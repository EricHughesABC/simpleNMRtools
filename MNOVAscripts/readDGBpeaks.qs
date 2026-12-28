/*globals Application, simpleUtils, MessageBox, FileDialog, NMRSpectrum, Peak, Peaks, Integral, Integrals, SpectrumRegion, EXPT, exptKey, File, Dir, TextStream, nmr, MnUi, print*/

// readDGBpeaks.qs
// Reads the peak lists written by Alan's DGB_correlations notebook (<experiment>_DGB_Correlations.txt) and sets them
// as the peaks of the active Mnova document:
//   2D spectra   every chosen file (HSQC, HMBC, HSQC-CLIP-COSY, HSQC-DD) goes to the 2D spectrum it was made from
//   1D 1H        one peak at each proton shift of the HSQC file
//   1D 13C       one peak at each carbon shift of the HSQC and HMBC files
//   HSQC         one integral around each peak, with Alan's signed intensity as its value (see setIntegrals below)
// The old peaks of these spectra are replaced. They are first saved in <document>_peaksBeforeRefine.json, the file that
// readRevisedPeaks.qs also uses, so undoRefinedPeaks() puts them back.
// The old integrals of the HSQC are replaced too and are NOT saved. Other integrals and multiplets are not touched.
//
// Which spectrum belongs to a file:
//   1. the Data File Name in the _params.txt that exportFIDs.qs wrote next to the FID, or the raw data folder in #DataPath
//   2. otherwise the experiment type and pulse program in the header of the file
//   3. if several spectra still fit, the active one (click on it before pressing the button)

function readDGBpeaks() {

    // Shifts closer than this (ppm) become one peak in the 1D spectrum. Real carbons only 0.04 ppm apart do occur.
    var SAME_H = 0.001;
    var SAME_C = 0.02;
    // Carbon peaks closer than this are kept, but counted in the final message.
    var CLOSE_C = 0.1;
    // Half the width (1H) and half the height (13C) of an HSQC integral in ppm, as in simpleIntegrate.qs.
    // Boxes that would overlap are made smaller.
    var BOX_H = 0.025;
    var BOX_C = 0.25;

    var su = new simpleUtils();

    // ---------- small helpers ----------

    function trim(text) {
        return String(text).replace(/^\s+|\s+$/g, "");
    }

    function param(spec, name) {
        var value;
        try {
            value = spec.getParam(name);
        } catch (e) {
            return "";
        }
        return value === undefined || value === null ? "" : trim(value);
    }

    function slashes(path) {
        return String(path).replace(/\\/g, "/");
    }

    function fileName(path) {
        return slashes(path).replace(/^.*\//, "");
    }

    function readText(path) {
        var file = new File(path);
        if (!file.open(File.ReadOnly)) {
            return null;
        }
        var text = new TextStream(file, "UTF-8").readAll();
        file.close();
        return text;
    }

    function exists(path) {
        return new Dir(path).fileExists(path);
    }

    // ---------- Alan's file ----------

    // Returns {name, path, type, pulse, dataPath, dataFile, rows: [{c, h, amp}]}; throws if it is not such a file.
    function readPeakFile(path) {
        var text = readText(path);
        if (text === null) {
            throw new Error("could not be opened");
        }
        var out = { name: fileName(path), path: path, type: "", pulse: "", dataPath: "", dataFile: "", rows: [] };
        var lines = text.split(/\r\n|\r|\n/);
        var inTable = false;
        for (var i = 0; i < lines.length; i++) {
            var line = trim(lines[i]);
            var m;
            if (line === "") {
                continue;
            }
            if (line.charAt(0) === "#") {
                if ((m = /^#DataPath:\s*(.*)$/.exec(line))) {
                    out.dataPath = slashes(m[1]);
                } else if ((m = /^#Experiment:\s*([^,;]+)(?:,\s*pulse program\s+([^;]*))?/.exec(line))) {
                    out.type = trim(m[1]);
                    out.pulse = trim(m[2] || "");
                } else if (/^#F1ppm/.test(line)) {
                    inTable = true;
                }
                continue;
            }
            if (!inTable) {
                continue;
            }
            var parts = line.split(/\s+/);
            var row = { c: Number(parts[0]), h: Number(parts[1]), amp: Number(parts[2]) };
            if (parts.length < 3 || !isFinite(row.c) || !isFinite(row.h) || !isFinite(row.amp)) {
                throw new Error("line " + (i + 1) + " is not 'F1ppm F2ppm Amp': " + line);
            }
            if (row.amp === 0) {
                row.amp = 0.05;             // written as 0.0 because it is below 0.05 % of the strongest peak
            }
            out.rows.push(row);
        }
        if (!inTable) {
            throw new Error("has no #F1ppm line, so it is not a DGB_Correlations file");
        }
        if (out.rows.length === 0) {
            throw new Error("holds no peaks");
        }
        if (out.type === "") {
            m = /clip|hmbc|hsqc/i.exec(out.name);
            out.type = !m ? "" : /clip/i.test(out.name) ? "HSQC-CC" : m[0].toUpperCase();
        }

        // the parameters that exportFIDs.qs wrote for this spectrum
        var paramsPath = path.replace(/_fid_DGB_Correlations\.txt$/i, "_params.txt");
        if (paramsPath !== path && exists(paramsPath)) {
            m = /(?:^|\n)\d+\tData File Name\t([^\r\n]*)/.exec(readText(paramsPath) || "");
            out.dataFile = m ? trim(m[1]) : "";
        }
        return out;
    }

    // ---------- the spectra of the document ----------

    function isPredicted(spec) {
        return /predict/i.test(param(spec, "Origin") + " " + spec.subtype);
    }

    // The type of a 1H-13C 2D spectrum in the words of Alan's notebook, or "" if it can not be told.
    function type2D(spec) {
        var pulse = param(spec, "Pulse Sequence");
        var text = pulse + " " + (spec.experimentType || "") + " " + param(spec, "Class");
        if (/clip/i.test(text)) {
            return "HSQC-CC";
        }
        if (/hcdept|ddept/i.test(text)) {
            return "HSQC-DD";
        }
        if (/noah/i.test(pulse)) {              // the name of the pulse program holds several experiments
            text = String(spec.experimentType || "") + " " + param(spec, "Class");
        }
        var m = /hmbc|hsqc|hmqc/i.exec(text);
        return m ? m[0].toUpperCase() : "";
    }

    function listSpectra(doc) {
        var list = [];
        for (var p = 0; p < doc.pageCount(); p++) {
            var page = doc.page(p);
            for (var j = 0; j < page.itemCount(); j++) {
                var spec = new NMRSpectrum(page.item(j));
                if (!spec.isValid() || isPredicted(spec)) {
                    continue;
                }
                var nucleus = param(spec, "Nucleus");
                var twoD = spec.dimCount === 2 || nucleus.indexOf(",") !== -1;
                list.push({
                    spec: spec,
                    page: p + 1,
                    twoD: twoD,
                    hc: twoD && /13C/.test(nucleus) && /1H/.test(nucleus),
                    nucleus: nucleus,
                    pulse: param(spec, "Pulse Sequence"),
                    dataFile: param(spec, "Data File Name"),
                    type: twoD ? type2D(spec) : ""
                });
            }
        }
        return list;
    }

    // The active spectrum if it is one of these, otherwise undefined
    function activeOf(list) {
        var active = nmr.activeSpectrum();
        if (!active) {
            return undefined;
        }
        active = new NMRSpectrum(active);
        if (!active.isValid()) {
            return undefined;
        }
        for (var i = 0; i < list.length; i++) {
            if (list[i].dataFile === param(active, "Data File Name") && list[i].spec.title === active.title) {
                return list[i];
            }
        }
        return undefined;
    }

    function select(list, test) {
        var out = [];
        for (var i = 0; i < list.length; i++) {
            if (test(list[i])) {
                out.push(list[i]);
            }
        }
        return out;
    }

    // last two folders of a path: <sample>/<experiment>
    function tail(path) {
        var parts = slashes(path).replace(/\/+$/, "").split("/");
        return parts.length < 2 ? "" : parts.slice(-2).join("/");
    }

    // The spectrum a peak file belongs to; throws with the reason if there is none.
    function findSpectrum(file, spectra) {
        var hc = select(spectra, function (s) { return s.hc; });
        var found;
        if (file.dataFile !== "") {
            found = select(hc, function (s) { return s.dataFile === file.dataFile; });
        } else {
            found = select(hc, function (s) {
                return s.dataFile !== "" && tail(file.dataPath) !== "" &&
                    tail(slashes(s.dataFile).replace(/\/(pdata\/.*|[^\/]*)$/, "")) === tail(file.dataPath);
            });
        }
        if (found.length === 0) {
            if (file.dataFile !== "") {
                var answer = MessageBox.question(file.name + "\nwas made from the data file\n" + file.dataFile +
                    "\nwhich is not in this document. Is this the right document?\n\n" +
                    "Yes: use it for the " + file.type + " spectrum of this document anyway.\nNo: leave this file out.",
                    MessageBox.Yes, MessageBox.No);
                if (answer !== MessageBox.Yes) {
                    throw new Error("left out, it belongs to another document");
                }
            }
            found = select(hc, function (s) { return s.type === file.type; });
            var pulse = file.pulse.replace(/\s*\[.*\]$/, "").toLowerCase();
            var same = select(found, function (s) { return pulse !== "" && s.pulse.toLowerCase() === pulse; });
            if (same.length > 0) {
                found = same;
            }
        }
        if (found.length === 0) {
            throw new Error("no " + (file.type || "matching 2D") + " spectrum found in this document");
        }
        if (found.length > 1) {
            var active = activeOf(found);
            if (!active) {
                throw new Error(found.length + " spectra fit; click on the right one and press the button again");
            }
            return active;
        }
        return found[0];
    }

    // The 1D spectrum of a nucleus: the active one if it fits, otherwise the last one in the document
    // (Alan's notebook also uses the last). Pure shift, DEPT, APT and selective experiments are not used.
    function find1D(spectra, nucleus) {
        var found = select(spectra, function (s) {
            var text = s.pulse + " " + (s.spec.experimentType || "") + " " + param(s.spec, "Experiment");
            return !s.twoD && s.nucleus === nucleus &&
                !/psyche|pure.?shift|dept|\bapt|jmod|noe|roe|tocsy|mlev|dipsi|selcs/i.test(text);
        });
        if (found.length === 0) {
            return undefined;
        }
        var chosen = activeOf(found) || found[found.length - 1];
        chosen.others = found.length - 1;
        return chosen;
    }

    // ---------- 1D peak lists ----------

    // Adds values to list, leaving out those within same ppm of a value that is already there.
    function addShifts(list, values, same) {
        for (var i = 0; i < values.length; i++) {
            var known = false;
            for (var k = 0; k < list.length && !known; k++) {
                known = Math.abs(list[k] - values[i]) <= same + 1e-9;
            }
            if (!known) {
                list.push(values[i]);
            }
        }
    }

    function column(file, key) {
        var out = [];
        for (var i = 0; i < file.rows.length; i++) {
            out.push(file.rows[i][key]);
        }
        return out;
    }

    // ---------- old peaks ----------

    // Same file and layout as savePeaksBeforeRefine in readRevisedPeaks.qs, for undoRefinedPeaks.qs.
    // Returns a line for the final message; throws if the old peaks could not be saved.
    function saveOldPeaks(doc, jobs, folder) {
        var base = doc.name ? su.splitPathAndFilename(slashes(doc.name)) : { directoryPath: folder, name: "unsaved" };
        var path = base.directoryPath + "/" + base.name + "_peaksBeforeRefine.json";
        var snap = exists(path) ? su.readJson(path, null) : null;
        if (!snap || !snap.spectra || snap.restored) {
            snap = { "datatype": "peaksBeforeRefine", "version": 1, "document": doc.name,
                     "created": new Date().toString(), "restored": false, "spectra": {} };
        }
        var added = 0, kept = 0;
        for (var i = 0; i < jobs.length; i++) {
            var s = jobs[i].target;
            if (snap.spectra.hasOwnProperty(s.dataFile)) {
                kept++;
                continue;
            }
            var peaks = s.spec.peaks();
            var list = [];
            for (var p = 0; p < peaks.count; p++) {
                var pk = peaks.at(p);
                list.push({ "delta1": pk.delta(1), "delta2": s.twoD ? pk.delta(2) : 0, "intensity": pk.intensity,
                            "type": pk.type, "kind": pk.kind, "flags": pk.flags, "annotation": pk.annotation });
            }
            snap.spectra[s.dataFile] = { "key": jobs[i].key, "title": s.spec.title, "dimCount": s.twoD ? 2 : 1, "peaks": list };
            added++;
        }
        if (added > 0 && !su.writeJson(path, snap, 2)) {
            throw new Error("The old peaks could not be saved to\n" + path + "\nNothing was changed.");
        }
        return "To get the old peaks back, run undoRefinedPeaks()." +
            (kept ? " For " + kept + " of these spectra that means the peaks saved on " + snap.created +
                    ", before the first read-in, not the ones just replaced." : "");
    }

    // ---------- HSQC integrals ----------

    // One box {h, c} (half width, half height) for each row, small enough that the boxes do not overlap. Otherwise a peak
    // lies in its neighbour's box and simpleNMR gives it the neighbour's integral.
    function boxes(rows) {
        var out = [], a, b;
        for (a = 0; a < rows.length; a++) {
            out.push({ h: BOX_H, c: BOX_C });
        }
        for (a = 0; a < rows.length; a++) {
            for (b = a + 1; b < rows.length; b++) {
                var dh = Math.abs(rows[a].h - rows[b].h), dc = Math.abs(rows[a].c - rows[b].c);
                if (dh >= 2 * BOX_H || dc >= 2 * BOX_C || (dh === 0 && dc === 0)) {
                    continue;
                }
                if (dh / BOX_H >= dc / BOX_C) {         // split them where they are further apart
                    out[a].h = Math.min(out[a].h, 0.49 * dh);
                    out[b].h = Math.min(out[b].h, 0.49 * dh);
                } else {
                    out[a].c = Math.min(out[a].c, 0.49 * dc);
                    out[b].c = Math.min(out[b].c, 0.49 * dc);
                }
            }
        }
        return out;
    }

    function setPeakRows(spec, rows) {
        var peaks = new Peaks();
        for (var n = 0; n < rows.length; n++) {
            peaks.append(new Peak(rows[n].c, rows[n].h, rows[n].amp));
        }
        spec.setPeaks(peaks);
    }

    // The integral value that simpleNMR's verify would use for each row, found with its own functions in simpleUtils.qs.
    // Returns undefined if peaks and integrals do not pair up.
    function valuesForVerify(spec, rows) {
        if (spec.integrals().count !== rows.length || spec.peaks().count !== rows.length) {
            return undefined;
        }
        var key = exptKey(EXPT.HSQC, 0);
        var block = su.spectrumBlock(spec, false);
        if (block.peaks.count !== rows.length) {
            return undefined;
        }
        var n;
        for (n = 0; n < rows.length; n++) {
            block.peaks.data[n].intensity = NaN;        // stays NaN if no integral contains the peak
        }
        var all = {};
        all[key] = block;
        su.hsqcIntensitiesFromIntegrals(all);
        var out = [];
        for (n = 0; n < rows.length; n++) {
            var pk = block.peaks.data[n];
            if (!isFinite(pk.intensity) || Math.abs(pk.delta1 - rows[n].c) > 0.001 || Math.abs(pk.delta2 - rows[n].h) > 0.001) {
                return undefined;
            }
            out.push(pk.intensity);
        }
        return out;
    }

    // "equal": the values are Alan's intensities; "proportional": they are, apart from one common factor;
    // "signs": only the signs agree; "": not even that
    function compare(values, rows) {
        if (!values) {
            return "";
        }
        var n, top = 0;
        for (n = 1; n < rows.length; n++) {
            top = Math.abs(rows[n].amp) > Math.abs(rows[top].amp) ? n : top;
        }
        var factor = values[top] / rows[top].amp;
        var equal = true, proportional = isFinite(factor) && factor > 0;
        for (n = 0; n < rows.length; n++) {
            if (!(values[n] * rows[n].amp > 0)) {
                return "";
            }
            var margin = 0.01 * Math.abs(rows[n].amp) + 0.01;
            equal = equal && Math.abs(values[n] - rows[n].amp) <= margin;
            proportional = proportional && Math.abs(values[n] / factor - rows[n].amp) <= margin;
        }
        return equal ? "equal" : proportional ? "proportional" : "signs";
    }

    // Puts an integral around every HSQC peak. Mnova has no script function that sets the value of an integral: it always
    // calculates it. The value can only become Alan's intensity through Mnova's calculation method "Peaks", which takes it
    // from the peaks in the box instead of from the spectrum, and through the normalization factor. Whether that works for
    // peaks made by a script is not documented, so the result is checked every time, with the values that verify would read.
    // Returns a line for the final message.
    function setIntegrals(spec, rows) {
        var box = boxes(rows), n;

        function measured() {
            var list = new Integrals();
            for (n = 0; n < rows.length; n++) {
                var region = new SpectrumRegion(rows[n].h - box[n].h, rows[n].h + box[n].h,
                                                rows[n].c - box[n].c, rows[n].c + box[n].c);
                list.append(new Integral(spec, region, false));
            }
            spec.setIntegrals(list);
            setPeakRows(spec, rows);        // making integrals can add or move peaks (see simpleIntegrate.qs)
            spec.update();
        }

        function result() {
            return compare(valuesForVerify(spec, rows), rows);
        }

        function normalize(factor) {
            var list = spec.integrals();
            list.normValue = factor;
            spec.setIntegrals(list);
            setPeakRows(spec, rows);
            spec.update();
        }

        var state = "";
        try {
            measured();
            var old = spec.integrals().at(0).calculationParams, params = {};
            for (var name in old) {
                params[name] = old[name];
            }
            params.method = "Peaks";
            params.ellipticalShape = false;
            spec.recalculateIntegrals(params);
            spec.update();
            state = result();
            if (state === "proportional") {
                var before = spec.integrals().normValue;
                var values = valuesForVerify(spec, rows), top = 0;
                for (n = 1; n < rows.length; n++) {
                    top = Math.abs(rows[n].amp) > Math.abs(rows[top].amp) ? n : top;
                }
                var factor = values[top] / rows[top].amp;
                var base = isFinite(before) && before !== 0 ? before : 1;
                var tries = [base * factor, base / factor];
                for (var t = 0; t < tries.length && state !== "equal"; t++) {
                    normalize(tries[t]);
                    state = result();
                }
                if (state !== "equal") {
                    normalize(before);
                    state = result();
                }
            }
        } catch (e) {
            print("readDGBpeaks: integrals from the peaks failed: " + (e.message || e));
            state = "";
        }
        if (state === "equal") {
            return "HSQC integrals: " + rows.length + " set, each with the intensity of its peak.";
        }
        if (state === "proportional") {
            return "HSQC integrals: " + rows.length + " set. They are Alan's intensities times one common factor.";
        }

        // Mnova did not take the values from the peaks: integrals measured in the spectrum, if they have the right signs
        try {
            measured();
            state = result();
        } catch (e2) {
            print("readDGBpeaks: measured integrals failed: " + (e2.message || e2));
            state = "";
        }
        if (state !== "") {
            return "HSQC integrals: " + rows.length + " set, but Mnova measured their values in the spectrum. " +
                "They are not Alan's intensities; only the signs agree.";
        }
        spec.setIntegrals(new Integrals());
        setPeakRows(spec, rows);
        spec.update();
        return "HSQC integrals: none set. Mnova could only measure them in the spectrum, and those values do not match the " +
            "signs of Alan's peaks. Without integrals, verify warns you and then uses the peak intensities, which are Alan's.";
    }

    // ---------- main ----------

    var doc = Application.mainWindow.activeDocument;
    if (!doc) {
        MessageBox.critical("Open a Mnova document first.", MessageBox.Ok);
        return;
    }

    // start in the folder that exportFIDs.qs made for this document
    var startFolder = "";
    if (doc.name) {
        var d = su.splitPathAndFilename(slashes(doc.name));
        startFolder = d.directoryPath;
        var fids = startFolder + "/" +
            (trim(d.name).replace(/[^A-Za-z0-9\-]+/g, "_").replace(/^_+|_+$/g, "") || "spectra") + "_FIDs";
        if (new Dir(fids).exists) {
            startFolder = fids;
        }
    }
    var paths = FileDialog.getOpenFileNames("*_DGB_Correlations.txt",
        "Choose the HSQC and HMBC peak files together (Ctrl or Cmd click)", startFolder);
    if (!paths || paths.length === 0) {
        print("readDGBpeaks: no file chosen");
        return;
    }

    var spectra = listSpectra(doc);
    var problems = [], notes = [], jobs = [];
    var hsqc, hmbcs = [];
    var i, k;

    for (i = 0; i < paths.length; i++) {
        try {
            var file = readPeakFile(slashes(paths[i]));
            var target = findSpectrum(file, spectra);
            for (k = 0; k < jobs.length; k++) {
                if (jobs[k].target === target) {
                    throw new Error("belongs to the same spectrum as " + jobs[k].file.name + "; choose only one of them");
                }
            }
            jobs.push({ target: target, file: file, key: file.type + "_0", label: file.type });
            if (file.type === "HMBC") {
                hmbcs.push(file);
            } else if (file.type === "HSQC") {
                var edited = Math.min.apply(null, column(file, "amp")) < 0;
                if (!hsqc || edited || !hsqc.edited) {  // an edited HSQC goes first, then the last one, as in the notebook
                    hsqc = file;
                    hsqc.edited = edited;
                }
            }
        } catch (e) {
            problems.push(fileName(paths[i]) + ": " + (e.message || e));
        }
    }

    // the two 1D spectra
    if (hsqc) {
        var protons = [], carbons = [];
        addShifts(protons, column(hsqc, "h"), SAME_H);
        var own = column(hsqc, "c");
        addShifts(carbons, own, 0.001);                 // carbons the HSQC lists separately stay separate
        for (i = 0; i < hmbcs.length; i++) {
            addShifts(carbons, column(hmbcs[i], "c"), SAME_C);
        }
        var h1 = find1D(spectra, "1H"), c13 = find1D(spectra, "13C");
        if (h1) {
            jobs.push({ target: h1, shifts: protons, key: "H1_1D_0", label: "1D 1H" });
        } else {
            notes.push("There is no 1D 1H spectrum in this document.");
        }
        if (c13) {
            jobs.push({ target: c13, shifts: carbons, key: "C13_1D_0", label: "1D 13C" });
            if (hmbcs.length === 0) {
                notes.push("No HMBC file was read, so the 1D 13C has no peaks for carbons without H.");
            }
            carbons.sort(function (a, b) { return a - b; });
            var close = 0;
            for (i = 1; i < carbons.length; i++) {
                close += carbons[i] - carbons[i - 1] < CLOSE_C ? 1 : 0;
            }
            if (close) {
                notes.push(close + " pair(s) of 1D 13C peaks are less than " + CLOSE_C +
                    " ppm apart: check whether they are the same carbon.");
            }
        } else {
            notes.push("There is no 1D 13C spectrum in this document.");
        }
        for (i = 0; i < hsqc.rows.length; i++) {
            if (Math.abs(hsqc.rows[i].h) < 0.05 && Math.abs(hsqc.rows[i].c) < 0.5) {
                notes.push("The HSQC list contains TMS (0 ppm). Delete it before you press verify.");
                break;
            }
        }
    } else if (jobs.length) {
        notes.push("No HSQC file was read, so the 1D spectra were not changed.");
    }

    if (jobs.length === 0) {
        MessageBox.warning("No peaks were set.\n\n" + problems.join("\n"), MessageBox.Ok);
        return;
    }

    // save all old peaks before the first one is replaced
    var undo;
    try {
        undo = saveOldPeaks(doc, jobs, startFolder || slashes(paths[0]).replace(/\/[^\/]*$/, ""));
    } catch (e2) {
        MessageBox.critical(String(e2.message || e2), MessageBox.Ok);
        return;
    }

    var done = [];
    for (i = 0; i < jobs.length; i++) {
        var job = jobs[i], spec = job.target.spec;
        var where = job.label + " (page " + job.target.page + ")";
        var wanted = job.file ? job.file.rows.length : job.shifts.length;
        try {
            if (job.file) {
                setPeakRows(spec, job.file.rows);
            } else {
                var peaks = new Peaks();
                for (k = 0; k < wanted; k++) {
                    peaks.append(new Peak(job.shifts[k], spec));    // the height comes from the spectrum
                }
                spec.setPeaks(peaks);
            }
            spec.update();
            var count = spec.peaks().count;
            if (count !== wanted) {
                problems.push(where + ": Mnova holds " + count + " peaks instead of " + wanted);
            }
            done.push(where + ": " + count + " peaks" +
                (job.target.others ? ", the document has " + job.target.others + " more of this kind" : ""));
            if (job.file && job.file.type === "HSQC") {
                if (spec.integrals().count > 0) {
                    undo += " The old HSQC integrals are not saved: press integrate 2D after that.";
                }
                notes.push(setIntegrals(spec, job.file.rows));
                if (spec.peaks().count !== wanted) {
                    problems.push(where + ": after the integrals Mnova holds " + spec.peaks().count + " peaks instead of " + wanted);
                }
            }
        } catch (e3) {
            problems.push(where + ": " + (e3.message || e3));
        }
    }

    var message = "Peaks set:\n  " + done.join("\n  ") +
        (problems.length ? "\n\nNot done:\n  " + problems.join("\n  ") : "") +
        (notes.length ? "\n\n" + notes.join("\n") : "") + "\n\n" + undo;
    print(message);
    if (problems.length) {
        MessageBox.warning(message, MessageBox.Ok);
    } else {
        MessageBox.information(message, MessageBox.Ok);
    }
}

// Button on the simpleNMRTools ribbon page and entry in the Web Services menu (see simpleNMRtools.mui)
if (this.MnUi && MnUi.simpleNMRtools) {
    MnUi.simpleNMRtools.simpleNMRtools_readDGBpeaks = readDGBpeaks;
}
