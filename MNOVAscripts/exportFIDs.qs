// <GUI menuname="Export FIDs" shortcut="Ctrl+2" tooltip="Export the raw FIDs, parameters and picked peaks of this document" />
/*globals Application, simpleUtils, peakRefineDialog, MessageBox, NMRSpectrum, File, Dir, TextStream, MnUi, print*/

// exportFIDs.qs
// For every NMR spectrum in the active Mnova document this writes two text files:
//   <document>_<nn>_<experiment>_fid.txt     raw FID, same layout as the Mnova FID text exports made by hand
//   <document>_<nn>_<experiment>_params.txt  Parameters table (13C axis, pulse sequence, solvent, ...)
// They go into a folder <document>_FIDs next to the .mnova file, with a log, export_log.txt.
// Then it asks which spectra are which, and writes the picked peaks of all spectra to the same folder:
//   <document>_claudePeakPicked_mresnova.json
// That part is collectPeaks.qs (see exportPeaksToFolder at the end) and needs simpleUtils.qs and peakRefineDialog.qs.
// If they are missing, or the dialog is cancelled, the FIDs are still exported.
// The document itself is not changed.
// JEOL data: the spectral width is corrected here. The direction of the frequency axis and the F1 pairs need the FID points,
// which this script does not read (see below); jeol2std.py does that part afterwards.
// Spectra predicted by Mnova are skipped.
//
// The FID points are written by Mnova itself, with the function behind its menu item Export > Group Delay Corrected FID
// (see Mestrelab's exportGDCorrectedFID.qs). This script never reads them: scripts that read millions of points made
// Mnova 17.0.1 crash on Apple silicon.

function exportFIDs() {

    var logLines = [];

    function log(text) {
        logLines.push(text);
        print(text);
    }

    // ---------- small helpers ----------

    function trim(text) {
        return String(text).replace(/^\s+|\s+$/g, "");
    }

    function safeName(text) {
        return trim(text).replace(/[^A-Za-z0-9\-]+/g, "_").replace(/^_+|_+$/g, "");
    }

    function isList(value) {
        return Object.prototype.toString.call(value) === "[object Array]";
    }

    function writeText(path, writer) {
        var file = new File(path);
        if (!file.open(File.WriteOnly)) {
            throw new Error("cannot write " + path);
        }
        var stream = new TextStream(file);
        try {
            writer(stream);
            stream.flush();
        } catch (e) {
            file.close();
            File.remove(path);          // never leave half a file behind
            throw e;
        }
        file.close();
    }

    // ---------- parameters ----------

    function rawParam(spec, name) {
        var value;
        try {
            value = spec.getParam(name);
        } catch (e) {
            return undefined;
        }
        if (value === undefined || value === null || String(value) === "") {
            return undefined;
        }
        return value;
    }

    function textParam(spec, name) {
        var value = rawParam(spec, name);
        return value === undefined ? "" : trim(String(value).replace(/[\r\n\t]+/g, " "));
    }

    // Parameter of one dimension, e.g. ("Spectral Width", 2) -> getParam("Spectral Width[2]").
    // Dimension 1 is F1 and 2 is F2 (1H) in a 2D; a 1D has only dimension 1.
    function dimParam(spec, name, dim) {
        var value = rawParam(spec, name + "[" + dim + "]");
        if (value === undefined && spec.dimCount === 1) {
            value = rawParam(spec, name);
        }
        if (value === undefined) {      // whole parameter as "[F1 value, F2 value]"
            value = rawParam(spec, name);
            if (value !== undefined && !isList(value)) {
                value = String(value).replace(/^[\[(]|[\])]$/g, "").split(",");
            }
        }
        if (isList(value)) {
            value = value.length === spec.dimCount ? trim(value[dim - 1]) : undefined;
        }
        return value;
    }

    function dimNumber(spec, name, dim) {
        var value = parseFloat(dimParam(spec, name, dim));
        if (!isFinite(value)) {
            throw new Error("Mnova gave no number for the parameter " + name + "[" + dim + "]");
        }
        return value;
    }

    function firstNumber(spec, names) {
        for (var i = 0; i < names.length; i++) {
            var value = parseFloat(rawParam(spec, names[i]));
            if (isFinite(value)) {
                return value;
            }
        }
        return undefined;
    }

    // How the indirect dimension was recorded. Bruker stores it as FnMODE.
    function protocolF1(spec, pulse) {
        var names = { 1: "QF", 2: "QSEQ", 3: "TPPI", 4: "States", 5: "States-TPPI", 6: "Echo-Antiecho" };
        var mode = firstNumber(spec, ["acqu2s($FnMODE)", "acqu2s(FnMODE)", "acqu2s.FnMODE", "FnMODE"]);
        if (mode !== undefined && names[mode]) {
            return names[mode];
        }
        if (/^(hsqc|hmqc|hmbc|hcdept)[a-z]*et/i.test(pulse)) {
            log("   note: FnMODE could not be read; Echo-Antiecho taken from the pulse sequence name " + pulse);
            return "Echo-Antiecho";
        }
        log("   WARNING: could not tell how F1 was recorded (FnMODE); Protocol[1] is written as Unknown");
        return "Unknown";
    }

    // ---------- one spectrum ----------

    function isVarian(spec) {
        return /varian|agilent/i.test(textParam(spec, "Origin"));
    }

    function isJeol(spec) {
        return /jeol/i.test(textParam(spec, "Origin"));
    }

    // JEOL records 1.25 times the spectral width that Mnova reports (the outer parts are only filter roll-off), but the FID
    // holds all of it. The width that belongs to the FID points is points / acquisition time; the centre stays the same.
    // Only the direct dimension is affected. Anything other than 1 or 1.25 times is left alone and reported in the log.
    function correctJeolWidth(spec, axis) {
        var time = firstNumber(spec, ["Acquisition Time", "Acquisition Time[" + spec.dimCount + "]"]);
        var ratio = time > 0 ? axis.size / time / axis.sw : NaN;
        if (Math.abs(ratio - 1) < 0.005) {
            return;
        }
        if (!(Math.abs(ratio - 1.25) < 0.005)) {
            log("   WARNING: JEOL data, points / acquisition time is " + (isFinite(ratio) ? ratio.toFixed(3) : "not known") +
                " times the spectral width; expected 1.25. The width is written as Mnova gives it, so check the ppm axis");
            return;
        }
        var width = axis.size / time;
        axis.low -= (width - axis.sw) / 2;
        log("   JEOL data: spectral width " + axis.sw.toFixed(1) + " Hz corrected to the recorded " + width.toFixed(1) + " Hz");
        axis.sw = width;
    }

    // NOAH data: one pulse sequence (e.g. NOAH3_HMBC_HSQC_COSY) recorded several experiments, which TopSpin splits into
    // expnos such as 14001, 14002, 14003. The last digits give the position in the name. Returns "" if this is not NOAH.
    function noahModule(spec, pulse) {
        var parts = pulse.replace(/\.[A-Za-z]+$/, "").split("_");
        var expno = /(\d+)00(\d)[\/\\]ser$/.exec(textParam(spec, "Data File Name"));
        if (!/^noah\d/i.test(parts[0]) || !expno) {
            return "";
        }
        return parts[Number(expno[2])] || "";
    }

    function experimentLabel(spec, nuclei) {
        var type = String(spec.experimentType || "");
        if (spec.dimCount === 1) {
            return safeName(nuclei[0] + (type === "1D" ? "" : type.replace(/^1D/, "")));
        }
        var pulse = textParam(spec, "Pulse Sequence");
        var module = noahModule(spec, pulse);
        if (module) {
            return safeName(module);
        }
        if (/clip.*cosy/i.test(pulse)) {
            return "HSQC-CLIP-COSY";    // Mnova calls it plain HSQC
        }
        type = type.replace(/^2D-?/, "");
        var known = /hmbc|hsqc|cosy/i.exec(pulse);
        if (isJeol(spec) && known && (type === "Unknown" || type === "")) {
            return known[0].toUpperCase();      // e.g. ghmbcad_auto.jxp
        }
        return safeName((type === "Unknown" ? "" : type) || pulse || "2D");
    }

    function exportSpectrum(spec, prefix) {
        var is2D = spec.dimCount === 2;
        var i;

        if (typeof spec.exportGDCorrectedFID !== "function") {
            throw new Error("this version of Mnova has no exportGDCorrectedFID");
        }
        var dims = is2D ? [2, 1] : [1];     // Mnova's dimension numbers, direct dimension first
        var nCols = spec.fidCount(dims[0]);
        var nRows = is2D ? spec.fidCount(1) : 1;

        // Axis information. Hz = -(offset of the carrier from 0 ppm), the meaning it has in Mnova's own export for 1H.
        var axes = [];
        for (i = 0; i < dims.length; i++) {
            var sf = dimNumber(spec, "Spectrometer Frequency", dims[i]);
            var sw = dimNumber(spec, "Spectral Width", dims[i]);
            var low = dimNumber(spec, "Lowest Frequency", dims[i]);
            axes.push({
                nucleus: trim(dimParam(spec, "Nucleus", dims[i])),
                sf: sf,
                sw: sw,
                low: low,
                hz: -(low + sw / 2),
                size: i === 0 ? nCols : nRows,
                acquired: dimParam(spec, "Acquired Size", dims[i])
            });
        }
        // The direct dimension must be the one whose acquired size fits the row length.
        if (is2D && Number(axes[1].acquired) > nRows && Number(axes[1].acquired) <= nCols && Number(axes[0].acquired) <= nRows) {
            throw new Error("the parameters of F1 and F2 look swapped (acquired sizes " + axes[0].acquired + ", " + axes[1].acquired +
                "; FID " + nCols + " x " + nRows + ")");
        }

        var jeol = isJeol(spec);
        var label = experimentLabel(spec, [axes[0].nucleus]);
        var pulse = textParam(spec, "Pulse Sequence");
        log(prefix.substring(prefix.lastIndexOf("/") + 1) + "_" + label + ": " + nCols + (is2D ? " x " + nRows : "") + " points, " + pulse);

        // Non-uniform sampling: when Mnova has filled in the missing increments, the FID has more rows than were recorded.
        var nus = 0;
        try {
            var schema = is2D ? spec.getNusSchema() : [];
            nus = schema && schema.length ? schema.length : 0;
        } catch (e) {
            // older Mnova versions have no getNusSchema
        }
        if (nus) {
            log("   note: non-uniform sampling, " + nus + " sampled points; exported as Mnova holds it, " + nRows + " rows (" +
                axes[1].acquired + " acquired). Missing increments are Mnova's reconstruction, not measured data");
        }

        var delay = firstNumber(spec, ["acqus($GRPDLY)", "acqus(GRPDLY)", "acqus.GRPDLY", "GRPDLY"]);
        if (delay > 0) {
            log("   digital filter: GRPDLY " + delay + ", corrected by Mnova");
        }
        var varian = isVarian(spec);
        if (varian) {
            log("   Varian/Agilent data: frequency axis as Mnova holds it (mirrored compared with Bruker)");
        }

        if (jeol) {
            correctJeolWidth(spec, axes[0]);
            log("   JEOL data: FID points as Mnova holds them; run jeol2std.py on this folder before using the notebooks");
        }

        var protocol = is2D ? protocolF1(spec, pulse) : "None";
        var base = prefix + "_" + label;

        writeText(base + "_fid.txt", function (out) {
            for (var a = 0; a < axes.length; a++) {
                var d = "[" + (axes.length - a) + "] = ";
                out.write("Size" + d + axes[a].size + "\n" +
                    "Nucleus" + d + axes[a].nucleus + "\n" +
                    "SpectrometerFrequency" + d + axes[a].sf + "\n" +
                    "SpectralWidth" + d + axes[a].sw + "\n" +
                    "Hz" + d + axes[a].hz + "\n" +
                    "Zero" + d + (a === 0 && delay !== undefined && delay > 0 ? delay : 0) + "\n" +
                    "RealFT" + d + "false\n" +
                    "Quadrature" + d + "true\n" +
                    "Invert" + d + "false\n" +
                    "Protocol" + d + (a === 1 ? protocol : "None") + "\n");
            }
            out.write("DataPoints = \n");
        });
        var headerSize = new File(base + "_fid.txt").size;
        spec.exportGDCorrectedFID(base + "_fid.txt");       // Mnova adds the points after the header
        var dataSize = new File(base + "_fid.txt").size - headerSize;
        if (!(dataSize >= 4 * nCols * nRows)) {             // the shortest possible line, "0<tab>0", takes 4 bytes
            File.remove(base + "_fid.txt");
            throw new Error("Mnova wrote only " + dataSize + " bytes for " + nCols * nRows + " points; the file is incomplete");
        }

        function both(key) {            // "(F2 value, F1 value)" as in Mnova's Parameters table
            return axes.length === 1 ? String(axes[0][key]) : "(" + axes[0][key] + ", " + axes[1][key] + ")";
        }
        var table = [];
        var plain = ["Data File Name", "Title", "Comment", "Origin", "Solvent", "Temperature", "Pulse Sequence", "Experiment",
            "Probe", "Number of Scans", "Receiver Gain", "Relaxation Delay", "Pulse Width", "Acquisition Time", "Acquisition Date"];
        var module = is2D ? noahModule(spec, pulse) : "";
        for (i = 0; i < plain.length; i++) {
            var text = textParam(spec, plain[i]);
            if (module && plain[i] === "Pulse Sequence") {
                text += " [" + module + "]";    // otherwise all parts of a NOAH experiment look the same to the notebooks
            }
            table.push([plain[i], text]);
        }
        table.push(["Spectrometer Frequency", both("sf")]);
        table.push(["Spectral Width", both("sw")]);
        table.push(["Lowest Frequency", both("low")]);
        table.push(["Nucleus", both("nucleus")]);
        table.push(["Acquired Size", both("acquired")]);
        if (varian) {
            table.push(["Frequency Axis", "as recorded (mirrored compared with Bruker)"]);
            if (is2D) {
                table.push(["f1coef", textParam(spec, "procpar(f1coef)")]);
            }
        }
        if (jeol) {
            table.push(["Frequency Axis", "as recorded by JEOL (run jeol2std.py)"]);
        }
        writeText(base + "_params.txt", function (out) {
            out.write("\tParameter\tValue\n");
            for (var t = 0; t < table.length; t++) {
                out.write((t + 1) + "\t" + table[t][0] + "\t" + table[t][1] + "\n");
            }
        });

        for (i = 0; i < axes.length; i++) {
            log("   F" + (axes.length - i) + ": " + axes[i].nucleus + ", centre " + (-axes[i].hz / axes[i].sf).toFixed(3) +
                " ppm, width " + (axes[i].sw / axes[i].sf).toFixed(2) + " ppm");
        }
    }

    // ---------- the document ----------

    // Exports the document and returns the message to show at the end.
    function exportDocument(doc) {
        logLines = [];
        var path = String(doc.name).replace(/\\/g, "/");
        var slash = path.lastIndexOf("/");
        if (slash < 0) {                    // never saved, so there is no folder to export to
            return { ok: false, text: path + ": not exported, because it has not been saved as a .mnova file" };
        }
        var folder = path.substring(0, slash);
        var name = safeName(path.substring(slash + 1).replace(/\.mnova$/i, "")) || "spectra";
        var outFolder = folder + "/" + name + "_FIDs";
        new Dir(folder + "/").mkpath(outFolder);
        if (!new Dir(outFolder).exists) {
            return { ok: false, text: name + ": could not create the folder " + outFolder };
        }

        function saveLog() {
            writeText(outFolder + "/export_log.txt", function (out) {
                out.write(logLines.join("\n") + "\n");
            });
        }

        log("exportFIDs: " + path);
        var count = 0, exported = 0, problems = 0, predicted = 0;
        for (var p = 0; p < doc.pageCount(); p++) {
            var page = doc.page(p);
            for (var j = 0; j < page.itemCount(); j++) {
                var spec = new NMRSpectrum(page.item(j));
                if (!spec.isValid()) {
                    continue;
                }
                count++;
                if (/predict/i.test(textParam(spec, "Origin"))) {
                    predicted++;
                    log("SKIPPED: page " + (p + 1) + ", " + spec.title + ": predicted by Mnova, not measured");
                    continue;
                }
                logLines.push("page " + (p + 1) + ", " + spec.title);
                saveLog();                  // if Mnova stops here, the last line of the log names the spectrum
                var prefix = outFolder + "/" + name + "_" + (count < 10 ? "0" : "") + count;
                try {
                    if (spec.dimCount > 2) {
                        throw new Error("only 1D and 2D spectra are supported");
                    }
                    if (!spec.fidIsFID()) {
                        throw new Error("Mnova holds only the processed spectrum, not the FID");
                    }
                    if (spec.specCount > 1) {
                        log("   WARNING: stacked spectra; only the current one is exported");
                    }
                    exportSpectrum(spec, prefix);
                    exported++;
                } catch (e) {
                    problems++;
                    log("NOT EXPORTED: page " + (p + 1) + ", " + spec.title + ": " + (e.message || e));
                }
            }
        }
        logLines.push("FIDs finished");
        saveLog();
        return {
            ok: problems === 0,
            folder: outFolder,
            saveLog: saveLog,
            text: name + ": " + exported + " of " + (count - predicted) + " spectra exported to " + outFolder +
                (problems ? " (see export_log.txt for the others)" : "")
        };
    }

    var doc = Application.mainWindow.activeDocument;
    if (!doc) {
        MessageBox.critical("Open a Mnova document first.", MessageBox.Ok);
        return;
    }
    var result = exportDocument(doc);
    var message = result.text;
    var ok = result.ok;
    if (result.folder) {                    // the FIDs are safely on disk before the peaks are touched
        var peaks;
        try {
            peaks = exportPeaksToFolder(doc, result.folder);
        } catch (e) {
            peaks = { ok: false, text: "Peaks not exported: " + (e.message || e) };
        }
        log(peaks.text);
        result.saveLog();
        message += "\n\n" + peaks.text;
        ok = ok && peaks.ok;
    }
    if (ok) {
        MessageBox.information(message, MessageBox.Ok);
    } else {
        MessageBox.warning(message, MessageBox.Ok);
    }
}

// The picked peaks of every spectrum in the document as JSON, for automatic peak refinement (simpleNMRclaudePeakRefine).
// This is collectPeaks.qs with two changes: the JSON file goes into outFolder, and the result is returned as a message
// instead of shown in its own box. The spectra are chosen in peakRefineDialog.qs; the choices are remembered in
// peakRefine_exptIdentifiers.json in the document's folder, as collectPeaks.qs does. No server is contacted.
function exportPeaksToFolder(doc, outFolder) {

    if (typeof simpleUtils !== "function" || typeof peakRefineDialog !== "function") {
        return { ok: false, text: "Peaks not exported: simpleUtils.qs or peakRefineDialog.qs is not loaded in Mnova" };
    }

    var su = new simpleUtils();
    var result = su.splitPathAndFilename(doc.name);

    // molecule (optional: only its formula is used by the refinement) and hostname
    var spectra = {};
    su.addMoleculeBlocks(spectra, su.getActiveMolecule(doc, Application.molecule));
    spectra["hostname"] = su.hostnameBlock();

    // every spectrum, with all peaks and their details
    var collected = su.collectSpectra(doc, {details: true});
    for (var key in collected) {
        spectra[key] = collected[key];
    }
    var spectra_with_peaks = su.spectraWithPeaks(spectra);
    if (spectra_with_peaks.length === 0) {
        return { ok: true, text: "No peaks exported: no spectrum in this document has picked peaks" };
    }

    // the labels chosen last time for this folder (falls back once to the verify step's choices)
    var exptIdentifiersJsonFilename = result.directoryPath + "/peakRefine_exptIdentifiers.json";
    var previousChoices = su.readJson(exptIdentifiersJsonFilename, null);
    if (previousChoices === null) {
        previousChoices = su.readJson(result.directoryPath + "/exptIdentifiers.json", null);
    }

    var chosen_spectra = peakRefineDialog(spectra_with_peaks, previousChoices, result["name"]);
    if (chosen_spectra === undefined) {
        return { ok: false, text: "Peaks not exported: no spectra chosen" };
    }

    // HSQC_0, HMBC_0, ... and the chosenSpectra block
    if (su.applyChosenSpectra(spectra, chosen_spectra) === undefined) {
        return { ok: false, text: "Peaks not exported: the chosen spectra could not be used" };
    }
    su.hsqcIntensitiesFromIntegrals(spectra);

    // not used by the peak refinement; written with neutral values so the file has
    // every field of the shared simpleNMR JSON format (simpleNMRbuilder contract)
    spectra["MNOVAcalcMethod"] = su.makeBlock("MNOVAcalcMethod", "");
    spectra["exptIdentifiers"] = su.makeListBlock("exptIdentifiers", chosen_spectra["exptIdentifiers"]);

    // remember the choices for next time (by spectrum name) - never written to the
    // verify step's exptIdentifiers.json
    su.writeJson(exptIdentifiersJsonFilename, chosen_spectra["choices"], 2);

    spectra["workingDirectory"] = su.makeBlock("workingDirectory", result["directoryPath"]);
    spectra["workingFilename"] = su.makeBlock("workingFilename", result["name"]);
    spectra["simulatedAnnealing"] = su.makeBlock("simulatedAnnealing", false);   // placeholder
    spectra["ml_consent"] = su.makeBlock("ml_consent", false);                   // placeholder
    spectra["spectraWithPeaks"] = su.makeListBlock("spectraWithPeaks", spectra_with_peaks);

    var jsonfilename = outFolder + "/" + result.name + "_claudePeakPicked_mresnova.json";
    if (new File(jsonfilename).exists) {
        File.remove(jsonfilename);          // so an old file cannot pass for a new one if writing fails
    }
    su.writeJson(jsonfilename, spectra, 4);
    if (!new File(jsonfilename).exists) {
        return { ok: false, text: "Peaks not exported: could not write " + jsonfilename };
    }
    return {
        ok: true,
        text: "Peaks exported to " + jsonfilename + " (" + chosen_spectra["checked_spectra"].length + " spectra chosen)"
    };
}

// Button on the simpleNMRTools ribbon page and entry in the Web Services menu (see simpleNMRtools.mui)
if (this.MnUi && MnUi.simpleNMRtools) {
    MnUi.simpleNMRtools.simpleNMRtools_exportFIDs = exportFIDs;
}
