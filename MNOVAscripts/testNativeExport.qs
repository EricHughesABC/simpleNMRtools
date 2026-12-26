// testNativeExport.qs
// A one-off test. It asks Mnova which file formats a script may save, then lets Mnova itself save the spectrum on the
// current page in every text format on that list. The files go into <document>_native_test next to the .mnova file.
// The document is not changed. Mnova may show an options window for a format: accept it with OK.

function testNativeExport() {

    function writeText(path, text) {
        var file = new File(path);
        if (!file.open(File.WriteOnly)) {
            throw new Error("cannot write " + path);
        }
        var stream = new TextStream(file);
        stream.write(text);
        stream.flush();
        file.close();
    }

    var doc = Application.mainWindow.activeDocument;
    if (!doc) {
        MessageBox.critical("Open a Mnova document first.", MessageBox.Ok);
        return;
    }
    var path = String(doc.name).replace(/\\/g, "/");
    var slash = path.lastIndexOf("/");
    if (slash < 0) {
        MessageBox.critical("Save the document as a .mnova file first.", MessageBox.Ok);
        return;
    }
    var folder = path.substring(0, slash);
    var name = path.substring(slash + 1).replace(/\.mnova$/i, "").replace(/[^A-Za-z0-9\-]+/g, "_");
    var outFolder = folder + "/" + name + "_native_test";
    new Dir(folder + "/").mkpath(outFolder);

    var filters = String(serialization.saveFilters()).split(";;");
    var log = "Formats a script may save (" + filters.length + "):\n" + filters.join("\n") + "\n\nTests:\n";
    var logPath = outFolder + "/native_test_log.txt";
    writeText(logPath, log);

    var tried = 0;
    for (var i = 0; i < filters.length; i++) {
        if (!/txt|ascii|text|fid/i.test(filters[i])) {
            continue;
        }
        tried++;
        var extension = /\*\.([A-Za-z0-9]+)/.exec(filters[i]);
        var target = outFolder + "/test_" + (i + 1) + "." + (extension ? extension[1] : "txt");
        log += (i + 1) + ". " + filters[i] + ": ";
        writeText(logPath, log + "started\n");      // if Mnova stops here, the log names the format
        try {
            var answer = serialization.save(target, filters[i]);
            log += "returned " + answer + ", file " + (new File(target).exists ? "written" : "NOT written") + "\n";
        } catch (e) {
            log += "error: " + (e.message || e) + "\n";
        }
        writeText(logPath, log);
    }
    writeText(logPath, log + "finished\n");
    MessageBox.information(tried + " text formats tried. The results are in " + outFolder, MessageBox.Ok);
}
