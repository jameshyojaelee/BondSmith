// <GUI menuname="Export Open Docs to JCAMP-DX & NMReData (BondSmith)" tooltip="Export open documents to open JCAMP-DX (.jdx) and NMReData (.sdf) for BondSmith" />
//
// Clean-Room MNova -> BondSmith Open Archive Rescue Script (MIT License)
//
// Exports every open document in your MestReNova session to standard open
// JCAMP-DX (.jdx) and NMReData (.sdf) files using only the public QtScript
// serialization API, without inspecting or reverse-engineering .mnova binaries.
//
// Usage in MestReNova:
//   1. Open the documents you want to migrate into BondSmith.
//   2. Run via Scripts -> Run Script... (or add this folder under
//      File -> Preferences -> Scripting -> Script Directories).
//   3. Select a destination folder; import the exported .jdx / .sdf files in BondSmith.

function export_jdx_nmredata() {
    var outDir = FileDialog.getExistingDirectory(Dir.home(), "Choose Export Folder for BondSmith (JCAMP-DX / NMReData)");
    if (!outDir) { return; }

    var mw = Application.mainWindow;
    var docs = (mw.documents && mw.documents.length) ? mw.documents : (mw.activeDocument ? [mw.activeDocument] : []);
    var exported = 0;

    for (var i = 0; i < docs.length; i++) {
        var doc = docs[i];
        if (!doc) { continue; }
        if (typeof mw.activateWindow === "function") { try { mw.activateWindow(doc); } catch (e) {} }
        var rawName = (doc.name || doc.title || ("document_" + (i + 1))) + "";
        var base = rawName.replace(/\.[^.]+$/, "").replace(/[^A-Za-z0-9._-]+/g, "_") || ("document_" + (i + 1));
        var ok = false;
        try { if (serialization.save(outDir + "/" + base + ".jdx", "jcamp") !== false) { ok = true; } } catch (e) { print("JCAMP-DX skip (" + base + "): " + e); }
        try { if (serialization.save(outDir + "/" + base + ".sdf", "nmredata") !== false) { ok = true; } } catch (e) { print("NMReData skip (" + base + "): " + e); }
        if (ok) { exported++; }
    }

    var msg = "Exported " + exported + " / " + docs.length + " open document(s) to " + outDir;
    print(msg);
    if (typeof MessageBox !== "undefined" && MessageBox.information) { MessageBox.information(msg); }
}
