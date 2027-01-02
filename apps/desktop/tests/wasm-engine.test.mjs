// Runs the real client.ts against the built WebAssembly engine, in a stub of the web app's page.
// Needs `npm run build:wasm` first. Run with `npm run test:wasm`.
import assert from "node:assert/strict";
import fs from "node:fs";
import path from "node:path";
import { after, before, beforeEach, test } from "node:test";
import { fileURLToPath } from "node:url";
import zlib from "node:zlib";
import { createServer } from "vite";

const desktopDir = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..");
const fixtures = path.resolve(desktopDir, "../../tests/oracle/fixtures/bmrb");

const STYLE = "acs_journal_14_4pt";
const FRAME = {
  num_bins: 1200,
  ppm_left: 12,
  ppm_right: -0.5,
  ph0_deg: 0,
  ph1_deg: 0,
  pivot_ppm: 7.26,
  arpls_enabled: true,
  arpls_log10_lambda: 6,
  solvent_ref_ppm: null,
  dragging_phase: false,
};

let server;
let client;
let engine;
/** What the page's host has stored and been asked to do. */
let host;

/** `window` as `osi-pwa-shim.js` sets it up: platform commands only, no `plugin:bondsmith|*`. */
function openWebApp({ canShare = true, shareAnswer = true } = {}) {
  host = { vault: new Map(), handoffs: new Map(), picks: [], saved: [], clipboard: [], opened: [] };
  const commands = {
    pick_files: () => host.picks.splice(0),
    vault_read_bytes: ({ path: p }) => {
      if (!host.vault.has(p)) throw new Error(`Vault file not found: ${p}`);
      return { bytesBase64: host.vault.get(p), sizeBytes: 0 };
    },
    save_or_share_file: (args) => {
      host.saved.push(args);
      return { path: `OSI-Vault/Exports/${args.suggestedName}`, shared: canShare && shareAnswer };
    },
    write_clipboard_multi_uti: ({ payload }) => {
      host.clipboard.push(payload);
      return { ok: true };
    },
    create_handoff: ({ input }) => {
      host.handoffs.set("h1", input);
      return { handoffId: "h1" };
    },
    consume_handoff: ({ handoffId }) => ({ payload: {}, bytesBase64: host.handoffs.get(handoffId).bytesBase64 }),
    trigger_haptic: () => null,
  };
  globalThis.window = {
    __OSI_HOST__: {
      runtime: "pwa",
      openStudio: async (slug, options) => void host.opened.push([slug, options]),
    },
    __TAURI__: {
      core: {
        invoke: async (command, args) => {
          const name = command.replace("plugin:osi-platform|", "");
          if (name === command || !commands[name]) throw new Error(`not in the web app: ${command}`);
          return commands[name](args);
        },
      },
    },
  };
  Object.defineProperty(globalThis, "navigator", {
    configurable: true,
    value: { share: async () => {}, canShare: () => canShare },
  });
}

/**
 * A plain browser tab, as on GitHub Pages at `/BondSmith/app/`: no host page and no Tauri, only
 * the DOM. Returns what the user would get, i.e. downloads and clipboard contents.
 */
function openStandaloneBrowser(t) {
  const page = { downloads: [], clipboard: [] };
  const blobs = new Map();
  const attached = new Set();
  const element = (tag) => ({
    tag,
    style: {},
    setAttribute(name, value) {
      this[name] = value;
    },
    remove() {
      attached.delete(this);
    },
    click() {
      const blob = blobs.get(this.href);
      assert.ok(blob, `clicked a link to ${this.href}, which is not a live object URL`);
      page.downloads.push({ name: this.download, type: blob.type, blob });
    },
  });
  const container = {
    appendChild: (node) => (attached.add(node), node),
    append: (...nodes) => nodes.forEach((node) => attached.add(node)),
    removeChild: (node) => (attached.delete(node), node),
  };
  // The types every browser must accept; the rest are optional and refused here.
  const writable = ["text/plain", "text/html", "image/png"];
  class ClipboardItem {
    constructor(items) {
      this.items = items;
      this.types = Object.keys(items);
    }
    static supports(type) {
      return writable.includes(type);
    }
  }
  const clipboard = {
    writeText: async (text) => void page.clipboard.push({ "text/plain": Buffer.from(text) }),
    write: async (items) => {
      const copied = {};
      for (const { items: contents } of items) {
        for (const [type, content] of Object.entries(contents)) {
          if (!writable.includes(type)) throw new Error(`Type ${type} not supported on write`);
          copied[type] = Buffer.from(await new Blob([await content]).arrayBuffer());
        }
      }
      page.clipboard.push(copied);
    },
  };
  const globals = {
    document: { createElement: element, body: container, documentElement: container },
    navigator: { clipboard },
    ClipboardItem,
  };
  const { createObjectURL, revokeObjectURL } = URL;
  const previous = Object.keys(globals).map((name) => [name, Object.getOwnPropertyDescriptor(globalThis, name)]);
  t.after(() => {
    Object.assign(URL, { createObjectURL, revokeObjectURL });
    for (const [name, descriptor] of previous) {
      if (descriptor) Object.defineProperty(globalThis, name, descriptor);
      else delete globalThis[name];
    }
  });
  for (const [name, value] of Object.entries(globals)) {
    Object.defineProperty(globalThis, name, { configurable: true, writable: true, value });
  }
  URL.createObjectURL = (blob) => {
    const url = `blob:test/${blobs.size}`;
    blobs.set(url, blob);
    return url;
  };
  URL.revokeObjectURL = (url) => void blobs.delete(url);
  globalThis.window = { ...globals, URL, setTimeout, clearTimeout };

  assert.equal(window.__OSI_HOST__, undefined);
  assert.equal(window.__TAURI__, undefined);
  assert.equal(client.isWasmRuntime(), true);
  return page;
}

/** The only download so far, with its contents. */
async function onlyDownload(page) {
  assert.equal(page.downloads.length, 1, "expected exactly one download");
  const { name, type, blob } = page.downloads.pop();
  return { name, type, bytes: Buffer.from(await blob.arrayBuffer()) };
}

/** `window` with a native engine that records what it is asked. */
function openNativeApp(osiHost) {
  const calls = [];
  const invoke = async (cmd, args) => void calls.push([cmd, args]);
  globalThis.window = { __TAURI_INTERNALS__: { invoke }, ...(osiHost ? { __OSI_HOST__: osiHost } : {}) };
  return calls;
}

function pick(name, bytes) {
  const p = `OSI-Vault/Chemistry/${name}`;
  host.vault.set(p, Buffer.from(bytes).toString("base64"));
  host.picks.push({ path: p, name, extension: path.extname(name).slice(1), sizeBytes: bytes.length });
}

/** An uncompressed zip. */
function zip(files) {
  const locals = [];
  const directory = [];
  let offset = 0;
  for (const [name, data] of files) {
    const fields = Buffer.alloc(26);
    fields.writeUInt16LE(20, 0);
    fields.writeUInt32LE(zlib.crc32(data), 10);
    fields.writeUInt32LE(data.length, 14);
    fields.writeUInt32LE(data.length, 18);
    fields.writeUInt16LE(Buffer.byteLength(name), 22);
    const entry = Buffer.alloc(46);
    entry.write("PK\x01\x02", "latin1");
    entry.writeUInt16LE(20, 4);
    fields.copy(entry, 6);
    entry.writeUInt32LE(offset, 42);
    directory.push(entry, Buffer.from(name));
    const local = Buffer.concat([Buffer.from("PK\x03\x04", "latin1"), fields, Buffer.from(name), data]);
    locals.push(local);
    offset += local.length;
  }
  const central = Buffer.concat(directory);
  const end = Buffer.alloc(22);
  end.write("PK\x05\x06", "latin1");
  end.writeUInt16LE(files.length, 8);
  end.writeUInt16LE(files.length, 10);
  end.writeUInt32LE(central.length, 12);
  end.writeUInt32LE(offset, 16);
  return Buffer.concat([...locals, central, end]);
}

function brukerZip(...experiments) {
  return zip(
    experiments.flatMap((name) =>
      ["acqus", "fid", "pdata/1/procs"].map((f) => [`${name}/${f}`, fs.readFileSync(path.join(fixtures, name, f))]),
    ),
  );
}

/** A processed 400 MHz proton spectrum with one line per entry of `peaks` (`[ppm, height]`). */
function jcamp(peaks) {
  const n = 4096;
  const mhz = 400;
  const ppm = (i) => 12 - (12.5 * i) / (n - 1);
  const y = Array.from({ length: n }, (_, i) =>
    Math.round(peaks.reduce((sum, [at, height]) => sum + height / (1 + ((ppm(i) - at) / 0.008) ** 2), 0)),
  );
  const rows = [];
  for (let i = 0; i < n; i += 8) rows.push(`${(ppm(i) * mhz).toFixed(4)} ${y.slice(i, i + 8).join(" ")}`);
  return [
    "##TITLE=Two singlets",
    "##JCAMP-DX=5.00",
    "##DATA TYPE=NMR SPECTRUM",
    "##DATA CLASS=XYDATA",
    "##ORIGIN=BondSmith test",
    "##OWNER=public domain",
    `##.OBSERVE FREQUENCY=${mhz}`,
    "##.OBSERVE NUCLEUS=^1H",
    "##.SOLVENT NAME=CDCl3",
    "##XUNITS=HZ",
    "##YUNITS=ARBITRARY UNITS",
    `##FIRSTX=${12 * mhz}`,
    `##LASTX=${-0.5 * mhz}`,
    "##XFACTOR=1",
    "##YFACTOR=1",
    `##FIRSTY=${y[0]}`,
    `##NPOINTS=${n}`,
    "##XYDATA=(X++(Y..Y))",
    ...rows,
    "##END=",
    "",
  ].join("\n");
}

before(async () => {
  // The engine downloads its .wasm; Node's fetch does not read files.
  globalThis.fetch = async (url) =>
    new Response(fs.readFileSync(fileURLToPath(url)), { headers: { "Content-Type": "application/wasm" } });
  globalThis.FileReader = class {
    readAsDataURL(file) {
      void file.arrayBuffer().then((b) => {
        this.result = `data:;base64,${Buffer.from(b).toString("base64")}`;
        this.onload();
      });
    }
  };
  process.env.VITE_OSI_MOBILE = "1";
  server = await createServer({
    root: desktopDir,
    configFile: path.join(desktopDir, "vite.config.ts"),
    // Test files run in parallel; two servers filling one cold cache can hang.
    cacheDir: path.join(desktopDir, "node_modules/.vite-wasm-engine-test"),
    server: { middlewareMode: true, hmr: false, ws: false, watch: null },
    optimizeDeps: { noDiscovery: true, include: [] },
    appType: "custom",
    logLevel: "error",
  });
  client = await server.ssrLoadModule("/src/ipc/client.ts");
  engine = await server.ssrLoadModule("/src/ipc/wasmEngine.ts");
});
after(() => server?.close());
beforeEach(() => openWebApp());

test("boots without RDKit and draws the start structure from a BSDS buffer", async () => {
  const status = await client.getRuntimeStatus();
  assert.equal(status.rdkit_ready, false);
  assert.equal(status.linux_guard.platform, "web");
  const raw = new Uint8Array(await client.studioInvoke("draw_get_scene_binary", { styleId: STYLE }));
  assert.equal(Buffer.from(raw.subarray(0, 4)).toString(), "SDSB"); // "BSDS", little-endian
  const { scene } = await client.fetchDisplaySceneBinary(STYLE); // throws on a malformed buffer
  assert.ok(scene);
});

test("editing a styled exponent or index keeps one pair of emphasis markers", () => {
  for (const [style, marks] of [
    [{ bold: true }, "**"],
    [{ italic: true }, "*"],
    [{ bold: true, italic: true }, "***"],
  ]) {
    const runs = [
      { ...style, text: "10" },
      { ...style, text: "−3", script: "super" },
      { ...style, text: " k" },
      { ...style, text: "1", script: "sub" },
    ];
    assert.equal(client.richTextToMarkup({ runs }), `${marks}10^{−3} k_{1}${marks}`);
  }
  const runs = [{ text: "**", italic: true, script: "super" }, { text: " note" }];
  assert.equal(client.richTextToMarkup({ runs }), "*^{**}* note");
});

test("applies, undoes and saves a drawing edit", async () => {
  const start = (await client.fetchSceneJson()).atoms.length;
  const receipt = await client.applyDrawEdit({ op: "bond_at_point", x: 300, y: 300, preset: "single" });
  assert.equal(receipt.atoms, start + 2);
  assert.equal(await client.documentIsDirty(), true);
  await client.applyDrawAction("history.undo");
  assert.equal((await client.fetchSceneJson()).atoms.length, start);

  await client.loadSmiles("C[C@H](N)C(=O)O");
  const saved = await client.saveStudyDialog(false);
  assert.equal(saved.cancelled, false);
  assert.equal(await client.documentIsDirty(), false);
  await client.loadSmiles("CCO");
  pick("alanine.chemz", Buffer.from(host.saved[0].bytesBase64, "base64"));
  const opened = await client.openStudyDialog();
  assert.equal(opened.result.properties.formula, "C3H7NO2");
});

test("a cancelled share sheet leaves the study unsaved, a download does not", async () => {
  await client.loadSmiles("CCO");
  openWebApp({ shareAnswer: false });
  assert.equal((await client.saveStudyDialog(false)).cancelled, true);
  assert.equal(await client.documentIsDirty(), true);
  openWebApp({ canShare: false });
  assert.equal((await client.saveStudyDialog(false)).cancelled, false);
  assert.equal(await client.documentIsDirty(), false);
});

test("every lab example opens, and the NMR one gives valid NMR1 frames of measured data", async () => {
  for (const [id, formula] of [
    ["suzuki_scheme", "C26H26BBrO4"],
    ["paclitaxel_plate", "C47H51NO14"],
    ["ibuprofen_stereo", "C13H18O2"],
    ["phenylacetaldehyde_nmr", "C8H8O"],
  ]) {
    const loaded = await client.openLabExample(id);
    assert.equal(loaded.study.properties.formula, formula);
  }
  const spectrum = (await client.getStudyState()).spectra;
  assert.match(spectrum.loaded_path, /bmse000427_1H$/);
  const raw = new Uint8Array(await client.studioInvoke("drag_phase_frame", { req: FRAME }));
  assert.equal(Buffer.from(raw.subarray(0, 4)).toString(), "1RMN"); // "NMR1", little-endian
  const { envelope } = await client.fetchSpectraFrameBinary(FRAME);
  assert.ok(envelope);
  const samples = await client.listDevBmrbFixtures();
  assert.deepEqual(samples.map((s) => s.id), ["bmse000427_1H", "bmse000001_13C", "bmse000427_DEPT135"]);
  assert.equal((await client.openBruker1d(samples[1].path)).nucleus, "13C");
});

test("imports a JCAMP-DX file and measures its peaks where they are", async () => {
  await client.loadSmiles("CC(C)=O");
  pick("two.jdx", Buffer.from(jcamp([[9.5, 100000], [2.0, 300000]])));
  const loaded = await client.openMultiVendorSpectrumDialog();
  assert.equal(loaded.vendor, "jcamp_dx");
  assert.equal(loaded.num_points, 4096);
  const peaks = await client.spectraAnalyzeMultiplets(4);
  assert.deepEqual(peaks.map((m) => m.ppm_center.toFixed(1)), ["9.5", "2.0"]);
  assert.ok(Math.abs(peaks[1].raw_area / peaks[0].raw_area - 3) < 0.1);
});

test("imports a zipped Bruker folder and switches between its experiments", async () => {
  pick("run.zip", brukerZip("bmse000427_1H", "bmse000001_13C"));
  const { result } = await client.pickBrukerDialog(false);
  assert.deepEqual(result.experiments.map((e) => e.nucleus).sort(), ["13C", "1H"]);
  for (const e of result.experiments) assert.equal((await client.openBruker1d(e.path)).nucleus, e.nucleus);
  await client.runAutoPhase();
  assert.ok((await client.updateSpectraRecipe({ lb_hz: 1 })).lb_hz === 1);
  await assert.rejects(client.pickBrukerDialog(true), /\.zip/);
});

test("opens dropped files and files handed over by another studio", async () => {
  await client.loadSmiles("c1ccncc1");
  await client.exportChemicalFormatDialog("mol_v2000");
  const mol = Buffer.from(host.saved[0].bytesBase64, "base64");
  const [dropped] = await engine.registerDroppedFiles([new File([mol], "pyridine.mol")]);
  assert.equal((await client.drawImportFile(dropped, true)).properties.formula, "C5H5N");
  await client.loadSmiles("C");
  host.handoffs.set("abc", { bytesBase64: mol.toString("base64") });
  const receipt = await client.drawImportFile("OSI-Vault/Handoff/abc/pyridine.mol", true);
  assert.equal(receipt.properties.formula, "C5H5N");
});

test("exports, copies and sends the drawing to FigSmith", async () => {
  await client.loadSmiles("c1ccccc1");
  const heads = { svg: "<svg", pdf: "%PDF", png: "\x89PNG" };
  for (const [format, head] of Object.entries(heads)) {
    await client.exportStructureDialog(format);
    const bytes = Buffer.from(host.saved.at(-1).bytesBase64, "base64").toString("latin1");
    assert.ok(bytes.startsWith(head), format);
  }
  await client.copyToClipboard("universal_mac_pdf14");
  assert.ok(host.clipboard[0].svgString.startsWith("<svg") && host.clipboard[0].pngBase64);
  assert.equal((await client.copyChemicalText("smiles")).ok, true);
  await client.exportOpenInFigsmith();
  assert.equal(host.handoffs.get("h1").toStudio, "figsmith");
  assert.deepEqual(host.opened, [["figsmith", { handoffId: "h1" }]]);
});

test("Quick Insert keeps stereochemistry and refuses what it cannot read", async () => {
  const insert = (payload) => client.insertFromSmilesOrTemplate({ mode: "replace", ...payload });
  const alanine = await insert({ name: "L-alanine" });
  assert.equal(alanine.properties.formula, "C3H7NO2");
  assert.match(alanine.smiles, /@/);
  assert.equal((await client.drawValidateStructure()).error_count, 0);
  await assert.rejects(insert({ name: "no such compound" }), /not a known name/);
  assert.ok(Math.abs((await client.computeMedchemDescriptors()).mw - 89.09) < 0.02);
});

test("opens studies by path: dropped, from the vault and from a hub link", async () => {
  await client.loadSmiles("c1ccncc1");
  await client.saveStudyDialog(false);
  const chemz = Buffer.from(host.saved[0].bytesBase64, "base64");
  host.vault.set("OSI-Vault/Chemistry/p.chemz", host.saved[0].bytesBase64);
  const [dropped] = await engine.registerDroppedFiles([new File([chemz], "p.chemz")]);
  const files = [];
  for (const p of [dropped, "OSI-Vault/Chemistry/p.chemz"]) {
    await client.newStudyFile();
    assert.equal((await client.openStudyDocument(p)).formula, "C5H5N");
    assert.equal((await client.getStudyState()).properties.formula, "C5H5N");
    files.push((await client.getStudyFiles()).find((f) => f.active).id);
  }
  // The same bytes again: the file that is open already is shown, not a second copy of it.
  assert.equal(files[0], files[1]);
});

test("SMILES keep the compound's name and land where they are asked to", async () => {
  const { active_id: id } = await client.getStudyState();
  await client.renameCompound(id, "Product 3a");
  assert.equal((await client.loadSmiles("C1CC1")).label, "Product 3a");
  assert.equal((await client.getStudyState()).compounds.find((c) => c.active).label, "Product 3a");
  const receipt = await client.drawInsertSmiles("CC", 500, 400);
  assert.equal(receipt.created.atom_ids.length, 2);
  const added = (await client.fetchSceneJson()).atoms.filter((a) => receipt.created.atom_ids.includes(a.id));
  const x = added.reduce((sum, a) => sum + a.position.x, 0) / added.length;
  const first = (await client.fetchSceneJson()).atoms[0].position.x;
  assert.ok(Math.abs(x - first) > 100, `${x} vs ${first}`);
});

test("schemes: template, align, copy and paste", async () => {
  const [template] = await client.studioInvoke("scheme_list_templates");
  const study = await client.schemeInsertTemplate(template.id);
  assert.ok(study.compounds.length > 0);
  const scene = await client.fetchSceneJson();
  const none = { atom_ids: [], bond_ids: [], arrow_ids: [], text_ids: [], shape_ids: [], stamp_ids: [] };
  const all = {
    ...none,
    atom_ids: scene.atoms.map((a) => a.id),
    bond_ids: scene.bonds.map((b) => b.id),
    arrow_ids: (scene.arrows ?? []).map((a) => a.id),
  };
  assert.equal((await client.schemeAlign(all, "center_y")).ok, true);
  assert.equal((await client.schemeCopySelection({ ...none, atom_ids: all.atom_ids, bond_ids: all.bond_ids })).ok, true);
  const pasted = await client.drawSmartPaste(null, null);
  assert.equal(pasted.atoms, scene.atoms.length * 2);
});

test("previews edits and applies a structure-check fix", async () => {
  await client.loadSmiles("CC");
  const { atoms } = await client.fetchSceneJson();
  const preview = await client.previewDrawEdit({ op: "bond_from_atom", atom_id: atoms[0].id, preset: "single" });
  assert.equal(preview.added.length, 1);
  assert.equal((await client.fetchSceneJson()).atoms.length, 2);
  // A fourth bond on nitrogen: the check offers the missing charge.
  await client.loadSmiles("CN(C)C");
  const nitrogen = (await client.fetchSceneJson()).atoms.find((a) => a.element === "N").id;
  await client.applyDrawEdit({ op: "bond_from_atom", atom_id: nitrogen, preset: "single" });
  const { warnings } = await client.drawValidateStructure();
  const fixable = warnings.find((w) => w.can_auto_fix);
  assert.ok(fixable, `no fix offered: ${warnings.map((w) => w.code)}`);
  const fixed = await client.drawApplyLintFix({
    warningId: fixable.id,
    code: fixable.code,
    atomIds: fixable.atom_ids,
    bondIds: fixable.bond_ids,
  });
  assert.equal(fixed.ok, true);
  assert.equal((await client.drawValidateStructure()).error_count, 0);
  assert.equal((await client.fetchSceneJson()).atoms.find((a) => a.id === nitrogen).formal_charge, 1);
});

test("edits integrals and links them to atoms", async () => {
  await client.loadSmiles("CC(C)=O");
  pick("two.jdx", Buffer.from(jcamp([[9.5, 100000], [2.0, 300000], [4.0, 200000]])));
  await client.openMultiVendorSpectrumDialog();
  let peaks = await client.spectraAnalyzeMultiplets(6);
  assert.equal(peaks.length, 3);
  peaks = await client.spectraDeleteMultiplet(peaks[1].id);
  assert.equal(peaks.length, 2);
  peaks = await client.spectraAddIntegralRegion(4.2, 3.8);
  assert.equal(peaks.length, 3);
  const methyl = peaks.find((m) => Math.abs(m.ppm_center - 2) < 0.1);
  peaks = await client.spectraCalibrateIntegral(methyl.id, 6);
  assert.ok(Math.abs(peaks.find((m) => m.id === methyl.id).normalized_h - 6) < 0.01);
  const atom = (await client.fetchSceneJson()).atoms[0].id;
  const links = await client.assignCreateLink(atom, methyl.id);
  assert.equal(links.length, 1);
  assert.equal((await client.assignListLinks()).length, 1);
  assert.equal((await client.assignDeleteLink(links[0].id)).length, 0);
  assert.match(await client.spectraDraftExperimental("acs", true), /^1H NMR \(400 MHz/);
  assert.match(host.clipboard[0].plainText, /^1H NMR/);
  assert.equal((await client.spectraExportFigure({ format: "svg", transparentBg: true })).ok, true);
  assert.ok((await client.predictNmrShifts()).proton_shifts.length > 0);
});

test("computes stoichiometry, isotopes and a conformer", async () => {
  await client.openLabExample("suzuki_scheme");
  const table = await client.computeReactionStoichiometry(undefined, 2);
  assert.equal(table.scale_mmol, 2);
  const product = table.rows.find((r) => r.role === "product");
  assert.ok(Math.abs(product.mw - 184.238) < 0.02 && Math.abs(product.mass_mg - 368.5) < 0.1);
  await client.loadSmiles("c1ccccc1");
  assert.ok(Math.abs((await client.simulateIsotopePattern("M+H")).monoisotopic_mz - 79.0542) < 0.001);
  assert.equal((await client.generateConformer3d(true)).total_atom_count, 12);
});

test("every command the client sends exists in the engine or belongs to the native apps", async () => {
  const native = /^(ai_|app_|lookup_|mcp_)|_dialog$/;
  // Reached only when no Open Science Infra host is present, or replaced for the browser.
  const replaced = ["clipboard_copy", "document_open", "document_save", "export_structure_with_options", "spectra_pick_bruker_folder"];
  // Exact set of desktop-only commands invoked via `desktopOnlyInvoke(...)` in `client.ts`
  // (CASE referee, ETKDG RDKit, autosave, desktop dialogs, desktop-only editors, and
  // the v1.1 DFT-GIAO, Adductomics, 3D forward NMR, and 25-Gate CASE commands),
  // kept in sync with `DESKTOP_ONLY` in `crates/tauri-plugin-bondsmith/src/tests.rs`.
  const desktopOnly = new Set([
    "ai_launch_cli_login",
    "ai_rank_regioisomers_case",
    "ai_verify_structure_25_gates",
    "check_autosave_recovery",
    "chem_generate_etkdg_ensemble",
    "chem_import_nmredata",
    "discard_autosave_recovery",
    "export_pick_save_path_dialog",
    "ms_build_covalent_adduct",
    "ms_screen_mzml_adducts",
    "nmr_batch_process_folder",
    "nmr_generate_dft_deck",
    "nmr_parse_dft_boltzmann",
    "nmr_predict_3d_forward",
    "nmr_save_dft_deck_file",
    "nmr_score_dp4_plus",
    "restore_autosave_recovery",
    "set_layout_annotation_options",
    "spectra_pick_2d_dialog",
    "spectra_pick_2d_file_dialog",
    "spectra_pick_batch_folder_dialog",
    "spectra_pick_files_dialog",
    "spectra_pick_mzml_dialog",
    "spectra_save_view_figure",
    "study_save_compound_dialog",
    "write_autosave_snapshot",
  ]);
  const source = fs.readFileSync(path.join(desktopDir, "src/ipc/client.ts"), "utf8");
  const sent = new Set(
    [...source.matchAll(/\b(?:studioInvoke|pureRustInvoke|desktopOnlyInvoke)(?:<[^(]*>)?\(\s*"(\w+)"/g)].map((m) => m[1]),
  );
  const desktopOnlySent = new Set(
    [...source.matchAll(/\bdesktopOnlyInvoke(?:<[^(]*>)?\(\s*"(\w+)"/g)].map((m) => m[1]),
  );
  assert.ok(sent.size > 110);
  assert.deepEqual([...desktopOnly].sort(), [...desktopOnlySent].sort());
  const wasm = await server.ssrLoadModule("@bondsmith/wasm-engine");
  const supported = JSON.parse(wasm.supported_commands());
  const overlap = [...desktopOnly].filter((c) => supported.includes(c));
  assert.deepEqual(overlap, []);
  const missing = [...sent].filter((c) => !supported.includes(c) && !native.test(c) && !replaced.includes(c) && !desktopOnly.has(c));
  assert.deepEqual(missing, []);
});

test("AI, MCP and updates stay native", async () => {
  await assert.rejects(client.aiDetectProviders(), /desktop app/);
  await assert.rejects(client.mcpGetHubInfo(), /Desktop only/);
  assert.equal((await client.appCheckUpdate("1.1.0")).status, "offline_or_private");
  assert.deepEqual(await client.aiListModels(), []);
});

test("standalone browser: saving a study downloads it and marks it clean", async (t) => {
  const page = openStandaloneBrowser(t);
  await client.loadSmiles("c1ccncc1");
  assert.equal(await client.documentIsDirty(), true);
  const saved = await client.saveStudyDialog(false);
  assert.equal(saved.cancelled, false);
  assert.equal(saved.result.properties.formula, "C5H5N");
  assert.equal(await client.documentIsDirty(), false);
  const { name, bytes } = await onlyDownload(page);
  assert.match(name, /\.chemz$/);
  // The download is a study that opens again.
  await client.loadSmiles("C");
  const [dropped] = await engine.registerDroppedFiles([new File([bytes], name)]);
  assert.equal((await client.openStudyDocument(dropped)).formula, "C5H5N");
});

test("standalone browser: exporting the structure downloads each format", async (t) => {
  const page = openStandaloneBrowser(t);
  await client.loadSmiles("c1ccccc1");
  for (const [format, type, head] of [
    ["svg", "image/svg+xml", "<svg"],
    ["pdf", "application/pdf", "%PDF"],
    ["png", "image/png", "\x89PNG"],
  ]) {
    const receipt = await client.exportStructureWithOptions({ format, transparentBg: true, outlineText: false, dpi: 300 });
    assert.equal(receipt.ok, true, format);
    const file = await onlyDownload(page);
    assert.ok(file.name.endsWith(`.${format}`), file.name);
    assert.ok(file.type.startsWith(type), file.type);
    assert.ok(file.bytes.toString("latin1").startsWith(head), format);
  }
});

test("standalone browser: exports the spectrum and copies its experimental text", async (t) => {
  const page = openStandaloneBrowser(t);
  await client.openLabExample("phenylacetaldehyde_nmr");
  assert.ok((await client.spectraAnalyzeMultiplets(4)).length > 0);
  for (const [format, head] of [["svg", "<svg"], ["pdf", "%PDF"]]) {
    assert.equal((await client.spectraExportFigure({ format, transparentBg: true })).ok, true, format);
    const file = await onlyDownload(page);
    assert.ok(file.name.endsWith(`.${format}`), file.name);
    assert.ok(file.bytes.toString("latin1").startsWith(head), format);
  }
  const text = await client.spectraDraftExperimental("acs", false);
  assert.match(text, /^1H NMR/);
  assert.equal(page.clipboard.length, 0);
  assert.equal(await client.spectraDraftExperimental("acs", true), text);
  assert.equal(page.clipboard.length, 1);
  assert.equal(page.clipboard[0]["text/plain"].toString(), text);
});

test("standalone browser: copies the drawing as a picture or SVG, and SMILES as text", async (t) => {
  const page = openStandaloneBrowser(t);
  await client.loadSmiles("CCO");
  assert.equal((await client.copyToClipboard("universal_mac_pdf14")).ok, true);
  assert.equal(page.clipboard.length, 1);
  const { "image/png": png, "text/plain": plain } = page.clipboard[0];
  assert.ok(
    png?.toString("latin1").startsWith("\x89PNG") || plain?.toString().startsWith("<svg"),
    `copied only ${Object.keys(page.clipboard[0])}`,
  );
  assert.equal((await client.copyToClipboard("canonical_smiles")).ok, true);
  assert.equal(page.clipboard.length, 2);
  assert.match(page.clipboard[1]["text/plain"].toString(), /^(CCO|OCC)$/);
});

test("native apps never reach the browser engine", async () => {
  const desktop = openNativeApp(null);
  await client.applyDrawAction("history.undo");
  assert.deepEqual(desktop, [["draw_apply_action", { action: "history.undo", targetId: null }]]);
  // The iOS host has a native engine and no `runtime`.
  const ios = openNativeApp({ schemaVersion: 1 });
  await client.applyDrawAction("history.undo");
  await client.studioInvoke("drag_phase_frame", { req: FRAME });
  assert.deepEqual(ios.map(([cmd]) => cmd), ["plugin:bondsmith|draw_apply_action", "plugin:bondsmith|drag_phase_frame"]);
});
