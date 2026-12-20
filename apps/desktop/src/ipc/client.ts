import { invoke } from "@tauri-apps/api/core";
import {
  BSDS_HEADER_BYTES,
  BSDS_MAGIC,
  BSDS_VERSION,
  NMR1_FLAG_AUTO_PHASED,
  NMR1_FLAG_BASELINE_APPLIED,
  NMR1_FLAG_SOLVENT_REFERENCED,
  NMR1_HEADER_BYTES,
  NMR1_MAGIC,
  NMR1_VERSION,
  decodeDisplayScene,
  decodeNmrEnvelope,
  type DecodedDisplayScene,
  type DecodedNmrEnvelope,
} from "./wire";
import type { StyleSheetId } from "../data/styles";

export interface RuntimeStatus {
  readonly app_name: string;
  readonly version: string;
  readonly promotion_status:
    | "unlocked_via_features"
    | "native_mac_os26_plus"
    | "unsupported_selector"
    | "mas_build_disabled"
    | "non_mac_os"
    | "error";
  readonly low_power_mode: boolean;
  readonly rdkit_ready: boolean;
  readonly linux_guard: {
    readonly platform: string;
    readonly effective_mode: string;
    readonly crash_sentinel_stepped_down: boolean;
    readonly notice: string | null;
  };
}

export interface CompoundPropertiesDto {
  readonly compound_id: string;
  readonly label: string;
  readonly smiles: string;
  readonly formula: string;
  readonly ciaaw_mw: number;
  readonly codata_exact_mass: number;
  readonly esi_m_plus_h: number;
  readonly esi_m_plus_na: number;
  readonly esi_m_minus_h: number;
  readonly inchi_key: string;
  readonly cip_labels: readonly string[];
  readonly active_style_id: StyleSheetId;
  readonly rdkit_ready: boolean;
}

export interface DevBmrbFixture {
  readonly id: string;
  readonly label: string;
  readonly path: string;
}

export interface SpectraLoadedDto {
  readonly loaded_path: string;
  readonly name: string;
  readonly nucleus: string;
  readonly spectrometer_mhz: number;
  readonly pulprog: string;
  readonly solvent: string;
  readonly raw_sha256: string;
  readonly digmod: number;
  readonly effective_grpdly: number;
  readonly baseopt_already_shifted: boolean;
  readonly auto_phase_method: string;
  readonly ph0_deg: number;
  readonly ph1_deg: number;
  readonly pivot_ppm: number;
  readonly arpls_enabled: boolean;
  readonly arpls_log10_lambda: number;
  readonly solvent_ref_ppm: number;
  readonly solvent_ref_matched: boolean;
  readonly offset_ppm: number;
  readonly sw_ppm: number;
  readonly ppm_left: number;
  readonly ppm_right: number;
  readonly num_points: number;
  readonly elapsed_ms: number;
}

export interface SpectraFrameRequest {
  readonly num_bins: number;
  readonly ppm_left: number;
  readonly ppm_right: number;
  readonly ph0_deg: number;
  readonly ph1_deg: number;
  readonly pivot_ppm: number;
  readonly arpls_enabled: boolean;
  readonly arpls_log10_lambda: number;
  readonly solvent_ref_ppm: number;
  readonly dragging_phase: boolean;
}

export interface UpdateRecipeRequest {
  readonly ph0_deg?: number;
  readonly ph1_deg?: number;
  readonly pivot_ppm?: number;
  readonly arpls_enabled?: boolean;
  readonly arpls_log10_lambda?: number;
  readonly auto_reference?: boolean;
  readonly manual_shift_delta_ppm?: number;
}

export interface ActionReceipt {
  readonly ok: boolean;
  readonly message: string;
  readonly elapsed_ms: number;
}

export interface AutoPhaseResult {
  readonly ph0_deg: number;
  readonly ph1_deg: number;
  readonly pivot_ppm: number;
  readonly method: string;
  readonly elapsed_ms: number;
}

export type CopyProfileId =
  | "universal_mac_pdf14"
  | "ms_office_svg_first"
  | "canonical_smiles"
  | "inchikey_text";

export type RingKind =
  | "benzene"
  | "cyclohexane"
  | "cyclopentane"
  | "cyclobutane"
  | "cyclopropane"
  | "cyclopentadiene"
  | "cycloheptane"
  | "cyclooctane";

export type BondPreset = "single" | "double" | "triple" | "solid_wedge" | "hashed_wedge";

/**
 * Structured Draw edit (mirror of `src-tauri/src/draw_ops.rs::DrawOp`).
 * All coordinates / angles are display-space `pt` (Y-down), exactly as hit entries report them.
 */
export type DrawOp =
  | { readonly op: "stamp_ring"; readonly ring: RingKind; readonly x: number; readonly y: number }
  | { readonly op: "ring_on_atom"; readonly ring: RingKind; readonly atom_id: string }
  | { readonly op: "fuse_ring"; readonly ring: RingKind; readonly bond_id: string }
  | {
      readonly op: "bond_from_atom";
      readonly atom_id: string;
      readonly preset: BondPreset;
      readonly angle_deg?: number | null;
      readonly to_atom_id?: string | null;
    }
  | {
      readonly op: "bond_at_point";
      readonly x: number;
      readonly y: number;
      readonly preset: BondPreset;
      readonly angle_deg?: number | null;
    }
  | { readonly op: "bond_click"; readonly bond_id: string; readonly preset: BondPreset }
  | {
      readonly op: "chain";
      readonly from_atom_id?: string | null;
      readonly x: number;
      readonly y: number;
      readonly angle_deg: number;
      readonly bonds: number;
    }
  | { readonly op: "erase_atom"; readonly atom_id: string }
  | { readonly op: "erase_bond"; readonly bond_id: string }
  | {
      readonly op: "delete_selection";
      readonly atom_ids: readonly string[];
      readonly bond_ids: readonly string[];
    }
  | { readonly op: "move_atoms"; readonly atom_ids: readonly string[]; readonly dx: number; readonly dy: number }
  | {
      readonly op: "set_label";
      readonly atom_id: string | null;
      readonly x: number;
      readonly y: number;
      readonly text: string;
    }
  | { readonly op: "flip"; readonly horizontal: boolean }
  | { readonly op: "clear_canvas" };

export interface EditReceipt extends ActionReceipt {
  readonly atoms: number;
  readonly bonds: number;
  readonly properties: CompoundPropertiesDto;
}

export interface PreviewBond {
  readonly x1: number;
  readonly y1: number;
  readonly x2: number;
  readonly y2: number;
  /** 1 single, 2 double, 3 triple, 4 quadruple, 5 aromatic. */
  readonly order: number;
  /** 0 none, 1 solid wedge, 2 hashed wedge. */
  readonly stereo: number;
}

export interface EditPreview {
  readonly added: readonly PreviewBond[];
  readonly removed: readonly PreviewBond[];
  readonly new_atoms: ReadonlyArray<readonly [number, number]>;
  readonly removed_atoms: ReadonlyArray<readonly [number, number]>;
  readonly message: string;
}

const WEB_PREVIEW_READ_ONLY =
  "Structure editing runs in the BondSmith desktop app (this web preview is read-only)";

export function isTauriRuntime(): boolean {
  return typeof window !== "undefined" && "__TAURI_INTERNALS__" in window;
}

export async function getRuntimeStatus(): Promise<RuntimeStatus> {
  if (isTauriRuntime()) {
    return invoke<RuntimeStatus>("get_runtime_status");
  }
  return {
    app_name: "BondSmith",
    version: "0.1.0",
    promotion_status: "non_mac_os",
    low_power_mode: false,
    rdkit_ready: false,
    linux_guard: {
      platform: "web-preview",
      effective_mode: "auto",
      crash_sentinel_stepped_down: false,
      notice: null,
    },
  };
}

export async function fetchDisplaySceneBinary(
  styleId: StyleSheetId,
): Promise<{ scene: DecodedDisplayScene; ipcMs: number }> {
  const t0 = performance.now();
  const buf = isTauriRuntime()
    ? await invoke<ArrayBuffer>("draw_get_scene_binary", { styleId })
    : buildPreviewBsdsBuffer(styleId);
  const scene = decodeDisplayScene(buf);
  return { scene, ipcMs: performance.now() - t0 };
}

export async function setActiveStyle(styleId: StyleSheetId): Promise<ActionReceipt> {
  if (isTauriRuntime()) {
    return invoke<ActionReceipt>("draw_set_style", { styleId });
  }
  return { ok: true, message: `Style switched to ${styleId}`, elapsed_ms: 0.05 };
}

export async function loadSmiles(smiles: string): Promise<CompoundPropertiesDto> {
  if (isTauriRuntime()) {
    return invoke<CompoundPropertiesDto>("draw_load_smiles", { smiles });
  }
  const clean = smiles.trim();
  if (clean === "CC(=O)Nc1ccc(O)cc1") {
    return {
      compound_id: "cmpd_002",
      label: "Acetaminophen (2a)",
      smiles: clean,
      formula: "C8H9NO2",
      ciaaw_mw: 151.163,
      codata_exact_mass: 151.0633285,
      esi_m_plus_h: 152.0706049,
      esi_m_plus_na: 174.0525496,
      esi_m_minus_h: 150.0560521,
      inchi_key: "RZVAJINKPMORJF-UHFFFAOYSA-N",
      cip_labels: [],
      active_style_id: "acs_journal_14_4pt",
      rdkit_ready: false,
    };
  }
  return {
    compound_id: "cmpd_001",
    label: "Acetylsalicylic Acid (1a)",
    smiles: clean || "CC(=O)Oc1ccccc1C(=O)O",
    formula: "C9H8O4",
    ciaaw_mw: 180.159,
    codata_exact_mass: 180.0422587,
    esi_m_plus_h: 181.0495351,
    esi_m_plus_na: 203.0314798,
    esi_m_minus_h: 179.0349823,
    inchi_key: "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
    cip_labels: [],
    active_style_id: "acs_journal_14_4pt",
    rdkit_ready: false,
  };
}

export async function applyDrawAction(
  action: string,
  targetId?: string,
): Promise<EditReceipt> {
  if (isTauriRuntime()) {
    return invoke<EditReceipt>("draw_apply_action", {
      action,
      targetId: targetId ?? null,
    });
  }
  throw new Error(WEB_PREVIEW_READ_ONLY);
}

export async function applyDrawEdit(op: DrawOp): Promise<EditReceipt> {
  if (isTauriRuntime()) {
    return invoke<EditReceipt>("draw_apply_edit", { op });
  }
  throw new Error(WEB_PREVIEW_READ_ONLY);
}

/** Exact Rust dry-run of `op` for Layer-1 ghost previews (`null` outside the desktop runtime). */
export async function previewDrawEdit(op: DrawOp): Promise<EditPreview | null> {
  if (!isTauriRuntime()) return null;
  try {
    return await invoke<EditPreview>("draw_preview_edit", { op });
  } catch {
    return null;
  }
}

/** Re-derives live properties (waits for RDKit SMILES / InChIKey when still warming up). */
export async function refreshProperties(): Promise<CompoundPropertiesDto | null> {
  if (!isTauriRuntime()) return null;
  return invoke<CompoundPropertiesDto>("draw_refresh_properties");
}

export async function copyToClipboard(profile: CopyProfileId): Promise<ActionReceipt> {
  if (isTauriRuntime()) {
    return invoke<ActionReceipt>("clipboard_copy", { profile });
  }
  throw new Error("Native clipboard copy runs in the BondSmith desktop app (web preview)");
}

export async function listDevBmrbFixtures(): Promise<readonly DevBmrbFixture[]> {
  if (isTauriRuntime()) {
    return invoke<DevBmrbFixture[]>("list_dev_bmrb_fixtures");
  }
  return [
    { id: "bmse000427_1H", label: "bmse000427 · ¹H (CC0 BMRB)", path: "tests/oracle/fixtures/bmrb/bmse000427_1H" },
    { id: "bmse000001_13C", label: "bmse000001 · ¹³C (CC0 BMRB)", path: "tests/oracle/fixtures/bmrb/bmse000001_13C" },
    { id: "bmse012583_1H_baseopt", label: "bmse012583 · ¹H baseopt DIGMOD=3", path: "tests/oracle/fixtures/bmrb/bmse012583_1H_baseopt" },
    { id: "bmse000427_DEPT135", label: "bmse000427 · DEPT-135 (WingSymmetry)", path: "tests/oracle/fixtures/bmrb/bmse000427_DEPT135" },
  ];
}

export async function openBruker1d(folderPath: string): Promise<SpectraLoadedDto> {
  if (isTauriRuntime()) {
    return invoke<SpectraLoadedDto>("open_bruker_1d", { folderPath });
  }
  return {
    loaded_path: folderPath,
    name: folderPath.split("/").pop() ?? "Bruker 1D",
    nucleus: "1H",
    spectrometer_mhz: 400.13,
    pulprog: "zg30",
    solvent: "CDCl3",
    raw_sha256: "preview-web-mode",
    digmod: 1,
    effective_grpdly: 67.98,
    baseopt_already_shifted: false,
    auto_phase_method: "high_pass_acme",
    ph0_deg: 0,
    ph1_deg: 0,
    pivot_ppm: 7.26,
    arpls_enabled: true,
    arpls_log10_lambda: 6.0,
    solvent_ref_ppm: 7.26,
    solvent_ref_matched: true,
    offset_ppm: 12.2,
    sw_ppm: 12.6,
    ppm_left: 12.2,
    ppm_right: -0.4,
    num_points: 65536,
    elapsed_ms: 0.42,
  };
}

export async function updateSpectraRecipe(
  req: UpdateRecipeRequest,
): Promise<SpectraLoadedDto | null> {
  if (isTauriRuntime()) {
    try {
      return await invoke<SpectraLoadedDto>("spectra_update_recipe", { req });
    } catch {
      return null;
    }
  }
  return null;
}

export async function fetchSpectraFrameBinary(
  req: SpectraFrameRequest,
): Promise<{ envelope: DecodedNmrEnvelope; ipcMs: number }> {
  const t0 = performance.now();
  const buf = isTauriRuntime()
    ? await invoke<ArrayBuffer>("drag_phase_frame", { req })
    : buildPreviewNmr1Buffer(req);
  const envelope = decodeNmrEnvelope(buf);
  return { envelope, ipcMs: performance.now() - t0 };
}

export async function runAutoPhase(): Promise<AutoPhaseResult> {
  if (isTauriRuntime()) {
    return invoke<AutoPhaseResult>("spectra_auto_phase");
  }
  return {
    ph0_deg: 0,
    ph1_deg: 0,
    pivot_ppm: 7.26,
    method: "high_pass_acme",
    elapsed_ms: 0.11,
  };
}

export async function saveStudyDocument(path: string): Promise<ActionReceipt> {
  if (isTauriRuntime()) {
    return invoke<ActionReceipt>("document_save", { path });
  }
  throw new Error("Saving .chem / .chemz runs in the BondSmith desktop app (web preview)");
}

export async function openStudyDocument(path: string): Promise<CompoundPropertiesDto | null> {
  if (isTauriRuntime()) {
    return invoke<CompoundPropertiesDto>("document_open", { path });
  }
  throw new Error("Opening .chem / .chemz runs in the BondSmith desktop app (web preview)");
}

/**
 * Browser-only preview fixture emitting a pre-encoded `BSDS` binary buffer so the
 * Canvas2D renderer always consumes identical binary packets even outside Tauri.
 */
function buildPreviewBsdsBuffer(styleId: StyleSheetId): ArrayBuffer {
  const scale =
    styleId === "slide_16_9_hd"
      ? 1.66
      : styleId === "rsc_journal_12_2pt" || styleId === "nature_research"
        ? 0.84
        : 1.0;
  const r = 14.4 * scale;
  const lw = 0.6 * scale;
  const fpt = 10.0 * scale;
  const dx = r * Math.cos(Math.PI / 6);
  const dy = r * 0.5;
  const ink = 0x000000ff;
  const oxy = 0xc62828ff;

  // Display-space (Y-down) mirror of `build_default_aspirin_scene` (ortho 2-acetoxybenzoic acid).
  const atoms: Array<{ id: string; p: [number, number]; label: string | null }> = [
    { id: "a_1", p: [0, r], label: null },
    { id: "a_2", p: [dx, dy], label: null },
    { id: "a_3", p: [dx, -dy], label: null },
    { id: "a_4", p: [0, -r], label: null },
    { id: "a_5", p: [-dx, -dy], label: null },
    { id: "a_6", p: [-dx, dy], label: null },
    { id: "a_7", p: [2 * dx, -r], label: null },
    { id: "a_8", p: [2 * dx, -2 * r], label: "O" },
    { id: "a_9", p: [3 * dx, -dy], label: "OH" },
    { id: "a_10", p: [2 * dx, r], label: "O" },
    { id: "a_11", p: [2 * dx, 2 * r], label: null },
    { id: "a_12", p: [dx, 2 * r + dy], label: "O" },
    { id: "a_13", p: [3 * dx, 2 * r + dy], label: null },
  ];
  const byId = new Map(atoms.map((a) => [a.id, a]));
  const bonds: Array<[string, string, string, 1 | 2, "ring" | "sym"]> = [
    ["b_1", "a_1", "a_2", 2, "ring"],
    ["b_2", "a_2", "a_3", 1, "ring"],
    ["b_3", "a_3", "a_4", 2, "ring"],
    ["b_4", "a_4", "a_5", 1, "ring"],
    ["b_5", "a_5", "a_6", 2, "ring"],
    ["b_6", "a_6", "a_1", 1, "ring"],
    ["b_7", "a_3", "a_7", 1, "sym"],
    ["b_8", "a_7", "a_8", 2, "sym"],
    ["b_9", "a_7", "a_9", 1, "sym"],
    ["b_10", "a_2", "a_10", 1, "sym"],
    ["b_11", "a_10", "a_11", 1, "sym"],
    ["b_12", "a_11", "a_12", 2, "sym"],
    ["b_13", "a_11", "a_13", 1, "sym"],
  ];

  const lines: Array<[number, number, number, number, number, number, number]> = [];
  const trim = fpt * 0.48;
  for (const [, aId, bId, order, kind] of bonds) {
    const a = byId.get(aId)!;
    const b = byId.get(bId)!;
    const vx = b.p[0] - a.p[0];
    const vy = b.p[1] - a.p[1];
    const len = Math.hypot(vx, vy);
    const ux = vx / len;
    const uy = vy / len;
    const ta = a.label ? trim : 0;
    const tb = b.label ? trim : 0;
    const x1 = a.p[0] + ux * ta;
    const y1 = a.p[1] + uy * ta;
    const x2 = b.p[0] - ux * tb;
    const y2 = b.p[1] - uy * tb;
    if (order === 1) {
      lines.push([x1, y1, x2, y2, lw, ink, 0]);
    } else if (kind === "ring") {
      lines.push([x1, y1, x2, y2, lw, ink, 0]);
      lines.push([x1 * 0.8, y1 * 0.8, x2 * 0.8, y2 * 0.8, lw, ink, 0]);
    } else {
      const off = r * 0.09;
      lines.push([x1 - uy * off, y1 + ux * off, x2 - uy * off, y2 + ux * off, lw, ink, 0]);
      lines.push([x1 + uy * off, y1 - ux * off, x2 + uy * off, y2 - ux * off, lw, ink, 0]);
    }
  }

  const glyphs = atoms
    .filter((a) => a.label)
    .map((a) => ({ x: a.p[0] - fpt * 0.38, y: a.p[1] + fpt * 0.35, text: a.label! }));

  const encoder = new TextEncoder();
  const strChunks: Uint8Array[] = [];
  let strLen = 0;
  const intern = (s: string): [number, number] => {
    const bytes = encoder.encode(s);
    const off = strLen;
    strChunks.push(bytes);
    strLen += bytes.length;
    return [off, bytes.length];
  };

  const glyphSpans = glyphs.map((g) => intern(g.text));
  const hitRecords: Array<{
    kind: number;
    span: [number, number];
    minX: number;
    minY: number;
    maxX: number;
    maxY: number;
    ax: number;
    ay: number;
    auxX: number;
    auxY: number;
  }> = [];

  for (const a of atoms) {
    const pad = Math.max(3.6, r * 0.28);
    hitRecords.push({
      kind: 0,
      span: intern(a.id),
      minX: a.p[0] - pad,
      minY: a.p[1] - pad,
      maxX: a.p[0] + pad,
      maxY: a.p[1] + pad,
      ax: a.p[0],
      ay: a.p[1],
      auxX: 0,
      auxY: 0,
    });
  }

  for (const [id, aId, bId] of bonds) {
    const p1 = byId.get(aId)!.p;
    const p2 = byId.get(bId)!.p;
    // Same convention as Rust `compile_scene`: anchor = midpoint, aux = absolute END point.
    hitRecords.push({
      kind: 1,
      span: intern(id),
      minX: Math.min(p1[0], p2[0]) - 2.6,
      minY: Math.min(p1[1], p2[1]) - 2.6,
      maxX: Math.max(p1[0], p2[0]) + 2.6,
      maxY: Math.max(p1[1], p2[1]) + 2.6,
      ax: 0.5 * (p1[0] + p2[0]),
      ay: 0.5 * (p1[1] + p2[1]),
      auxX: p2[0],
      auxY: p2[1],
    });
  }

  const boundsMin: [number, number] = [-dx - fpt, -2 * r - fpt * 1.2];
  const boundsMax: [number, number] = [3 * dx + fpt * 1.8, 2 * r + dy + fpt * 1.2];

  const totalBytes =
    BSDS_HEADER_BYTES +
    lines.length * 28 +
    glyphs.length * 32 +
    hitRecords.length * 44 +
    strLen;
  const buf = new ArrayBuffer(totalBytes);
  const view = new DataView(buf);
  let off = 0;

  view.setUint32(0, BSDS_MAGIC, true);
  view.setUint32(4, BSDS_VERSION, true);
  view.setUint32(8, lines.length, true);
  view.setUint32(12, 0, true);
  view.setUint32(16, glyphs.length, true);
  view.setUint32(20, hitRecords.length, true);
  view.setUint32(24, strLen, true);
  view.setUint32(28, 0, true);
  view.setFloat32(32, boundsMin[0], true);
  view.setFloat32(36, boundsMin[1], true);
  view.setFloat32(40, boundsMax[0], true);
  view.setFloat32(44, boundsMax[1], true);
  off = BSDS_HEADER_BYTES;

  for (const l of lines) {
    view.setFloat32(off, l[0], true);
    view.setFloat32(off + 4, l[1], true);
    view.setFloat32(off + 8, l[2], true);
    view.setFloat32(off + 12, l[3], true);
    view.setFloat32(off + 16, l[4], true);
    view.setUint32(off + 20, l[5], true);
    view.setUint32(off + 24, l[6], true);
    off += 28;
  }

  for (let i = 0; i < glyphs.length; i++) {
    const g = glyphs[i]!;
    const [tOff, tLen] = glyphSpans[i]!;
    view.setFloat32(off, g.x, true);
    view.setFloat32(off + 4, g.y, true);
    view.setFloat32(off + 8, fpt, true);
    view.setUint32(off + 12, oxy, true);
    view.setUint32(off + 16, styleId === "slide_16_9_hd" ? 3 | (1 << 4) : 0, true);
    view.setUint32(off + 20, tOff, true);
    view.setUint32(off + 24, tLen, true);
    view.setFloat32(off + 28, g.text.length * fpt * 0.74, true);
    off += 32;
  }

  for (const h of hitRecords) {
    view.setUint32(off, h.kind, true);
    view.setUint32(off + 4, h.span[0], true);
    view.setUint32(off + 8, h.span[1], true);
    view.setFloat32(off + 12, h.minX, true);
    view.setFloat32(off + 16, h.minY, true);
    view.setFloat32(off + 20, h.maxX, true);
    view.setFloat32(off + 24, h.maxY, true);
    view.setFloat32(off + 28, h.ax, true);
    view.setFloat32(off + 32, h.ay, true);
    view.setFloat32(off + 36, h.auxX, true);
    view.setFloat32(off + 40, h.auxY, true);
    off += 44;
  }

  const outBytes = new Uint8Array(buf, off, strLen);
  let cursor = 0;
  for (const chunk of strChunks) {
    outBytes.set(chunk, cursor);
    cursor += chunk.length;
  }
  return buf;
}

function buildPreviewNmr1Buffer(req: SpectraFrameRequest): ArrayBuffer {
  const numBins = Math.max(128, Math.min(4096, Math.round(req.num_bins)));
  const buf = new ArrayBuffer(NMR1_HEADER_BYTES + numBins * 8);
  const view = new DataView(buf);
  const out = new Float32Array(buf, NMR1_HEADER_BYTES, numBins * 2);

  const refShift = req.solvent_ref_ppm - 7.26;
  const peaks: ReadonlyArray<[number, number, number]> = [
    [11.35, 0.22, 0.065],
    [8.11, 0.42, 0.008],
    [8.09, 0.42, 0.008],
    [7.63, 0.24, 0.008],
    [7.61, 0.46, 0.008],
    [7.59, 0.24, 0.008],
    [7.36, 0.25, 0.008],
    [7.34, 0.48, 0.008],
    [7.32, 0.25, 0.008],
    [7.26, 0.58, 0.004],
    [7.14, 0.41, 0.008],
    [7.12, 0.41, 0.008],
    [2.35, 1.0, 0.006],
    [1.56, 0.16, 0.015],
  ];

  const span = Math.max(1e-4, req.ppm_left - req.ppm_right);
  const ph0 = (req.ph0_deg * Math.PI) / 180;
  const ph1 = (req.ph1_deg * Math.PI) / 180;
  const baseScale = req.arpls_enabled
    ? 0.008 * Math.min(1, Math.abs(req.arpls_log10_lambda - 6.0) * 0.25)
    : 1.0;

  let yMin = Infinity;
  let yMax = -Infinity;

  for (let b = 0; b < numBins; b++) {
    let bMin = Infinity;
    let bMax = -Infinity;
    for (let s = 0; s < 4; s++) {
      const frac = (b + (s + 0.5) / 4) / numBins;
      const ppm = req.ppm_left - frac * span;
      const theta = ph0 + ph1 * ((ppm - req.pivot_ppm) / 12.5);
      const cosT = Math.cos(theta);
      const sinT = Math.sin(theta);

      let re = 0;
      let im = 0;
      for (let p = 0; p < peaks.length; p++) {
        const [p0, amp, g] = peaks[p]!;
        const d = ppm - (p0 + refShift);
        const g2 = g * g;
        const denom = d * d + g2;
        re += amp * (g2 / denom);
        im += amp * ((g * d) / denom);
      }

      const hump =
        0.065 * Math.exp(-(((ppm - 4.2) / 3.4) ** 2)) + 0.025 * Math.sin(ppm * 0.45);
      const v = re * cosT - im * sinT + hump * baseScale;
      if (v < bMin) bMin = v;
      if (v > bMax) bMax = v;
    }
    out[b * 2] = bMin;
    out[b * 2 + 1] = bMax;
    if (bMin < yMin) yMin = bMin;
    if (bMax > yMax) yMax = bMax;
  }

  let flags = NMR1_FLAG_SOLVENT_REFERENCED;
  if (req.arpls_enabled) flags |= NMR1_FLAG_BASELINE_APPLIED;
  if (Math.abs(req.ph0_deg) < 1e-3 && Math.abs(req.ph1_deg) < 1e-3) {
    flags |= NMR1_FLAG_AUTO_PHASED;
  }

  view.setUint32(0, NMR1_MAGIC, true);
  view.setUint32(4, NMR1_VERSION, true);
  view.setUint32(8, numBins, true);
  view.setUint32(12, flags, true);
  view.setFloat32(16, req.ppm_left, true);
  view.setFloat32(20, req.ppm_right, true);
  view.setFloat32(24, Math.min(-0.08, yMin), true);
  view.setFloat32(28, Math.max(0.2, yMax), true);

  return buf;
}

// ---------------------------------------------------------------------------
// Multi-compound study + native dialogs
// ---------------------------------------------------------------------------

export interface CompoundSummary {
  readonly id: string;
  readonly label: string;
  readonly formula: string;
  readonly atoms: number;
  readonly active: boolean;
}

export interface StudyState {
  readonly document_name: string;
  readonly document_path: string | null;
  readonly active_id: string;
  readonly compounds: readonly CompoundSummary[];
  readonly properties: CompoundPropertiesDto;
  readonly message: string;
}

export interface DialogOutcome<T> {
  readonly cancelled: boolean;
  readonly result: T | null;
  readonly message: string;
}

const DESKTOP_ONLY = "runs in the BondSmith desktop app (web preview is read-only)";

export async function getStudyState(): Promise<StudyState | null> {
  if (!isTauriRuntime()) return null;
  return invoke<StudyState>("study_state");
}

export async function newCompound(): Promise<StudyState> {
  if (!isTauriRuntime()) throw new Error(`New Compound ${DESKTOP_ONLY}`);
  return invoke<StudyState>("compound_new");
}

export async function selectCompound(id: string): Promise<StudyState> {
  if (!isTauriRuntime()) throw new Error(`Compound switching ${DESKTOP_ONLY}`);
  return invoke<StudyState>("compound_select", { id });
}

export async function renameCompound(id: string, label: string): Promise<StudyState> {
  if (!isTauriRuntime()) throw new Error(`Renaming ${DESKTOP_ONLY}`);
  return invoke<StudyState>("compound_rename", { id, label });
}

export async function duplicateCompound(id: string): Promise<StudyState> {
  if (!isTauriRuntime()) throw new Error(`Duplicating ${DESKTOP_ONLY}`);
  return invoke<StudyState>("compound_duplicate", { id });
}

export async function deleteCompound(id: string): Promise<StudyState> {
  if (!isTauriRuntime()) throw new Error(`Deleting ${DESKTOP_ONLY}`);
  return invoke<StudyState>("compound_delete", { id });
}

export async function saveStudyDialog(saveAs: boolean): Promise<DialogOutcome<StudyState>> {
  if (!isTauriRuntime()) throw new Error(`Saving ${DESKTOP_ONLY}`);
  return invoke<DialogOutcome<StudyState>>("study_save_dialog", { saveAs });
}

export async function openStudyDialog(): Promise<DialogOutcome<StudyState>> {
  if (!isTauriRuntime()) throw new Error(`Opening studies ${DESKTOP_ONLY}`);
  return invoke<DialogOutcome<StudyState>>("study_open_dialog");
}

export type ExportFormat = "pdf" | "svg" | "png";

export async function exportStructureDialog(format: ExportFormat): Promise<DialogOutcome<ActionReceipt>> {
  if (!isTauriRuntime()) throw new Error(`Export ${DESKTOP_ONLY}`);
  return invoke<DialogOutcome<ActionReceipt>>("export_structure_dialog", { format });
}

export interface BrukerExperiment {
  readonly id: string;
  readonly label: string;
  readonly path: string;
  readonly nucleus: string;
}

/** Smart Bruker import: the opened experiment (flattened) + every experiment discovered. */
export type BrukerImport = SpectraLoadedDto & {
  readonly experiments?: readonly BrukerExperiment[];
};

/** Native picker: `folder` = folder dialog, otherwise a .zip / fid / acqus / 1r file dialog. */
export async function pickBrukerDialog(folder: boolean): Promise<DialogOutcome<BrukerImport>> {
  if (!isTauriRuntime()) throw new Error(`Opening Bruker data ${DESKTOP_ONLY}`);
  return invoke<DialogOutcome<BrukerImport>>("spectra_pick_bruker_folder", { folder });
}

/** Smart import of a dropped Finder path (expno, fid, pdata/1/1r, parent folder, .zip). */
export async function importBrukerPath(path: string): Promise<BrukerImport> {
  if (!isTauriRuntime()) throw new Error(`Importing Bruker data ${DESKTOP_ONLY}`);
  return invoke<BrukerImport>("spectra_import_path", { path });
}
