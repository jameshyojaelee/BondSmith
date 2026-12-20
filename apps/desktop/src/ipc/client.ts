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
  | "canonical_smiles";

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
): Promise<ActionReceipt> {
  if (isTauriRuntime()) {
    return invoke<ActionReceipt>("draw_apply_action", {
      action,
      targetId: targetId ?? null,
    });
  }
  return {
    ok: true,
    message: `Applied ${action} on ${targetId ?? "canvas"}`,
    elapsed_ms: 0.04,
  };
}

export async function copyToClipboard(profile: CopyProfileId): Promise<ActionReceipt> {
  if (isTauriRuntime()) {
    return invoke<ActionReceipt>("clipboard_copy", { profile });
  }
  return {
    ok: true,
    message: `Clipboard profile ${profile} ready (native Rust clipboard in Tauri runtime)`,
    elapsed_ms: 0.05,
  };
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
  return { ok: true, message: `Saved ${path}`, elapsed_ms: 0.08 };
}

export async function openStudyDocument(path: string): Promise<CompoundPropertiesDto | null> {
  if (isTauriRuntime()) {
    return invoke<CompoundPropertiesDto>("document_open", { path });
  }
  return null;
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
  const ink = 0x0f172aff;
  const oxy = 0xb91c1cff;

  const ring: [number, number][] = [
    [0, -r],
    [dx, -dy],
    [dx, dy],
    [0, r],
    [-dx, dy],
    [-dx, -dy],
  ];
  const cAcid: [number, number] = [-2 * dx, -2 * dy];
  const oAcid: [number, number] = [-2 * dx, -2 * dy - r];
  const oOh: [number, number] = [-3 * dx, -dy];
  const oEst: [number, number] = [2 * dx, -2 * dy];
  const cAcyl: [number, number] = [3 * dx, -dy];
  const oAcyl: [number, number] = [3 * dx, dy];
  const cMe: [number, number] = [4 * dx, -2 * dy];

  const lines: Array<[number, number, number, number, number, number, number]> = [
    [ring[0]![0], ring[0]![1], ring[1]![0], ring[1]![1], lw, ink, 0],
    [ring[0]![0] * 0.82, ring[0]![1] * 0.82, ring[1]![0] * 0.82, ring[1]![1] * 0.82, lw, ink, 1],
    [ring[1]![0], ring[1]![1], ring[2]![0], ring[2]![1], lw, ink, 0],
    [ring[2]![0], ring[2]![1], ring[3]![0], ring[3]![1], lw, ink, 0],
    [ring[2]![0] * 0.82, ring[2]![1] * 0.82, ring[3]![0] * 0.82, ring[3]![1] * 0.82, lw, ink, 1],
    [ring[3]![0], ring[3]![1], ring[4]![0], ring[4]![1], lw, ink, 0],
    [ring[4]![0], ring[4]![1], ring[5]![0], ring[5]![1], lw, ink, 0],
    [ring[4]![0] * 0.82, ring[4]![1] * 0.82, ring[5]![0] * 0.82, ring[5]![1] * 0.82, lw, ink, 1],
    [ring[5]![0], ring[5]![1], ring[0]![0], ring[0]![1], lw, ink, 0],
    [ring[5]![0], ring[5]![1], cAcid[0], cAcid[1], lw, ink, 0],
    [cAcid[0] - r * 0.09, cAcid[1], oAcid[0] - r * 0.09, oAcid[1] + fpt * 0.55, lw, ink, 0],
    [cAcid[0] + r * 0.09, cAcid[1], oAcid[0] + r * 0.09, oAcid[1] + fpt * 0.55, lw, ink, 0],
    [cAcid[0], cAcid[1], oOh[0] + fpt * 0.45, oOh[1] - fpt * 0.25, lw, ink, 0],
    [ring[1]![0], ring[1]![1], oEst[0] - fpt * 0.45, oEst[1] + fpt * 0.25, lw, ink, 0],
    [oEst[0] + fpt * 0.45, oEst[1] + fpt * 0.25, cAcyl[0], cAcyl[1], lw, ink, 0],
    [cAcyl[0] - r * 0.09, cAcyl[1], oAcyl[0] - r * 0.09, oAcyl[1] - fpt * 0.55, lw, ink, 0],
    [cAcyl[0] + r * 0.09, cAcyl[1], oAcyl[0] + r * 0.09, oAcyl[1] - fpt * 0.55, lw, ink, 0],
    [cAcyl[0], cAcyl[1], cMe[0], cMe[1], lw, ink, 0],
  ];

  const glyphs = [
    { x: oAcid[0] - fpt * 0.38, y: oAcid[1] + fpt * 0.35, text: "O" },
    { x: oOh[0] - fpt * 1.12, y: oOh[1] + fpt * 0.35, text: "HO" },
    { x: oEst[0] - fpt * 0.38, y: oEst[1] + fpt * 0.35, text: "O" },
    { x: oAcyl[0] - fpt * 0.38, y: oAcyl[1] + fpt * 0.35, text: "O" },
  ];

  const atomPts: Array<[string, [number, number]]> = [
    ["a_1", ring[0]!],
    ["a_2", ring[1]!],
    ["a_3", ring[2]!],
    ["a_4", ring[3]!],
    ["a_5", ring[4]!],
    ["a_6", ring[5]!],
    ["a_7", cAcid],
    ["a_8", oAcid],
    ["a_9", oOh],
    ["a_10", oEst],
    ["a_11", cAcyl],
    ["a_12", oAcyl],
    ["a_13", cMe],
  ];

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

  for (const [id, pt] of atomPts) {
    const pad = Math.max(3.6, r * 0.28);
    hitRecords.push({
      kind: 0,
      span: intern(id),
      minX: pt[0] - pad,
      minY: pt[1] - pad,
      maxX: pt[0] + pad,
      maxY: pt[1] + pad,
      ax: pt[0],
      ay: pt[1],
      auxX: 0,
      auxY: 0,
    });
  }

  const bondPairs: Array<[string, [number, number], [number, number]]> = [
    ["b_1", ring[0]!, ring[1]!],
    ["b_2", ring[1]!, ring[2]!],
    ["b_3", ring[2]!, ring[3]!],
    ["b_4", ring[3]!, ring[4]!],
    ["b_5", ring[4]!, ring[5]!],
    ["b_6", ring[5]!, ring[0]!],
    ["b_7", ring[5]!, cAcid],
    ["b_8", cAcid, oAcid],
    ["b_9", cAcid, oOh],
    ["b_10", ring[1]!, oEst],
    ["b_11", oEst, cAcyl],
    ["b_12", cAcyl, oAcyl],
    ["b_13", cAcyl, cMe],
  ];

  for (const [id, p1, p2] of bondPairs) {
    hitRecords.push({
      kind: 1,
      span: intern(id),
      minX: Math.min(p1[0], p2[0]) - 2.6,
      minY: Math.min(p1[1], p2[1]) - 2.6,
      maxX: Math.max(p1[0], p2[0]) + 2.6,
      maxY: Math.max(p1[1], p2[1]) + 2.6,
      ax: 0.5 * (p1[0] + p2[0]),
      ay: 0.5 * (p1[1] + p2[1]),
      auxX: p2[0] - p1[0],
      auxY: p2[1] - p1[1],
    });
  }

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
  view.setFloat32(32, oOh[0] - fpt * 1.8, true);
  view.setFloat32(36, oAcid[1] - fpt * 1.2, true);
  view.setFloat32(40, cMe[0] + fpt, true);
  view.setFloat32(44, ring[3]![1] + fpt * 1.2, true);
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
