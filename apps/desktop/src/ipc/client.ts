import { invoke } from "@tauri-apps/api/core";
import {
  BSDS_HEADER_BYTES,
  BSDS_MAGIC,
  BSDS_VERSION_V1,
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

export type WarningSeverity = "error" | "warning" | "info";
export type WarningCategory =
  | "valence"
  | "stereochemistry"
  | "geometry"
  | "sanitization"
  | "aromaticity"
  | "charge";

export interface StructureWarningDto {
  readonly id: string;
  readonly code: string;
  readonly severity: WarningSeverity;
  readonly category: WarningCategory;
  readonly title: string;
  readonly message: string;
  readonly atom_ids: readonly string[];
  readonly bond_ids: readonly string[];
  readonly x_pt: number;
  readonly y_pt: number;
  readonly can_auto_fix: boolean;
  readonly fix_hint?: string | null;
}

export interface LintReportDto {
  readonly warnings: readonly StructureWarningDto[];
  readonly error_count: number;
  readonly warning_count: number;
  readonly info_count: number;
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
  readonly warnings?: readonly StructureWarningDto[];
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
  readonly solvent_ref_ppm: number | null;
  readonly solvent_ref_matched: boolean;
  readonly offset_ppm: number;
  readonly sw_ppm: number;
  readonly ppm_left: number;
  readonly ppm_right: number;
  readonly num_points: number;
  readonly elapsed_ms: number;
  readonly manual_shift_delta_ppm?: number;
  readonly lb_hz?: number;
  readonly zf_factor?: number;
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
  readonly solvent_ref_ppm: number | null;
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
  readonly lb_hz?: number;
  readonly zf_factor?: number;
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

/** Mirror of `chem_model::ArrowKind` (serde snake_case). */
export type ArrowKind =
  | "straight"
  | "equilibrium"
  | "resonance"
  | "retrosynthetic"
  | "block_wide"
  | "curved_mechanism"
  | "curved_fishhook"
  | "curved_byproduct";

/** Mirror of `chem_model::ChemStampKind`. */
export type StampKind = "photo_cat_cycle" | "lightbulb_hv" | "radical_dot" | "plus_sign" | "minus_sign" | "delta_heat";

/** Mirror of `scheme_ops::ShapeTool`. */
export type ShapeTool = "callout_box" | "header_bar" | "arc_bracket";

/** Mirror of `scheme_ops::AlignMode`. */
export type AlignMode = "center_y" | "center_x" | "distribute_horizontally";

/** Mixed selection of every first-class scene object (mirror of `scheme_ops::SchemeSelection`). */
export interface SchemeSelection {
  readonly atom_ids: readonly string[];
  readonly bond_ids: readonly string[];
  readonly arrow_ids: readonly string[];
  readonly text_ids: readonly string[];
  readonly shape_ids: readonly string[];
  readonly stamp_ids: readonly string[];
}

export interface RadicalLobeDto {
  readonly angle_deg: number;
  readonly color_hex: string;
  readonly show_electron: boolean;
}

export interface AtomBadgeDto {
  readonly radius_pt: number;
  readonly fill_hex: string;
  readonly stroke_hex?: string | null;
  readonly label?: string | null;
  readonly label_color_hex?: string | null;
}

/** Partial style update (mirror of `scheme_ops::StylePatch`; `""` resets a string field). */
export interface StylePatch {
  readonly color?: string;
  readonly bold?: boolean;
  readonly dashed?: boolean;
  readonly radical?: boolean;
  readonly radical_lobe?: RadicalLobeDto;
  readonly clear_radical_lobe?: boolean;
  readonly badge?: AtomBadgeDto;
  readonly clear_badge?: boolean;
  readonly arrow_kind?: ArrowKind;
  readonly above?: string;
  readonly below?: string;
  readonly title?: string;
  readonly stroke_hex?: string;
  readonly fill_hex?: string;
  readonly markup?: string;
  readonly font_size_pt?: number;
}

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
      readonly arrow_ids?: readonly string[];
      readonly text_ids?: readonly string[];
      readonly shape_ids?: readonly string[];
      readonly stamp_ids?: readonly string[];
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
  | { readonly op: "clear_canvas" }
  | {
      readonly op: "add_arrow";
      readonly kind: ArrowKind;
      readonly x1: number;
      readonly y1: number;
      readonly x2: number;
      readonly y2: number;
      readonly above?: string | null;
      readonly below?: string | null;
    }
  | {
      readonly op: "add_text_box";
      readonly x: number;
      readonly y: number;
      readonly markup: string;
      readonly font_size_pt?: number | null;
    }
  | {
      readonly op: "add_shape";
      readonly shape: ShapeTool;
      readonly x1: number;
      readonly y1: number;
      readonly x2: number;
      readonly y2: number;
      readonly title?: string | null;
    }
  | {
      readonly op: "add_stamp";
      readonly kind: StampKind;
      readonly x: number;
      readonly y: number;
      readonly on_arrow_id?: string | null;
    }
  | { readonly op: "move_selection"; readonly selection: SchemeSelection; readonly dx: number; readonly dy: number }
  | { readonly op: "duplicate_selection"; readonly selection: SchemeSelection; readonly dx: number; readonly dy: number }
  | { readonly op: "paste_fragment"; readonly dx: number; readonly dy: number }
  | { readonly op: "align_selection"; readonly selection: SchemeSelection; readonly mode: AlignMode }
  | { readonly op: "set_style"; readonly selection: SchemeSelection; readonly patch: StylePatch }
  | {
      readonly op: "shade_ring";
      readonly atom_id?: string | null;
      readonly bond_id?: string | null;
      readonly fill_hex: string;
    }
  | {
      readonly op: "rotate_selection";
      readonly selection: SchemeSelection;
      readonly angle_deg: number;
      readonly pivot_x: number;
      readonly pivot_y: number;
    }
  | {
      readonly op: "flip_selection";
      readonly selection: SchemeSelection;
      readonly axis: "horizontal" | "vertical";
    }
  | {
      readonly op: "set_arrow_geometry";
      readonly id: string;
      readonly start_x: number;
      readonly start_y: number;
      readonly end_x: number;
      readonly end_y: number;
      readonly control_x?: number | null;
      readonly control_y?: number | null;
    }
  | { readonly op: "flip_arrow_bow"; readonly id: string }
  | {
      readonly op: "set_shape_geometry";
      readonly id: string;
      readonly x: number;
      readonly y: number;
      readonly width: number;
      readonly height: number;
      readonly arc_start_deg?: number | null;
      readonly arc_end_deg?: number | null;
    }
  | { readonly op: "set_stamp_scale"; readonly id: string; readonly scale: number }
  | { readonly op: "clean_up_selection"; readonly selection: SchemeSelection };

export interface EditReceipt extends ActionReceipt {
  readonly atoms: number;
  readonly bonds: number;
  readonly properties: CompoundPropertiesDto;
  /** Ids created by this edit (duplicates / pastes / templates select them). Absent when none. */
  readonly created?: Partial<SchemeSelection>;
}

// ------------------------------------------------------------------ scene JSON (Inspector)

export interface PointDto {
  readonly x: number;
  readonly y: number;
}

export interface RichRunDto {
  readonly text: string;
  readonly bold?: boolean;
  readonly italic?: boolean;
  readonly color?: string | null;
  readonly script?: "normal" | "sub" | "super";
}

export interface RichTextDto {
  readonly runs: readonly RichRunDto[];
}

export interface SceneAtomDto {
  readonly id: string;
  readonly position: PointDto;
  readonly element: string;
  readonly color?: string | null;
  readonly radical_electrons?: number;
  readonly radical_lobe?: RadicalLobeDto | null;
  readonly badge?: AtomBadgeDto | null;
  readonly label_override?: string | null;
}

export interface SceneBondDto {
  readonly id: string;
  readonly begin: string;
  readonly end: string;
  readonly order: string;
  readonly stereo?: string;
  readonly color?: string | null;
  readonly bold?: boolean;
  readonly dashed_highlight?: boolean;
}

export interface SchemeArrowDto {
  readonly id: string;
  readonly kind: ArrowKind;
  readonly start: PointDto;
  readonly end: PointDto;
  readonly control?: PointDto | null;
  readonly color?: string | null;
  readonly fill_hex?: string | null;
  readonly above_label?: RichTextDto | null;
  readonly below_label?: RichTextDto | null;
}

export interface TextBoxDto {
  readonly id: string;
  readonly pos: PointDto;
  readonly content: RichTextDto;
  readonly font_size_pt: number;
  readonly bg_fill_hex?: string | null;
}

export type SchemeShapeKindDto =
  | {
      readonly kind: "callout_box";
      readonly min: PointDto;
      readonly max: PointDto;
      readonly stroke_hex: string;
      readonly fill_hex?: string | null;
      readonly top_badge?: RichTextDto | null;
    }
  | {
      readonly kind: "header_bar";
      readonly min: PointDto;
      readonly max: PointDto;
      readonly fill_hex: string;
      readonly text: RichTextDto;
    }
  | {
      readonly kind: "arc_bracket";
      readonly center: PointDto;
      readonly radius_pt: number;
      readonly start_deg: number;
      readonly end_deg: number;
      readonly stroke_hex: string;
    };

export interface SchemeShapeDto {
  readonly id: string;
  readonly kind: SchemeShapeKindDto;
}

export interface ChemStampDto {
  readonly id: string;
  readonly kind: StampKind;
  readonly pos: PointDto;
  readonly scale?: number;
  readonly color?: string | null;
  readonly fill_hex?: string | null;
  readonly label?: string | null;
}

export interface RingFillDto {
  readonly id: string;
  readonly atom_ids: readonly string[];
  readonly fill_hex: string;
  readonly opacity: number;
}

export interface RingCrossingBondDto {
  readonly id: string;
  readonly ring_atom_ids: readonly string[];
  readonly external_atom: string;
  readonly order?: string;
  readonly color?: string | null;
}

/** Canonical `SceneGraph` JSON (scene space, Y-up) — read-only mirror for the Inspector. */
export interface SceneJson {
  readonly atoms: readonly SceneAtomDto[];
  readonly bonds: readonly SceneBondDto[];
  readonly ring_crossing_bonds?: readonly RingCrossingBondDto[];
  readonly arrows?: readonly SchemeArrowDto[];
  readonly text_boxes?: readonly TextBoxDto[];
  readonly shapes?: readonly SchemeShapeDto[];
  readonly stamps?: readonly ChemStampDto[];
  readonly ring_fills?: readonly RingFillDto[];
}

export interface SchemeTemplateInfo {
  readonly id: "photoredox_ch" | "skeletal_edit" | "radical_mech";
  readonly label: string;
  readonly citation: string;
  readonly doi: string;
  /** Licence of the cited article (when open) plus the provenance of BondSmith's drawing. */
  readonly license_note: string;
}

/** Built-in original archetype schemes (mirror of `scheme_templates::TEMPLATES`). */
export const SCHEME_TEMPLATES: readonly SchemeTemplateInfo[] = [
  {
    id: "photoredox_ch",
    label: "Photoredox C–H",
    citation: "Li et al. (Ritter), Nat. Chem. 12, 56–62 (2020)",
    doi: "10.1038/s41557-019-0353-3",
    license_note: "Original schematic",
  },
  {
    id: "skeletal_edit",
    label: "Skeletal Edit",
    citation: "Cheng et al. (Studer), Nat. Chem. 16, 741–748 (2024)",
    doi: "10.1038/s41557-023-01428-2",
    license_note: "CC BY 4.0 · Original schematic",
  },
  {
    id: "radical_mech",
    label: "Radical Mech",
    citation: "Flügge et al. (Wagenknecht), JACS Au 6, 965–972 (2026)",
    doi: "10.1021/jacsau.5c01407",
    license_note: "CC BY-NC-ND 4.0 · Original schematic",
  },
];

/** Rich-text runs back to editable inline markup (`**bold**`, `*italic*`, `_{sub}`, `^{sup}`, `{#hex|..}`). */
export function richTextToMarkup(rt: RichTextDto | null | undefined): string {
  if (!rt) return "";
  let out = "";
  for (const run of rt.runs) {
    let t = run.text;
    if (run.script === "sub") t = `_{${t}}`;
    else if (run.script === "super") t = `^{${t}}`;
    if (run.italic) t = `*${t}*`;
    if (run.bold) t = `**${t}**`;
    if (run.color) t = `{${run.color}|${t}}`;
    out += t;
  }
  return out;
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
    version: "0.3.0",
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

/** Canonical scene JSON of the active compound (`null` outside the desktop runtime). */
export async function fetchSceneJson(): Promise<SceneJson | null> {
  if (!isTauriRuntime()) return null;
  try {
    const json = await invoke<unknown>("draw_get_scene_json");
    const ok =
      typeof json === "object" &&
      json !== null &&
      Array.isArray((json as { atoms?: unknown }).atoms) &&
      Array.isArray((json as { bonds?: unknown }).bonds);
    return ok ? (json as SceneJson) : null;
  } catch {
    return null;
  }
}

export async function schemeAlign(selection: SchemeSelection, mode: AlignMode): Promise<EditReceipt> {
  if (isTauriRuntime()) {
    return invoke<EditReceipt>("scheme_align", { selection, mode });
  }
  throw new Error(WEB_PREVIEW_READ_ONLY);
}

export async function schemeCopySelection(selection: SchemeSelection): Promise<ActionReceipt> {
  if (isTauriRuntime()) {
    return invoke<ActionReceipt>("scheme_copy_selection", { selection });
  }
  throw new Error(WEB_PREVIEW_READ_ONLY);
}

export async function schemeInsertTemplate(templateId: SchemeTemplateInfo["id"]): Promise<StudyState> {
  if (isTauriRuntime()) {
    const st = await invoke<unknown>("scheme_insert_template", { templateId });
    if (typeof st !== "object" || st === null || !Array.isArray((st as { compounds?: unknown }).compounds)) {
      throw new Error(`Scheme template ${templateId}: unexpected backend response`);
    }
    return st as StudyState;
  }
  throw new Error(WEB_PREVIEW_READ_ONLY);
}

/** Re-derives live properties (waits for RDKit SMILES / InChIKey when still warming up). */
export async function refreshProperties(): Promise<CompoundPropertiesDto | null> {
  if (!isTauriRuntime()) return null;
  return invoke<CompoundPropertiesDto>("draw_refresh_properties");
}

export async function drawValidateStructure(): Promise<LintReportDto> {
  if (isTauriRuntime()) {
    return invoke<LintReportDto>("draw_validate_structure");
  }
  return { warnings: [], error_count: 0, warning_count: 0, info_count: 0 };
}

export async function drawApplyLintFix(args: {
  readonly warningId: string;
  readonly code: string;
  readonly atomIds: readonly string[];
  readonly bondIds: readonly string[];
}): Promise<EditReceipt> {
  if (isTauriRuntime()) {
    return invoke<EditReceipt>("draw_apply_lint_fix", {
      warningId: args.warningId,
      code: args.code,
      atomIds: [...args.atomIds],
      bondIds: [...args.bondIds],
    });
  }
  throw new Error(WEB_PREVIEW_READ_ONLY);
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
  view.setUint32(4, BSDS_VERSION_V1, true);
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

  const refShift = (req.solvent_ref_ppm ?? 7.26) - 7.26;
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
  readonly spectra?: SpectraLoadedDto | null;
  readonly message: string;
  readonly dirty?: boolean;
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

// =============================================================================
// v0.2 · BYO AI assistant, MCP Hub, Live Canvas Bridge, update checker
// (mirrors `ai_bridge.rs` / `updater.rs`; enum names are serde snake_case, see
// `ai_bridge::tests::serde_wire_names_match_typescript_unions`)
// =============================================================================

export type AiProviderKind =
  | "claude_cli"
  | "codex_cli"
  | "gemini_cli"
  | "anthropic_api"
  | "open_ai_compatible_api"
  | "gemini_api"
  | "ollama_local";

export interface AiSettingsSummary {
  readonly active_provider: AiProviderKind;
  readonly anthropic_key_redacted: string | null;
  readonly anthropic_model: string;
  readonly openai_key_redacted: string | null;
  readonly openai_base_url: string;
  readonly openai_model: string;
  readonly gemini_key_redacted: string | null;
  readonly gemini_model: string;
  readonly ollama_base_url: string;
  readonly ollama_model: string;
  readonly claude_cli_model?: string | null;
  readonly max_tool_rounds: number;
}

export interface DetectedProvider {
  readonly kind: AiProviderKind;
  readonly name: string;
  readonly available: boolean;
  /** `"subscription_cli"` | `"local_server"` | `"api_key"` */
  readonly mode: string;
  readonly detail: string;
  readonly models: readonly string[];
}

export interface AiProvidersInfo {
  readonly settings: AiSettingsSummary;
  readonly providers: readonly DetectedProvider[];
  readonly settings_note: string | null;
}

export interface AiSaveSettingsRequest {
  readonly provider: AiProviderKind;
  readonly model?: string | null;
  readonly base_url?: string | null;
  readonly api_key?: string | null;
  readonly clear_api_key?: boolean;
}

export interface AiChatMessage {
  readonly role: "user" | "assistant";
  readonly content: string;
}

export interface AiToolCall {
  readonly name: string;
  readonly summary: string;
  readonly ok: boolean;
}

export interface AiChatResult {
  readonly assistant_text: string;
  readonly tool_calls: readonly AiToolCall[];
  readonly scene_changed: boolean;
  readonly provider_label: string;
  readonly model: string;
  readonly scene_note: string | null;
}

export type McpClientKind =
  | "claude_desktop"
  | "claude_code"
  | "open_ai_codex"
  | "cursor"
  | "gemini_cli"
  | "vs_code_windsurf"
  | "windsurf";

export interface McpClientSnippet {
  readonly client: McpClientKind;
  readonly display_name: string;
  readonly format: string;
  readonly config_path_hint: string;
  readonly snippet: string;
}

export interface McpHubInfo {
  readonly binary_path: string;
  readonly binary_found: boolean;
  readonly live_bridge_enabled: boolean;
  readonly live_bridge_port: number | null;
  readonly snippets: readonly McpClientSnippet[];
}

export interface McpInstallResult {
  readonly path: string;
  readonly backup_path: string | null;
  readonly installed: boolean;
}

export interface LiveBridgeStatus {
  readonly enabled: boolean;
  readonly port: number | null;
}

export interface UpdateInfo {
  readonly current_version: string;
  readonly latest_version: string;
  readonly update_available: boolean;
  readonly release_url: string;
  readonly download_url: string | null;
  readonly sha256sums_url: string | null;
  readonly asset_name: string | null;
  readonly release_notes: string;
  readonly status: "update_available" | "up_to_date" | "offline_or_private";
}

export interface DownloadUpdateRequest {
  readonly download_url: string;
  readonly asset_name: string;
  readonly sha256sums_url: string;
}

export interface DownloadUpdateResult {
  readonly path: string;
  readonly sha256: string;
  readonly verified: boolean;
  readonly opened: boolean;
}

export const RELEASES_PAGE_URL = "https://github.com/jameshyojaelee/BondSmith/releases";
export const GUIDE_BOOK_URL = "https://jameshyojaelee.github.io/BondSmith/guide/";

export async function aiDetectProviders(): Promise<AiProvidersInfo> {
  if (!isTauriRuntime()) throw new Error(`AI provider detection ${DESKTOP_ONLY}`);
  return invoke<AiProvidersInfo>("ai_detect_providers");
}

export async function aiSaveSettings(req: AiSaveSettingsRequest): Promise<AiSettingsSummary> {
  if (!isTauriRuntime()) throw new Error(`AI settings ${DESKTOP_ONLY}`);
  return invoke<AiSettingsSummary>("ai_save_settings", { req });
}

export async function aiChat(
  prompt: string,
  history: readonly AiChatMessage[],
  activeCompoundId: string | null,
): Promise<AiChatResult> {
  if (!isTauriRuntime()) throw new Error(`The AI assistant ${DESKTOP_ONLY}`);
  return invoke<AiChatResult>("ai_chat", {
    req: { prompt, history, active_compound_id: activeCompoundId },
  });
}

export async function mcpGetHubInfo(): Promise<McpHubInfo> {
  if (!isTauriRuntime()) throw new Error(`The MCP Hub ${DESKTOP_ONLY}`);
  return invoke<McpHubInfo>("mcp_get_hub_info");
}

export async function mcpInstallClientConfig(clientId: McpClientKind): Promise<McpInstallResult> {
  if (!isTauriRuntime()) throw new Error(`MCP client install ${DESKTOP_ONLY}`);
  return invoke<McpInstallResult>("mcp_install_client_config", { req: { client_id: clientId } });
}

export async function mcpToggleLiveBridge(enabled: boolean): Promise<LiveBridgeStatus> {
  if (!isTauriRuntime()) throw new Error(`The Live Canvas Bridge ${DESKTOP_ONLY}`);
  return invoke<LiveBridgeStatus>("mcp_toggle_live_bridge", { req: { enabled } });
}

/** Never throws: offline / private repo / web preview all resolve to `offline_or_private`. */
export async function appCheckUpdate(currentVersion: string): Promise<UpdateInfo> {
  const offline: UpdateInfo = {
    current_version: currentVersion,
    latest_version: currentVersion,
    update_available: false,
    release_url: RELEASES_PAGE_URL,
    download_url: null,
    sha256sums_url: null,
    asset_name: null,
    release_notes: "",
    status: "offline_or_private",
  };
  if (!isTauriRuntime()) return offline;
  try {
    const info = await invoke<Partial<UpdateInfo> | null>("app_check_update");
    if (!info || typeof info.latest_version !== "string" || typeof info.current_version !== "string") {
      return offline;
    }
    return { ...offline, ...info, update_available: info.update_available === true } as UpdateInfo;
  } catch {
    return offline;
  }
}

/** Opens the fixed releases page via the OS (the webview ignores `target="_blank"`). */
export async function appOpenReleasesPage(): Promise<void> {
  if (!isTauriRuntime()) {
    window.open(RELEASES_PAGE_URL, "_blank", "noopener,noreferrer");
    return;
  }
  await invoke<void>("app_open_releases_page");
}

/** Opens the online Guide Book via Tauri opener or browser, falling back cleanly if offline/blocked. */
export async function appOpenGuideBook(): Promise<boolean> {
  if (!isTauriRuntime()) {
    try {
      const w = window.open(GUIDE_BOOK_URL, "_blank", "noopener,noreferrer");
      return w !== null;
    } catch {
      return false;
    }
  }
  try {
    await invoke<void>("app_open_guide_book");
    return true;
  } catch {
    try {
      const w = window.open(GUIDE_BOOK_URL, "_blank", "noopener,noreferrer");
      if (w) return true;
    } catch {
      // Ignore WKWebView popup block
    }
    try {
      await navigator.clipboard?.writeText(GUIDE_BOOK_URL);
    } catch {
      // Ignore clipboard restriction
    }
    return false;
  }
}

export async function appDownloadAndOpenUpdate(req: DownloadUpdateRequest): Promise<DownloadUpdateResult> {
  if (!isTauriRuntime()) throw new Error(`Updating ${DESKTOP_ONLY}`);
  return invoke<DownloadUpdateResult>("app_download_and_open_update", { req });
}

// =============================================================================
// v0.3 · Direct CAD, Smart Import/Export, NMR Multiplets, Assign Links, AI Stream
// =============================================================================

export type ExperimentalStyle = "acs" | "nature" | "rsc";

export interface MultipletDto {
  readonly id: string;
  readonly label?: string | null;
  readonly k_start?: number;
  readonly k_end?: number;
  readonly ppm_center: number;
  readonly ppm_high: number;
  readonly ppm_low: number;
  readonly raw_area: number;
  readonly normalized_h?: number | null;
  readonly n_h?: number | null;
  readonly lines_hz?: readonly number[];
  readonly multiplicity: string;
  readonly j_hz: readonly number[];
}

export function multipletDisplayLabel(m: Pick<MultipletDto, "id" | "label">): string {
  return m.label || m.id;
}

export function multipletNormalizedH(m: Pick<MultipletDto, "normalized_h" | "n_h">): number | null {
  return m.normalized_h ?? m.n_h ?? null;
}

/** Returns true for proton (`1H` / `H1` / `H`) spectra and false for heteronuclei (`13C`, `DEPT-135`, etc.). */
export function isProtonSpectrum(nucleus?: string | null): boolean {
  if (!nucleus) return true;
  const norm = nucleus
    .replace(/¹/g, "1")
    .replace(/²/g, "2")
    .replace(/³/g, "3")
    .trim()
    .toUpperCase()
    .replace(/[^A-Z0-9]/g, "");
  return norm === "1H" || norm === "H1" || norm === "H";
}

/** Returns true when a molecular formula contains a generic dummy substituent `R` (not `Rh`, `Ru`, `Rb`, etc.). */
export function formulaHasDummyGroup(formula: string): boolean {
  return /R(?![a-z])/.test(formula);
}

/**
 * Extracts total hydrogen count from a molecular formula like `C9H8O4` -> `8`.
 * Ignores two-letter elements beginning with H (`He`, `Hf`, `Hg`, `Ho`, `Hs`) and returns `null` when empty or dummy `R` is present.
 */
export function formulaHydrogenCount(formula: string): number | null {
  const clean = formula.trim();
  if (!clean || formulaHasDummyGroup(clean)) return null;
  const re = /H(?![a-z])(\d*)/g;
  let total = 0;
  let match: RegExpExecArray | null;
  while ((match = re.exec(clean)) !== null) {
    total += match[1] === "" ? 1 : Number(match[1]);
  }
  return total;
}

/** Counts O and N heteroatoms in a molecular formula (ignoring `Os`, `Na`, `Nb`, `Ni`, etc.). */
export function formulaExchangeableHeteroatomCount(formula: string): number {
  const re = /(?:O|N)(?![a-z])(\d*)/g;
  let total = 0;
  let match: RegExpExecArray | null;
  while ((match = re.exec(formula)) !== null) {
    total += match[1] === "" ? 1 : Number(match[1]);
  }
  return total;
}

/** Formats raw H-slot strings (`pro_r`, `ProR`, `pro_s`, `all`, etc.) cleanly as `ProR` / `ProS` / `All`. */
export function formatHSlot(raw?: string | null): "All" | "ProR" | "ProS" {
  const norm = (raw ?? "all").trim().toLowerCase().replace(/[^a-z]/g, "");
  if (norm === "pror") return "ProR";
  if (norm === "pros") return "ProS";
  return "All";
}

export type HSlotKind = "all" | "pro_r" | "pro_s";

export interface AssignmentLinkDto {
  readonly id: string;
  readonly atom_id?: string;
  readonly multiplet_id?: string;
  readonly h_slot?: string | null;
  readonly compound_id?: string;
  readonly spectrum_id?: string;
  readonly provenance?: string;
  readonly confidence?: number;
  readonly targets?: ReadonlyArray<{
    readonly target?: string;
    readonly atom_id?: string;
    readonly parent?: string;
    readonly slot?: { readonly kind?: string; readonly index?: number } | string;
  }>;
  readonly spectral_target?: {
    readonly kind?: string;
    readonly multiplet_id?: string;
    readonly peak_id?: string;
  };
}

/** Extracts normalized `{ atomId, multipletId, hSlot, provenance }` from either flat or nested AssignmentLinkDto. */
export function normalizeAssignmentLink(link: AssignmentLinkDto): {
  readonly id: string;
  readonly atomId: string;
  readonly multipletId: string;
  readonly hSlot: string;
  readonly provenance: string;
} {
  let atomId = link.atom_id ?? "";
  let rawSlot = link.h_slot ?? "All";
  if (!atomId && link.targets && link.targets.length > 0) {
    const t = link.targets[0]!;
    atomId = t.parent ?? t.atom_id ?? "";
    if (typeof t.slot === "string") {
      rawSlot = t.slot;
    } else if (t.slot && typeof t.slot === "object" && t.slot.kind) {
      rawSlot = t.slot.kind;
    }
  }
  const hSlot = formatHSlot(rawSlot);
  const multipletId =
    link.multiplet_id ??
    link.spectral_target?.multiplet_id ??
    link.spectral_target?.peak_id ??
    "";
  const provenance = link.provenance ?? "manual";
  return { id: link.id, atomId, multipletId, hSlot, provenance };
}

export interface ExportOptionsRequest {
  readonly format: ExportFormat;
  readonly path?: string | null;
  readonly transparentBg: boolean;
  readonly outlineText: boolean;
  readonly dpi: number;
}

export interface SpectraExportFigureRequest {
  readonly format: "svg" | "pdf";
  readonly path?: string | null;
  readonly transparentBg: boolean;
  readonly insetPpmHigh?: number | null;
  readonly insetPpmLow?: number | null;
}

export interface AiImageAttachment {
  readonly mime_type: "image/png" | "image/jpeg" | "image/webp";
  readonly base64_data: string;
}

export interface AiStreamMessage {
  readonly role: "user" | "assistant";
  readonly content: string;
  readonly images?: readonly AiImageAttachment[];
}

export interface AiStreamEvent {
  readonly request_id: string;
  readonly kind?: "delta" | "tool_start" | "tool_finish" | "done" | "error";
  readonly type?: "delta" | "tool_start" | "tool_finish" | "done" | "error";
  readonly text?: string;
  readonly name?: string;
  readonly summary?: string;
  readonly message?: string;
}

export interface AiChatResponseDto extends AiChatResult {
  readonly cancelled?: boolean;
}

export interface AiModelInfoDto {
  readonly id: string;
  readonly label: string;
  readonly supports_vision: boolean;
  readonly local: boolean;
}

export interface AiConnectionTestDto {
  readonly ok: boolean;
  readonly latency_ms: number;
  readonly summary: string;
  readonly detected_version: string | null;
  readonly models: readonly AiModelInfoDto[];
}

export async function drawInsertSmiles(
  smiles: string,
  xPt?: number | null,
  yPt?: number | null,
): Promise<EditReceipt> {
  if (isTauriRuntime()) {
    return invoke<EditReceipt>("draw_insert_smiles", {
      smiles,
      xPt: xPt ?? null,
      yPt: yPt ?? null,
    });
  }
  throw new Error(WEB_PREVIEW_READ_ONLY);
}

export async function drawSmartPaste(
  xPt?: number | null,
  yPt?: number | null,
): Promise<EditReceipt> {
  if (isTauriRuntime()) {
    return invoke<EditReceipt>("draw_smart_paste", {
      xPt: xPt ?? null,
      yPt: yPt ?? null,
    });
  }
  throw new Error(WEB_PREVIEW_READ_ONLY);
}

export async function drawImportFile(path: string, replace: boolean): Promise<EditReceipt> {
  if (isTauriRuntime()) {
    return invoke<EditReceipt>("draw_import_file", { path, replace });
  }
  throw new Error(WEB_PREVIEW_READ_ONLY);
}

export async function exportStructureWithOptions(
  req: ExportOptionsRequest,
): Promise<ActionReceipt> {
  if (isTauriRuntime()) {
    return invoke<ActionReceipt>("export_structure_with_options", {
      format: req.format,
      path: req.path ?? null,
      transparentBg: req.transparentBg,
      outlineText: req.outlineText,
      dpi: req.dpi,
    });
  }
  throw new Error(`Export ${DESKTOP_ONLY}`);
}

export async function exportOpenInFigsmith(): Promise<ActionReceipt> {
  if (isTauriRuntime()) {
    return invoke<ActionReceipt>("export_open_in_figsmith");
  }
  throw new Error(`Open in FigSmith ${DESKTOP_ONLY}`);
}

/** A failed check counts as dirty: asking once too often beats dropping unsaved work. */
export async function documentIsDirty(): Promise<boolean> {
  if (!isTauriRuntime()) return false;
  try {
    return await invoke<boolean>("document_is_dirty");
  } catch {
    return true;
  }
}

export async function documentMarkClean(): Promise<void> {
  if (!isTauriRuntime()) return;
  try {
    await invoke<void>("document_mark_clean");
  } catch {
    // Non-fatal
  }
}

export async function appConsumePendingOpenPaths(): Promise<readonly string[]> {
  if (!isTauriRuntime()) return [];
  try {
    const res = await invoke<string[]>("app_consume_pending_open_paths");
    return Array.isArray(res) ? res : [];
  } catch {
    return [];
  }
}

export async function spectraAnalyzeMultiplets(
  expectedTotalH?: number | null,
): Promise<readonly MultipletDto[]> {
  if (isTauriRuntime()) {
    return invoke<MultipletDto[]>("spectra_analyze_multiplets", {
      expectedTotalH: expectedTotalH ?? null,
    });
  }
  return [
    { id: "M1", ppm_center: 8.10, ppm_high: 8.18, ppm_low: 8.02, raw_area: 1.0, normalized_h: 1.0, multiplicity: "dd", j_hz: [7.8, 1.6] },
    { id: "M2", ppm_center: 7.61, ppm_high: 7.69, ppm_low: 7.53, raw_area: 1.0, normalized_h: 1.0, multiplicity: "td", j_hz: [7.8, 1.6] },
    { id: "M3", ppm_center: 7.34, ppm_high: 7.42, ppm_low: 7.28, raw_area: 1.0, normalized_h: 1.0, multiplicity: "td", j_hz: [7.6, 1.2] },
    { id: "M4", ppm_center: 7.13, ppm_high: 7.20, ppm_low: 7.06, raw_area: 1.0, normalized_h: 1.0, multiplicity: "dd", j_hz: [8.0, 1.2] },
    { id: "M5", ppm_center: 2.35, ppm_high: 2.42, ppm_low: 2.28, raw_area: 3.0, normalized_h: 3.0, multiplicity: "s", j_hz: [] },
  ];
}

export async function spectraGetMultiplets(): Promise<readonly MultipletDto[]> {
  if (!isTauriRuntime()) return [];
  try {
    const res = await invoke<MultipletDto[]>("spectra_get_multiplets");
    return Array.isArray(res) ? res : [];
  } catch {
    return [];
  }
}

export async function spectraAddIntegralRegion(
  ppmHigh: number,
  ppmLow: number,
): Promise<readonly MultipletDto[]> {
  if (isTauriRuntime()) {
    return invoke<MultipletDto[]>("spectra_add_integral_region", { ppmHigh, ppmLow });
  }
  throw new Error(`NMR integration ${DESKTOP_ONLY}`);
}

export async function spectraDeleteMultiplet(id: string): Promise<readonly MultipletDto[]> {
  if (isTauriRuntime()) {
    return invoke<MultipletDto[]>("spectra_delete_multiplet", { id });
  }
  throw new Error(`NMR multiplet edit ${DESKTOP_ONLY}`);
}

export async function spectraCalibrateIntegral(
  id: string,
  referenceH: number,
): Promise<readonly MultipletDto[]> {
  if (isTauriRuntime()) {
    return invoke<MultipletDto[]>("spectra_calibrate_integral", { id, referenceH });
  }
  throw new Error(`Integral calibration ${DESKTOP_ONLY}`);
}

export async function spectraDraftExperimental(
  style: ExperimentalStyle,
  copyToClipboard = false,
): Promise<string> {
  if (isTauriRuntime()) {
    return invoke<string>("spectra_draft_experimental", { style, copyToClipboard });
  }
  const text =
    "1H NMR (400 MHz, CDCl3) δ 8.10 (dd, J = 7.8, 1.6 Hz, 1H), 7.61 (td, J = 7.8, 1.6 Hz, 1H), 7.34 (td, J = 7.6, 1.2 Hz, 1H), 7.13 (dd, J = 8.0, 1.2 Hz, 1H), 2.35 (s, 3H).";
  if (copyToClipboard) {
    if (!navigator.clipboard?.writeText) {
      throw new Error("Clipboard API unavailable in this browser");
    }
    await navigator.clipboard.writeText(text);
  }
  return text;
}

export async function spectraExportFigure(
  req: SpectraExportFigureRequest,
): Promise<ActionReceipt> {
  if (isTauriRuntime()) {
    return invoke<ActionReceipt>("spectra_export_figure", {
      format: req.format,
      path: req.path ?? null,
      transparentBg: req.transparentBg,
      insetPpmHigh: req.insetPpmHigh ?? null,
      insetPpmLow: req.insetPpmLow ?? null,
    });
  }
  throw new Error(`Spectrum export ${DESKTOP_ONLY}`);
}

export async function assignListLinks(): Promise<readonly AssignmentLinkDto[]> {
  if (!isTauriRuntime()) return [];
  try {
    const res = await invoke<AssignmentLinkDto[]>("assign_list_links");
    return Array.isArray(res) ? res : [];
  } catch {
    return [];
  }
}

export async function assignCreateLink(
  atomId: string,
  multipletId: string,
  hSlot?: string | null,
): Promise<readonly AssignmentLinkDto[]> {
  if (isTauriRuntime()) {
    return invoke<AssignmentLinkDto[]>("assign_create_link", {
      atomId,
      multipletId,
      hSlot: hSlot ?? null,
    });
  }
  throw new Error(`Assign links ${DESKTOP_ONLY}`);
}

export async function assignDeleteLink(id: string): Promise<readonly AssignmentLinkDto[]> {
  if (isTauriRuntime()) {
    return invoke<AssignmentLinkDto[]>("assign_delete_link", { id });
  }
  throw new Error(`Assign links ${DESKTOP_ONLY}`);
}

export async function aiChatStream(
  requestId: string,
  messages: readonly AiStreamMessage[],
): Promise<AiChatResponseDto> {
  if (isTauriRuntime()) {
    return invoke<AiChatResponseDto>("ai_chat_stream", { requestId, messages });
  }
  throw new Error(`The AI assistant ${DESKTOP_ONLY}`);
}

export async function aiChatCancel(requestId: string): Promise<boolean> {
  if (!isTauriRuntime()) return false;
  try {
    return await invoke<boolean>("ai_chat_cancel", { requestId });
  } catch {
    return false;
  }
}

export async function aiListModels(): Promise<readonly AiModelInfoDto[]> {
  if (!isTauriRuntime()) return [];
  try {
    const res = await invoke<AiModelInfoDto[]>("ai_list_models");
    return Array.isArray(res) ? res : [];
  } catch {
    return [];
  }
}

export async function aiTestConnection(): Promise<AiConnectionTestDto> {
  if (isTauriRuntime()) {
    return invoke<AiConnectionTestDto>("ai_test_connection");
  }
  throw new Error(`AI connection test ${DESKTOP_ONLY}`);
}

export async function aiUpdateSelection(selectionIds: readonly string[]): Promise<void> {
  if (!isTauriRuntime()) return;
  try {
    await invoke<void>("ai_update_selection", { selectionIds });
  } catch {
    // Non-fatal
  }
}
