/**
 * Clean-room collision-free shortcut dispatcher mirroring `keymaps/organic_hover.toml`,
 * the `classic_organic` preset, and `keymaps/spectroscopy.toml`.
 */

export type KeymapProfileId = "organic_hover" | "classic_organic" | "spectroscopy";

export interface KeymapProfileMeta {
  readonly id: KeymapProfileId;
  readonly label: string;
  readonly description: string;
}

export const KEYMAP_PROFILES: readonly KeymapProfileMeta[] = [
  {
    id: "organic_hover",
    label: "Organic Hover (Default)",
    description: "Collision-free single-key hover drawing with TMS on t and full ring/stereo shortcuts.",
  },
  {
    id: "classic_organic",
    label: "Classic Organic",
    description: "Familiar organic synthesis bindings: t → t-Bu, 0 → Chair, ⇧F → Chair Flip, ⌘E → Expand/Contract, ' → Atom #, / → Properties.",
  },
  {
    id: "spectroscopy",
    label: "Spectroscopy Focus",
    description: "Prioritizes 1D/2D NMR phase, baseline, integration, peak picking, and Alt+drag zoom insets.",
  },
];

export type KeymapScope =
  | "Global"
  | "DrawHoverAtom"
  | "DrawHoverBond"
  | "DrawOpenSpace"
  | "Spectra";

export interface KeyBinding {
  readonly scope: KeymapScope;
  readonly chord: string;
  readonly action: string;
  readonly description: string;
  readonly keywords?: string;
}

export interface KeyDispatchContext {
  readonly mode: "draw" | "spectra" | "assign" | "lookup" | "ai";
  readonly hoveredKind: "atom" | "bond" | "superatom" | "none";
  readonly hoverKeysEnabled?: boolean;
  readonly profile?: KeymapProfileId;
}

const HOVER_KEYS_STORAGE_KEY = "bondsmith.hoverKeysInDrawTools";
const KEYMAP_PROFILE_STORAGE_KEY = "bondsmith.keymapProfile";

function isKeymapProfileId(value: string | null): value is KeymapProfileId {
  return value === "organic_hover" || value === "classic_organic" || value === "spectroscopy";
}

export function readKeymapProfile(): KeymapProfileId {
  try {
    const raw = window.localStorage.getItem(KEYMAP_PROFILE_STORAGE_KEY);
    if (isKeymapProfileId(raw)) return raw;
  } catch {
    // Ignore storage errors
  }
  return "organic_hover";
}

export function saveKeymapProfile(profile: KeymapProfileId): void {
  try {
    window.localStorage.setItem(KEYMAP_PROFILE_STORAGE_KEY, profile);
  } catch {
    // Non-fatal
  }
}

export function readHoverKeysPreference(): boolean {
  try {
    const raw = window.localStorage.getItem(HOVER_KEYS_STORAGE_KEY);
    if (raw === "false") return false;
  } catch {
    // Ignore storage errors
  }
  return true;
}

export function saveHoverKeysPreference(enabled: boolean): void {
  try {
    window.localStorage.setItem(HOVER_KEYS_STORAGE_KEY, enabled ? "true" : "false");
  } catch {
    // Non-fatal
  }
}

/** Formats canonical chord strings (`Shift+Mod+I`, `Alt+Mod+0`) into crisp macOS/native symbols. */
export function formatChord(chord: string): string {
  if (!chord || chord === "Menu") return chord;
  const isMac = typeof navigator !== "undefined" && navigator.platform.toUpperCase().includes("MAC");
  const parts = chord.split("+");
  const out: string[] = [];
  for (const part of parts) {
    if (part === "Shift") out.push(isMac ? "⇧" : "Shift+");
    else if (part === "Alt") out.push(isMac ? "⌥" : "Alt+");
    else if (part === "Mod") out.push(isMac ? "⌘" : "Ctrl+");
    else if (part === "Backspace") out.push("⌫");
    else if (part === "Delete") out.push("⌦");
    else if (part === "Enter") out.push("↩");
    else if (part === "Escape") out.push("Esc");
    else if (part === "Space") out.push("Space");
    else if (part === "-") out.push("−");
    else if (part.length === 1) out.push(part.toUpperCase());
    else out.push(part);
  }
  return out.join("");
}

const GLOBAL_BINDINGS: Record<string, KeyBinding> = {
  "Mod+1": { scope: "Global", chord: "Mod+1", action: "mode.draw", description: "Switch Mode: Draw" },
  "Mod+2": { scope: "Global", chord: "Mod+2", action: "mode.spectra", description: "Switch Mode: Spectra" },
  "Mod+3": { scope: "Global", chord: "Mod+3", action: "mode.assign_si", description: "Switch Mode: Assign" },
  "Mod+4": { scope: "Global", chord: "Mod+4", action: "mode.lookup", description: "Switch Mode: Open Lookup" },
  "Mod+5": { scope: "Global", chord: "Mod+5", action: "mode.ai", description: "Switch Mode: AI Copilot" },
  "Mod+K": { scope: "Global", chord: "Mod+K", action: "ui.command_palette", description: "Open Command Palette" },
  "Shift+Mod+H": { scope: "Global", chord: "Shift+Mod+H", action: "ui.toggle_home", description: "Toggle Home / Task Launcher", keywords: "home launcher start welcome" },
  "Shift+Mod+I": { scope: "Global", chord: "Shift+Mod+I", action: "ui.toggle_ai", description: "AI Assistant & MCP Hub" },
  "Shift+Mod+P": { scope: "Global", chord: "Shift+Mod+P", action: "view.print_preview_lock", description: "Toggle Publication Print Preview Lock" },
  "Mod+\\": { scope: "Global", chord: "Mod+\\", action: "ui.toggle_inspector", description: "Toggle Inspector Panel" },
  "Shift+Mod+B": { scope: "Global", chord: "Shift+Mod+B", action: "ui.toggle_study_tree", description: "Toggle Study Tree Panel" },
  "Mod+C": { scope: "Global", chord: "Mod+C", action: "clipboard.copy_vector", description: "Vector Copy (Universal Mac PDF 1.4)" },
  "Shift+Alt+Mod+C": { scope: "Global", chord: "Shift+Alt+Mod+C", action: "clipboard.copy_ms_office_svg_first", description: "MS Office Cross-Platform SVG-First Copy" },
  "Alt+Mod+C": { scope: "Global", chord: "Alt+Mod+C", action: "clipboard.copy_smiles", description: "Copy Canonical SMILES" },
  "Shift+Mod+C": { scope: "Global", chord: "Shift+Mod+C", action: "clipboard.copy_context_text", description: "Copy InChIKey (text)" },
  "Shift+Mod+D": { scope: "Global", chord: "Shift+Mod+D", action: "view.toggle_theme", description: "Toggle Dark / Light Appearance" },
  "Mod+Z": { scope: "Global", chord: "Mod+Z", action: "history.undo", description: "Atomic Undo" },
  "Mod+N": { scope: "Global", chord: "Mod+N", action: "study.new_compound", description: "New Compound" },
  "Mod+S": { scope: "Global", chord: "Mod+S", action: "study.save", description: "Save Study" },
  "Shift+Mod+S": { scope: "Global", chord: "Shift+Mod+S", action: "study.save_as", description: "Save Study As…" },
  "Alt+Mod+S": { scope: "Global", chord: "Alt+Mod+S", action: "study.save_compound", description: "Save Active Compound…", keywords: "save single compound chemz" },
  "Mod+O": { scope: "Global", chord: "Mod+O", action: "study.open", description: "Open Study…" },
  "Shift+Mod+E": { scope: "Global", chord: "Shift+Mod+E", action: "ui.export_options", description: "Export Options (SVG / PDF / PNG)…" },
  "Shift+Mod+Z": { scope: "Global", chord: "Shift+Mod+Z", action: "history.redo", description: "Atomic Redo" },
  "Mod+V": { scope: "Global", chord: "Mod+V", action: "clipboard.smart_paste", description: "Smart Paste (SMILES / MOL / Canvas)" },
  "Mod+=": { scope: "Global", chord: "Mod+=", action: "view.zoom_in", description: "Zoom In" },
  "Mod++": { scope: "Global", chord: "Mod+=", action: "view.zoom_in", description: "Zoom In" },
  "Mod+-": { scope: "Global", chord: "Mod+-", action: "view.zoom_out", description: "Zoom Out" },
  "Mod+0": { scope: "Global", chord: "Mod+0", action: "view.zoom_fit", description: "Zoom to Fit All" },
  "Alt+Mod+0": { scope: "Global", chord: "Alt+Mod+0", action: "view.zoom_100", description: "Zoom to 100% Actual Size" },
  "?": { scope: "Global", chord: "?", action: "ui.guide_book", description: "Open BondSmith Guide Book", keywords: "help docs manual shortcuts" },
};

const DRAW_HOVER_ATOM_BINDINGS: Record<string, KeyBinding> = {
  c: { scope: "DrawHoverAtom", chord: "c", action: "atom.set_element.C", description: "Set atom to Carbon (C)", keywords: "carbon element" },
  n: { scope: "DrawHoverAtom", chord: "n", action: "atom.set_element.N", description: "Set atom to Nitrogen (N)", keywords: "nitrogen amine element" },
  o: { scope: "DrawHoverAtom", chord: "o", action: "atom.set_element.O", description: "Set atom to Oxygen (O)", keywords: "oxygen hydroxyl element" },
  s: { scope: "DrawHoverAtom", chord: "s", action: "atom.set_element.S", description: "Set atom to Sulfur (S)", keywords: "sulfur thiol element" },
  p: { scope: "DrawHoverAtom", chord: "p", action: "atom.set_element.P", description: "Set atom to Phosphorus (P)", keywords: "phosphorus element" },
  f: { scope: "DrawHoverAtom", chord: "f", action: "atom.set_element.F", description: "Set atom to Fluorine (F)", keywords: "fluorine halogen element" },
  l: { scope: "DrawHoverAtom", chord: "l", action: "atom.set_element.Cl", description: "Set atom to Chlorine (Cl)", keywords: "chlorine halogen element" },
  b: { scope: "DrawHoverAtom", chord: "b", action: "atom.set_element.Br", description: "Set atom to Bromine (Br)", keywords: "bromine halogen element" },
  i: { scope: "DrawHoverAtom", chord: "i", action: "atom.set_element.I", description: "Set atom to Iodine (I)", keywords: "iodine halogen element" },
  h: { scope: "DrawHoverAtom", chord: "h", action: "atom.set_element.H", description: "Set atom to Hydrogen (H)", keywords: "hydrogen element" },
  d: { scope: "DrawHoverAtom", chord: "d", action: "atom.set_element.D", description: "Set atom to Deuterium (D)", keywords: "deuterium isotope" },
  k: { scope: "DrawHoverAtom", chord: "k", action: "atom.set_element.K", description: "Set atom to Potassium (K)", keywords: "potassium metal" },
  m: { scope: "DrawHoverAtom", chord: "m", action: "atom.set_superatom.Me", description: "Apply superatom Me (Methyl)", keywords: "methyl group" },
  e: { scope: "DrawHoverAtom", chord: "e", action: "atom.set_superatom.Et", description: "Apply superatom Et (Ethyl)", keywords: "ethyl group" },
  a: { scope: "DrawHoverAtom", chord: "a", action: "atom.set_superatom.Ph", description: "Apply superatom Ph (Phenyl)", keywords: "phenyl aryl group" },
  t: { scope: "DrawHoverAtom", chord: "t", action: "atom.set_superatom.TMS", description: "Apply superatom TMS", keywords: "trimethylsilyl protecting group" },
  y: { scope: "DrawHoverAtom", chord: "y", action: "atom.set_superatom.Boc", description: "Apply superatom Boc", keywords: "protecting group carbamate" },
  "1": { scope: "DrawHoverAtom", chord: "1", action: "atom.set_superatom.n-Bu", description: "Apply superatom n-Bu", keywords: "butyl group" },
  "2": { scope: "DrawHoverAtom", chord: "2", action: "atom.set_superatom.Ac", description: "Apply superatom Ac (Acetyl)", keywords: "acetyl group" },
  "7": { scope: "DrawHoverAtom", chord: "7", action: "atom.set_superatom.CH2OH", description: "Apply superatom CH2OH", keywords: "hydroxymethyl" },
  "8": { scope: "DrawHoverAtom", chord: "8", action: "atom.set_superatom.NH2", description: "Apply superatom NH2", keywords: "amine amino" },
  "9": { scope: "DrawHoverAtom", chord: "9", action: "atom.set_superatom.COOH", description: "Apply superatom COOH", keywords: "carboxylic acid" },
  "3": { scope: "DrawHoverAtom", chord: "3", action: "atom.sprout_ring.3", description: "Sprout 3-ring (cyclopropane)", keywords: "cyclopropane ring" },
  "4": { scope: "DrawHoverAtom", chord: "4", action: "atom.sprout_ring.4", description: "Sprout 4-ring (cyclobutane)", keywords: "cyclobutane ring" },
  "5": { scope: "DrawHoverAtom", chord: "5", action: "atom.sprout_ring.5", description: "Sprout 5-ring (cyclopentane)", keywords: "cyclopentane ring" },
  "6": { scope: "DrawHoverAtom", chord: "6", action: "atom.sprout_ring.6", description: "Sprout 6-ring (cyclohexane)", keywords: "cyclohexane ring" },
  "0": { scope: "DrawHoverAtom", chord: "0", action: "atom.sprout_chair", description: "Sprout Cyclohexane Chair", keywords: "chair cyclohexane conformer ring" },
  r: { scope: "DrawHoverAtom", chord: "r", action: "atom.set_generic.R", description: "Set generic substituent R", keywords: "markush generic" },
  x: { scope: "DrawHoverAtom", chord: "x", action: "atom.set_generic.X", description: "Set generic halide X", keywords: "markush generic" },
  q: { scope: "DrawHoverAtom", chord: "q", action: "atom.set_generic.Q", description: "Set generic heteroatom Q", keywords: "markush generic" },
  "+": { scope: "DrawHoverAtom", chord: "+", action: "atom.charge_increment", description: "Formal charge +1", keywords: "cation positive" },
  "-": { scope: "DrawHoverAtom", chord: "-", action: "atom.charge_decrement", description: "Formal charge −1", keywords: "anion negative" },
  "'": { scope: "DrawHoverAtom", chord: "'", action: "view.toggle_atom_numbers", description: "Toggle Atom Numbers (#)", keywords: "atom number index" },
  "/": { scope: "DrawHoverAtom", chord: "/", action: "atom.properties_popover", description: "Atom Properties Popover", keywords: "charge isotope radical properties" },
  Enter: { scope: "DrawHoverAtom", chord: "Enter", action: "atom.inline_label_edit", description: "Inline label editor", keywords: "rename custom label" },
  Backspace: { scope: "DrawHoverAtom", chord: "Backspace", action: "atom.delete", description: "Delete hovered atom" },
  Delete: { scope: "DrawHoverAtom", chord: "Delete", action: "atom.delete", description: "Delete hovered atom" },
};

const CLASSIC_ORGANIC_HOVER_ATOM_BINDINGS: Record<string, KeyBinding> = {
  ...DRAW_HOVER_ATOM_BINDINGS,
  t: { scope: "DrawHoverAtom", chord: "t", action: "atom.set_superatom.t-Bu", description: "Apply superatom t-Bu (tert-butyl)", keywords: "tert-butyl tbu group classic organic" },
  "Shift+T": { scope: "DrawHoverAtom", chord: "Shift+T", action: "atom.set_superatom.TMS", description: "Apply superatom TMS", keywords: "trimethylsilyl protecting group" },
};

const DRAW_HOVER_BOND_BINDINGS: Record<string, KeyBinding> = {
  "1": { scope: "DrawHoverBond", chord: "1", action: "bond.set_order.single", description: "Single bond" },
  "2": { scope: "DrawHoverBond", chord: "2", action: "bond.set_order.double", description: "Double bond" },
  "3": { scope: "DrawHoverBond", chord: "3", action: "bond.set_order.triple", description: "Triple bond" },
  "Shift+4": { scope: "DrawHoverBond", chord: "Shift+4", action: "bond.set_order.quadruple", description: "Quadruple bond" },
  w: { scope: "DrawHoverBond", chord: "w", action: "bond.set_style.solid_wedge", description: "Solid wedge (repeat flips)", keywords: "stereo wedge up" },
  h: { scope: "DrawHoverBond", chord: "h", action: "bond.set_style.hashed_wedge", description: "Hashed wedge (repeat flips)", keywords: "stereo hash dash down" },
  b: { scope: "DrawHoverBond", chord: "b", action: "bond.set_style.bold", description: "Bold bond" },
  d: { scope: "DrawHoverBond", chord: "d", action: "bond.set_style.dashed", description: "Dashed bond" },
  y: { scope: "DrawHoverBond", chord: "y", action: "bond.set_style.wavy", description: "Wavy stereobond", keywords: "racemic wavy" },
  f: { scope: "DrawHoverBond", chord: "f", action: "bond.set_style.front_undercut", description: "Front crossing undercut" },
  l: { scope: "DrawHoverBond", chord: "l", action: "bond.double_offset.left", description: "Double-bond offset: Left" },
  c: { scope: "DrawHoverBond", chord: "c", action: "bond.double_offset.centered", description: "Double-bond offset: Centered" },
  r: { scope: "DrawHoverBond", chord: "r", action: "bond.double_offset.right", description: "Double-bond offset: Right" },
  a: { scope: "DrawHoverBond", chord: "a", action: "bond.fuse_ring.benzene", description: "Fuse benzene ring", keywords: "benzene phenyl aromatic" },
  z: { scope: "DrawHoverBond", chord: "z", action: "bond.fuse_ring.cyclopentadiene", description: "Fuse cyclopentadiene ring" },
  "Shift+3": { scope: "DrawHoverBond", chord: "Shift+3", action: "bond.fuse_ring.3", description: "Fuse 3-ring" },
  "4": { scope: "DrawHoverBond", chord: "4", action: "bond.fuse_ring.4", description: "Fuse 4-ring" },
  "5": { scope: "DrawHoverBond", chord: "5", action: "bond.fuse_ring.5", description: "Fuse 5-ring" },
  "6": { scope: "DrawHoverBond", chord: "6", action: "bond.fuse_ring.6", description: "Fuse 6-ring" },
  "7": { scope: "DrawHoverBond", chord: "7", action: "bond.fuse_ring.7", description: "Fuse 7-ring" },
  "8": { scope: "DrawHoverBond", chord: "8", action: "bond.fuse_ring.8", description: "Fuse 8-ring" },
  Backspace: { scope: "DrawHoverBond", chord: "Backspace", action: "bond.delete", description: "Delete hovered bond" },
  Delete: { scope: "DrawHoverBond", chord: "Delete", action: "bond.delete", description: "Delete hovered bond" },
};

const DRAW_OPEN_SPACE_BINDINGS: Record<string, KeyBinding> = {
  Space: { scope: "DrawOpenSpace", chord: "Space", action: "draw.select_molecule_or_marquee", description: "Select Molecule / Hold+Drag Pan" },
  "Shift+Space": { scope: "DrawOpenSpace", chord: "Shift+Space", action: "draw.toggle_lasso", description: "Toggle Lasso Tool" },
  "Shift+1": { scope: "DrawOpenSpace", chord: "Shift+1", action: "view.zoom_selection", description: "Zoom to Fit Selection" },
  x: { scope: "DrawOpenSpace", chord: "x", action: "tool.bond", description: "Bond Tool" },
  "Shift+X": { scope: "DrawOpenSpace", chord: "Shift+X", action: "tool.chain", description: "Acyclic Chain Tool" },
  t: { scope: "DrawOpenSpace", chord: "t", action: "tool.text", description: "Text Tool" },
  w: { scope: "DrawOpenSpace", chord: "w", action: "tool.solid_wedge", description: "Solid Wedge Bond Tool" },
  "Shift+W": { scope: "DrawOpenSpace", chord: "Shift+W", action: "tool.hashed_wedge", description: "Hashed Wedge Bond Tool" },
  j: { scope: "DrawOpenSpace", chord: "j", action: "tool.benzene", description: "Benzene Ring Tool", keywords: "benzene aromatic ring" },
  "Shift+J": { scope: "DrawOpenSpace", chord: "Shift+J", action: "tool.cyclohexane", description: "Cyclohexane Ring Tool" },
  g: { scope: "DrawOpenSpace", chord: "g", action: "tool.eraser", description: "Eraser Tool" },
  e: { scope: "DrawOpenSpace", chord: "e", action: "tool.reaction_arrows", description: "Reaction Arrow Tool", keywords: "fishhook resonance equilibrium" },
  "Shift+E": { scope: "DrawOpenSpace", chord: "Shift+E", action: "tool.symbols", description: "Chemistry Stamp Tool ([PC], hν, •, +, −, Δ)" },
  "Shift+T": { scope: "DrawOpenSpace", chord: "Shift+T", action: "tool.brackets", description: "Frame Tool (callout box, header bar, arc bracket)" },
  "Mod+D": { scope: "DrawOpenSpace", chord: "Mod+D", action: "draw.duplicate", description: "Duplicate Selection (fresh ids)" },
  "Shift+Mod+K": { scope: "DrawOpenSpace", chord: "Shift+Mod+K", action: "structure.cleanup_2d", description: "Clean Up 2D (CoordGen)" },
  "Mod+A": { scope: "DrawOpenSpace", chord: "Mod+A", action: "draw.select_all", description: "Select All" },
  Escape: { scope: "DrawOpenSpace", chord: "Escape", action: "draw.escape", description: "Clear Selection / Select Tool" },
  "Alt+Mod+Backspace": { scope: "DrawOpenSpace", chord: "Alt+Mod+Backspace", action: "structure.clear", description: "New Blank Canvas" },
  "Alt+Shift+Mod+H": { scope: "DrawOpenSpace", chord: "Alt+Shift+Mod+H", action: "structure.flip_horizontal", description: "Flip Horizontal" },
  "Shift+Mod+V": { scope: "DrawOpenSpace", chord: "Shift+Mod+V", action: "structure.flip_vertical", description: "Flip Vertical" },
  "0": { scope: "DrawOpenSpace", chord: "0", action: "structure.insert_chair", description: "Insert Cyclohexane Chair", keywords: "chair cyclohexane conformer" },
  "Shift+F": { scope: "DrawOpenSpace", chord: "Shift+F", action: "structure.flip_chair_2d", description: "2D Cyclohexane Chair Flip", keywords: "chair flip ring invert conformer" },
  "Mod+E": { scope: "DrawOpenSpace", chord: "Mod+E", action: "superatom.toggle_expand", description: "Expand / Contract Superatom", keywords: "expand contract abbreviation sgroup" },
  "Shift+Mod+A": { scope: "DrawOpenSpace", chord: "Shift+Mod+A", action: "superatom.auto_abbreviate", description: "SMARTS Auto-Abbreviate Groups", keywords: "abbreviate smarts protecting group superatom" },
  "'": { scope: "DrawOpenSpace", chord: "'", action: "view.toggle_atom_numbers", description: "Toggle Atom Numbers (#)", keywords: "atom numbering index" },
  "/": { scope: "DrawOpenSpace", chord: "/", action: "atom.properties_popover", description: "Atom Properties Popover", keywords: "charge isotope radical properties" },
};

const SPECTRA_BINDINGS: Record<string, KeyBinding> = {
  z: { scope: "Spectra", chord: "z", action: "spectra.box_zoom", description: "Box Zoom" },
  "Shift+Z": { scope: "Spectra", chord: "Shift+Z", action: "spectra.zoom_out", description: "Zoom Out" },
  f: { scope: "Spectra", chord: "f", action: "spectra.full_spectrum", description: "Full Spectrum" },
  "Shift+F": { scope: "Spectra", chord: "Shift+F", action: "spectra.publication_range", description: "Range for a Paper", keywords: "publication range zoom ppm figure" },
  h: { scope: "Spectra", chord: "h", action: "spectra.fit_height", description: "Fit Vertical Height" },
  "+": { scope: "Spectra", chord: "+", action: "spectra.scale_up", description: "Increase Vertical Intensity Scale" },
  "=": { scope: "Spectra", chord: "+", action: "spectra.scale_up", description: "Increase Vertical Intensity Scale" },
  "-": { scope: "Spectra", chord: "-", action: "spectra.scale_down", description: "Decrease Vertical Intensity Scale" },
  c: { scope: "Spectra", chord: "c", action: "spectra.toggle_crosshair", description: "Toggle Crosshair" },
  Escape: { scope: "Spectra", chord: "Escape", action: "spectra.pointer", description: "Pointer Tool" },
  p: { scope: "Spectra", chord: "p", action: "spectra.phase_hud", description: "Phase HUD (drag PH0, right/Alt-drag PH1)" },
  "Shift+P": { scope: "Spectra", chord: "Shift+P", action: "spectra.auto_phase", description: "Auto-Phase" },
  b: { scope: "Spectra", chord: "b", action: "spectra.baseline_hud", description: "Baseline HUD (arPLS)" },
  l: { scope: "Spectra", chord: "l", action: "spectra.solvent_lock_ref", description: "Solvent Lock-Ref (Fulmer 2010)" },
  r: { scope: "Spectra", chord: "r", action: "spectra.manual_ref", description: "Manual Shift Reference (click peak)" },
  m: { scope: "Spectra", chord: "m", action: "spectra.analyze_multiplets", description: "Auto-Pick Peaks & Multiplets" },
  i: { scope: "Spectra", chord: "i", action: "spectra.integrate_mode", description: "Integrate Region Drag Mode" },
  d: { scope: "Spectra", chord: "d", action: "spectra.description", description: "Show Multiplicity, J and H over the Signals", keywords: "description multiplicity coupling label" },
  k: { scope: "Spectra", chord: "k", action: "spectra.manual_peak", description: "Manual Peak Picking (sticky)", keywords: "manual peak pick click add delete" },
  "Shift+M": { scope: "Spectra", chord: "Shift+M", action: "spectra.toggle_2d_markers", description: "Toggle 2D Cross-Peak Markers", keywords: "2d cross peak markers hide show" },
  "Shift+E": { scope: "Spectra", chord: "Shift+E", action: "spectra.preview_experimental", description: "Preview & Copy Experimental Text", keywords: "experimental text copy journal multiplet report" },
};

export function isEditableElement(target: EventTarget | null): boolean {
  if (!(target instanceof HTMLElement)) return false;
  const tag = target.tagName;
  return (
    tag === "INPUT" ||
    tag === "TEXTAREA" ||
    tag === "SELECT" ||
    target.isContentEditable
  );
}

/** Normalizes a DOM KeyboardEvent to canonical chord notation matching `keymaps/*.toml`. */
export function normalizeChord(e: KeyboardEvent): string {
  const isMac =
    typeof navigator !== "undefined" && navigator.platform.toUpperCase().includes("MAC");
  const mod = isMac ? e.metaKey : e.ctrlKey;

  let key = e.key;
  const keyCodeMatch = /^Key([A-Z])$/.exec(e.code);
  const digitCodeMatch = /^Digit([0-9])$/.exec(e.code);
  if (e.code === "Space" || key === " ") {
    key = "Space";
  } else if (e.code === "Equal" && mod) {
    key = "=";
  } else if (e.code === "Minus" && mod) {
    key = "-";
  } else if (e.code === "Backslash" && mod) {
    key = "\\";
  } else if (digitCodeMatch) {
    // Normalize physical digits independent of keyboard layout (Cyrillic/Greek/Hebrew/Korean/AZERTY).
    key = digitCodeMatch[1]!;
  } else if (keyCodeMatch) {
    // Normalize physical letters independent of keyboard layout and macOS Option rewrites.
    const letter = keyCodeMatch[1]!;
    key = mod || e.altKey || e.shiftKey ? letter.toUpperCase() : letter.toLowerCase();
  } else if (key.length === 1 && /^[a-zA-Z]$/.test(key)) {
    key = mod || e.altKey || e.shiftKey ? key.toUpperCase() : key.toLowerCase();
  }

  // Handle '?', '+', '=', '-', '\'', '/' directly without prefixing Shift on unmodded keys
  if (
    !mod &&
    !e.altKey &&
    (key === "+" || key === "-" || key === "=" || key === "?" || key === "'" || key === "/")
  ) {
    return key;
  }

  const parts: string[] = [];
  if (e.shiftKey && !(mod && (key === "=" || key === "-"))) parts.push("Shift");
  if (e.altKey) parts.push("Alt");
  if (mod) parts.push("Mod");
  parts.push(key);
  return parts.join("+");
}

function hoverAtomTableFor(profile: KeymapProfileId): Record<string, KeyBinding> {
  return profile === "classic_organic"
    ? CLASSIC_ORGANIC_HOVER_ATOM_BINDINGS
    : DRAW_HOVER_ATOM_BINDINGS;
}

/** Returns the full ordered list of bindings active for the selected keymap profile. */
export function getKeymapBindings(profile: KeymapProfileId = readKeymapProfile()): readonly KeyBinding[] {
  const hoverAtoms = hoverAtomTableFor(profile);
  const spectraExtra: KeyBinding[] =
    profile === "spectroscopy"
      ? [
          {
            scope: "Spectra",
            chord: "Alt+Drag",
            action: "spectra.add_zoom_inset",
            description: "Create WYSIWYG Zoom Inset Box",
            keywords: "inset zoom callout expansion",
          },
        ]
      : [];
  const ordered =
    profile === "spectroscopy"
      ? [
          ...Object.values(GLOBAL_BINDINGS),
          ...Object.values(SPECTRA_BINDINGS),
          ...spectraExtra,
          ...Object.values(DRAW_OPEN_SPACE_BINDINGS),
          ...Object.values(hoverAtoms),
          ...Object.values(DRAW_HOVER_BOND_BINDINGS),
        ]
      : [
          ...Object.values(GLOBAL_BINDINGS),
          ...Object.values(DRAW_OPEN_SPACE_BINDINGS),
          ...Object.values(hoverAtoms),
          ...Object.values(DRAW_HOVER_BOND_BINDINGS),
          ...Object.values(SPECTRA_BINDINGS),
        ];
  return dedupedBindings(ordered);
}

export function dispatchKeyEvent(
  e: KeyboardEvent,
  ctx: KeyDispatchContext,
): KeyBinding | null {
  const chord = normalizeChord(e);
  const inInput = isEditableElement(e.target);
  const profile = ctx.profile ?? readKeymapProfile();

  // Global chords with Mod always work except native text editing copy/paste/undo inside inputs
  const globalMatch = GLOBAL_BINDINGS[chord];
  if (globalMatch) {
    if (chord === "?" && inInput) return null;
    if (
      inInput &&
      (chord === "Mod+C" || chord === "Mod+V" || chord === "Mod+Z" || chord === "Shift+Mod+Z")
    ) {
      return null;
    }
    if (chord === "Mod+C") {
      if (ctx.mode === "lookup" || ctx.mode === "ai") return null;
      if (typeof window !== "undefined" && (window.getSelection()?.toString().length ?? 0) > 0) {
        return null;
      }
    }
    return globalMatch;
  }

  if (inInput) return null;

  if (ctx.mode === "spectra") {
    return SPECTRA_BINDINGS[chord] ?? null;
  }

  if (ctx.mode === "assign") {
    if (chord === "f") return SPECTRA_BINDINGS.f ?? null;
    return null;
  }

  if (ctx.mode === "draw") {
    const allowHover = ctx.hoverKeysEnabled !== false;
    const hoverAtomTable = hoverAtomTableFor(profile);
    if (allowHover && (ctx.hoveredKind === "atom" || ctx.hoveredKind === "superatom")) {
      const atomHit = hoverAtomTable[chord];
      if (atomHit) return atomHit;
    } else if (allowHover && ctx.hoveredKind === "bond") {
      const bondHit = DRAW_HOVER_BOND_BINDINGS[chord];
      if (bondHit) return bondHit;
    }
    return DRAW_OPEN_SPACE_BINDINGS[chord] ?? null;
  }

  return null;
}

const dedupedBindings = (list: readonly KeyBinding[]): KeyBinding[] => {
  const seen = new Set<string>();
  const out: KeyBinding[] = [];
  for (const b of list) {
    if (b.action === "ui.command_palette") continue;
    const key = `${b.scope}:${b.action}`;
    if (seen.has(key)) continue;
    seen.add(key);
    out.push(b);
  }
  return out;
};

export const ALL_PALETTE_BINDINGS: readonly KeyBinding[] = dedupedBindings([
  ...Object.values(GLOBAL_BINDINGS),
  { scope: "DrawOpenSpace", chord: "Menu", action: "view.toggle_warnings", description: "Toggle Structure Check Overlay", keywords: "lint warning valence stereo halos check" },
  { scope: "Global", chord: "Menu", action: "ai.review_structure", description: "Ask My AI to Review Structure", keywords: "lint warning valence stereo check ai review" },
  { scope: "Global", chord: "Menu", action: "ui.check_updates", description: "Check for Updates…" },
  { scope: "Global", chord: "Menu", action: "export.open_figsmith", description: "Open in FigSmith…" },
  ...Object.values(DRAW_OPEN_SPACE_BINDINGS),
  ...Object.values(SPECTRA_BINDINGS),
  ...Object.values(DRAW_HOVER_ATOM_BINDINGS),
  ...Object.values(DRAW_HOVER_BOND_BINDINGS),
]);
