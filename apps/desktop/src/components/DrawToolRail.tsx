import React from "react";
import type { DrawToolId } from "../canvas/DrawCanvas";
import type { ArrowKind, BondPreset, RingKind, ShapeTool, StampKind } from "../ipc/client";
import {
  ArrowIcon,
  BondIcon,
  BracketsIcon,
  ChainIcon,
  CleanupIcon,
  CyclohexaneIcon,
  EraserIcon,
  HashedWedgeIcon,
  LassoIcon,
  RingsIcon,
  SelectIcon,
  SolidWedgeIcon,
  StampIcon,
  TextAtomIcon,
} from "./Icons";

export type ExtendedBondStyle = "wavy" | "dative" | "front_undercut";
export type ExtendedChemistryTool = ExtendedBondStyle | "polymer_bracket";

export interface ToolSelection {
  readonly tool: DrawToolId;
  readonly bondPreset?: BondPreset;
  readonly ringKind?: RingKind;
  readonly arrowKind?: ArrowKind;
  readonly shapeTool?: ShapeTool;
  readonly stampKind?: StampKind;
  readonly extendedTool?: ExtendedChemistryTool;
}

export interface DrawToolRailProps {
  readonly activeTool: DrawToolId;
  readonly bondPreset: BondPreset;
  readonly ringKind: RingKind;
  readonly onSelectTool: (sel: ToolSelection) => void;
  readonly onRunCleanup: () => void;
  /** Optional active extended chemistry tool (`wavy`, `dative`, `front_undercut`, `polymer_bracket`). */
  readonly activeExtendedTool?: ExtendedChemistryTool | null;
  /** Optional unified selector for extended bond & polymer tools. */
  readonly onSelectExtendedTool?: (tool: ExtendedChemistryTool) => void;
  /** Optional individual handlers for extended chemistry tools. */
  readonly onSelectWavyBond?: () => void;
  readonly onSelectDativeBond?: () => void;
  readonly onSelectFrontUndercut?: () => void;
  readonly onSelectPolymerBracket?: () => void;
  /** Optional modal & checker actions. */
  readonly onOpenTlcModal?: () => void;
  readonly onOpenHelmModal?: () => void;
  readonly onCheckMechanism?: () => void;
  readonly mechanismCheckActive?: boolean;
  /** Optional canvas overlay toggles (`CIP (R/S)` and `Atom #`). */
  readonly showCipLabels?: boolean;
  readonly onToggleCipLabels?: () => void;
  readonly showAtomNumbers?: boolean;
  readonly onToggleAtomNumbers?: () => void;
  /** When true, mutating drawing tools and builders are sensibly disabled while selection and overlays stay active. */
  readonly readOnly?: boolean;
}

const SATURATED: readonly RingKind[] = ["cyclohexane", "cyclopentane", "cyclobutane", "cyclopropane"];

const EXTENDED_BOND_TOOLS: readonly ExtendedBondStyle[] = ["wavy", "dative", "front_undercut"];

const railIconProps = {
  width: 17,
  height: 17,
  viewBox: "0 0 20 20",
  fill: "none",
  stroke: "currentColor",
  strokeWidth: 1.5,
  strokeLinecap: "round" as const,
  strokeLinejoin: "round" as const,
  "aria-hidden": true,
};

const WavyBondIcon: React.FC = () => (
  <svg {...railIconProps}>
    <path d="M3.6 15.6C4.4 13.6 6.2 14.4 7 12.4C7.8 10.4 9.6 11.2 10.4 9.2C11.2 7.2 13 8 13.8 6C14.6 4 16 4.6 16.6 3.6" />
  </svg>
);

const DativeBondIcon: React.FC = () => (
  <svg {...railIconProps}>
    <line x1="4" y1="15.8" x2="15.4" y2="4.4" />
    <polyline points="10.2,4.4 15.6,4.4 15.6,9.8" />
    <circle cx="4" cy="15.8" r="1.2" fill="currentColor" stroke="none" />
  </svg>
);

const FrontUndercutIcon: React.FC = () => (
  <svg {...railIconProps}>
    <line x1="4.2" y1="4.2" x2="8.1" y2="8.1" />
    <line x1="11.9" y1="11.9" x2="15.8" y2="15.8" />
    <line x1="4.2" y1="15.8" x2="15.8" y2="4.2" strokeWidth={1.8} />
  </svg>
);

const PolymerBracketIcon: React.FC = () => (
  <svg {...railIconProps}>
    <path d="M7.4 4.2H5.2V15.8H7.4" />
    <path d="M12.6 4.2H14.8V15.8H12.6" />
    <line x1="2.4" y1="10" x2="6.6" y2="10" />
    <line x1="13.4" y1="10" x2="17.6" y2="10" />
    <path d="M15.8 17.5V14.4C15.8 14.4 16.5 14 17.3 14.4C17.8 14.7 17.8 15.3 17.8 17.5" strokeWidth={1.2} />
  </svg>
);

const TlcPlateIcon: React.FC = () => (
  <svg {...railIconProps}>
    <rect x="4.6" y="2.8" width="10.8" height="14.4" rx="1.6" />
    <line x1="6.4" y1="14.4" x2="13.6" y2="14.4" strokeWidth={1.2} />
    <line x1="6.4" y1="5.4" x2="13.6" y2="5.4" strokeDasharray="1.8 1.6" strokeWidth={1.1} />
    <circle cx="7.8" cy="11.2" r="1.15" fill="currentColor" stroke="none" />
    <circle cx="10.2" cy="8.4" r="1.15" fill="currentColor" stroke="none" />
    <circle cx="12.4" cy="10.2" r="1.15" fill="currentColor" stroke="none" />
  </svg>
);

const HelmBiopolymerIcon: React.FC = () => (
  <svg {...railIconProps}>
    <circle cx="4.8" cy="13.8" r="2.1" />
    <circle cx="10" cy="6.4" r="2.1" />
    <circle cx="15.2" cy="13.8" r="2.1" />
    <line x1="6.1" y1="11.9" x2="8.7" y2="8.2" />
    <line x1="11.3" y1="8.2" x2="13.9" y2="11.9" />
  </svg>
);

const MechanismCheckIcon: React.FC = () => (
  <svg {...railIconProps}>
    <path d="M4 12.2C4.2 6.8 8.8 4.4 13.6 6.4" />
    <polyline points="10.8,4 14,6.5 11.2,9.1" />
    <polyline points="9.2,14.2 11.4,16.4 16.2,11.6" />
  </svg>
);

const SCOPED_STYLES = `
.tool-rail .rail-btn:disabled,
.tool-rail .rail-toggle-btn:disabled {
  opacity: 0.36;
  cursor: not-allowed;
}

.tool-rail .rail-btn:disabled:hover,
.tool-rail .rail-toggle-btn:disabled:hover {
  background: transparent;
  border-color: transparent;
  color: var(--ink-secondary);
}

.tool-rail .rail-btn.is-busy {
  border-color: rgba(var(--accent-rgb), 0.45);
  color: var(--accent-strong);
}

.tool-rail .rail-toggle-btn {
  width: 32px;
  height: 24px;
  padding: 0;
  border: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
  border-radius: 6px;
  color: var(--ink-secondary);
  font-family: var(--font-mono);
  font-size: 9.5px;
  font-weight: 700;
  letter-spacing: -0.02em;
  line-height: 1;
  cursor: pointer;
  display: inline-flex;
  align-items: center;
  justify-content: center;
  flex-shrink: 0;
}

.tool-rail .rail-toggle-btn:hover {
  background: var(--bg-hover);
  border-color: var(--border-strong);
  color: var(--ink-primary);
}

.tool-rail .rail-toggle-btn.is-active {
  background: var(--bg-active);
  border-color: rgba(var(--accent-rgb), 0.45);
  color: var(--accent-ink);
}

@media (pointer: coarse) {
  .tool-rail .rail-toggle-btn {
    width: 44px;
    height: 36px;
    font-size: 11px;
  }
}
`;

/** Core drawing tools + optional extended chemistry tools, modals, mechanism check, and canvas overlays. */
export const DrawToolRail: React.FC<DrawToolRailProps> = React.memo(({
  activeTool,
  bondPreset,
  ringKind,
  onSelectTool,
  onRunCleanup,
  activeExtendedTool = null,
  onSelectExtendedTool,
  onSelectWavyBond,
  onSelectDativeBond,
  onSelectFrontUndercut,
  onSelectPolymerBracket,
  onOpenTlcModal,
  onOpenHelmModal,
  onCheckMechanism,
  mechanismCheckActive = false,
  showCipLabels = false,
  onToggleCipLabels,
  showAtomNumbers = false,
  onToggleAtomNumbers,
  readOnly = false,
}) => {
  const isWedge = bondPreset === "solid_wedge" || bondPreset === "hashed_wedge";
  const isExtendedBondActive =
    activeExtendedTool !== null && EXTENDED_BOND_TOOLS.includes(activeExtendedTool as ExtendedBondStyle);
  const isPolymerActive = activeExtendedTool === "polymer_bracket";

  const items: ReadonlyArray<{
    key: string;
    label: string;
    shortcut: string;
    icon: React.ReactNode;
    active: boolean;
    disabled: boolean;
    onClick: () => void;
  }> = [
    {
      key: "select",
      label: activeTool === "lasso" ? "Lasso Select (drag to lasso, drag item to move)" : "Select / Marquee (drag item to move)",
      shortcut: activeTool === "lasso" ? "⇧Space" : "Space",
      icon: activeTool === "lasso" ? <LassoIcon /> : <SelectIcon />,
      active: activeTool === "select" || activeTool === "lasso",
      disabled: false,
      onClick: () => onSelectTool({ tool: activeTool === "select" ? "select" : activeTool === "lasso" ? "lasso" : "select" }),
    },
    {
      key: "bond",
      label: "Bond: click atom / bond / canvas, drag to draw",
      shortcut: "X",
      icon: <BondIcon />,
      active: activeTool === "bond" && !isWedge && !isExtendedBondActive,
      disabled: readOnly,
      onClick: () => onSelectTool({ tool: "bond", bondPreset: isWedge ? "single" : bondPreset }),
    },
    {
      key: "solid_wedge",
      label: "Solid Wedge (click bond; again flips)",
      shortcut: "W",
      icon: <SolidWedgeIcon />,
      active: activeTool === "bond" && bondPreset === "solid_wedge" && !isExtendedBondActive,
      disabled: readOnly,
      onClick: () => onSelectTool({ tool: "bond", bondPreset: "solid_wedge" }),
    },
    {
      key: "hashed_wedge",
      label: "Hashed Wedge (click bond; again flips)",
      shortcut: "⇧W",
      icon: <HashedWedgeIcon />,
      active: activeTool === "bond" && bondPreset === "hashed_wedge" && !isExtendedBondActive,
      disabled: readOnly,
      onClick: () => onSelectTool({ tool: "bond", bondPreset: "hashed_wedge" }),
    },
    {
      key: "benzene",
      label: "Benzene: click canvas / atom / bond (fuses)",
      shortcut: "J",
      icon: <RingsIcon />,
      active: activeTool === "ring" && ringKind === "benzene",
      disabled: readOnly,
      onClick: () => onSelectTool({ tool: "ring", ringKind: "benzene" }),
    },
    {
      key: "cycloalkane",
      label: "Cyclohexane (also 5 / 4 / 3 rings in the options bar)",
      shortcut: "⇧J",
      icon: <CyclohexaneIcon />,
      active: activeTool === "ring" && SATURATED.includes(ringKind),
      disabled: readOnly,
      onClick: () =>
        onSelectTool({ tool: "ring", ringKind: SATURATED.includes(ringKind) ? ringKind : "cyclohexane" }),
    },
    {
      key: "chain",
      label: "Chain: drag for a zig-zag (live C count)",
      shortcut: "⇧X",
      icon: <ChainIcon />,
      active: activeTool === "chain",
      disabled: readOnly,
      onClick: () => onSelectTool({ tool: "chain" }),
    },
    {
      key: "text",
      label: "Text: click canvas = rich caption · click atom = OH / NHBoc / CO2Me · ⇧-click = new atom",
      shortcut: "T or ↩ on atom",
      icon: <TextAtomIcon />,
      active: activeTool === "text",
      disabled: readOnly,
      onClick: () => onSelectTool({ tool: "text" }),
    },
    {
      key: "arrow",
      label: "Reaction Arrow: drag start → end (15° snap) · double-click arrow = conditions",
      shortcut: "E",
      icon: <ArrowIcon />,
      active: activeTool === "arrow",
      disabled: readOnly,
      onClick: () => onSelectTool({ tool: "arrow" }),
    },
    {
      key: "shape",
      label: "Frame: drag a callout box, header bar or arc bracket",
      shortcut: "⇧T",
      icon: <BracketsIcon />,
      active: activeTool === "shape" && !isPolymerActive,
      disabled: readOnly,
      onClick: () => onSelectTool({ tool: "shape" }),
    },
    {
      key: "stamp",
      label: "Chemistry Stamp: [PC] cycle, hν, radical •, +, Δ (click canvas or an arrow)",
      shortcut: "⇧E",
      icon: <StampIcon />,
      active: activeTool === "stamp",
      disabled: readOnly,
      onClick: () => onSelectTool({ tool: "stamp" }),
    },
    {
      key: "eraser",
      label: "Eraser: click atom or bond",
      shortcut: "G",
      icon: <EraserIcon />,
      active: activeTool === "eraser",
      disabled: readOnly,
      onClick: () => onSelectTool({ tool: "eraser" }),
    },
  ];

  const extendedTools: Array<{
    key: ExtendedChemistryTool;
    label: string;
    title: string;
    icon: React.ReactNode;
    active: boolean;
    onClick: () => void;
  }> = [];

  if (onSelectWavyBond || onSelectExtendedTool) {
    extendedTools.push({
      key: "wavy",
      label: "Wavy Bond",
      title: "Wavy Bond: unspecified or racemic stereochemistry (Y)",
      icon: <WavyBondIcon />,
      active: activeExtendedTool === "wavy",
      onClick: () => {
        if (onSelectWavyBond) onSelectWavyBond();
        else onSelectExtendedTool?.("wavy");
      },
    });
  }
  if (onSelectDativeBond || onSelectExtendedTool) {
    extendedTools.push({
      key: "dative",
      label: "Dative Coordination Bond",
      title: "Dative Bond: metal-ligand coordination bond",
      icon: <DativeBondIcon />,
      active: activeExtendedTool === "dative",
      onClick: () => {
        if (onSelectDativeBond) onSelectDativeBond();
        else onSelectExtendedTool?.("dative");
      },
    });
  }
  if (onSelectFrontUndercut || onSelectExtendedTool) {
    extendedTools.push({
      key: "front_undercut",
      label: "Front Undercut Crossing Bond",
      title: "Front Undercut: bridged 3D crossing bond",
      icon: <FrontUndercutIcon />,
      active: activeExtendedTool === "front_undercut",
      onClick: () => {
        if (onSelectFrontUndercut) onSelectFrontUndercut();
        else onSelectExtendedTool?.("front_undercut");
      },
    });
  }
  if (onSelectPolymerBracket || onSelectExtendedTool) {
    extendedTools.push({
      key: "polymer_bracket",
      label: "Polymer Bracket",
      title: "Polymer Bracket: repeat-unit S-group [ ]n",
      icon: <PolymerBracketIcon />,
      active: activeExtendedTool === "polymer_bracket",
      onClick: () => {
        if (onSelectPolymerBracket) onSelectPolymerBracket();
        else onSelectExtendedTool?.("polymer_bracket");
      },
    });
  }

  const builderActions: Array<{
    key: string;
    label: string;
    title: string;
    icon: React.ReactNode;
    disabled: boolean;
    busy?: boolean;
    onClick: () => void;
  }> = [];

  if (onOpenTlcModal) {
    builderActions.push({
      key: "tlc_plate",
      label: "TLC Plate",
      title: readOnly ? "TLC Plate (read-only)" : "TLC Plate: build publication TLC plate",
      icon: <TlcPlateIcon />,
      disabled: readOnly,
      onClick: onOpenTlcModal,
    });
  }
  if (onOpenHelmModal) {
    builderActions.push({
      key: "helm_biopolymer",
      label: "HELM Biopolymer",
      title: readOnly ? "HELM Biopolymer (read-only)" : "HELM Biopolymer: build peptide, DNA, or RNA sequence",
      icon: <HelmBiopolymerIcon />,
      disabled: readOnly,
      onClick: onOpenHelmModal,
    });
  }
  if (onCheckMechanism) {
    builderActions.push({
      key: "mechanism_check",
      label: "Mechanism Check",
      title: "Mechanism Check: validate curved arrows, valence, and charges",
      icon: <MechanismCheckIcon />,
      disabled: false,
      busy: mechanismCheckActive,
      onClick: onCheckMechanism,
    });
  }

  const overlayToggles: Array<{
    key: string;
    text: string;
    label: string;
    title: string;
    active: boolean;
    onClick: () => void;
  }> = [];

  if (onToggleCipLabels) {
    overlayToggles.push({
      key: "cip_labels",
      text: "R/S",
      label: "Toggle CIP (R/S) labels",
      title: "CIP (R/S): toggle stereocenter labels on canvas",
      active: showCipLabels,
      onClick: onToggleCipLabels,
    });
  }
  if (onToggleAtomNumbers) {
    overlayToggles.push({
      key: "atom_numbers",
      text: "#",
      label: "Toggle Atom # numbering",
      title: "Atom #: toggle atom index numbers on canvas",
      active: showAtomNumbers,
      onClick: onToggleAtomNumbers,
    });
  }

  return (
    <aside className="tool-rail" aria-label="Chemical drawing tools">
      <style>{SCOPED_STYLES}</style>
      {items.map((it) => (
        <button
          key={it.key}
          type="button"
          className={`rail-btn ${it.active ? "is-active" : ""}`}
          title={it.disabled ? `${it.label} (read-only)` : `${it.label} (${it.shortcut})`}
          aria-label={it.label}
          aria-pressed={it.active}
          disabled={it.disabled}
          onClick={it.onClick}
        >
          {it.icon}
        </button>
      ))}

      {extendedTools.map((ext, idx) => (
        <button
          key={ext.key}
          type="button"
          className={`rail-btn ${idx === 0 ? "rail-btn-separated" : ""} ${ext.active ? "is-active" : ""}`}
          title={readOnly ? `${ext.title} (read-only)` : ext.title}
          aria-label={ext.label}
          aria-pressed={ext.active}
          disabled={readOnly}
          onClick={ext.onClick}
        >
          {ext.icon}
        </button>
      ))}

      {builderActions.map((act, idx) => (
        <button
          key={act.key}
          type="button"
          className={`rail-btn ${idx === 0 ? "rail-btn-separated" : ""} ${act.busy ? "is-busy is-active" : ""}`}
          title={act.title}
          aria-label={act.label}
          aria-pressed={act.busy !== undefined ? act.busy : undefined}
          disabled={act.disabled}
          onClick={act.onClick}
        >
          {act.icon}
        </button>
      ))}

      <button
        type="button"
        className="rail-btn rail-btn-separated"
        title={readOnly ? "Clean Up 2D (read-only)" : "Clean Up 2D: RDKit CoordGen on the current drawing (⇧⌘K)"}
        aria-label="Clean Up 2D"
        disabled={readOnly}
        onClick={onRunCleanup}
      >
        <CleanupIcon />
      </button>

      {overlayToggles.map((tog, idx) => (
        <button
          key={tog.key}
          type="button"
          className={`rail-toggle-btn ${idx === 0 ? "rail-btn-separated" : ""} ${tog.active ? "is-active" : ""}`}
          title={tog.title}
          aria-label={tog.label}
          aria-pressed={tog.active}
          onClick={tog.onClick}
        >
          {tog.text}
        </button>
      ))}
    </aside>
  );
});

export interface ToolOptionsBarProps {
  readonly activeTool: DrawToolId;
  readonly bondPreset: BondPreset;
  readonly ringKind: RingKind;
  readonly arrowKind: ArrowKind;
  readonly shapeTool: ShapeTool;
  readonly stampKind: StampKind;
  readonly onSelectTool: (sel: ToolSelection) => void;
  /** Optional extended tool selection state for Wavy / Dative / Front Undercut / Polymer Bracket. */
  readonly activeExtendedTool?: ExtendedChemistryTool | null;
  readonly onSelectExtendedTool?: (tool: ExtendedChemistryTool) => void;
  readonly readOnly?: boolean;
}

const ARROW_OPTIONS: ReadonlyArray<{ id: ArrowKind; label: string }> = [
  { id: "straight", label: "Straight" },
  { id: "block_wide", label: "Block" },
  { id: "equilibrium", label: "Equilibrium" },
  { id: "resonance", label: "Resonance" },
  { id: "retrosynthetic", label: "Retro" },
  { id: "curved_mechanism", label: "Curved" },
  { id: "curved_fishhook", label: "Fishhook" },
  { id: "curved_byproduct", label: "Byproduct" },
];

const SHAPE_OPTIONS: ReadonlyArray<{ id: ShapeTool; label: string }> = [
  { id: "callout_box", label: "Callout Box" },
  { id: "header_bar", label: "Header Bar" },
  { id: "arc_bracket", label: "Arc Bracket" },
];

const STAMP_OPTIONS: ReadonlyArray<{ id: StampKind; label: string; title: string }> = [
  { id: "photo_cat_cycle", label: "[PC]", title: "Photocatalyst cycle" },
  { id: "lightbulb_hv", label: "hν", title: "Light / lightbulb" },
  { id: "radical_dot", label: "•", title: "Radical dot" },
  { id: "plus_sign", label: "+", title: "Plus" },
  { id: "minus_sign", label: "−", title: "Minus" },
  { id: "delta_heat", label: "Δ", title: "Heat" },
];

const BOND_OPTIONS: ReadonlyArray<{ id: BondPreset; label: string }> = [
  { id: "single", label: "Single" },
  { id: "double", label: "Double" },
  { id: "triple", label: "Triple" },
  { id: "solid_wedge", label: "Wedge" },
  { id: "hashed_wedge", label: "Hash" },
];

const EXTENDED_BOND_OPTIONS: ReadonlyArray<{ id: ExtendedBondStyle; label: string; title: string }> = [
  { id: "wavy", label: "Wavy", title: "Wavy bond (unspecified stereo)" },
  { id: "dative", label: "Dative", title: "Dative coordination bond" },
  { id: "front_undercut", label: "Undercut", title: "Front undercut crossing bond" },
];

const RING_OPTIONS: ReadonlyArray<{ id: RingKind; label: string }> = [
  { id: "benzene", label: "Benzene" },
  { id: "cyclohexane", label: "C6" },
  { id: "cyclopentane", label: "C5" },
  { id: "cyclobutane", label: "C4" },
  { id: "cyclopropane", label: "C3" },
];

const HINTS: Partial<Record<DrawToolId, string>> = {
  chain: "Drag from canvas or an atom · 15° snap · live carbon count",
  text: "Click canvas = caption (**bold** *italic* CO_2 R^1 {#hex|colour}) · click atom = OH / NHBoc / CO2Me · ⇧-click = new atom",
  eraser: "Click an atom or bond · ⌘A then ⌫ clears everything",
};

/** Floating sub-selector pill for the active tool (sizes, bond orders, wedges, extended tools, hints). */
export const ToolOptionsBar: React.FC<ToolOptionsBarProps> = ({
  activeTool,
  bondPreset,
  ringKind,
  arrowKind,
  shapeTool,
  stampKind,
  onSelectTool,
  activeExtendedTool = null,
  onSelectExtendedTool,
  readOnly = false,
}) => {
  if (activeTool === "arrow") {
    return (
      <div className="tool-options" role="toolbar" aria-label="Arrow type">
        {ARROW_OPTIONS.map((o) => (
          <button
            key={o.id}
            type="button"
            className={`tool-option ${arrowKind === o.id ? "is-active" : ""}`}
            aria-pressed={arrowKind === o.id}
            disabled={readOnly}
            onClick={() => onSelectTool({ tool: "arrow", arrowKind: o.id })}
          >
            {o.label}
          </button>
        ))}
        <span className="tool-options-hint">drag start → end · click = 3-bond arrow · double-click = conditions</span>
      </div>
    );
  }
  if (activeTool === "shape") {
    return (
      <div className="tool-options" role="toolbar" aria-label="Frame type">
        {SHAPE_OPTIONS.map((o) => (
          <button
            key={o.id}
            type="button"
            className={`tool-option ${shapeTool === o.id && activeExtendedTool !== "polymer_bracket" ? "is-active" : ""}`}
            aria-pressed={shapeTool === o.id && activeExtendedTool !== "polymer_bracket"}
            disabled={readOnly}
            onClick={() => onSelectTool({ tool: "shape", shapeTool: o.id })}
          >
            {o.label}
          </button>
        ))}
        {onSelectExtendedTool && (
          <button
            type="button"
            className={`tool-option ${activeExtendedTool === "polymer_bracket" ? "is-active" : ""}`}
            aria-pressed={activeExtendedTool === "polymer_bracket"}
            title="Repeat-unit polymer bracket [ ]n"
            disabled={readOnly}
            onClick={() => onSelectExtendedTool("polymer_bracket")}
          >
            Polymer [ ]n
          </button>
        )}
        <span className="tool-options-hint">drag a rectangle · title badge in the Inspector</span>
      </div>
    );
  }
  if (activeTool === "stamp") {
    return (
      <div className="tool-options" role="toolbar" aria-label="Chemistry stamp">
        {STAMP_OPTIONS.map((o) => (
          <button
            key={o.id}
            type="button"
            title={o.title}
            className={`tool-option ${stampKind === o.id ? "is-active" : ""}`}
            aria-pressed={stampKind === o.id}
            disabled={readOnly}
            onClick={() => onSelectTool({ tool: "stamp", stampKind: o.id })}
          >
            {o.label}
          </button>
        ))}
        <span className="tool-options-hint">click canvas · click an arrow = stamp above it</span>
      </div>
    );
  }
  if (activeTool === "bond") {
    const hasExtendedBond =
      activeExtendedTool !== null && EXTENDED_BOND_TOOLS.includes(activeExtendedTool as ExtendedBondStyle);
    return (
      <div className="tool-options" role="toolbar" aria-label="Bond type">
        {BOND_OPTIONS.map((o) => (
          <button
            key={o.id}
            type="button"
            className={`tool-option ${bondPreset === o.id && !hasExtendedBond ? "is-active" : ""}`}
            aria-pressed={bondPreset === o.id && !hasExtendedBond}
            disabled={readOnly}
            onClick={() => onSelectTool({ tool: "bond", bondPreset: o.id })}
          >
            {o.label}
          </button>
        ))}
        {onSelectExtendedTool &&
          EXTENDED_BOND_OPTIONS.map((o) => (
            <button
              key={o.id}
              type="button"
              title={o.title}
              className={`tool-option ${activeExtendedTool === o.id ? "is-active" : ""}`}
              aria-pressed={activeExtendedTool === o.id}
              disabled={readOnly}
              onClick={() => onSelectExtendedTool(o.id)}
            >
              {o.label}
            </button>
          ))}
        <span className="tool-options-hint">click bond = cycle order</span>
      </div>
    );
  }
  if (activeTool === "ring") {
    return (
      <div className="tool-options" role="toolbar" aria-label="Ring type">
        {RING_OPTIONS.map((o) => (
          <button
            key={o.id}
            type="button"
            className={`tool-option ${ringKind === o.id ? "is-active" : ""}`}
            aria-pressed={ringKind === o.id}
            disabled={readOnly}
            onClick={() => onSelectTool({ tool: "ring", ringKind: o.id })}
          >
            {o.label}
          </button>
        ))}
        <span className="tool-options-hint">canvas = stamp · atom = sprout · bond = fuse</span>
      </div>
    );
  }
  if (activeTool === "select" || activeTool === "lasso") {
    return (
      <div className="tool-options" role="toolbar" aria-label="Selection mode">
        <button
          type="button"
          className={`tool-option ${activeTool === "select" ? "is-active" : ""}`}
          aria-pressed={activeTool === "select"}
          onClick={() => onSelectTool({ tool: "select" })}
        >
          Marquee
        </button>
        <button
          type="button"
          className={`tool-option ${activeTool === "lasso" ? "is-active" : ""}`}
          aria-pressed={activeTool === "lasso"}
          onClick={() => onSelectTool({ tool: "lasso" })}
        >
          Lasso
        </button>
        <span className="tool-options-hint">drag = move (smart guides) · ⌥-drag / ⌘D = duplicate · double-click = molecule · ⌘A · ⌫</span>
      </div>
    );
  }
  const hint = HINTS[activeTool];
  return hint ? (
    <div className="tool-options" role="note">
      <span className="tool-options-hint">{hint}</span>
    </div>
  ) : null;
};
