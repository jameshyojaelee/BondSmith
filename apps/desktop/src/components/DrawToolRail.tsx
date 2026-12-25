import React from "react";
import type { DrawToolId } from "../canvas/DrawCanvas";
import type { ArrowKind, BondPreset, RingKind, ShapeTool, StampKind } from "../ipc/client";
import {
  ArrowIcon,
  BondIcon,
  BracketsIcon,
  ChainIcon,
  CleanupIcon,
  EraserIcon,
  HashedWedgeIcon,
  LassoIcon,
  RingsIcon,
  SelectIcon,
  SolidWedgeIcon,
  TextAtomIcon,
} from "./Icons";

export type ExtendedBondStyle = "wavy" | "dative" | "front_undercut";
export type ExtendedChemistryTool = ExtendedBondStyle | "polymer_bracket" | "transition_state_bracket";

export interface DrawRailCapabilities {
  readonly rdkit?: boolean;
  readonly nmr2d?: boolean;
  readonly mzml?: boolean;
  readonly nativeFs?: boolean;
  readonly ai?: boolean;
  readonly zeroEgressPolicy?: boolean;
}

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
  /** Optional active extended chemistry tool (`wavy`, `dative`, `front_undercut`, `polymer_bracket`, `transition_state_bracket`). */
  readonly activeExtendedTool?: ExtendedChemistryTool | null;
  /** Optional unified selector for extended bond & bracket tools. */
  readonly onSelectExtendedTool?: (tool: ExtendedChemistryTool) => void;
  /** Optional individual handlers for extended chemistry tools. */
  readonly onSelectWavyBond?: () => void;
  readonly onSelectDativeBond?: () => void;
  readonly onSelectFrontUndercut?: () => void;
  readonly onSelectPolymerBracket?: () => void;
  /** Optional cyclohexane chair conformer insertion (`0`) and 2D chair flip (`⇧F`). */
  readonly onSelectChair?: () => void;
  readonly onFlipChair?: () => void;
  /** Optional superatom expand/contract (`⌘E`) and SMARTS auto-abbreviate (`⇧⌘A`). */
  readonly onExpandSuperatom?: () => void;
  readonly onAutoAbbreviate?: () => void;
  /** Optional live runtime capabilities used to gate RDKit-backed operations cleanly. */
  readonly capabilities?: DrawRailCapabilities;
  /**
   * Retained for backwards compatibility with callers; TLC, HELM, and Mechanism Check are
   * intentionally evicted from the primary 9-icon synthesis rail and live in the Omnibar (`⌘K`).
   */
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

const ChairIcon: React.FC = () => (
  <svg {...railIconProps}>
    <polygon points="3.2,11.6 7.8,8.2 12.6,9.8 16.8,6.8 12.2,13.6 7.4,12.2" />
  </svg>
);

const ChairFlipIcon: React.FC = () => (
  <svg {...railIconProps}>
    <path d="M4.2 8.2C6.2 5.4 10.6 4.8 13.8 6.8" />
    <polyline points="11.6,4.8 14.2,6.9 11.4,8.6" />
    <path d="M15.8 11.8C13.8 14.6 9.4 15.2 6.2 13.2" />
    <polyline points="8.4,15.2 5.8,13.1 8.6,11.4" />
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

/**
 * Calm, focused 9-icon primary organic synthesis rail:
 * 1. Select / Lasso
 * 2. Bonds (Single / Double / Triple / Wavy / Dative / Front Undercut)
 * 3. Stereo Wedges (Solid / Hashed)
 * 4. Rings + Cyclohexane Chair/Boat
 * 5. Chain
 * 6. Text / Atom
 * 7. Arrows
 * 8. Brackets (Polymer [ ]n, [...]‡, Frames)
 * 9. Eraser
 * Plus separated Cleanup & optional Chair/Superatom/Overlay utilities.
 * Niche builders (TLC, HELM, Mechanism Check) live in the Omnibar (⌘K).
 */
export const DrawToolRail: React.FC<DrawToolRailProps> = React.memo(({
  activeTool,
  bondPreset,
  ringKind,
  onSelectTool,
  onRunCleanup,
  activeExtendedTool = null,
  onSelectExtendedTool,
  onSelectChair,
  onFlipChair,
  onExpandSuperatom,
  onAutoAbbreviate,
  capabilities,
  showCipLabels = false,
  onToggleCipLabels,
  showAtomNumbers = false,
  onToggleAtomNumbers,
  readOnly = false,
}) => {
  const isWedge = bondPreset === "solid_wedge" || bondPreset === "hashed_wedge";
  const isExtendedBondActive =
    activeExtendedTool !== null && EXTENDED_BOND_TOOLS.includes(activeExtendedTool as ExtendedBondStyle);
  const isBracketExtendedActive =
    activeExtendedTool === "polymer_bracket" || activeExtendedTool === "transition_state_bracket";
  const rdkitAvailable = capabilities?.rdkit !== false;

  const primaryItems: ReadonlyArray<{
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
      label:
        activeTool === "lasso"
          ? "Lasso Select (click again for Marquee · drag item to move)"
          : "Select / Lasso (click again for Lasso · drag item to move)",
      shortcut: activeTool === "lasso" ? "⇧Space" : "Space",
      icon: activeTool === "lasso" ? <LassoIcon /> : <SelectIcon />,
      active: activeTool === "select" || activeTool === "lasso",
      disabled: false,
      onClick: () =>
        onSelectTool({
          tool: activeTool === "select" ? "lasso" : "select",
        }),
    },
    {
      key: "bond",
      label: "Bonds: Single / Double / Triple / Wavy / Dative / Front Undercut",
      shortcut: "X",
      icon: <BondIcon />,
      active: (activeTool === "bond" && !isWedge) || isExtendedBondActive,
      disabled: readOnly,
      onClick: () => onSelectTool({ tool: "bond", bondPreset: isWedge ? "single" : bondPreset }),
    },
    {
      key: "stereo_wedge",
      label:
        bondPreset === "hashed_wedge"
          ? "Stereo Wedges: Hashed Wedge (click again for Solid Wedge)"
          : "Stereo Wedges: Solid Wedge (click again for Hashed Wedge)",
      shortcut: bondPreset === "hashed_wedge" ? "⇧W" : "W",
      icon: bondPreset === "hashed_wedge" ? <HashedWedgeIcon /> : <SolidWedgeIcon />,
      active: activeTool === "bond" && isWedge && !isExtendedBondActive,
      disabled: readOnly,
      onClick: () =>
        onSelectTool({
          tool: "bond",
          bondPreset:
            activeTool === "bond" && bondPreset === "solid_wedge" ? "hashed_wedge" : "solid_wedge",
        }),
    },
    {
      key: "rings",
      label: "Rings & Cyclohexane Chair/Boat (Benzene, C6–C3, Chair 0, Flip ⇧F)",
      shortcut: "J / ⇧J / 0",
      icon: <RingsIcon />,
      active: activeTool === "ring",
      disabled: readOnly,
      onClick: () =>
        onSelectTool({
          tool: "ring",
          ringKind: activeTool === "ring" && ringKind === "benzene" ? "cyclohexane" : ringKind,
        }),
    },
    {
      key: "chain",
      label: "Acyclic Chain: drag for zig-zag carbon chain (live C count)",
      shortcut: "⇧X",
      icon: <ChainIcon />,
      active: activeTool === "chain",
      disabled: readOnly,
      onClick: () => onSelectTool({ tool: "chain" }),
    },
    {
      key: "text",
      label: "Text / Atom: click canvas = rich caption · click atom = OH / NHBoc / CO2tBu",
      shortcut: "T or hover-type",
      icon: <TextAtomIcon />,
      active: activeTool === "text",
      disabled: readOnly,
      onClick: () => onSelectTool({ tool: "text" }),
    },
    {
      key: "arrow",
      label: "Arrows: Reaction, Equilibrium, Resonance, Retro, Curved & Fishhook",
      shortcut: "E",
      icon: <ArrowIcon />,
      active: activeTool === "arrow",
      disabled: readOnly,
      onClick: () => onSelectTool({ tool: "arrow" }),
    },
    {
      key: "brackets",
      label: "Brackets & Frames: Polymer [ ]n, Transition State [...]‡, Callout & Arc",
      shortcut: "⇧T",
      icon: <BracketsIcon />,
      active: activeTool === "shape" || isBracketExtendedActive,
      disabled: readOnly,
      onClick: () => onSelectTool({ tool: "shape" }),
    },
    {
      key: "eraser",
      label: "Eraser: click atom or bond to delete",
      shortcut: "G",
      icon: <EraserIcon />,
      active: activeTool === "eraser",
      disabled: readOnly,
      onClick: () => onSelectTool({ tool: "eraser" }),
    },
  ];

  const hasChairUtilities = Boolean(onSelectChair || onFlipChair);
  const hasSuperatomUtilities = Boolean(onExpandSuperatom || onAutoAbbreviate);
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
      title: "Atom #: toggle atom index numbers on canvas (')",
      active: showAtomNumbers,
      onClick: onToggleAtomNumbers,
    });
  }

  return (
    <aside className="tool-rail" aria-label="Chemical drawing tools">
      <style>{SCOPED_STYLES}</style>
      {primaryItems.map((it) => (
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

      <button
        type="button"
        className="rail-btn rail-btn-separated"
        title={
          readOnly
            ? "Clean Up 2D (read-only)"
            : !rdkitAvailable
              ? "Clean Up 2D unavailable (RDKit engine offline)"
              : "Clean Up 2D: CoordGen layout on current drawing (⇧⌘K)"
        }
        aria-label="Clean Up 2D"
        disabled={readOnly || !rdkitAvailable}
        onClick={onRunCleanup}
      >
        <CleanupIcon />
      </button>

      {hasChairUtilities && (
        <>
          {onSelectChair && (
            <button
              type="button"
              className="rail-btn rail-btn-separated"
              title={readOnly ? "Cyclohexane Chair (read-only)" : "Insert Cyclohexane Chair conformer (0)"}
              aria-label="Insert Cyclohexane Chair"
              disabled={readOnly}
              onClick={onSelectChair}
            >
              <ChairIcon />
            </button>
          )}
          {onFlipChair && (
            <button
              type="button"
              className={`rail-btn ${!onSelectChair ? "rail-btn-separated" : ""}`}
              title={readOnly ? "2D Chair Flip (read-only)" : "2D Cyclohexane Chair Flip (⇧F)"}
              aria-label="2D Chair Flip"
              disabled={readOnly}
              onClick={onFlipChair}
            >
              <ChairFlipIcon />
            </button>
          )}
        </>
      )}

      {hasSuperatomUtilities && (
        <>
          {onExpandSuperatom && (
            <button
              type="button"
              className="rail-toggle-btn rail-btn-separated"
              title={readOnly ? "Expand / Contract Superatom (read-only)" : "Expand / Contract Superatom (⌘E)"}
              aria-label="Expand or Contract Superatom"
              disabled={readOnly}
              onClick={onExpandSuperatom}
            >
              Exp
            </button>
          )}
          {onAutoAbbreviate && (
            <button
              type="button"
              className={`rail-toggle-btn ${!onExpandSuperatom ? "rail-btn-separated" : ""}`}
              title={
                readOnly
                  ? "SMARTS Auto-Abbreviate (read-only)"
                  : !rdkitAvailable
                    ? "SMARTS Auto-Abbreviate unavailable (RDKit engine offline)"
                    : "SMARTS Auto-Abbreviate protecting groups (⇧⌘A)"
              }
              aria-label="SMARTS Auto-Abbreviate"
              disabled={readOnly || !rdkitAvailable}
              onClick={onAutoAbbreviate}
            >
              Abv
            </button>
          )}
        </>
      )}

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
      {onSelectExtendedTool ? null : null}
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
  /** Optional extended tool selection state for Wavy / Dative / Front Undercut / Polymer / [...]‡ Brackets. */
  readonly activeExtendedTool?: ExtendedChemistryTool | null;
  readonly onSelectExtendedTool?: (tool: ExtendedChemistryTool) => void;
  readonly onSelectChair?: () => void;
  readonly onFlipChair?: () => void;
  readonly onExpandSuperatom?: () => void;
  readonly onAutoAbbreviate?: () => void;
  readonly capabilities?: DrawRailCapabilities;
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
  { id: "wavy", label: "Wavy", title: "Wavy bond (unspecified / racemic stereo · Y)" },
  { id: "dative", label: "Dative", title: "Dative coordination bond" },
  { id: "front_undercut", label: "Undercut", title: "Front undercut crossing bond (F)" },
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
  text: "Click canvas = caption · hover atom & type otbdps / nhboc / bpin / co2tbu (no Enter needed)",
  eraser: "Click an atom or bond · ⌘A then ⌫ clears everything",
};

/** Floating sub-selector pill for the active tool (bond orders, wedges, rings/chair, brackets, hints). */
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
  onSelectChair,
  onFlipChair,
  onExpandSuperatom,
  onAutoAbbreviate,
  capabilities,
  readOnly = false,
}) => {
  const rdkitAvailable = capabilities?.rdkit !== false;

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
    const isBracketExt =
      activeExtendedTool === "polymer_bracket" || activeExtendedTool === "transition_state_bracket";
    return (
      <div className="tool-options" role="toolbar" aria-label="Bracket and frame type">
        <button
          type="button"
          className={`tool-option ${activeExtendedTool === "polymer_bracket" ? "is-active" : ""}`}
          aria-pressed={activeExtendedTool === "polymer_bracket"}
          title="Repeat-unit polymer bracket [ ]n"
          disabled={readOnly}
          onClick={() => {
            if (onSelectExtendedTool) onSelectExtendedTool("polymer_bracket");
            else onSelectTool({ tool: "shape", shapeTool: "arc_bracket", extendedTool: "polymer_bracket" });
          }}
        >
          Polymer [ ]n
        </button>
        <button
          type="button"
          className={`tool-option ${activeExtendedTool === "transition_state_bracket" ? "is-active" : ""}`}
          aria-pressed={activeExtendedTool === "transition_state_bracket"}
          title="Transition-state bracket [...]‡"
          disabled={readOnly}
          onClick={() => {
            if (onSelectExtendedTool) onSelectExtendedTool("transition_state_bracket");
            else onSelectTool({ tool: "shape", shapeTool: "arc_bracket", extendedTool: "transition_state_bracket" });
          }}
        >
          [...]‡
        </button>
        {SHAPE_OPTIONS.map((o) => (
          <button
            key={o.id}
            type="button"
            className={`tool-option ${shapeTool === o.id && !isBracketExt ? "is-active" : ""}`}
            aria-pressed={shapeTool === o.id && !isBracketExt}
            disabled={readOnly}
            onClick={() => onSelectTool({ tool: "shape", shapeTool: o.id })}
          >
            {o.label}
          </button>
        ))}
        <span className="tool-options-hint">drag a rectangle · brackets & title badges in the Inspector</span>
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
        {EXTENDED_BOND_OPTIONS.map((o) => (
          <button
            key={o.id}
            type="button"
            title={o.title}
            className={`tool-option ${activeExtendedTool === o.id ? "is-active" : ""}`}
            aria-pressed={activeExtendedTool === o.id}
            disabled={readOnly}
            onClick={() => {
              if (onSelectExtendedTool) onSelectExtendedTool(o.id);
              else onSelectTool({ tool: "bond", bondPreset: "single", extendedTool: o.id });
            }}
          >
            {o.label}
          </button>
        ))}
        <span className="tool-options-hint">click bond = cycle order · W / ⇧W wedges</span>
      </div>
    );
  }
  if (activeTool === "ring") {
    return (
      <div className="tool-options" role="toolbar" aria-label="Ring and conformer type">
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
        {onSelectChair && (
          <button
            type="button"
            className="tool-option"
            title="Insert Cyclohexane Chair conformer (0)"
            disabled={readOnly}
            onClick={onSelectChair}
          >
            Chair
          </button>
        )}
        {onFlipChair && (
          <button
            type="button"
            className="tool-option"
            title="2D Cyclohexane Chair Flip (⇧F)"
            disabled={readOnly}
            onClick={onFlipChair}
          >
            Flip Chair
          </button>
        )}
        <span className="tool-options-hint">canvas = stamp · atom = sprout · bond = fuse · 0 chair · ⇧F flip</span>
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
        {onExpandSuperatom && (
          <button
            type="button"
            className="tool-option"
            title="Expand or contract superatom (⌘E)"
            disabled={readOnly}
            onClick={onExpandSuperatom}
          >
            Expand / Contract
          </button>
        )}
        {onAutoAbbreviate && (
          <button
            type="button"
            className="tool-option"
            title={
              rdkitAvailable
                ? "SMARTS Auto-Abbreviate common protecting groups (⇧⌘A)"
                : "Requires RDKit engine"
            }
            disabled={readOnly || !rdkitAvailable}
            onClick={onAutoAbbreviate}
          >
            Auto-Abbrev
          </button>
        )}
        <span className="tool-options-hint">drag = move · ⌥-drag / ⌘D = duplicate · double-click = molecule · ⌘A · ⌫</span>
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
