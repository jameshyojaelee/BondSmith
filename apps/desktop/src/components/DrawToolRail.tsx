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

export interface ToolSelection {
  readonly tool: DrawToolId;
  readonly bondPreset?: BondPreset;
  readonly ringKind?: RingKind;
  readonly arrowKind?: ArrowKind;
  readonly shapeTool?: ShapeTool;
  readonly stampKind?: StampKind;
}

export interface DrawToolRailProps {
  readonly activeTool: DrawToolId;
  readonly bondPreset: BondPreset;
  readonly ringKind: RingKind;
  readonly onSelectTool: (sel: ToolSelection) => void;
  readonly onRunCleanup: () => void;
}

const SATURATED: readonly RingKind[] = ["cyclohexane", "cyclopentane", "cyclobutane", "cyclopropane"];

/** 13 real tools (molecule + scheme authoring), zero dead buttons. */
export const DrawToolRail: React.FC<DrawToolRailProps> = React.memo(({
  activeTool,
  bondPreset,
  ringKind,
  onSelectTool,
  onRunCleanup,
}) => {
  const isWedge = bondPreset === "solid_wedge" || bondPreset === "hashed_wedge";
  const items: ReadonlyArray<{
    key: string;
    label: string;
    shortcut: string;
    icon: React.ReactNode;
    active: boolean;
    onClick: () => void;
  }> = [
    {
      key: "select",
      label: activeTool === "lasso" ? "Lasso Select (drag to lasso, drag item to move)" : "Select / Marquee (drag item to move)",
      shortcut: activeTool === "lasso" ? "⇧Space" : "Space",
      icon: activeTool === "lasso" ? <LassoIcon /> : <SelectIcon />,
      active: activeTool === "select" || activeTool === "lasso",
      onClick: () => onSelectTool({ tool: activeTool === "select" ? "select" : activeTool === "lasso" ? "lasso" : "select" }),
    },
    {
      key: "bond",
      label: "Bond: click atom / bond / canvas, drag to draw",
      shortcut: "X",
      icon: <BondIcon />,
      active: activeTool === "bond" && !isWedge,
      onClick: () => onSelectTool({ tool: "bond", bondPreset: isWedge ? "single" : bondPreset }),
    },
    {
      key: "solid_wedge",
      label: "Solid Wedge (click bond; again flips)",
      shortcut: "W",
      icon: <SolidWedgeIcon />,
      active: activeTool === "bond" && bondPreset === "solid_wedge",
      onClick: () => onSelectTool({ tool: "bond", bondPreset: "solid_wedge" }),
    },
    {
      key: "hashed_wedge",
      label: "Hashed Wedge (click bond; again flips)",
      shortcut: "⇧W",
      icon: <HashedWedgeIcon />,
      active: activeTool === "bond" && bondPreset === "hashed_wedge",
      onClick: () => onSelectTool({ tool: "bond", bondPreset: "hashed_wedge" }),
    },
    {
      key: "benzene",
      label: "Benzene: click canvas / atom / bond (fuses)",
      shortcut: "J",
      icon: <RingsIcon />,
      active: activeTool === "ring" && ringKind === "benzene",
      onClick: () => onSelectTool({ tool: "ring", ringKind: "benzene" }),
    },
    {
      key: "cycloalkane",
      label: "Cyclohexane (also 5 / 4 / 3 rings in the options bar)",
      shortcut: "⇧J",
      icon: <CyclohexaneIcon />,
      active: activeTool === "ring" && SATURATED.includes(ringKind),
      onClick: () =>
        onSelectTool({ tool: "ring", ringKind: SATURATED.includes(ringKind) ? ringKind : "cyclohexane" }),
    },
    {
      key: "chain",
      label: "Chain: drag for a zig-zag (live C count)",
      shortcut: "⇧X",
      icon: <ChainIcon />,
      active: activeTool === "chain",
      onClick: () => onSelectTool({ tool: "chain" }),
    },
    {
      key: "text",
      label: "Text: click canvas = rich caption · click atom = OH / NHBoc / CO2Me · ⇧-click = new atom",
      shortcut: "T or ↩ on atom",
      icon: <TextAtomIcon />,
      active: activeTool === "text",
      onClick: () => onSelectTool({ tool: "text" }),
    },
    {
      key: "arrow",
      label: "Reaction Arrow: drag start → end (15° snap) · double-click arrow = conditions",
      shortcut: "E",
      icon: <ArrowIcon />,
      active: activeTool === "arrow",
      onClick: () => onSelectTool({ tool: "arrow" }),
    },
    {
      key: "shape",
      label: "Frame: drag a callout box, header bar or arc bracket",
      shortcut: "⇧T",
      icon: <BracketsIcon />,
      active: activeTool === "shape",
      onClick: () => onSelectTool({ tool: "shape" }),
    },
    {
      key: "stamp",
      label: "Chemistry Stamp: [PC] cycle, hν, radical •, +, Δ (click canvas or an arrow)",
      shortcut: "⇧E",
      icon: <StampIcon />,
      active: activeTool === "stamp",
      onClick: () => onSelectTool({ tool: "stamp" }),
    },
    {
      key: "eraser",
      label: "Eraser: click atom or bond",
      shortcut: "G",
      icon: <EraserIcon />,
      active: activeTool === "eraser",
      onClick: () => onSelectTool({ tool: "eraser" }),
    },
  ];

  return (
    <aside className="tool-rail" aria-label="Chemical drawing tools">
      {items.map((it) => (
        <button
          key={it.key}
          type="button"
          className={`rail-btn ${it.active ? "is-active" : ""}`}
          title={`${it.label} (${it.shortcut})`}
          aria-label={it.label}
          aria-pressed={it.active}
          onClick={it.onClick}
        >
          {it.icon}
        </button>
      ))}
      <button
        type="button"
        className="rail-btn rail-btn-separated"
        title="Clean Up 2D: RDKit CoordGen on the current drawing (⇧⌘K)"
        aria-label="Clean Up 2D"
        onClick={onRunCleanup}
      >
        <CleanupIcon />
      </button>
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

/** Floating sub-selector pill for the active tool (sizes, bond orders, wedges, hints). */
export const ToolOptionsBar: React.FC<ToolOptionsBarProps> = ({
  activeTool,
  bondPreset,
  ringKind,
  arrowKind,
  shapeTool,
  stampKind,
  onSelectTool,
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
            className={`tool-option ${shapeTool === o.id ? "is-active" : ""}`}
            aria-pressed={shapeTool === o.id}
            onClick={() => onSelectTool({ tool: "shape", shapeTool: o.id })}
          >
            {o.label}
          </button>
        ))}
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
    return (
      <div className="tool-options" role="toolbar" aria-label="Bond type">
        {BOND_OPTIONS.map((o) => (
          <button
            key={o.id}
            type="button"
            className={`tool-option ${bondPreset === o.id ? "is-active" : ""}`}
            aria-pressed={bondPreset === o.id}
            onClick={() => onSelectTool({ tool: "bond", bondPreset: o.id })}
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
