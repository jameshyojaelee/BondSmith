import React from "react";
import type { DrawToolId } from "../canvas/DrawCanvas";
import type { BondPreset, RingKind } from "../ipc/client";
import {
  BondIcon,
  ChainIcon,
  CleanupIcon,
  CyclohexaneIcon,
  EraserIcon,
  HashedWedgeIcon,
  LassoIcon,
  RingsIcon,
  SelectIcon,
  SolidWedgeIcon,
  TextAtomIcon,
} from "./Icons";

export interface ToolSelection {
  readonly tool: DrawToolId;
  readonly bondPreset?: BondPreset;
  readonly ringKind?: RingKind;
}

export interface DrawToolRailProps {
  readonly activeTool: DrawToolId;
  readonly bondPreset: BondPreset;
  readonly ringKind: RingKind;
  readonly onSelectTool: (sel: ToolSelection) => void;
  readonly onRunCleanup: () => void;
}

const SATURATED: readonly RingKind[] = ["cyclohexane", "cyclopentane", "cyclobutane", "cyclopropane"];

/** 10 real tools, zero dead buttons. */
export const DrawToolRail: React.FC<DrawToolRailProps> = ({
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
      label: "Text: click atom, type OH / NHBoc / CO2Me",
      shortcut: "T or ↩ on atom",
      icon: <TextAtomIcon />,
      active: activeTool === "text",
      onClick: () => onSelectTool({ tool: "text" }),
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
};

export interface ToolOptionsBarProps {
  readonly activeTool: DrawToolId;
  readonly bondPreset: BondPreset;
  readonly ringKind: RingKind;
  readonly onSelectTool: (sel: ToolSelection) => void;
}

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
  text: "Click an atom (or hover + ↩) · OH · NH2 · NHBoc · CO2Me · CF3 · Ph · TMS · NO2",
  eraser: "Click an atom or bond · ⌘A then ⌫ clears everything",
};

/** Floating sub-selector pill for the active tool (sizes, bond orders, wedges, hints). */
export const ToolOptionsBar: React.FC<ToolOptionsBarProps> = ({ activeTool, bondPreset, ringKind, onSelectTool }) => {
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
        <span className="tool-options-hint">drag molecule to move · double-click = whole molecule · ⌘A · ⌫</span>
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
