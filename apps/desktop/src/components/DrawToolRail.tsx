import React from "react";
import type { DrawToolId } from "../canvas/DrawCanvas";
import {
  ArrowIcon,
  BondIcon,
  BracketsIcon,
  ChainIcon,
  CleanupIcon,
  EraserIcon,
  LassoIcon,
  RingsIcon,
  SelectIcon,
  TextAtomIcon,
} from "./Icons";

export interface DrawToolRailProps {
  readonly activeTool: DrawToolId;
  readonly onSelectTool: (tool: DrawToolId) => void;
  readonly onRunCleanup: () => void;
}

const TOOLS: ReadonlyArray<{
  readonly id: DrawToolId;
  readonly label: string;
  readonly shortcut: string;
  readonly icon: React.ReactNode;
}> = [
  { id: "select", label: "Select / Marquee", shortcut: "Space", icon: <SelectIcon /> },
  { id: "lasso", label: "Lasso Selection", shortcut: "⇧Space", icon: <LassoIcon /> },
  { id: "bond", label: "Bond (drag from atom)", shortcut: "X", icon: <BondIcon /> },
  { id: "rings", label: "Benzene / Rings", shortcut: "J", icon: <RingsIcon /> },
  { id: "chain", label: "Acyclic Chain", shortcut: "⇧X", icon: <ChainIcon /> },
  { id: "text", label: "Atom / Text Label", shortcut: "T", icon: <TextAtomIcon /> },
  { id: "arrows", label: "Reaction Arrows", shortcut: "E", icon: <ArrowIcon /> },
  { id: "brackets", label: "Brackets / Grouping", shortcut: "⇧T", icon: <BracketsIcon /> },
  { id: "eraser", label: "Eraser", shortcut: "G", icon: <EraserIcon /> },
  { id: "cleanup", label: "Clean Up 2D (CoordGen)", shortcut: "⇧⌘K", icon: <CleanupIcon /> },
];

export const DrawToolRail: React.FC<DrawToolRailProps> = ({
  activeTool,
  onSelectTool,
  onRunCleanup,
}) => {
  return (
    <aside className="tool-rail" aria-label="Chemical drawing tools">
      {TOOLS.map((tool) => {
        const isActive = activeTool === tool.id;
        return (
          <button
            key={tool.id}
            type="button"
            className={`rail-btn ${isActive ? "is-active" : ""}`}
            title={`${tool.label} (${tool.shortcut})`}
            aria-label={tool.label}
            aria-pressed={isActive}
            onClick={() => {
              if (tool.id === "cleanup") {
                onRunCleanup();
              } else {
                onSelectTool(tool.id);
              }
            }}
          >
            {tool.icon}
          </button>
        );
      })}
    </aside>
  );
};
