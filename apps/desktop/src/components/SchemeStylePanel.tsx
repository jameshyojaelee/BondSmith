import React, { useEffect, useRef, useState } from "react";
import type { DrawSelection } from "../canvas/DrawCanvas";
import {
  SCHEME_TEMPLATES,
  richTextToMarkup,
  type AlignMode,
  type ArrowKind,
  type AtomBadgeDto,
  type SceneJson,
  type SchemeTemplateInfo,
  type StylePatch,
} from "../ipc/client";

/** 7 Swiss / publication swatches (`""` = default ink). */
export const PUBLICATION_SWATCHES: ReadonlyArray<{ readonly hex: string; readonly name: string }> = [
  { hex: "", name: "Default Ink" },
  { hex: "#c81e32", name: "Crimson" },
  { hex: "#2563eb", name: "Cobalt" },
  { hex: "#7c3aed", name: "Purple" },
  { hex: "#0f766e", name: "Teal" },
  { hex: "#10b981", name: "Mint" },
  { hex: "#d97706", name: "Amber" },
];

const RING_TINTS: ReadonlyArray<{ readonly hex: string; readonly name: string }> = [
  { hex: "#dbeafe", name: "Sky" },
  { hex: "#dcfce7", name: "Mint" },
  { hex: "#ede9fe", name: "Lilac" },
];

const BADGE_PRESETS: ReadonlyArray<{ readonly id: string; readonly name: string; readonly badge: AtomBadgeDto | null }> = [
  { id: "none", name: "None", badge: null },
  { id: "mint", name: "Mint Sphere", badge: { radius_pt: 5.5, fill_hex: "#10b981" } },
  {
    id: "blue_pg",
    name: "Blue PG",
    badge: { radius_pt: 6.5, fill_hex: "#2563eb", label: "PG", label_color_hex: "#ffffff" },
  },
  {
    id: "navy_r",
    name: "Navy R",
    badge: { radius_pt: 6, fill_hex: "#1e3a8a", label: "R", label_color_hex: "#ffffff" },
  },
];

const ARROW_KINDS: ReadonlyArray<{ readonly id: ArrowKind; readonly name: string }> = [
  { id: "straight", name: "Straight" },
  { id: "block_wide", name: "Block" },
  { id: "equilibrium", name: "Equilibrium" },
  { id: "resonance", name: "Resonance" },
  { id: "retrosynthetic", name: "Retro" },
  { id: "curved_mechanism", name: "Curved" },
  { id: "curved_fishhook", name: "Fishhook" },
  { id: "curved_byproduct", name: "Byproduct" },
];

export interface SchemeStylePanelProps {
  readonly selection: DrawSelection;
  readonly scene: SceneJson | null;
  readonly onStyle: (patch: StylePatch) => void | boolean | Promise<void | boolean>;
  readonly onShadeRing: (fillHex: string) => void;
  readonly onAlign: (mode: AlignMode) => void;
  readonly onDuplicate: () => void;
}

/** Inline markup field that commits on ↩ / ⌘↩ / blur (⇧↩ inserts newline, Esc reverts). */
const MarkupField: React.FC<{
  readonly label: string;
  readonly value: string;
  readonly placeholder: string;
  readonly multiline?: boolean;
  readonly onCommit: (value: string) => void | boolean | Promise<void | boolean>;
}> = ({ label, value, placeholder, multiline = false, onCommit }) => {
  const [draft, setDraft] = useState(value);
  const lastCommittedRef = useRef(value);
  const inFlightRef = useRef<string | null>(null);
  const generationRef = useRef(0);
  const skipBlurCommitRef = useRef(false);

  useEffect(() => {
    generationRef.current += 1;
    inFlightRef.current = null;
    skipBlurCommitRef.current = false;
    setDraft(value);
    lastCommittedRef.current = value;
  }, [value]);

  const commitOnce = () => {
    const candidate = draft;
    if (candidate === lastCommittedRef.current || candidate === inFlightRef.current) {
      return;
    }
    const gen = generationRef.current;
    let result: void | boolean | Promise<void | boolean>;
    try {
      result = onCommit(candidate);
    } catch {
      // Refused synchronously: keep lastCommittedRef unchanged so a subsequent ⌘Q/⌘S retries.
      return;
    }
    if (
      result !== null &&
      typeof result === "object" &&
      "then" in result &&
      typeof result.then === "function"
    ) {
      inFlightRef.current = candidate;
      result.then(
        (outcome) => {
          if (inFlightRef.current === candidate) inFlightRef.current = null;
          if (generationRef.current === gen && outcome !== false) {
            lastCommittedRef.current = candidate;
          }
        },
        () => {
          if (inFlightRef.current === candidate) inFlightRef.current = null;
          // Rejected: keep lastCommittedRef unchanged so refused text is not silently dropped.
        },
      );
    } else if (result !== false) {
      lastCommittedRef.current = candidate;
    }
  };

  const revertAndBlur = (el: HTMLInputElement | HTMLTextAreaElement) => {
    generationRef.current += 1;
    inFlightRef.current = null;
    skipBlurCommitRef.current = true;
    setDraft(lastCommittedRef.current);
    el.blur();
  };

  const handleBlur = () => {
    if (skipBlurCommitRef.current) {
      skipBlurCommitRef.current = false;
      return;
    }
    commitOnce();
  };

  return (
    <label className="style-field">
      <span>{label}</span>
      {multiline ? (
        <textarea
          rows={2}
          className="mono-input style-textarea"
          value={draft}
          placeholder={placeholder}
          spellCheck={false}
          onChange={(e) => {
            skipBlurCommitRef.current = false;
            setDraft(e.target.value);
          }}
          onKeyDown={(e) => {
            e.stopPropagation();
            if (e.key === "Escape") {
              e.preventDefault();
              revertAndBlur(e.currentTarget);
              return;
            }
            if (e.key === "Enter" && (!e.shiftKey || e.metaKey || e.ctrlKey)) {
              e.preventDefault();
              commitOnce();
            }
          }}
          onBlur={handleBlur}
        />
      ) : (
        <input
          className="mono-input"
          value={draft}
          placeholder={placeholder}
          spellCheck={false}
          onChange={(e) => {
            skipBlurCommitRef.current = false;
            setDraft(e.target.value);
          }}
          onKeyDown={(e) => {
            e.stopPropagation();
            if (e.key === "Escape") {
              e.preventDefault();
              revertAndBlur(e.currentTarget);
              return;
            }
            if (e.key === "Enter") {
              e.preventDefault();
              commitOnce();
            }
          }}
          onBlur={handleBlur}
        />
      )}
    </label>
  );
};

/** Connected alignment-unit count matching Rust's `scheme_ops::align_units`. */
function countAlignmentUnits(selection: DrawSelection, scene: SceneJson | null): number {
  const atomSet = new Set<string>(selection.atoms);
  if (scene) {
    const selectedBonds = new Set<string>(selection.bonds);
    for (const b of scene.bonds ?? []) {
      if (selectedBonds.has(b.id)) {
        atomSet.add(b.begin);
        atomSet.add(b.end);
      }
    }
    for (const rc of scene.ring_crossing_bonds ?? []) {
      if (selectedBonds.has(rc.id)) {
        atomSet.add(rc.external_atom);
        for (const ra of rc.ring_atom_ids) atomSet.add(ra);
      }
    }
  }
  let compCount = 0;
  if (atomSet.size > 0) {
    const adj = new Map<string, string[]>();
    const link = (u: string, v: string) => {
      if (!atomSet.has(u) || !atomSet.has(v)) return;
      let lu = adj.get(u);
      if (!lu) adj.set(u, (lu = []));
      lu.push(v);
      let lv = adj.get(v);
      if (!lv) adj.set(v, (lv = []));
      lv.push(u);
    };
    if (scene) {
      for (const b of scene.bonds ?? []) link(b.begin, b.end);
      for (const rc of scene.ring_crossing_bonds ?? []) {
        for (const ra of rc.ring_atom_ids) link(rc.external_atom, ra);
      }
    }
    const seen = new Set<string>();
    for (const start of atomSet) {
      if (seen.has(start)) continue;
      compCount += 1;
      const q = [start];
      seen.add(start);
      while (q.length > 0) {
        const cur = q.pop()!;
        for (const nb of adj.get(cur) ?? []) {
          if (!seen.has(nb)) {
            seen.add(nb);
            q.push(nb);
          }
        }
      }
    }
  }
  return (
    compCount +
    selection.arrows.length +
    selection.texts.length +
    selection.shapes.length +
    selection.stamps.length
  );
}

/**
 * Context Style Swatch Panel: appears at the top of the Inspector whenever an atom, bond, ring,
 * arrow, text box, shape or stamp is selected. Every control maps to one `set_style` /
 * `shade_ring` / `align_selection` Rust edit (one undo step each).
 */
export const SchemeStylePanel: React.FC<SchemeStylePanelProps> = ({
  selection,
  scene,
  onStyle,
  onShadeRing,
  onAlign,
  onDuplicate,
}) => {
  const [lobeAngle, setLobeAngle] = useState<number>(90);
  const [lobeColor, setLobeColor] = useState<string>("#7c3aed");
  const [badgeLabel, setBadgeLabel] = useState<string>("");
  const [badgeColor, setBadgeColor] = useState<string>("#10b981");

  const firstAtom = scene?.atoms?.find((a) => a.id === selection.atoms[0]);
  useEffect(() => {
    if (firstAtom?.radical_lobe) {
      setLobeAngle(firstAtom.radical_lobe.angle_deg);
      setLobeColor(firstAtom.radical_lobe.color_hex);
    }
  }, [firstAtom?.id, firstAtom?.radical_lobe?.angle_deg, firstAtom?.radical_lobe?.color_hex]);

  const total =
    selection.atoms.length +
    selection.bonds.length +
    selection.arrows.length +
    selection.texts.length +
    selection.shapes.length +
    selection.stamps.length;
  if (total === 0) return null;

  const unitCount = countAlignmentUnits(selection, scene);
  const firstBond = scene?.bonds?.find((b) => b.id === selection.bonds[0]);
  const arrow = selection.arrows.length === 1 ? scene?.arrows?.find((a) => a.id === selection.arrows[0]) : undefined;
  const text = selection.texts.length === 1 ? scene?.text_boxes?.find((t) => t.id === selection.texts[0]) : undefined;
  const shape = selection.shapes.length === 1 ? scene?.shapes?.find((s) => s.id === selection.shapes[0]) : undefined;
  const stamp = selection.stamps.length === 1 ? scene?.stamps?.find((s) => s.id === selection.stamps[0]) : undefined;
  const currentColor =
    firstBond?.color ?? firstAtom?.color ?? arrow?.color ?? stamp?.color ?? (shape?.kind.kind !== "header_bar" ? shape?.kind.stroke_hex : null) ?? "";
  const ringAnchor = selection.atoms.length > 0 || selection.bonds.length > 0;

  const parts: string[] = [];
  if (selection.atoms.length) parts.push(`${selection.atoms.length} atom${selection.atoms.length > 1 ? "s" : ""}`);
  if (selection.bonds.length) parts.push(`${selection.bonds.length} bond${selection.bonds.length > 1 ? "s" : ""}`);
  if (selection.arrows.length) parts.push(`${selection.arrows.length} arrow${selection.arrows.length > 1 ? "s" : ""}`);
  if (selection.texts.length) parts.push(`${selection.texts.length} text`);
  if (selection.shapes.length) parts.push(`${selection.shapes.length} frame${selection.shapes.length > 1 ? "s" : ""}`);
  if (selection.stamps.length) parts.push(`${selection.stamps.length} stamp${selection.stamps.length > 1 ? "s" : ""}`);

  return (
    <section className="inspector-section style-panel" aria-label="Selection style">
      <div className="panel-section-title">Style · {parts.join(" · ")}</div>
      <div className="swatch-row" role="group" aria-label="Colour">
        {PUBLICATION_SWATCHES.map((sw) => {
          const active = (currentColor ?? "").toLowerCase() === sw.hex;
          return (
            <button
              key={sw.name}
              type="button"
              className={`swatch ${sw.hex === "" ? "swatch-default" : ""} ${active ? "is-active" : ""}`}
              style={sw.hex ? { background: sw.hex } : undefined}
              title={sw.name}
              aria-label={sw.name}
              aria-pressed={active}
              onClick={() => onStyle({ color: sw.hex })}
            />
          );
        })}
      </div>

      {selection.bonds.length > 0 && (
        <div className="style-toggles">
          <button
            type="button"
            className={`tool-option ${firstBond?.bold ? "is-active" : ""}`}
            aria-pressed={Boolean(firstBond?.bold)}
            onClick={() => onStyle({ bold: !firstBond?.bold })}
          >
            Bold Highlight
          </button>
          <button
            type="button"
            className={`tool-option ${firstBond?.dashed_highlight ? "is-active" : ""}`}
            aria-pressed={Boolean(firstBond?.dashed_highlight)}
            onClick={() => onStyle({ dashed: !firstBond?.dashed_highlight })}
          >
            Dashed
          </button>
        </div>
      )}

      {selection.atoms.length > 0 && (
        <>
          <div className="style-toggles">
            <button
              type="button"
              className={`tool-option ${firstAtom?.radical_electrons ? "is-active" : ""}`}
              aria-pressed={Boolean(firstAtom?.radical_electrons)}
              onClick={() => onStyle({ radical: !firstAtom?.radical_electrons })}
            >
              Radical •
            </button>
            <button
              type="button"
              className={`tool-option ${firstAtom?.radical_lobe ? "is-active" : ""}`}
              aria-pressed={Boolean(firstAtom?.radical_lobe)}
              onClick={() =>
                firstAtom?.radical_lobe
                  ? onStyle({ clear_radical_lobe: true })
                  : onStyle({ radical_lobe: { angle_deg: lobeAngle, color_hex: lobeColor, show_electron: true } })
              }
            >
              Radical Lobe
            </button>
          </div>
          <div className="style-toggles">
            <span className="style-label">Lobe</span>
            <div className="style-inline-group">
              <label className="style-inline" title="Lobe angle (° CCW)">
                <input
                  type="number"
                  className="mono-input tiny"
                  value={lobeAngle}
                  step={15}
                  onChange={(e) => {
                    const next = Number(e.target.value) || 0;
                    setLobeAngle(next);
                    if (firstAtom?.radical_lobe) {
                      onStyle({ radical_lobe: { angle_deg: next, color_hex: lobeColor, show_electron: true } });
                    }
                  }}
                />
                °
              </label>
              <input
                type="color"
                className="color-input"
                value={lobeColor}
                title="Lobe colour"
                onChange={(e) => {
                  const next = e.target.value;
                  setLobeColor(next);
                  if (firstAtom?.radical_lobe) {
                    onStyle({ radical_lobe: { angle_deg: lobeAngle, color_hex: next, show_electron: true } });
                  }
                }}
              />
            </div>
          </div>
          <div className="style-toggles" role="group" aria-label="Circle badge">
            <span className="style-label">Circle Badge</span>
            {BADGE_PRESETS.map((b) => (
              <button
                key={b.id}
                type="button"
                className="tool-option"
                onClick={() => (b.badge ? onStyle({ badge: b.badge }) : onStyle({ clear_badge: true }))}
              >
                {b.name}
              </button>
            ))}
          </div>
          <div className="style-toggles">
            <input
              className="mono-input tiny"
              value={badgeLabel}
              placeholder="label"
              aria-label="Custom badge label"
              onChange={(e) => setBadgeLabel(e.target.value)}
              onKeyDown={(e) => e.stopPropagation()}
            />
            <input
              type="color"
              className="color-input"
              value={badgeColor}
              title="Badge colour"
              onChange={(e) => setBadgeColor(e.target.value)}
            />
            <button
              type="button"
              className="tool-option"
              onClick={() =>
                onStyle({
                  badge: {
                    radius_pt: 6,
                    fill_hex: badgeColor,
                    label: badgeLabel.trim() || null,
                    label_color_hex: badgeLabel.trim() ? "#ffffff" : null,
                  },
                })
              }
            >
              Custom badge
            </button>
          </div>
        </>
      )}

      {ringAnchor && (
        <div className="style-toggles" role="group" aria-label="Shade ring">
          <span className="style-label">Shade Ring</span>
          {RING_TINTS.map((t) => (
            <button
              key={t.hex}
              type="button"
              className="swatch"
              style={{ background: t.hex }}
              title={`Shade smallest ring · ${t.name} (again = remove)`}
              aria-label={`Shade ring ${t.name}`}
              onClick={() => onShadeRing(t.hex)}
            />
          ))}
        </div>
      )}

      {arrow && (
        <>
          <div className="style-toggles" role="group" aria-label="Arrow type">
            {ARROW_KINDS.map((k) => (
              <button
                key={k.id}
                type="button"
                className={`tool-option ${arrow.kind === k.id ? "is-active" : ""}`}
                aria-pressed={arrow.kind === k.id}
                onClick={() => onStyle({ arrow_kind: k.id })}
              >
                {k.name}
              </button>
            ))}
          </div>
          <MarkupField
            label="Above"
            value={richTextToMarkup(arrow.above_label)}
            placeholder="*dialkylaniline* (⇧↩ newline)"
            multiline
            onCommit={(v) => onStyle({ above: v })}
          />
          <MarkupField
            label="Below"
            value={richTextToMarkup(arrow.below_label)}
            placeholder="–CO_2, MeCN (⇧↩ newline)"
            multiline
            onCommit={(v) => onStyle({ below: v })}
          />
          {arrow.kind === "block_wide" && (
            <MarkupField
              label="Fill"
              value={arrow.fill_hex ?? ""}
              placeholder="#dbeafe"
              onCommit={(v) => onStyle({ fill_hex: v })}
            />
          )}
        </>
      )}

      {text && (
        <MarkupField
          label="Text"
          value={richTextToMarkup(text.content)}
          placeholder="**bold** *italic* CO_2"
          multiline
          onCommit={(v) => onStyle({ markup: v })}
        />
      )}

      {shape && shape.kind.kind === "callout_box" && (
        <>
          <MarkupField
            label="Title Badge"
            value={richTextToMarkup(shape.kind.top_badge)}
            placeholder="**e.** This work"
            onCommit={(v) => onStyle({ title: v })}
          />
          <MarkupField
            label="Fill"
            value={shape.kind.fill_hex ?? ""}
            placeholder="#eff6ff (empty = none)"
            onCommit={(v) => onStyle({ fill_hex: v })}
          />
        </>
      )}
      {shape && shape.kind.kind === "header_bar" && (
        <>
          <MarkupField
            label="Header"
            value={richTextToMarkup(shape.kind.text)}
            placeholder="**Scope**"
            onCommit={(v) => onStyle({ title: v })}
          />
          <MarkupField label="Fill" value={shape.kind.fill_hex} placeholder="#e5e7eb" onCommit={(v) => onStyle({ fill_hex: v })} />
        </>
      )}
      {stamp && (
        <MarkupField
          label="Label"
          value={stamp.label ?? ""}
          placeholder="[Ir], 450 nm"
          onCommit={(v) => onStyle({ title: v })}
        />
      )}

      <div className="style-toggles align-row" role="group" aria-label="Align and distribute">
        <button type="button" className="tool-option" disabled={unitCount < 2} onClick={() => onAlign("center_y")} title="Reaction row: share one vertical centre">
          Align Center Y
        </button>
        <button type="button" className="tool-option" disabled={unitCount < 2} onClick={() => onAlign("center_x")} title="Column: share one horizontal centre">
          Align Center X
        </button>
        <button
          type="button"
          className="tool-option"
          disabled={unitCount < 3}
          onClick={() => onAlign("distribute_horizontally")}
          title="Equal gaps between reactants, arrows and products"
        >
          Distribute Horizontally
        </button>
        <button type="button" className="tool-option" onClick={onDuplicate} title="Duplicate selection (⌘D, or ⌥-drag)">
          Duplicate ⌘D
        </button>
      </div>
    </section>
  );
};

export interface SchemeTemplateMenuProps {
  readonly onInsert: (id: SchemeTemplateInfo["id"]) => void;
}

/** One-click original archetype schemes (each credits the article that motivated it). */
export const SchemeTemplateMenu: React.FC<SchemeTemplateMenuProps> = ({ onInsert }) => (
  <section className="inspector-section">
    <div className="panel-section-title">Insert Publication Scheme</div>
    <div className="template-list">
      {SCHEME_TEMPLATES.map((t) => (
        <button key={t.id} type="button" className="template-option" onClick={() => onInsert(t.id)}>
          <span className="template-option-name">{t.label}</span>
          <span className="template-option-meta">
            {t.citation} · DOI: {t.doi} ({t.license_note})
          </span>
        </button>
      ))}
    </div>
  </section>
);
