import React, { forwardRef, useCallback, useEffect, useImperativeHandle, useRef, useState } from "react";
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
import {
  RichTextToolbar,
  type RichTextFontFamily,
  type TextSelectionRange,
} from "./RichTextToolbar";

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
  /** Optional rich-text font family control (wired into RichTextToolbar). */
  readonly fontFamily?: RichTextFontFamily;
  readonly onFontFamilyChange?: (fontFamily: RichTextFontFamily) => void;
  /** Optional font size override/callback (Text boxes also wire directly to `onStyle({ font_size_pt })`). */
  readonly fontSizePt?: number;
  readonly onFontSizeChange?: (fontSizePt: number) => void;
}

const SCOPED_STYLES = `
.ssp-rich-block {
  display: flex;
  flex-direction: column;
  gap: 5px;
}

.ssp-rich-target-bar {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 6px;
}

.ssp-rich-target-pills {
  display: inline-flex;
  align-items: center;
  gap: 3px;
}

.ssp-rich-target-pill {
  height: 18px;
  padding: 0 6px;
  border-radius: 5px;
  border: 1px solid var(--border-subtle);
  background: transparent;
  color: var(--ink-muted);
  font-size: 10px;
  font-weight: 600;
  cursor: pointer;
}

.ssp-rich-target-pill:hover {
  background: var(--bg-hover);
  color: var(--ink-primary);
}

.ssp-rich-target-pill.is-active {
  background: var(--bg-active);
  border-color: rgba(var(--accent-rgb), 0.4);
  color: var(--accent-ink);
}

.ssp-rtt.bs-rtt-root .bs-rtt-anchor {
  position: static;
}

.ssp-rtt.bs-rtt-root .bs-rtt-popover,
.ssp-rtt.bs-rtt-root .bs-rtt-popover.is-right {
  left: 0;
  right: 0;
  min-width: 0;
  max-width: 100%;
  top: calc(100% + 4px);
}

.style-field.is-rich-target > span {
  color: var(--accent-ink);
  font-weight: 600;
}
`;

interface MarkupFieldHandle {
  readonly applyToolbarEdit: (nextValue: string, nextRange?: TextSelectionRange) => void;
}

interface MarkupFieldProps {
  readonly label: string;
  readonly value: string;
  readonly placeholder: string;
  readonly multiline?: boolean;
  readonly onCommit: (value: string) => void | boolean | Promise<void | boolean>;
  /** Optional ref mirror to the underlying input/textarea for RichTextToolbar cursor operations. */
  readonly inputRef?: React.MutableRefObject<HTMLInputElement | HTMLTextAreaElement | null>;
  /** Optional callback notifying parent toolbar of live draft text and selection range. */
  readonly onDraftSync?: (draft: string, selection: TextSelectionRange) => void;
  /** Optional focus notification for multi-field rich markup sections (e.g. arrow Above/Below). */
  readonly onFieldFocus?: () => void;
  /** Highlights label when this field is the active target of a shared RichTextToolbar. */
  readonly isRichTarget?: boolean;
}

/** Inline markup field that commits on ↩ / ⌘↩ / blur (⇧↩ inserts newline, Esc reverts). */
const MarkupField = forwardRef<MarkupFieldHandle, MarkupFieldProps>(
  (
    {
      label,
      value,
      placeholder,
      multiline = false,
      onCommit,
      inputRef,
      onDraftSync,
      onFieldFocus,
      isRichTarget = false,
    },
    ref,
  ) => {
    const [draft, setDraft] = useState(value);
    const [selectionRange, setSelectionRange] = useState<TextSelectionRange>({
      start: value.length,
      end: value.length,
    });
    const draftRef = useRef(value);
    const lastCommittedRef = useRef(value);
    const inFlightRef = useRef<string | null>(null);
    const generationRef = useRef(0);
    const skipBlurCommitRef = useRef(false);

    useEffect(() => {
      generationRef.current += 1;
      inFlightRef.current = null;
      skipBlurCommitRef.current = false;
      draftRef.current = value;
      setDraft(value);
      setSelectionRange({ start: value.length, end: value.length });
      lastCommittedRef.current = value;
    }, [value]);

    useEffect(() => {
      onDraftSync?.(draft, selectionRange);
    }, [draft, selectionRange, onDraftSync]);

    useImperativeHandle(
      ref,
      () => ({
        applyToolbarEdit(nextValue: string, nextRange?: TextSelectionRange) {
          skipBlurCommitRef.current = false;
          draftRef.current = nextValue;
          setDraft(nextValue);
          setSelectionRange(nextRange ?? { start: nextValue.length, end: nextValue.length });
        },
      }),
      [],
    );

    const bindInputNode = (node: HTMLInputElement | HTMLTextAreaElement | null) => {
      if (inputRef) {
        inputRef.current = node;
      }
    };

    const syncSelectionFromEl = (el: HTMLInputElement | HTMLTextAreaElement) => {
      const start = el.selectionStart ?? el.value.length;
      const end = el.selectionEnd ?? start;
      setSelectionRange((prev) =>
        prev.start === start && prev.end === end ? prev : { start, end },
      );
    };

    const commitOnce = () => {
      const candidate = draftRef.current;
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
      const reverted = lastCommittedRef.current;
      draftRef.current = reverted;
      setDraft(reverted);
      setSelectionRange({ start: reverted.length, end: reverted.length });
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
      <label className={`style-field ${isRichTarget ? "is-rich-target" : ""}`}>
        <span>{label}</span>
        {multiline ? (
          <textarea
            ref={bindInputNode}
            rows={2}
            className="mono-input style-textarea"
            value={draft}
            placeholder={placeholder}
            spellCheck={false}
            onFocus={(e) => {
              onFieldFocus?.();
              syncSelectionFromEl(e.currentTarget);
            }}
            onSelect={(e) => syncSelectionFromEl(e.currentTarget)}
            onKeyUp={(e) => syncSelectionFromEl(e.currentTarget)}
            onMouseUp={(e) => syncSelectionFromEl(e.currentTarget)}
            onChange={(e) => {
              skipBlurCommitRef.current = false;
              draftRef.current = e.target.value;
              setDraft(e.target.value);
              syncSelectionFromEl(e.currentTarget);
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
            ref={bindInputNode}
            className="mono-input"
            value={draft}
            placeholder={placeholder}
            spellCheck={false}
            onFocus={(e) => {
              onFieldFocus?.();
              syncSelectionFromEl(e.currentTarget);
            }}
            onSelect={(e) => syncSelectionFromEl(e.currentTarget)}
            onKeyUp={(e) => syncSelectionFromEl(e.currentTarget)}
            onMouseUp={(e) => syncSelectionFromEl(e.currentTarget)}
            onChange={(e) => {
              skipBlurCommitRef.current = false;
              draftRef.current = e.target.value;
              setDraft(e.target.value);
              syncSelectionFromEl(e.currentTarget);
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
  },
);

/** Single caption/text MarkupField paired directly beneath RichTextToolbar. */
const RichMarkupField: React.FC<{
  readonly label: string;
  readonly value: string;
  readonly placeholder: string;
  readonly multiline?: boolean;
  readonly onCommit: (value: string) => void | boolean | Promise<void | boolean>;
  readonly toolbarAriaLabel: string;
  readonly color?: string;
  readonly colorMode?: "auto" | "inline" | "block";
  readonly onColorChange?: (hex: string) => void;
  readonly fontFamily?: RichTextFontFamily;
  readonly onFontFamilyChange?: (fontFamily: RichTextFontFamily) => void;
  readonly fontSizePt?: number;
  readonly onFontSizeChange?: (fontSizePt: number) => void;
  readonly showTypographyControls?: boolean;
}> = ({
  label,
  value,
  placeholder,
  multiline = false,
  onCommit,
  toolbarAriaLabel,
  color,
  colorMode = "auto",
  onColorChange,
  fontFamily,
  onFontFamilyChange,
  fontSizePt,
  onFontSizeChange,
  showTypographyControls = true,
}) => {
  const fieldRef = useRef<MarkupFieldHandle | null>(null);
  const inputRef = useRef<HTMLInputElement | HTMLTextAreaElement | null>(null);
  const [liveDraft, setLiveDraft] = useState(value);
  const [liveSelection, setLiveSelection] = useState<TextSelectionRange>({
    start: value.length,
    end: value.length,
  });

  const handleDraftSync = useCallback((nextDraft: string, nextSelection: TextSelectionRange) => {
    setLiveDraft(nextDraft);
    setLiveSelection(nextSelection);
  }, []);

  const handleToolbarChange = useCallback((nextValue: string, nextRange?: TextSelectionRange) => {
    fieldRef.current?.applyToolbarEdit(nextValue, nextRange);
  }, []);

  return (
    <div className="ssp-rich-block">
      <RichTextToolbar
        compact
        className="ssp-rtt"
        ariaLabel={toolbarAriaLabel}
        value={liveDraft}
        onChange={handleToolbarChange}
        inputRef={inputRef}
        selection={liveSelection}
        color={color}
        colorMode={colorMode}
        onColorChange={onColorChange}
        fontFamily={fontFamily}
        onFontFamilyChange={onFontFamilyChange}
        fontSizePt={fontSizePt}
        onFontSizeChange={onFontSizeChange}
        showTypographyControls={showTypographyControls}
      />
      <MarkupField
        ref={fieldRef}
        inputRef={inputRef}
        label={label}
        value={value}
        placeholder={placeholder}
        multiline={multiline}
        onCommit={onCommit}
        onDraftSync={handleDraftSync}
      />
    </div>
  );
};

/** Shared RichTextToolbar targeting a reaction arrow's Above or Below condition markup field. */
const ArrowMarkupEditor: React.FC<{
  readonly arrowId: string;
  readonly aboveValue: string;
  readonly belowValue: string;
  readonly onCommitAbove: (value: string) => void | boolean | Promise<void | boolean>;
  readonly onCommitBelow: (value: string) => void | boolean | Promise<void | boolean>;
  readonly color?: string;
  readonly fontFamily?: RichTextFontFamily;
  readonly onFontFamilyChange?: (fontFamily: RichTextFontFamily) => void;
  readonly fontSizePt?: number;
  readonly onFontSizeChange?: (fontSizePt: number) => void;
  readonly showTypographyControls?: boolean;
}> = ({
  arrowId,
  aboveValue,
  belowValue,
  onCommitAbove,
  onCommitBelow,
  color,
  fontFamily,
  onFontFamilyChange,
  fontSizePt,
  onFontSizeChange,
  showTypographyControls = false,
}) => {
  const [target, setTarget] = useState<"above" | "below">("above");
  const aboveFieldRef = useRef<MarkupFieldHandle | null>(null);
  const belowFieldRef = useRef<MarkupFieldHandle | null>(null);
  const aboveInputRef = useRef<HTMLInputElement | HTMLTextAreaElement | null>(null);
  const belowInputRef = useRef<HTMLInputElement | HTMLTextAreaElement | null>(null);

  const [aboveState, setAboveState] = useState<{ draft: string; selection: TextSelectionRange }>({
    draft: aboveValue,
    selection: { start: aboveValue.length, end: aboveValue.length },
  });
  const [belowState, setBelowState] = useState<{ draft: string; selection: TextSelectionRange }>({
    draft: belowValue,
    selection: { start: belowValue.length, end: belowValue.length },
  });

  useEffect(() => {
    setTarget("above");
  }, [arrowId]);

  const syncAbove = useCallback((draft: string, selection: TextSelectionRange) => {
    setAboveState({ draft, selection });
  }, []);

  const syncBelow = useCallback((draft: string, selection: TextSelectionRange) => {
    setBelowState({ draft, selection });
  }, []);

  const focusAbove = useCallback(() => setTarget("above"), []);
  const focusBelow = useCallback(() => setTarget("below"), []);

  const activeState = target === "above" ? aboveState : belowState;
  const activeInputRef = target === "above" ? aboveInputRef : belowInputRef;

  const handleToolbarChange = useCallback(
    (nextValue: string, nextRange?: TextSelectionRange) => {
      if (target === "above") {
        aboveFieldRef.current?.applyToolbarEdit(nextValue, nextRange);
      } else {
        belowFieldRef.current?.applyToolbarEdit(nextValue, nextRange);
      }
    },
    [target],
  );

  return (
    <div className="ssp-rich-block">
      <div className="ssp-rich-target-bar">
        <span className="style-label">Format</span>
        <div className="ssp-rich-target-pills" role="group" aria-label="Active arrow label field">
          <button
            type="button"
            className={`ssp-rich-target-pill ${target === "above" ? "is-active" : ""}`}
            aria-pressed={target === "above"}
            onMouseDown={(e) => e.preventDefault()}
            onClick={() => {
              setTarget("above");
              aboveInputRef.current?.focus();
            }}
          >
            Above
          </button>
          <button
            type="button"
            className={`ssp-rich-target-pill ${target === "below" ? "is-active" : ""}`}
            aria-pressed={target === "below"}
            onMouseDown={(e) => e.preventDefault()}
            onClick={() => {
              setTarget("below");
              belowInputRef.current?.focus();
            }}
          >
            Below
          </button>
        </div>
      </div>

      <RichTextToolbar
        compact
        className="ssp-rtt"
        ariaLabel={`Rich text formatting for arrow ${target} label`}
        value={activeState.draft}
        onChange={handleToolbarChange}
        inputRef={activeInputRef}
        selection={activeState.selection}
        color={color}
        colorMode="inline"
        fontFamily={fontFamily}
        onFontFamilyChange={onFontFamilyChange}
        fontSizePt={fontSizePt}
        onFontSizeChange={onFontSizeChange}
        showTypographyControls={showTypographyControls}
      />

      <MarkupField
        ref={aboveFieldRef}
        inputRef={aboveInputRef}
        label="Above"
        value={aboveValue}
        placeholder="*dialkylaniline* (⇧↩ newline)"
        multiline
        isRichTarget={target === "above"}
        onFieldFocus={focusAbove}
        onDraftSync={syncAbove}
        onCommit={onCommitAbove}
      />
      <MarkupField
        ref={belowFieldRef}
        inputRef={belowInputRef}
        label="Below"
        value={belowValue}
        placeholder="–CO_2, MeCN (⇧↩ newline)"
        multiline
        isRichTarget={target === "below"}
        onFieldFocus={focusBelow}
        onDraftSync={syncBelow}
        onCommit={onCommitBelow}
      />
    </div>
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
  fontFamily,
  onFontFamilyChange,
  fontSizePt,
  onFontSizeChange,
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
  const hasExternalTypography = Boolean(onFontFamilyChange || onFontSizeChange);

  const parts: string[] = [];
  if (selection.atoms.length) parts.push(`${selection.atoms.length} atom${selection.atoms.length > 1 ? "s" : ""}`);
  if (selection.bonds.length) parts.push(`${selection.bonds.length} bond${selection.bonds.length > 1 ? "s" : ""}`);
  if (selection.arrows.length) parts.push(`${selection.arrows.length} arrow${selection.arrows.length > 1 ? "s" : ""}`);
  if (selection.texts.length) parts.push(`${selection.texts.length} text`);
  if (selection.shapes.length) parts.push(`${selection.shapes.length} frame${selection.shapes.length > 1 ? "s" : ""}`);
  if (selection.stamps.length) parts.push(`${selection.stamps.length} stamp${selection.stamps.length > 1 ? "s" : ""}`);

  return (
    <section className="inspector-section style-panel" aria-label="Selection style">
      <style>{SCOPED_STYLES}</style>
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
          <ArrowMarkupEditor
            key={arrow.id}
            arrowId={arrow.id}
            aboveValue={richTextToMarkup(arrow.above_label)}
            belowValue={richTextToMarkup(arrow.below_label)}
            onCommitAbove={(v) => onStyle({ above: v })}
            onCommitBelow={(v) => onStyle({ below: v })}
            color={arrow.color ?? ""}
            fontFamily={fontFamily}
            onFontFamilyChange={onFontFamilyChange}
            fontSizePt={fontSizePt}
            onFontSizeChange={onFontSizeChange}
            showTypographyControls={hasExternalTypography}
          />
          {arrow.kind === "block_wide" && (
            <MarkupField
              key={`${arrow.id}-fill`}
              label="Fill"
              value={arrow.fill_hex ?? ""}
              placeholder="#dbeafe"
              onCommit={(v) => onStyle({ fill_hex: v })}
            />
          )}
        </>
      )}

      {text && (
        <RichMarkupField
          key={text.id}
          label="Text"
          value={richTextToMarkup(text.content)}
          placeholder="**bold** *italic* CO_2"
          multiline
          toolbarAriaLabel="Rich text formatting for text box"
          color={currentColor}
          colorMode="auto"
          onColorChange={(hex) => {
            void onStyle({ color: hex });
          }}
          fontFamily={fontFamily}
          onFontFamilyChange={onFontFamilyChange}
          fontSizePt={fontSizePt ?? text.font_size_pt}
          onFontSizeChange={(sz) => {
            onFontSizeChange?.(sz);
            void onStyle({ font_size_pt: sz });
          }}
          showTypographyControls
          onCommit={(v) => onStyle({ markup: v })}
        />
      )}

      {shape && shape.kind.kind === "callout_box" && (
        <>
          <RichMarkupField
            key={`${shape.id}-callout`}
            label="Title Badge"
            value={richTextToMarkup(shape.kind.top_badge)}
            placeholder="**e.** This work"
            toolbarAriaLabel="Rich text formatting for callout title badge"
            color=""
            colorMode="inline"
            fontFamily={fontFamily}
            onFontFamilyChange={onFontFamilyChange}
            fontSizePt={fontSizePt}
            onFontSizeChange={onFontSizeChange}
            showTypographyControls={hasExternalTypography}
            onCommit={(v) => onStyle({ title: v })}
          />
          <MarkupField
            key={`${shape.id}-callout-fill`}
            label="Fill"
            value={shape.kind.fill_hex ?? ""}
            placeholder="#eff6ff (empty = none)"
            onCommit={(v) => onStyle({ fill_hex: v })}
          />
        </>
      )}
      {shape && shape.kind.kind === "header_bar" && (
        <>
          <RichMarkupField
            key={`${shape.id}-header`}
            label="Header"
            value={richTextToMarkup(shape.kind.text)}
            placeholder="**Scope**"
            toolbarAriaLabel="Rich text formatting for header bar"
            color={currentColor}
            colorMode="auto"
            onColorChange={(hex) => {
              void onStyle({ color: hex });
            }}
            fontFamily={fontFamily}
            onFontFamilyChange={onFontFamilyChange}
            fontSizePt={fontSizePt}
            onFontSizeChange={onFontSizeChange}
            showTypographyControls={hasExternalTypography}
            onCommit={(v) => onStyle({ title: v })}
          />
          <MarkupField
            key={`${shape.id}-header-fill`}
            label="Fill"
            value={shape.kind.fill_hex}
            placeholder="#e5e7eb"
            onCommit={(v) => onStyle({ fill_hex: v })}
          />
        </>
      )}
      {stamp && (
        <MarkupField
          key={`${stamp.id}-label`}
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
