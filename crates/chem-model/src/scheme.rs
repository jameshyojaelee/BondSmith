//! First-class publication reaction-scheme primitives stored directly inside `SceneGraph`.
//!
//! Supports multi-panel publication schemes (*Nature Chemistry* / *JACS Au* style):
//! rich scientific text (`**bold**`, `*italic*`, `_{sub}` / `_2`, `^{sup}` / `^+`,
//! `{#hex|colored}`), straight/equilibrium/resonance/retrosynthetic/block/curved arrows,
//! chemistry stamps, translucent ring fills, ring-crossing generic bonds, and framing
//! callout boxes / header bars / arc brackets.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::ids::{ArrowId, AtomId, BondId, RingFillId, ShapeId, StampId, TextBoxId};
use crate::scene::{BondOrder, Point2D, SceneGraph};

const fn default_dagger_label() -> String {
    String::new()
}

fn default_black_hex() -> String {
    "#000000".to_owned()
}

const fn is_false(v: &bool) -> bool {
    !*v
}

const fn is_normal_script(s: &TextScript) -> bool {
    matches!(s, TextScript::Normal)
}

const fn default_font_size_pt() -> f64 {
    10.0
}

const fn default_scale() -> f64 {
    1.0
}

const fn default_ring_fill_opacity() -> f32 {
    0.25
}

const fn default_stroke_width_pt() -> f64 {
    0.75
}

/// Vertical script positioning for a [`RichRun`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TextScript {
    #[default]
    Normal,
    Sub,
    Super,
}

/// Horizontal text alignment for a [`TextBox`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TextAlign {
    #[default]
    Left,
    Center,
    Right,
}

/// A uniformly styled run inside a [`RichText`] paragraph.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct RichRun {
    pub text: String,
    #[serde(default, skip_serializing_if = "is_false")]
    pub bold: bool,
    #[serde(default, skip_serializing_if = "is_false")]
    pub italic: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub color: Option<String>,
    #[serde(default, skip_serializing_if = "is_normal_script")]
    pub script: TextScript,
}

impl RichRun {
    /// Creates an unstyled normal-script run.
    #[must_use]
    pub fn plain(text: impl Into<String>) -> Self {
        Self {
            text: text.into(),
            bold: false,
            italic: false,
            color: None,
            script: TextScript::Normal,
        }
    }

    fn matches_style(&self, style: &MarkupStyle) -> bool {
        self.bold == style.bold
            && self.italic == style.italic
            && self.color == style.color
            && self.script == style.script
    }
}

/// Styled scientific text composed of one or more [`RichRun`] spans.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct RichText {
    #[serde(default)]
    pub runs: Vec<RichRun>,
}

#[derive(Clone, Debug)]
struct MarkupStyle {
    bold: bool,
    italic: bool,
    color: Option<String>,
    script: TextScript,
}

impl Default for MarkupStyle {
    fn default() -> Self {
        Self {
            bold: false,
            italic: false,
            color: None,
            script: TextScript::Normal,
        }
    }
}

impl RichText {
    /// Creates a plain single-run [`RichText`] without parsing markup.
    #[must_use]
    pub fn plain(text: impl Into<String>) -> Self {
        let s = text.into();
        if s.is_empty() {
            Self { runs: Vec::new() }
        } else {
            Self {
                runs: vec![RichRun::plain(s)],
            }
        }
    }

    /// Concatenates the plain text across all runs.
    #[must_use]
    pub fn plain_text(&self) -> String {
        let mut out = String::new();
        for run in &self.runs {
            out.push_str(&run.text);
        }
        out
    }

    /// Returns `true` if there are no runs or all runs are empty.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.runs.iter().all(|r| r.text.is_empty())
    }

    /// Parses lightweight inline scientific markup into coalesced [`RichRun`]s.
    ///
    /// Supported syntax:
    /// - `***bold+italic***`, `**bold**`, and `*italic*`
    /// - `_{subscript}` or single-character shorthand `_2` / `_n`
    /// - `^{superscript}` or single-character shorthand `^+` / `^-` / `^–` / `^2` / `^•`
    /// - `{#RRGGBB|colored text}` (also `#RGB` / `#RRGGBBAA`), supporting nested markup inside
    ///
    /// Unmatched delimiters are emitted verbatim and never panic. Nesting deeper than
    /// `MAX_MARKUP_DEPTH` (16) is emitted verbatim in linear time.
    #[must_use]
    pub fn from_markup(input: &str) -> Self {
        let brace_match = precompute_brace_matches(input);
        let star_index = AsteriskIndex::build(input);
        let mut runs = Vec::new();
        let style = MarkupStyle::default();
        parse_markup_into(
            input,
            0,
            input.len(),
            &brace_match,
            &star_index,
            0,
            &style,
            &mut runs,
        );
        Self { runs }
    }
}

/// Maximum recursion depth for nested inline markup spans.
const MAX_MARKUP_DEPTH: usize = 16;

fn push_run_char(runs: &mut Vec<RichRun>, ch: char, style: &MarkupStyle) {
    if let Some(last) = runs.last_mut()
        && last.matches_style(style)
    {
        last.text.push(ch);
        return;
    }
    let mut text = String::new();
    text.push(ch);
    runs.push(RichRun {
        text,
        bold: style.bold,
        italic: style.italic,
        color: style.color.clone(),
        script: style.script,
    });
}

fn push_run_str(runs: &mut Vec<RichRun>, text: &str, style: &MarkupStyle) {
    if text.is_empty() {
        return;
    }
    if let Some(last) = runs.last_mut()
        && last.matches_style(style)
    {
        last.text.push_str(text);
        return;
    }
    runs.push(RichRun {
        text: text.to_owned(),
        bold: style.bold,
        italic: style.italic,
        color: style.color.clone(),
        script: style.script,
    });
}

/// Pre-computes matching `}` byte indices for every `{` in a single `O(N)` pass.
/// Unmatched `{` positions hold `usize::MAX`.
fn precompute_brace_matches(input: &str) -> Vec<usize> {
    let mut matches = vec![usize::MAX; input.len()];
    let mut stack: Vec<usize> = Vec::new();
    for (idx, ch) in input.char_indices() {
        match ch {
            '{' => stack.push(idx),
            '}' => {
                if let Some(open) = stack.pop() {
                    matches[open] = idx;
                }
            }
            _ => {}
        }
    }
    matches
}

/// Pre-computes the next byte index of an exact maximal `*` run of length 1, 2, or 3 starting
/// at or after each byte position in a single `O(N)` pass, eliminating quadratic rescanning on
/// unmatched or longer asterisk runs (e.g. `****`).
struct AsteriskIndex {
    next_1: Vec<usize>,
    next_2: Vec<usize>,
    next_3: Vec<usize>,
}

impl AsteriskIndex {
    fn build(input: &str) -> Self {
        let bytes = input.as_bytes();
        if !bytes.contains(&b'*') {
            return Self {
                next_1: Vec::new(),
                next_2: Vec::new(),
                next_3: Vec::new(),
            };
        }
        let n = bytes.len();
        let mut next_1 = vec![usize::MAX; n + 1];
        let mut next_2 = vec![usize::MAX; n + 1];
        let mut next_3 = vec![usize::MAX; n + 1];

        let mut cur1 = usize::MAX;
        let mut cur2 = usize::MAX;
        let mut cur3 = usize::MAX;

        let mut i = n;
        while i > 0 {
            if bytes[i - 1] == b'*' {
                let run_end = i;
                while i > 0 && bytes[i - 1] == b'*' {
                    i -= 1;
                }
                let run_start = i;
                let run_len = run_end - run_start;
                for pos in (run_start + 1)..run_end {
                    next_1[pos] = cur1;
                    next_2[pos] = cur2;
                    next_3[pos] = cur3;
                }
                match run_len {
                    1 => cur1 = run_start,
                    2 => cur2 = run_start,
                    3 => cur3 = run_start,
                    _ => {}
                }
                next_1[run_start] = cur1;
                next_2[run_start] = cur2;
                next_3[run_start] = cur3;
            } else {
                i -= 1;
                next_1[i] = cur1;
                next_2[i] = cur2;
                next_3[i] = cur3;
            }
        }
        Self {
            next_1,
            next_2,
            next_3,
        }
    }

    /// Returns the byte index in `input` of the first exact `count`-asterisk run at or after
    /// `search_start` that lies strictly within `[search_start, end]`.
    #[inline]
    fn find_exact(&self, search_start: usize, end: usize, count: usize) -> Option<usize> {
        let table = match count {
            1 => &self.next_1,
            2 => &self.next_2,
            3 => &self.next_3,
            _ => return None,
        };
        if table.is_empty() || search_start >= table.len() {
            return None;
        }
        let pos = table[search_start];
        if pos.checked_add(count).is_some_and(|e| e <= end) {
            Some(pos)
        } else {
            None
        }
    }
}

fn is_valid_hex_color(s: &str) -> bool {
    let Some(hex) = s.strip_prefix('#') else {
        return false;
    };
    matches!(hex.len(), 3 | 6 | 8) && hex.bytes().all(|b| b.is_ascii_hexdigit())
}

fn is_short_script_char(ch: char) -> bool {
    ch.is_ascii_alphanumeric() || matches!(ch, '+' | '-' | '−' | '–' | '•' | '·' | '*')
}

#[allow(clippy::too_many_arguments)]
fn parse_markup_into(
    input: &str,
    start: usize,
    end: usize,
    brace_match: &[usize],
    star_index: &AsteriskIndex,
    depth: usize,
    style: &MarkupStyle,
    runs: &mut Vec<RichRun>,
) {
    if start >= end {
        return;
    }
    if depth >= MAX_MARKUP_DEPTH {
        push_run_str(runs, &input[start..end], style);
        return;
    }

    let bytes = input.as_bytes();
    let mut i = start;

    while i < end {
        let rest = &input[i..end];

        // Bold + Italic: ***...*** (handled before **...**)
        if rest.starts_with("***")
            && !rest.starts_with("****")
            && let Some(close_pos) = star_index.find_exact(i + 3, end, 3)
            && close_pos > i + 3
        {
            let mut inner = style.clone();
            inner.bold = true;
            inner.italic = true;
            parse_markup_into(
                input,
                i + 3,
                close_pos,
                brace_match,
                star_index,
                depth + 1,
                &inner,
                runs,
            );
            i = close_pos + 3;
            continue;
        }

        // Bold: **...**
        if rest.starts_with("**")
            && !rest.starts_with("***")
            && let Some(close_pos) = star_index.find_exact(i + 2, end, 2)
            && close_pos > i + 2
        {
            let mut inner = style.clone();
            inner.bold = true;
            parse_markup_into(
                input,
                i + 2,
                close_pos,
                brace_match,
                star_index,
                depth + 1,
                &inner,
                runs,
            );
            i = close_pos + 2;
            continue;
        }

        // Italic: *...* (single asterisk, not followed by another asterisk)
        if bytes[i] == b'*'
            && !rest.starts_with("**")
            && let Some(close_pos) = star_index.find_exact(i + 1, end, 1)
            && close_pos > i + 1
        {
            let mut inner = style.clone();
            inner.italic = true;
            parse_markup_into(
                input,
                i + 1,
                close_pos,
                brace_match,
                star_index,
                depth + 1,
                &inner,
                runs,
            );
            i = close_pos + 1;
            continue;
        }

        // Colored span: {#hex|...}
        if bytes[i] == b'{' && rest.starts_with("{#") {
            let close = brace_match[i];
            if close < end
                && let Some((hex, _)) = input[i + 1..close].split_once('|')
                && is_valid_hex_color(hex)
            {
                let body_start = i + 1 + hex.len() + 1;
                let mut inner = style.clone();
                inner.color = Some(hex.to_owned());
                parse_markup_into(
                    input,
                    body_start,
                    close,
                    brace_match,
                    star_index,
                    depth + 1,
                    &inner,
                    runs,
                );
                i = close + 1;
                continue;
            }
        }

        // Subscript / Superscript: _{...} / ^{...} or single-char shorthand _2 / ^+
        if bytes[i] == b'_' || bytes[i] == b'^' {
            let script = if bytes[i] == b'_' {
                TextScript::Sub
            } else {
                TextScript::Super
            };
            let after = &rest[1..];
            if after.starts_with('{') {
                let open = i + 1;
                let close = brace_match[open];
                if close < end {
                    let mut inner = style.clone();
                    inner.script = script;
                    parse_markup_into(
                        input,
                        open + 1,
                        close,
                        brace_match,
                        star_index,
                        depth + 1,
                        &inner,
                        runs,
                    );
                    i = close + 1;
                    continue;
                }
            } else if let Some(ch) = after.chars().next()
                && is_short_script_char(ch)
            {
                let mut inner = style.clone();
                inner.script = script;
                push_run_char(runs, ch, &inner);
                i += 1 + ch.len_utf8();
                continue;
            }
        }

        let ch = rest.chars().next().expect("i < end");
        push_run_char(runs, ch, style);
        i += ch.len_utf8();
    }
}

/// Positioned rich-text annotation box (conditions, yields, panel titles, legends).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct TextBox {
    pub id: TextBoxId,
    pub pos: Point2D,
    pub content: RichText,
    #[serde(default = "default_font_size_pt")]
    pub font_size_pt: f64,
    #[serde(default)]
    pub align: TextAlign,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bg_fill_hex: Option<String>,
    #[serde(default)]
    pub padding_pt: f64,
}

/// Reaction or mechanism arrow style.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ArrowKind {
    #[default]
    Straight,
    Equilibrium,
    Resonance,
    Retrosynthetic,
    BlockWide,
    CurvedMechanism,
    CurvedByproduct,
    CurvedFishhook,
}

/// Reaction or electron-pushing arrow with optional condition labels above and below.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SchemeArrow {
    pub id: ArrowId,
    #[serde(default)]
    pub kind: ArrowKind,
    pub start: Point2D,
    pub end: Point2D,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub control: Option<Point2D>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub color: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub width_pt: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fill_hex: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub above_label: Option<RichText>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub below_label: Option<RichText>,
    #[serde(default)]
    pub above_offset_pt: f64,
    #[serde(default)]
    pub below_offset_pt: f64,
}

/// Built-in vector chemistry stamp glyph.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ChemStampKind {
    PhotoCatCycle,
    LightbulbHv,
    RadicalDot,
    PlusSign,
    MinusSign,
    DeltaHeat,
}

/// Positioned vector chemistry symbol stamp (photoredox icon, `hν`, `+`, `Δ`, radical dot).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ChemStamp {
    pub id: StampId,
    pub kind: ChemStampKind,
    pub pos: Point2D,
    #[serde(default = "default_scale")]
    pub scale: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub color: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fill_hex: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub label: Option<String>,
}

/// Translucent shaded fill over a cycle of scene atoms (aromatic/heterocyclic highlight).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RingFill {
    pub id: RingFillId,
    pub atom_ids: Vec<AtomId>,
    pub fill_hex: String,
    #[serde(default = "default_ring_fill_opacity")]
    pub opacity: f32,
}

/// Markush / ring-crossing substituent bond anchored to the centroid/interior of a ring.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RingCrossingBond {
    pub id: BondId,
    pub ring_atom_ids: Vec<AtomId>,
    pub external_atom: AtomId,
    #[serde(default)]
    pub order: BondOrder,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub color: Option<String>,
}

/// Framing, callout, or grouping graphic shape for multi-panel reaction schemes.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum SchemeShapeKind {
    CalloutBox {
        min: Point2D,
        max: Point2D,
        stroke_hex: String,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        fill_hex: Option<String>,
        #[serde(default = "default_stroke_width_pt")]
        stroke_width_pt: f64,
        #[serde(default)]
        corner_radius_pt: f64,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        top_badge: Option<RichText>,
    },
    HeaderBar {
        min: Point2D,
        max: Point2D,
        fill_hex: String,
        text: RichText,
    },
    ArcBracket {
        center: Point2D,
        radius_pt: f64,
        start_deg: f64,
        end_deg: f64,
        stroke_hex: String,
        #[serde(default = "default_stroke_width_pt")]
        stroke_width_pt: f64,
    },
}

/// A framed callout, header bar, or arc bracket in a [`crate::SceneGraph`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SchemeShape {
    pub id: ShapeId,
    pub kind: SchemeShapeKind,
}

/// Extended reaction-arrow styles (`NoReaction` crossed-out `X`, `Dashed` theoretical/planned
/// step, `Convergent` multi-branch synthesis, and `UnequalEquilibrium` biased reversible step)
/// preserved across `.cdx` / `SceneGraph` interchange without breaking legacy exhaustive matchers.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ExtendedArrowKind {
    NoReaction,
    Dashed,
    Convergent,
    UnequalEquilibrium,
}

/// Extended chemical bracket shapes (`[...]‡` transition-state brackets and `[...]⁺/⁻` charged
/// complex brackets) preserved across `.cdx` / `SceneGraph` interchange.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum ExtendedShapeKind {
    TransitionStateBracket {
        min: Point2D,
        max: Point2D,
        #[serde(default = "default_black_hex")]
        stroke_hex: String,
        #[serde(default = "default_stroke_width_pt")]
        stroke_width_pt: f64,
        #[serde(default = "default_dagger_label", skip_serializing_if = "String::is_empty")]
        dagger_label: String,
    },
    ChargedBracket {
        min: Point2D,
        max: Point2D,
        charge_label: String,
        #[serde(default = "default_black_hex")]
        stroke_hex: String,
        #[serde(default = "default_stroke_width_pt")]
        stroke_width_pt: f64,
    },
}

/// Positioned extended bracket shape stored in `SceneGraph::style_overrides.extra`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ExtendedSchemeShape {
    pub id: ShapeId,
    pub kind: ExtendedShapeKind,
}

/// `style_overrides.extra` key storing per-arrow [`ExtendedArrowKind`] annotations.
pub const EXTRA_EXTENDED_ARROW_KINDS_KEY: &str = "extended_arrow_kinds";
/// `style_overrides.extra` key storing [`ExtendedSchemeShape`] bracket annotations.
pub const EXTRA_EXTENDED_SHAPES_KEY: &str = "extended_shapes";

/// Reads per-arrow [`ExtendedArrowKind`] annotations from `scene.style_overrides.extra`.
#[must_use]
pub fn scene_extended_arrow_kinds(scene: &SceneGraph) -> BTreeMap<ArrowId, ExtendedArrowKind> {
    scene
        .style_overrides
        .extra
        .get(EXTRA_EXTENDED_ARROW_KINDS_KEY)
        .and_then(|v| serde_json::from_value(v.clone()).ok())
        .unwrap_or_default()
}

/// Stores per-arrow [`ExtendedArrowKind`] annotations on `scene.style_overrides.extra`.
pub fn set_scene_extended_arrow_kinds(
    scene: &mut SceneGraph,
    styles: &BTreeMap<ArrowId, ExtendedArrowKind>,
) {
    if styles.is_empty() {
        scene
            .style_overrides
            .extra
            .remove(EXTRA_EXTENDED_ARROW_KINDS_KEY);
    } else if let Ok(val) = serde_json::to_value(styles) {
        scene
            .style_overrides
            .extra
            .insert(EXTRA_EXTENDED_ARROW_KINDS_KEY.to_owned(), val);
    }
}

/// Tags a single [`ArrowId`] on `scene` with an [`ExtendedArrowKind`].
pub fn set_arrow_extended_kind(scene: &mut SceneGraph, arrow_id: ArrowId, kind: ExtendedArrowKind) {
    let mut map = scene_extended_arrow_kinds(scene);
    map.insert(arrow_id, kind);
    set_scene_extended_arrow_kinds(scene, &map);
}

/// Reads [`ExtendedSchemeShape`] annotations (`TransitionStateBracket`, `ChargedBracket`) from
/// `scene.style_overrides.extra`.
#[must_use]
pub fn scene_extended_shapes(scene: &SceneGraph) -> Vec<ExtendedSchemeShape> {
    scene
        .style_overrides
        .extra
        .get(EXTRA_EXTENDED_SHAPES_KEY)
        .and_then(|v| serde_json::from_value(v.clone()).ok())
        .unwrap_or_default()
}

/// Stores [`ExtendedSchemeShape`] annotations on `scene.style_overrides.extra`.
pub fn set_scene_extended_shapes(scene: &mut SceneGraph, shapes: &[ExtendedSchemeShape]) {
    if shapes.is_empty() {
        scene
            .style_overrides
            .extra
            .remove(EXTRA_EXTENDED_SHAPES_KEY);
    } else if let Ok(val) = serde_json::to_value(shapes) {
        scene
            .style_overrides
            .extra
            .insert(EXTRA_EXTENDED_SHAPES_KEY.to_owned(), val);
    }
}
