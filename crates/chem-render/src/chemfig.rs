//! LaTeX export of a [`SceneGraph`]: editable `chemfig` source ([`export_chemfig`]) and an exact
//! standalone TikZ figure ([`export_tikz_standalone`]).
//!
//! # `chemfig`
//!
//! Every connected fragment becomes one `\chemfig{...}`. A spanning tree of the bond graph is
//! written as nested branches with absolute bond angles (`-[:30]`), and each remaining bond closes
//! a ring through a uniquely named pair of hooks (`?[r1]`). Tree edges are chosen so that wedges,
//! multiple bonds, and styled bonds stay in the tree and hooks are plain single bonds whenever the
//! ring contains one. Scene and `chemfig` coordinates are both y-up, so stereochemistry is
//! preserved without mirroring: a wedge leaving its narrow end is `<` / `<:` and the same bond
//! traversed from its wide end is `>` / `>:`.
//!
//! Scenes with reaction arrows become `\schemestart ... \arrow{->[above][below]} ... \schemestop`.
//! Fragments and text drawn directly above or below an arrow turn into its conditions, and text
//! under a fragment turns into its `\chemname`. Branched and cyclic schemes use named compounds.
//!
//! `chemfig` has no counterpart for curved electron arrows, callout shapes, stamps, ring fills, and
//! radical lobes. They are listed in a trailing comment instead of being dropped silently; the TikZ
//! export draws all of them.
//!
//! # Errors
//!
//! Both exporters return source text. A scene rejected by [`SceneGraph::validate`] yields a source
//! file that contains only a comment with the reason, so callers that need a typed error should
//! validate first.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

use chem_layout::{
    DisplayLine, DisplayPolygon, DisplayScene, DisplayVectorPath, FontFamilyId, FontRegistry,
    LayoutOptions, LineCap, PathVerb, RingCycle, VectorPathLayer, compile_scene, find_small_rings,
    invert_formula_rtl, median_bond_length_pt, parse_hex_rgba,
};
use chem_model::import::DEFAULT_IMPORT_BOND_LENGTH_PT;
use chem_model::{
    ArrowKind, AtomId, BondOrder, BondStereo, ChemStampKind, DoubleBondOffset, JournalStyle,
    Point2D, RichRun, RichText, SceneAtom, SceneBond, SceneGraph, SchemeArrow, SuperatomGroup,
    TextAlign, TextBox, TextScript,
};

/// Options for [`export_chemfig`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ChemfigOptions {
    /// Emit a complete compilable document instead of a fragment for an existing one.
    pub standalone: bool,
    /// Emit a `\setchemfig{...}` line that reproduces the scene's bond length and line weights.
    /// Disable it to inherit the settings of the surrounding document.
    pub include_settings: bool,
    /// Carry over explicit atom, bond, arrow, and text colors.
    pub include_colors: bool,
}

impl Default for ChemfigOptions {
    fn default() -> Self {
        Self {
            standalone: false,
            include_settings: true,
            include_colors: true,
        }
    }
}

/// `compound sep` written by `include_settings`; numerically the `chemfig` default (5 em) at 10 pt.
const COMPOUND_SEP_PT: f64 = 50.0;
/// `arrow offset` written by `include_settings`, and the `chemfig` default at 10 pt.
const ARROW_OFFSET_PT: f64 = 6.0;
const DEFAULT_ARROW_OFFSET_PT: f64 = 10.0;
/// Mean glyph width at the 10 pt document font, used to keep arrows longer than their labels.
const LABEL_CHAR_WIDTH_PT: f64 = 5.2;

// =================================================================================================
// LaTeX escaping
// =================================================================================================

/// Escapes arbitrary text for LaTeX text mode.
///
/// Handles the reserved characters (`# $ % & _ { } ~ ^ \`), the characters that the default OT1
/// encoding misprints (`< > |`), and the Unicode symbols common in reaction conditions. Control
/// characters are removed and line breaks become spaces. Other characters pass through unchanged.
#[must_use]
pub fn escape_latex(text: &str) -> String {
    let mut out = String::with_capacity(text.len() + 8);
    for ch in text.chars() {
        match ch {
            '#' | '$' | '%' | '&' | '_' | '{' | '}' => {
                out.push('\\');
                out.push(ch);
            }
            '\\' => out.push_str("\\textbackslash{}"),
            '~' => out.push_str("\\textasciitilde{}"),
            '^' => out.push_str("\\textasciicircum{}"),
            '<' | '>' | '|' => {
                let _ = write!(out, "\\ensuremath{{{ch}}}");
            }
            '\n' | '\r' | '\t' | '\u{2009}' | '\u{202F}' => out.push(' '),
            '\u{A0}' => out.push('~'),
            '\u{2013}' => out.push_str("--"),
            '\u{2014}' => out.push_str("---"),
            '\u{2018}' => out.push('`'),
            '\u{2019}' => out.push('\''),
            '\u{201C}' => out.push_str("``"),
            '\u{201D}' => out.push_str("''"),
            '\u{2026}' => out.push_str("\\dots{}"),
            '\u{C5}' | '\u{212B}' => out.push_str("\\AA{}"),
            '\u{200B}' | '\u{FEFF}' => {}
            c if c.is_control() => {}
            c => match unicode_math(c) {
                Some(cmd) => {
                    let _ = write!(out, "\\ensuremath{{{cmd}}}");
                }
                None => out.push(c),
            },
        }
    }
    out
}

/// Math-mode command of a Unicode symbol. Script forms carry their own empty nucleus so that they
/// can follow another script without a "double superscript" error.
fn unicode_math(ch: char) -> Option<&'static str> {
    Some(match ch {
        '\u{2212}' => "-",
        '\u{B0}' => "{}^\\circ",
        '\u{2032}' => "{}'",
        '\u{2033}' => "{}''",
        '\u{B7}' | '\u{22C5}' => "\\cdot",
        '\u{2022}' => "\\bullet",
        '\u{D7}' => "\\times",
        '\u{B1}' => "\\pm",
        '\u{2192}' => "\\rightarrow",
        '\u{2190}' => "\\leftarrow",
        '\u{2194}' => "\\leftrightarrow",
        '\u{21CC}' => "\\rightleftharpoons",
        '\u{2264}' => "\\leq",
        '\u{2265}' => "\\geq",
        '\u{2248}' => "\\approx",
        '\u{223C}' => "\\sim",
        '\u{2020}' => "\\dagger",
        '\u{2021}' => "\\ddagger",
        '\u{221E}' => "\\infty",
        '\u{2080}' => "{}_0",
        '\u{2081}' => "{}_1",
        '\u{2082}' => "{}_2",
        '\u{2083}' => "{}_3",
        '\u{2084}' => "{}_4",
        '\u{2085}' => "{}_5",
        '\u{2086}' => "{}_6",
        '\u{2087}' => "{}_7",
        '\u{2088}' => "{}_8",
        '\u{2089}' => "{}_9",
        '\u{2070}' => "{}^0",
        '\u{B9}' => "{}^1",
        '\u{B2}' => "{}^2",
        '\u{B3}' => "{}^3",
        '\u{2074}' => "{}^4",
        '\u{2075}' => "{}^5",
        '\u{2076}' => "{}^6",
        '\u{2077}' => "{}^7",
        '\u{2078}' => "{}^8",
        '\u{2079}' => "{}^9",
        '\u{207A}' => "{}^+",
        '\u{207B}' => "{}^-",
        'α' => "\\alpha",
        'β' => "\\beta",
        'γ' => "\\gamma",
        'δ' => "\\delta",
        'ε' => "\\varepsilon",
        'ζ' => "\\zeta",
        'η' => "\\eta",
        'θ' => "\\theta",
        'κ' => "\\kappa",
        'λ' => "\\lambda",
        'μ' | '\u{B5}' => "\\mu",
        'ν' => "\\nu",
        'ξ' => "\\xi",
        'π' => "\\pi",
        'ρ' => "\\rho",
        'σ' => "\\sigma",
        'τ' => "\\tau",
        'φ' => "\\varphi",
        'χ' => "\\chi",
        'ψ' => "\\psi",
        'ω' => "\\omega",
        'Γ' => "\\Gamma",
        'Δ' | '\u{2206}' => "\\Delta",
        'Θ' => "\\Theta",
        'Λ' => "\\Lambda",
        'Π' => "\\Pi",
        'Σ' => "\\Sigma",
        'Φ' => "\\Phi",
        'Ψ' => "\\Psi",
        'Ω' | '\u{2126}' => "\\Omega",
        _ => return None,
    })
}

/// Typesets a chemical formula for the inside of a `chemfig` atom, which is math mode with an
/// upright font: digits become subscripts and everything but letters and brackets is boxed text.
fn formula_math(formula: &str) -> String {
    let mut out = String::new();
    let mut chars = formula.chars().peekable();
    let subscript_digit = |c: char| match c {
        '0'..='9' => Some(c),
        '\u{2080}'..='\u{2089}' => char::from_digit(c as u32 - 0x2080, 10),
        _ => None,
    };
    let is_plain = |c: char| c.is_ascii_alphabetic() || matches!(c, '(' | ')' | '[' | ']');
    while let Some(&ch) = chars.peek() {
        if is_plain(ch) {
            out.push(ch);
            chars.next();
        } else if subscript_digit(ch).is_some() {
            let mut digits = String::new();
            while let Some(d) = chars.peek().copied().and_then(subscript_digit) {
                digits.push(d);
                chars.next();
            }
            let _ = if digits.len() == 1 {
                write!(out, "_{digits}")
            } else {
                write!(out, "_{{{digits}}}")
            };
        } else if ch == '+' || ch == '\u{2212}' {
            out.push_str(if ch == '+' { "{+}" } else { "{-}" });
            chars.next();
        } else {
            let mut text = String::new();
            while let Some(&c) = chars.peek() {
                if is_plain(c) || subscript_digit(c).is_some() || c == '+' || c == '\u{2212}' {
                    break;
                }
                text.push(c);
                chars.next();
            }
            let escaped = escape_latex(&text);
            if !escaped.is_empty() {
                let _ = write!(out, "\\mbox{{{escaped}}}");
            }
        }
    }
    out
}

/// `true` when `chemfig` reads `code` as a single atom without protective braces (`N`, `Cl`, `H_2`).
fn is_bare_atom(code: &str) -> bool {
    let mut chars = code.chars();
    if !chars.next().is_some_and(|c| c.is_ascii_uppercase()) {
        return false;
    }
    let rest = chars.as_str().trim_start_matches(|c: char| c.is_ascii_lowercase());
    match rest.strip_prefix('_') {
        Some(digit) => digit.len() == 1 && digit.as_bytes()[0].is_ascii_digit(),
        None => rest.is_empty(),
    }
}

fn hex_rgb(hex: Option<&str>) -> Option<[u8; 3]> {
    let [r, g, b, _] = parse_hex_rgba(hex?)?.to_be_bytes();
    Some([r, g, b])
}

/// Inline `xcolor` expression usable as a TikZ option value.
fn tikz_color([r, g, b]: [u8; 3]) -> String {
    if [r, g, b] == [0, 0, 0] {
        "black".to_owned()
    } else {
        format!("{{rgb,255:red,{r};green,{g};blue,{b}}}")
    }
}

/// Styled text split into LaTeX lines (one entry per line of the source text).
fn rich_text_lines(text: &RichText, colors: bool) -> Vec<String> {
    let mut lines = vec![String::new()];
    for run in &text.runs {
        for (i, piece) in run.text.split('\n').enumerate() {
            if i > 0 {
                lines.push(String::new());
            }
            if let Some(line) = lines.last_mut() {
                push_run(line, run, piece, colors);
            }
        }
    }
    lines.retain(|l| !l.trim().is_empty());
    lines
}

fn push_run(line: &mut String, run: &RichRun, piece: &str, colors: bool) {
    if piece.is_empty() {
        return;
    }
    let mut code = escape_latex(piece);
    if run.italic {
        code = format!("\\textit{{{code}}}");
    }
    if run.bold {
        code = format!("\\textbf{{{code}}}");
    }
    match run.script {
        TextScript::Normal => {}
        TextScript::Sub => code = format!("\\textsubscript{{{code}}}"),
        TextScript::Super => code = format!("\\textsuperscript{{{code}}}"),
    }
    if colors && let Some([r, g, b]) = hex_rgb(run.color.as_deref()) {
        code = format!("\\textcolor[HTML]{{{r:02X}{g:02X}{b:02X}}}{{{code}}}");
    }
    line.push_str(&code);
}

fn stack_lines(lines: &[String]) -> String {
    match lines {
        [] => String::new(),
        [one] => one.clone(),
        // `\\` would take a following `[` or `*` as its own argument.
        many => format!("\\shortstack{{{}}}", many.join("\\\\{}")),
    }
}

fn plain_text(text: &RichText) -> String {
    text.runs.iter().map(|r| r.text.as_str()).collect()
}

/// Single line that is safe to place after a `%`.
fn comment_text(text: &str) -> String {
    text.split_whitespace()
        .collect::<Vec<_>>()
        .join(" ")
        .chars()
        .filter(|c| !c.is_control())
        .take(200)
        .collect()
}

/// Fixed-point number without trailing zeros or a negative zero.
fn num(value: f64, decimals: usize) -> String {
    let mut s = format!("{value:.decimals$}");
    if s.contains('.') {
        s.truncate(s.trim_end_matches('0').trim_end_matches('.').len());
    }
    if s == "-0" { "0".to_owned() } else { s }
}

// =================================================================================================
// Molecular graph
// =================================================================================================

/// An atom label split into `chemfig` atoms, so that bonds can name the one they attach to.
#[derive(Clone, Debug)]
struct Label {
    parts: Vec<String>,
    /// 1-based index of the part that carries the bonds.
    anchor: usize,
    outline: LabelOutline,
}

/// Document font size assumed when label sizes (em) are compared with bond lengths.
const FONT_SIZE_PT: f64 = 10.0;

/// Estimated glyph boxes `[x0, y0, x1, y1]` of a label, in em relative to the anchor's center.
///
/// `chemfig` stops a bond at the box of the atom it attaches to and lets it run through the rest
/// of the label (the `H` of a ring `NH`). These boxes say how much further it has to stop.
#[derive(Clone, Debug, Default)]
struct LabelOutline {
    anchor: [f64; 4],
    others: Vec<[f64; 4]>,
}

impl LabelOutline {
    /// Distance from the anchor's center to where a ray leaves the anchor, and the additional
    /// distance to where it leaves the rest of the label.
    fn exit(&self, dx: f64, dy: f64) -> (f64, f64) {
        let leave = |b: &[f64; 4]| -> Option<f64> {
            let (mut enter, mut exit) = (0.0_f64, f64::MAX);
            for (d, lo, hi) in [(dx, b[0], b[2]), (dy, b[1], b[3])] {
                if d.abs() < 1e-9 {
                    if lo > 0.0 || hi < 0.0 {
                        return None;
                    }
                } else {
                    let (t0, t1) = (lo / d, hi / d);
                    enter = enter.max(t0.min(t1));
                    exit = exit.min(t0.max(t1));
                }
            }
            (exit > enter && exit < f64::MAX).then_some(exit)
        };
        let own = leave(&self.anchor).unwrap_or(0.0);
        let all = self.others.iter().filter_map(leave).fold(own, f64::max);
        (own, all - own)
    }
}

/// Lays estimated glyph boxes side by side.
#[derive(Default)]
struct OutlineBuilder {
    cursor: f64,
    boxes: Vec<[f64; 4]>,
}

impl OutlineBuilder {
    const SCRIPT: f64 = 0.7;

    /// Advance width in em of a typical serif text font.
    fn advance(c: char) -> f64 {
        match c {
            'M' | 'W' | 'm' => 0.92,
            'I' | 'i' | 'j' | 'l' | 'f' | 't' | 'r' | 's' | '(' | ')' | '[' | ']' | ' ' => 0.37,
            '+' | '-' | '\u{2212}' => 0.78,
            c if c.is_uppercase() => 0.74,
            _ => 0.5,
        }
    }

    fn push(&mut self, c: char, size: f64, y0: f64, y1: f64) {
        // Slightly larger than the ink, so that bonds do not graze a glyph.
        const PAD: f64 = 0.05;
        let width = Self::advance(c) * size;
        self.boxes
            .push([self.cursor - PAD, y0 - PAD, self.cursor + width + PAD, y1 + PAD]);
        self.cursor += width;
    }

    /// Formula text, with digits as subscripts. Heights are relative to the middle of a capital.
    fn formula(&mut self, text: &str) {
        for c in text.chars() {
            if c.is_ascii_digit() || ('\u{2080}'..='\u{2089}').contains(&c) {
                self.push('0', Self::SCRIPT, -0.49, -0.04);
            } else {
                self.push(c, 1.0, -0.34, 0.34);
            }
        }
    }

    fn superscript(&mut self, text: &str) {
        for c in text.chars() {
            self.push(c, Self::SCRIPT, 0.02, 0.47);
        }
    }

    /// Splits off the boxes in `range` as the anchor and centers everything on them.
    fn finish(self, range: std::ops::Range<usize>) -> LabelOutline {
        let mut anchor = [f64::MAX, f64::MAX, f64::MIN, f64::MIN];
        for b in &self.boxes[range.clone()] {
            anchor = [
                anchor[0].min(b[0]),
                anchor[1].min(b[1]),
                anchor[2].max(b[2]),
                anchor[3].max(b[3]),
            ];
        }
        if range.is_empty() {
            return LabelOutline::default();
        }
        let (cx, cy) = (0.5 * (anchor[0] + anchor[2]), 0.5 * (anchor[1] + anchor[3]));
        let center = |b: &[f64; 4]| [b[0] - cx, b[1] - cy, b[2] - cx, b[3] - cy];
        LabelOutline {
            anchor: center(&anchor),
            others: self
                .boxes
                .iter()
                .enumerate()
                .filter(|(i, _)| !range.contains(i))
                .map(|(_, b)| center(b))
                .collect(),
        }
    }
}

#[derive(Clone, Debug)]
struct Node {
    pos: Point2D,
    label: Option<Label>,
}

/// A drawable bond between two nodes.
#[derive(Clone, Debug)]
struct Edge {
    a: usize,
    b: usize,
    /// `chemfig` bond symbol when drawn from `a` to `b`, and from `b` to `a`.
    forward: &'static str,
    backward: &'static str,
    tikz: Vec<String>,
    /// Edges with a higher priority are kept in the spanning tree in preference to lower ones.
    priority: u8,
}

/// Line weights and gaps (pt) of the scene's style sheet.
#[derive(Clone, Copy, Debug)]
struct Metrics {
    line_width: f64,
    bold_width: f64,
    double_sep: f64,
    hash_spacing: f64,
    bond_offset: f64,
}

impl Metrics {
    fn new(scene: &SceneGraph, style: &JournalStyle) -> Self {
        let (g, ov) = (&style.geometry, &scene.style_overrides);
        let percent = ov.double_bond_spacing_pct.unwrap_or(g.double_bond_spacing_pct);
        Self {
            line_width: ov.plain_line_width_pt.unwrap_or(g.plain_line_width_pt),
            bold_width: ov.bold_wedge_width_pt.unwrap_or(g.bold_wedge_width_pt),
            // Relative to the bond length of the style, not of the drawing, as on screen.
            double_sep: ov.fixed_bond_length_pt.unwrap_or(g.fixed_bond_length_pt) * percent / 100.0,
            hash_spacing: ov.hash_spacing_pt.unwrap_or(g.hash_spacing_pt),
            bond_offset: ov.margin_width_pt.unwrap_or(g.margin_width_pt),
        }
    }

    fn bold_option(&self) -> String {
        format!("line width={}bp", num(self.bold_width, 2))
    }

    fn dash_option(&self) -> String {
        let on = 3.0 * self.line_width;
        format!("dash pattern=on {}bp off {}bp", num(on, 2), num(0.8 * on, 2))
    }
}

/// TikZ libraries that the emitted code depends on.
#[derive(Clone, Copy, Debug, Default)]
struct Libraries {
    path_morphing: bool,
    arrows_meta: bool,
}

struct MolGraph {
    nodes: Vec<Node>,
    edges: Vec<Edge>,
    /// Node indices of each connected fragment, ordered by first node.
    fragments: Vec<Vec<usize>>,
    /// Median bond length; the `atom sep` that bond lengths are expressed in.
    unit: f64,
    metrics: Metrics,
    uses_wavy: bool,
    /// Aromatic bonds without a valid alternating assignment, drawn dashed.
    delocalized: usize,
}

fn total_hydrogens(atom: &SceneAtom) -> u16 {
    u16::from(atom.implicit_h) + u16::from(atom.explicit_h)
}

/// Splits `text` into `(before, anchor, after)`: the first element-like token attaches the bond of
/// a left-to-right label, the last one that of a reversed label. Balanced leading (LTR) or
/// trailing (RTL) parenthesized substituent groups such as `(CH3)3` in `(CH3)3C` are skipped so
/// bonds attach to the anchor atom rather than `"("` or `")"`.
fn split_anchor(text: &str, rtl: bool) -> (&str, &str, &str) {
    let starts: Vec<usize> = text.char_indices().map(|(i, _)| i).collect();
    if starts.len() <= 1 {
        return ("", text, "");
    }
    let n = starts.len();
    let is_digit = |c: char| c.is_ascii_digit() || ('\u{2080}'..='\u{2089}').contains(&c);
    let char_at = |k: usize| starts.get(k).and_then(|&i| text[i..].chars().next());
    let is_lower = |k: usize| char_at(k).is_some_and(|c| c.is_ascii_lowercase());
    let is_upper = |k: usize| char_at(k).is_some_and(|c| c.is_ascii_uppercase());
    let start = if rtl {
        // Skip trailing balanced `(...)` substituent groups + multipliers (e.g. `B(OH)2` -> `B`).
        let mut limit = n;
        loop {
            let mut probe = limit;
            while probe > 0 && char_at(probe - 1).is_some_and(is_digit) {
                probe -= 1;
            }
            if probe > 0 && char_at(probe - 1) == Some(')') {
                let mut depth = 0usize;
                let mut scan = probe;
                let mut matched = None;
                while scan > 0 {
                    scan -= 1;
                    match char_at(scan) {
                        Some(')') => depth += 1,
                        Some('(') => {
                            depth -= 1;
                            if depth == 0 {
                                matched = Some(scan);
                                break;
                            }
                        }
                        _ => {}
                    }
                }
                if let Some(open) = matched
                    && open > 0
                {
                    limit = open;
                    continue;
                }
            }
            break;
        }
        // Last token: digits belong to the letters before them.
        let mut k = limit - 1;
        while k > 0 && char_at(k).is_some_and(is_digit) {
            k -= 1;
        }
        if char_at(k) == Some(')')
            && let Some(pos) = (0..k).rev().find(|&j| is_upper(j) || is_lower(j))
        {
            k = pos;
        }
        if k > 0 && is_lower(k) && is_upper(k - 1) {
            k -= 1;
        }
        k
    } else {
        // Skip leading balanced `(...)` substituent groups + multipliers (e.g. `(CH3)3C` -> `C`,
        // `(MeO)2P(O)` -> `P`, `((CH3)2CH)2N` -> `N`).
        let mut k = 0usize;
        while k < n && char_at(k) == Some('(') {
            let mut depth = 0usize;
            let mut scan = k;
            let mut matched = None;
            while scan < n {
                match char_at(scan) {
                    Some('(') => depth += 1,
                    Some(')') => {
                        depth -= 1;
                        if depth == 0 {
                            matched = Some(scan + 1);
                            break;
                        }
                    }
                    _ => {}
                }
                scan += 1;
            }
            let Some(mut after_group) = matched else {
                break;
            };
            while after_group < n && char_at(after_group).is_some_and(is_digit) {
                after_group += 1;
            }
            if after_group < n {
                k = after_group;
            } else {
                break;
            }
        }
        if char_at(k) == Some('(') {
            // Unbalanced or fully parenthesized label (e.g. `(CH3)`): anchor on first letter inside.
            (k..n)
                .find(|&j| is_upper(j))
                .or_else(|| (k..n).find(|&j| is_lower(j)))
                .unwrap_or(k)
        } else {
            k
        }
    };
    // One capital plus one lowercase letter is an element or a two-letter group (`Cl`, `Me`);
    // longer words (`Boc`) attach through their first letter.
    let mut end = start + 1;
    if is_lower(end) && !is_lower(end + 1) && is_upper(start) {
        end += 1;
    }
    while char_at(end).is_some_and(is_digit) {
        end += 1;
    }
    let from = starts[start];
    let to = starts.get(end).copied().unwrap_or(text.len());
    (&text[..from], &text[from..to], &text[to..])
}

/// Builds the label of `atom`, or `None` for an unlabelled carbon vertex.
fn atom_label(
    atom: &SceneAtom,
    superatom: Option<&SuperatomGroup>,
    bonded: bool,
    rtl: bool,
    colors: bool,
) -> Option<Label> {
    let badge = atom.badge.as_ref().and_then(|b| b.label.as_deref());
    let custom = superatom
        .map(|s| s.display_formula.as_str())
        .or(badge)
        .or(atom.label_override.as_deref())
        .map(str::trim)
        .filter(|s| !s.is_empty());
    let element = atom.element.trim();
    let isotope = atom.isotope.filter(|&m| m > 0);
    let is_vertex = custom.is_none()
        && element == "C"
        && atom.formal_charge == 0
        && isotope.is_none()
        && atom.radical_electrons == 0
        && bonded;
    if is_vertex {
        return None;
    }

    let hydrogens = match total_hydrogens(atom) {
        0 => String::new(),
        1 => "H".to_owned(),
        n => format!("H{n}"),
    };
    let text = match custom {
        Some(label) if rtl => invert_formula_rtl(label),
        Some(label) => label.to_owned(),
        None => element.to_owned(),
    };
    let (before, anchor, after) = match custom {
        Some(_) => split_anchor(&text, rtl),
        None if rtl => (hydrogens.as_str(), text.as_str(), ""),
        None => ("", text.as_str(), hydrogens.as_str()),
    };

    let radicals = usize::from(atom.radical_electrons);
    let mut charge = String::new();
    // Authors may already have typed the charge into a custom label.
    let already_signed = custom.is_some_and(|l| {
        l.ends_with(['+', '-', '\u{2212}', '\u{207A}', '\u{207B}'])
    });
    if atom.formal_charge != 0 && !already_signed {
        let sign = if atom.formal_charge > 0 { '+' } else { '-' };
        match atom.formal_charge.unsigned_abs() {
            1 => charge.push(sign),
            n => {
                let _ = write!(charge, "{n}{sign}");
            }
        }
    }

    let mut outline = OutlineBuilder::default();
    outline.formula(before);
    if let Some(mass) = isotope {
        outline.superscript(&mass.to_string());
    }
    let anchor_start = outline.boxes.len();
    outline.formula(anchor);
    let anchor_boxes = anchor_start..outline.boxes.len();
    outline.formula(after);
    outline.superscript(&"\u{2022}".repeat(radicals));
    outline.superscript(&charge);

    let color = colors
        .then(|| hex_rgb(atom.color.as_deref()))
        .flatten()
        .map(|[r, g, b]| format!("\\color[HTML]{{{r:02X}{g:02X}{b:02X}}}"));
    let mut parts: Vec<String> = Vec::new();
    let mut push = |code: String| {
        if code.is_empty() {
            return;
        }
        parts.push(match &color {
            Some(cmd) => format!("{{{cmd}{code}}}"),
            None if is_bare_atom(&code) => code,
            None => format!("{{{code}}}"),
        });
    };
    push(formula_math(before));
    if let Some(mass) = isotope {
        push(format!("{{}}^{{{mass}}}"));
    }
    push(formula_math(anchor));
    let mut tail = formula_math(after);
    let superscript = format!("{}{charge}", "\\bullet ".repeat(radicals));
    if !superscript.is_empty() {
        let _ = write!(tail, "{{}}^{{{}}}", superscript.trim_end());
    }
    let has_tail = !tail.is_empty();
    push(tail);
    if parts.is_empty() {
        // A label made only of characters that cannot be typeset still needs a node.
        parts.push("{}".to_owned());
    }
    let anchor = parts.len() - usize::from(has_tail && parts.len() > 1);
    Some(Label {
        parts,
        anchor,
        outline: outline.finish(anchor_boxes),
    })
}

/// Same rule as the on-screen renderer: the label is reversed when its bonds come from the right.
fn is_rtl(pos: Point2D, neighbors: &[Point2D], superatom: Option<&SuperatomGroup>) -> bool {
    if neighbors.is_empty() || superatom.is_some_and(|s| !s.auto_rtl) {
        return false;
    }
    let sum: f64 = neighbors
        .iter()
        .map(|n| {
            let (dx, dy) = (n.x - pos.x, n.y - pos.y);
            let len = dx.hypot(dy);
            if len > 1e-9 { dx / len } else { 0.0 }
        })
        .sum();
    sum / neighbors.len() as f64 > 0.25
}

/// Side of the second line of a double bond: `1` left of the begin -> end direction, `-1` right,
/// `0` centered. Mirrors the on-screen renderer.
fn double_bond_side(
    bond: &SceneBond,
    ring: Option<&RingCycle>,
    pos: &BTreeMap<AtomId, Point2D>,
    degree: &BTreeMap<AtomId, usize>,
) -> i8 {
    match bond.double_bond_offset {
        DoubleBondOffset::Left => return 1,
        DoubleBondOffset::Right => return -1,
        DoubleBondOffset::Center => return 0,
        DoubleBondOffset::Auto => {}
    }
    let Some(ring) = ring else {
        let (d0, d1) = (degree[&bond.begin], degree[&bond.end]);
        let centered = d0 == 1 || d1 == 1 || (d0 <= 2 && d1 <= 2);
        return i8::from(!centered);
    };
    let (a, b) = (pos[&bond.begin], pos[&bond.end]);
    let members: Vec<Point2D> = ring.atoms.iter().filter_map(|id| pos.get(id).copied()).collect();
    let n = members.len().max(1) as f64;
    let cx = members.iter().map(|p| p.x).sum::<f64>() / n;
    let cy = members.iter().map(|p| p.y).sum::<f64>() / n;
    let cross = (b.x - a.x) * (cy - a.y) - (b.y - a.y) * (cx - a.x);
    if cross >= 0.0 { 1 } else { -1 }
}

/// Alternating single / double assignment for `BondOrder::Aromatic` bonds.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum AromaticRole {
    Single,
    Double,
    /// No valid alternating structure exists for this ring system.
    Delocalized,
}

/// Kekule structure of every aromatic ring system, by bond index.
fn assign_aromatic_bonds(scene: &SceneGraph) -> BTreeMap<usize, AromaticRole> {
    let aromatic: Vec<usize> = (0..scene.bonds.len())
        .filter(|&i| scene.bonds[i].order == BondOrder::Aromatic)
        .collect();
    let mut roles = BTreeMap::new();
    if aromatic.is_empty() {
        return roles;
    }
    let atoms: BTreeMap<AtomId, &SceneAtom> = scene.atoms.iter().map(|a| (a.id, a)).collect();
    let mut degree: BTreeMap<AtomId, usize> = BTreeMap::new();
    let mut has_pi: BTreeSet<AtomId> = BTreeSet::new();
    for b in &scene.bonds {
        for id in [b.begin, b.end] {
            *degree.entry(id).or_default() += 1;
            if !matches!(b.order, BondOrder::Single | BondOrder::Aromatic) {
                has_pi.insert(id);
            }
        }
    }
    // Atoms that must take part in exactly one ring double bond.
    let needs_double = |id: AtomId| {
        let atom = atoms[&id];
        if has_pi.contains(&id) {
            return false;
        }
        let sigma = degree[&id] + usize::from(total_hydrogens(atom));
        match (atom.element.trim(), atom.formal_charge) {
            ("C" | "Si" | "Ge", 0) => true,
            ("N" | "P" | "As", 0) => sigma == 2,
            ("N" | "P" | "As", 1) => sigma == 3,
            ("O" | "S" | "Se" | "Te", 1) => sigma == 2,
            _ => false,
        }
    };

    // Solve each connected aromatic system on its own.
    let mut adjacency: BTreeMap<AtomId, Vec<usize>> = BTreeMap::new();
    for &i in &aromatic {
        adjacency.entry(scene.bonds[i].begin).or_default().push(i);
        adjacency.entry(scene.bonds[i].end).or_default().push(i);
    }
    let mut seen: BTreeSet<AtomId> = BTreeSet::new();
    for &seed in adjacency.keys() {
        if !seen.insert(seed) {
            continue;
        }
        let mut system = vec![seed];
        let mut cursor = 0;
        while let Some(&id) = system.get(cursor) {
            cursor += 1;
            for &bond in &adjacency[&id] {
                let other = other_end(&scene.bonds[bond], id);
                if seen.insert(other) {
                    system.push(other);
                }
            }
        }
        let slots: BTreeMap<AtomId, usize> = system
            .iter()
            .copied()
            .filter(|&id| needs_double(id))
            .enumerate()
            .map(|(slot, id)| (id, slot))
            .collect();
        let mut neighbors = vec![Vec::new(); slots.len()];
        for (id, &slot) in &slots {
            for &bond in &adjacency[id] {
                if let Some(&other) = slots.get(&other_end(&scene.bonds[bond], *id)) {
                    neighbors[slot].push(other);
                }
            }
        }
        let mates = perfect_matching(&neighbors);
        for id in &system {
            for &bond in &adjacency[id] {
                let role = match &mates {
                    None => AromaticRole::Delocalized,
                    Some(mates) => {
                        let b = &scene.bonds[bond];
                        match (slots.get(&b.begin), slots.get(&b.end)) {
                            (Some(&x), Some(&y)) if mates[x] == y => AromaticRole::Double,
                            _ => AromaticRole::Single,
                        }
                    }
                };
                roles.insert(bond, role);
            }
        }
    }
    roles
}

fn other_end(bond: &SceneBond, id: AtomId) -> AtomId {
    if bond.begin == id { bond.end } else { bond.begin }
}

/// Perfect matching by most-constrained-first search with bounded backtracking.
fn perfect_matching(neighbors: &[Vec<usize>]) -> Option<Vec<usize>> {
    const FREE: usize = usize::MAX;
    struct Choice {
        atom: usize,
        options: Vec<usize>,
        next: usize,
    }
    let n = neighbors.len();
    if !n.is_multiple_of(2) {
        return None;
    }
    let mut mate = vec![FREE; n];
    let mut stack: Vec<Choice> = Vec::new();
    let mut budget = 2_000 + 8 * n;
    loop {
        let free_degree = |mate: &[usize], v: usize| {
            neighbors[v].iter().filter(|&&u| mate[u] == FREE).count()
        };
        let Some(atom) = (0..n)
            .filter(|&v| mate[v] == FREE)
            .min_by_key(|&v| free_degree(&mate, v))
        else {
            return Some(mate);
        };
        let mut options: Vec<usize> = neighbors[atom]
            .iter()
            .copied()
            .filter(|&u| mate[u] == FREE)
            .collect();
        options.sort_by_key(|&u| free_degree(&mate, u));
        stack.push(Choice {
            atom,
            options,
            next: 0,
        });
        // Take the next untried option, undoing exhausted choices on the way.
        loop {
            budget = budget.checked_sub(1)?;
            let top = stack.last_mut()?;
            if mate[top.atom] != FREE {
                let partner = mate[top.atom];
                mate[partner] = FREE;
                mate[top.atom] = FREE;
            }
            if let Some(&partner) = top.options.get(top.next) {
                top.next += 1;
                mate[top.atom] = partner;
                mate[partner] = top.atom;
                break;
            }
            stack.pop();
        }
    }
}

/// Bond symbols (drawn forwards, backwards) and TikZ options of a bond.
fn bond_style(
    order: BondOrder,
    stereo: BondStereo,
    side: i8,
    metrics: &Metrics,
) -> (&'static str, &'static str, Vec<String>) {
    let mut tikz = Vec::new();
    let (forward, backward) = match (order, stereo) {
        // The narrow end of a wedge is the bond's begin atom.
        (BondOrder::Single, BondStereo::SolidWedge) => ("<", ">"),
        (BondOrder::Single, BondStereo::HashedWedge) => ("<:", ">:"),
        (BondOrder::Single, _) => ("-", "-"),
        (BondOrder::Double | BondOrder::Aromatic, _) => match side {
            1 => ("=^", "=_"),
            -1 => ("=_", "=^"),
            _ => ("=", "="),
        },
        (BondOrder::Triple, _) => ("~", "~"),
        (BondOrder::Quadruple, _) => {
            // Two parallel lines, each split into two.
            tikz.push("double".to_owned());
            tikz.push(format!("double distance={}bp", num(0.35 * metrics.double_sep, 2)));
            ("=", "=")
        }
    };
    match stereo {
        BondStereo::Bold => tikz.push(metrics.bold_option()),
        BondStereo::Dashed => tikz.push(metrics.dash_option()),
        BondStereo::Wavy => {
            tikz.push("decorate".to_owned());
            tikz.push(format!(
                "decoration={{snake,amplitude={}bp,segment length={}bp}}",
                num(0.55 * metrics.bold_width, 2),
                num(1.8 * metrics.bold_width, 2)
            ));
        }
        BondStereo::None
        | BondStereo::SolidWedge
        | BondStereo::HashedWedge
        | BondStereo::FrontUndercut => {}
    }
    (forward, backward, tikz)
}

impl MolGraph {
    fn new(scene: &SceneGraph, style: &JournalStyle, colors: bool) -> Self {
        let index: BTreeMap<AtomId, usize> =
            scene.atoms.iter().enumerate().map(|(i, a)| (a.id, i)).collect();
        let pos: BTreeMap<AtomId, Point2D> = scene.atoms.iter().map(|a| (a.id, a.position)).collect();
        let superatoms: BTreeMap<AtomId, &SuperatomGroup> = scene
            .superatoms
            .iter()
            .filter(|s| s.collapsed)
            .map(|s| (s.attachment_atom, s))
            .collect();
        let mut adjacent: BTreeMap<AtomId, Vec<Point2D>> = BTreeMap::new();
        for b in &scene.bonds {
            adjacent.entry(b.begin).or_default().push(pos[&b.end]);
            adjacent.entry(b.end).or_default().push(pos[&b.begin]);
        }
        let crossing_atoms: BTreeSet<AtomId> =
            scene.ring_crossing_bonds.iter().map(|r| r.external_atom).collect();
        let nodes = scene
            .atoms
            .iter()
            .map(|atom| {
                let around = adjacent.get(&atom.id).map_or(&[][..], Vec::as_slice);
                let sup = superatoms.get(&atom.id).copied();
                let bonded = !around.is_empty() || crossing_atoms.contains(&atom.id);
                let rtl = is_rtl(atom.position, around, sup);
                Node {
                    pos: atom.position,
                    label: atom_label(atom, sup, bonded, rtl, colors),
                }
            })
            .collect();
        let unit = median_bond_length_pt(scene).unwrap_or(DEFAULT_IMPORT_BOND_LENGTH_PT);
        let metrics = Metrics::new(scene, style);
        let mut graph = Self {
            nodes,
            edges: Vec::with_capacity(scene.bonds.len()),
            fragments: Vec::new(),
            unit,
            metrics,
            uses_wavy: false,
            delocalized: 0,
        };

        let degree: BTreeMap<AtomId, usize> =
            adjacent.iter().map(|(&id, v)| (id, v.len())).collect();
        let rings = find_small_rings(&scene.bonds);
        let mut ring_of_bond = BTreeMap::new();
        for ring in &rings {
            for &bond in &ring.bonds {
                ring_of_bond.entry(bond).or_insert(ring);
            }
        }
        let aromatic = assign_aromatic_bonds(scene);
        for (i, bond) in scene.bonds.iter().enumerate() {
            let role = aromatic.get(&i).copied();
            let order = match role {
                Some(AromaticRole::Single) => BondOrder::Single,
                Some(AromaticRole::Double) => BondOrder::Double,
                Some(AromaticRole::Delocalized) | None => bond.order,
            };
            let ring = ring_of_bond.get(&bond.id).copied();
            let side = double_bond_side(bond, ring, &pos, &degree);
            let (a, b) = (index[&bond.begin], index[&bond.end]);
            graph.push_edge(a, b, order, bond.stereo, side);
            if let Some(edge) = graph.edges.last_mut() {
                if bond.bold && bond.stereo != BondStereo::Bold {
                    edge.tikz.push(metrics.bold_option());
                }
                if (bond.dashed_highlight && bond.stereo != BondStereo::Dashed)
                    || role == Some(AromaticRole::Delocalized)
                {
                    edge.tikz.push(metrics.dash_option());
                }
                if colors && let Some(rgb) = hex_rgb(bond.color.as_deref()) {
                    edge.tikz.push(format!("color={}", tikz_color(rgb)));
                }
            }
            graph.delocalized += usize::from(role == Some(AromaticRole::Delocalized));
        }
        graph.add_ring_crossing_bonds(scene, &index, colors);
        graph.rank_edges();
        graph.fragments = graph.connected_fragments();
        graph
    }

    fn push_edge(&mut self, a: usize, b: usize, order: BondOrder, stereo: BondStereo, side: i8) {
        let (forward, backward, tikz) = bond_style(order, stereo, side, &self.metrics);
        self.uses_wavy |= stereo == BondStereo::Wavy;
        self.edges.push(Edge {
            a,
            b,
            forward,
            backward,
            tikz,
            priority: 0,
        });
    }

    /// A bond drawn into the middle of a ring ends at a helper vertex inside that ring, which an
    /// invisible bond ties to the nearest ring atom.
    fn add_ring_crossing_bonds(
        &mut self,
        scene: &SceneGraph,
        index: &BTreeMap<AtomId, usize>,
        colors: bool,
    ) {
        for crossing in &scene.ring_crossing_bonds {
            let ring: Vec<usize> = crossing
                .ring_atom_ids
                .iter()
                .filter_map(|id| index.get(id).copied())
                .collect();
            let Some(&external) = index.get(&crossing.external_atom) else {
                continue;
            };
            let ext = self.nodes[external].pos;
            let distance = |p: Point2D| (p.x - ext.x).hypot(p.y - ext.y);
            let Some(&nearest) = ring.iter().min_by(|&&a, &&b| {
                distance(self.nodes[a].pos).total_cmp(&distance(self.nodes[b].pos))
            }) else {
                continue;
            };
            let n = ring.len() as f64;
            let cx = ring.iter().map(|&i| self.nodes[i].pos.x).sum::<f64>() / n;
            let cy = ring.iter().map(|&i| self.nodes[i].pos.y).sum::<f64>() / n;
            // 60 % of the way from the center to the edge, as on screen.
            let radius = distance(Point2D::new(cx, cy)).max(1e-9);
            let reach = (0.52 * self.unit / radius).min(1.0);
            let inner = self.nodes.len();
            self.nodes.push(Node {
                pos: Point2D::new(cx + (ext.x - cx) * reach, cy + (ext.y - cy) * reach),
                label: None,
            });
            self.edges.push(Edge {
                a: nearest,
                b: inner,
                forward: "-",
                backward: "-",
                tikz: vec!["draw=none".to_owned()],
                priority: 0,
            });
            self.push_edge(external, inner, crossing.order, BondStereo::None, 0);
            if colors
                && let Some(rgb) = hex_rgb(crossing.color.as_deref())
                && let Some(edge) = self.edges.last_mut()
            {
                edge.tikz.push(format!("color={}", tikz_color(rgb)));
            }
        }
    }

    /// Room (em) that a bond from `from` to `to` must leave at each end to clear the label parts it
    /// would otherwise cross, and the distance (pt) from each atom center to that clear point.
    fn clearance(&self, from: usize, to: usize) -> [(f64, f64); 2] {
        let (p, q) = (self.nodes[from].pos, self.nodes[to].pos);
        let length = (q.x - p.x).hypot(q.y - p.y);
        if length < 1e-6 {
            return [(0.0, 0.0); 2];
        }
        let (ux, uy) = ((q.x - p.x) / length, (q.y - p.y) / length);
        let end = |node: usize, sign: f64| match &self.nodes[node].label {
            None => (0.0, 0.0),
            Some(l) => {
                let (own, extra) = l.outline.exit(sign * ux, sign * uy);
                (own * FONT_SIZE_PT + self.metrics.bond_offset, extra * FONT_SIZE_PT)
            }
        };
        let ends = [end(from, 1.0), end(to, -1.0)];
        // Always leave a visible stub of the bond.
        let wanted = ends[0].1 + ends[1].1;
        let available = 0.85 * length - ends[0].0 - ends[1].0;
        let scale = if wanted > 0.0 { (available / wanted).clamp(0.0, 1.0) } else { 0.0 };
        ends.map(|(own, extra)| {
            let extra = extra * scale;
            if extra < 0.5 { (0.0, 0.0) } else { (extra / FONT_SIZE_PT, own + extra) }
        })
    }

    /// Which part of a split label its bonds attach to: the element, not its hydrogens, charge, or
    /// isotope mass.
    fn attach_index(&self, node: usize) -> String {
        match &self.nodes[node].label {
            Some(l) if l.parts.len() > 1 => l.anchor.to_string(),
            _ => String::new(),
        }
    }

    fn rank_edges(&mut self) {
        let Self { nodes, edges, .. } = self;
        let is_split = |i: usize| nodes[i].label.as_ref().is_some_and(|l| l.parts.len() > 1);
        for edge in edges {
            edge.priority = if edge.forward.starts_with('=') {
                4
            } else if edge.forward != "-" {
                3
            } else if !edge.tikz.is_empty() {
                2
            } else {
                u8::from(is_split(edge.a) || is_split(edge.b))
            };
        }
    }

    fn connected_fragments(&self) -> Vec<Vec<usize>> {
        let mut sets = DisjointSets::new(self.nodes.len());
        for e in &self.edges {
            sets.union(e.a, e.b);
        }
        let mut slot: BTreeMap<usize, usize> = BTreeMap::new();
        let mut fragments: Vec<Vec<usize>> = Vec::new();
        for i in 0..self.nodes.len() {
            let k = *slot.entry(sets.find(i)).or_insert_with(|| {
                fragments.push(Vec::new());
                fragments.len() - 1
            });
            fragments[k].push(i);
        }
        fragments
    }

    fn fragment_bounds(&self, fragment: usize) -> Bounds {
        let mut b = Bounds::EMPTY;
        for &i in &self.fragments[fragment] {
            b.include(self.nodes[i].pos);
        }
        // Labels extend about half a line beyond the atom center.
        b.inflate(4.0)
    }

    /// `\chemfig{...}` for one fragment. `centered` starts at the atom nearest to the vertical
    /// middle, because `chemfig` puts the first atom on the baseline of the surrounding line.
    fn chemfig(&self, fragment: usize, centered: bool) -> String {
        let members = &self.fragments[fragment];
        // Kruskal: the highest-priority edges form the tree, the rest close rings.
        let in_fragment: BTreeSet<usize> = members.iter().copied().collect();
        let mut order: Vec<usize> = (0..self.edges.len())
            .filter(|&e| in_fragment.contains(&self.edges[e].a))
            .collect();
        order.sort_by_key(|&e| std::cmp::Reverse(self.edges[e].priority));
        let mut sets = DisjointSets::new(self.nodes.len());
        let mut tree: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        let mut closures = Vec::new();
        for e in order {
            let Edge { a, b, .. } = self.edges[e];
            if sets.union(a, b) {
                tree.entry(a).or_default().push(e);
                tree.entry(b).or_default().push(e);
            } else {
                closures.push(e);
            }
        }
        closures.sort_unstable();
        let mut hooks: BTreeMap<usize, Vec<(usize, usize)>> = BTreeMap::new();
        for (k, &e) in closures.iter().enumerate() {
            hooks.entry(self.edges[e].a).or_default().push((k + 1, e));
            hooks.entry(self.edges[e].b).or_default().push((k + 1, e));
        }

        let root = self.root_atom(members, &tree, centered);
        let mut writer = FragmentWriter {
            graph: self,
            tree: &tree,
            hooks: &hooks,
            subtree: subtree_sizes(self, &tree, root),
            open_hooks: BTreeSet::new(),
            out: String::new(),
        };
        writer.chain(root, None);
        format!("\\chemfig{{{}}}", writer.out)
    }

    fn root_atom(
        &self,
        members: &[usize],
        tree: &BTreeMap<usize, Vec<usize>>,
        centered: bool,
    ) -> usize {
        // Starting at the wide end of a wedge would write that wedge backwards.
        let wedge_ends: BTreeSet<usize> = self
            .edges
            .iter()
            .filter(|e| e.forward.starts_with('<'))
            .map(|e| e.b)
            .collect();
        let (lo, hi) = members.iter().fold((f64::MAX, f64::MIN), |(lo, hi), &i| {
            (lo.min(self.nodes[i].pos.y), hi.max(self.nodes[i].pos.y))
        });
        let mid = 0.5 * (lo + hi);
        let key = |i: usize| {
            let p = self.nodes[i].pos;
            let is_terminal = tree.get(&i).is_none_or(|e| e.len() <= 1);
            // Quantized so that atoms on the same line compare equal.
            let off_center = if centered { ((p.y - mid).abs() / 0.5).round() } else { 0.0 };
            (off_center, wedge_ends.contains(&i), !is_terminal, p.x)
        };
        members
            .iter()
            .copied()
            .min_by(|&a, &b| {
                let (a, b) = (key(a), key(b));
                a.0.total_cmp(&b.0)
                    .then(a.1.cmp(&b.1))
                    .then(a.2.cmp(&b.2))
                    .then(a.3.total_cmp(&b.3))
            })
            .unwrap_or(0)
    }
}

/// Number of nodes below each node when the tree hangs from `root`.
fn subtree_sizes(
    graph: &MolGraph,
    tree: &BTreeMap<usize, Vec<usize>>,
    root: usize,
) -> BTreeMap<usize, usize> {
    let mut order = vec![(root, usize::MAX)];
    let mut cursor = 0;
    while let Some(&(node, parent)) = order.get(cursor) {
        cursor += 1;
        for &e in tree.get(&node).map_or(&[][..], Vec::as_slice) {
            let next = graph.edges[e].a + graph.edges[e].b - node;
            if next != parent {
                order.push((next, node));
            }
        }
    }
    let mut size: BTreeMap<usize, usize> = BTreeMap::new();
    for &(node, parent) in order.iter().rev() {
        let own = *size.entry(node).and_modify(|s| *s += 1).or_insert(1);
        if parent != usize::MAX {
            *size.entry(parent).or_insert(0) += own;
        }
    }
    size
}

struct FragmentWriter<'a> {
    graph: &'a MolGraph,
    tree: &'a BTreeMap<usize, Vec<usize>>,
    hooks: &'a BTreeMap<usize, Vec<(usize, usize)>>,
    subtree: BTreeMap<usize, usize>,
    /// Hooks whose first end has been written.
    open_hooks: BTreeSet<usize>,
    out: String,
}

impl FragmentWriter<'_> {
    /// Writes `node` and everything below it. The largest subtree continues the current chain and
    /// smaller ones become branches, which bounds the nesting depth by `log2(atoms)`.
    fn chain(&mut self, mut node: usize, mut parent_edge: Option<usize>) {
        loop {
            self.atom(node);
            let edges = &self.graph.edges;
            let mut children: Vec<(usize, usize)> = self
                .tree
                .get(&node)
                .map_or(&[][..], Vec::as_slice)
                .iter()
                .filter(|&&e| Some(e) != parent_edge)
                .map(|&e| (e, edges[e].a + edges[e].b - node))
                .collect();
            children.sort_by_key(|&(e, child)| (self.subtree.get(&child).copied(), e));
            let Some((last_edge, last_child)) = children.pop() else {
                return;
            };
            for (edge, child) in children {
                self.out.push('(');
                self.bond(node, child, edge);
                self.chain(child, Some(edge));
                self.out.push(')');
            }
            self.bond(node, last_child, last_edge);
            node = last_child;
            parent_edge = Some(last_edge);
        }
    }

    fn atom(&mut self, node: usize) {
        let mut hooks = String::new();
        let mut spurs = String::new();
        let label = self.graph.nodes[node].label.as_ref();
        for &(name, e) in self.hooks.get(&node).map_or(&[][..], Vec::as_slice) {
            let edge = &self.graph.edges[e];
            if self.open_hooks.insert(name) {
                let _ = write!(hooks, "?[r{name}]");
                continue;
            }
            // The second hook draws the bond, from the first hook towards this atom.
            let sided = if edge.b == node { edge.forward } else { edge.backward };
            let symbol = sided.trim_end_matches(['^', '_']);
            let mut args = format!("r{name}");
            let first = if edge.b == node { edge.a } else { edge.b };
            let mut options = edge.tikz.clone();
            options.extend(shorten_options(self.graph.clearance(first, node)));
            if symbol != "-" || !options.is_empty() {
                let _ = write!(args, ",{{{symbol}}}");
            }
            if !options.is_empty() {
                // Unbraced `=` or `,` signs inside a hook would be read as bonds or separate args.
                let _ = write!(args, ",{{{}}}", options.join(","));
            }
            if symbol == "=" {
                // A hook cannot say on which side its second line goes: it copies the bond read
                // last. A tiny invisible bond to a copy of this atom sets that side.
                let from = self.graph.attach_index(node);
                let copy = label.map_or(String::new(), |l| {
                    format!("\\phantom{{{}}}", l.parts[l.anchor - 1])
                });
                let _ = write!(spurs, "({sided}[:0,0.01,{from},,draw=none]{copy}?[{args}])");
            } else {
                let _ = write!(hooks, "?[{args}]");
            }
        }
        match label {
            None => self.out.push_str(&hooks),
            Some(label) => {
                for (i, part) in label.parts.iter().enumerate() {
                    if i > 0 {
                        self.out.push('|');
                    }
                    self.out.push_str(part);
                    if i + 1 == label.anchor {
                        self.out.push_str(&hooks);
                    }
                }
            }
        }
        self.out.push_str(&spurs);
    }

    fn bond(&mut self, from: usize, to: usize, e: usize) {
        let edge = &self.graph.edges[e];
        let (p, q) = (self.graph.nodes[from].pos, self.graph.nodes[to].pos);
        let (dx, dy) = (q.x - p.x, q.y - p.y);
        let angle = format!(":{}", num(dy.atan2(dx).to_degrees(), 2));
        let ratio = dx.hypot(dy) / self.graph.unit;
        let attach = |node: usize| self.graph.attach_index(node);
        let symbol = if edge.a == from { edge.forward } else { edge.backward };
        let clearance = self.graph.clearance(from, to);
        let mut piece = |symbol: &str, ratio: f64, from: String, to: String, tikz: String| {
            let length = if (ratio - 1.0).abs() < 0.005 {
                String::new()
            } else {
                num(ratio.max(0.001), 3)
            };
            let mut args = [angle.clone(), length, from, to, tikz].to_vec();
            while args.last().is_some_and(String::is_empty) {
                args.pop();
            }
            let _ = write!(self.out, "{symbol}[{}]", args.join(","));
        };

        let [start, end] = clearance.map(|(_, distance)| distance / self.graph.unit);
        if symbol.contains(['<', '>']) && start + end > 0.0 {
            // TikZ cannot shorten a wedge, so an invisible bond leads up to where it starts.
            let hidden = || "draw=none".to_owned();
            if start > 0.0 {
                piece("-", start, attach(from), String::new(), hidden());
            }
            let depart = if start > 0.0 { String::new() } else { attach(from) };
            let arrive = if end > 0.0 { String::new() } else { attach(to) };
            piece(symbol, ratio - start - end, depart, arrive, edge.tikz.join(","));
            if end > 0.0 {
                piece("-", end, String::new(), attach(to), hidden());
            }
        } else {
            let mut options = edge.tikz.clone();
            options.extend(shorten_options(clearance));
            piece(symbol, ratio, attach(from), attach(to), options.join(","));
        }
    }
}

fn shorten_options([start, end]: [(f64, f64); 2]) -> impl Iterator<Item = String> {
    [("<", start.0), (">", end.0)]
        .into_iter()
        .filter(|&(_, em)| em > 0.0)
        .map(|(side, em)| format!("shorten {side}={}em", num(em, 2)))
}

struct DisjointSets(Vec<usize>);

impl DisjointSets {
    fn new(n: usize) -> Self {
        Self((0..n).collect())
    }

    fn find(&mut self, mut i: usize) -> usize {
        while self.0[i] != i {
            self.0[i] = self.0[self.0[i]];
            i = self.0[i];
        }
        i
    }

    /// Merges two sets; `false` if they were already joined.
    fn union(&mut self, a: usize, b: usize) -> bool {
        let (a, b) = (self.find(a), self.find(b));
        self.0[a.max(b)] = a.min(b);
        a != b
    }
}

// =================================================================================================
// Reaction schemes
// =================================================================================================

/// Axis-aligned box in scene coordinates (y-up).
#[derive(Clone, Copy, Debug)]
struct Bounds {
    min: Point2D,
    max: Point2D,
}

impl Bounds {
    const EMPTY: Self = Self {
        min: Point2D::new(f64::MAX, f64::MAX),
        max: Point2D::new(f64::MIN, f64::MIN),
    };

    fn include(&mut self, p: Point2D) {
        self.min = Point2D::new(self.min.x.min(p.x), self.min.y.min(p.y));
        self.max = Point2D::new(self.max.x.max(p.x), self.max.y.max(p.y));
    }

    fn inflate(self, d: f64) -> Self {
        Self {
            min: Point2D::new(self.min.x - d, self.min.y - d),
            max: Point2D::new(self.max.x + d, self.max.y + d),
        }
    }

    fn center(&self) -> Point2D {
        Point2D::new(0.5 * (self.min.x + self.max.x), 0.5 * (self.min.y + self.max.y))
    }

    fn distance_to(&self, p: Point2D) -> f64 {
        let dx = (self.min.x - p.x).max(p.x - self.max.x).max(0.0);
        let dy = (self.min.y - p.y).max(p.y - self.max.y).max(0.0);
        dx.hypot(dy)
    }
}

/// Estimated extent of a text box whose first line is centered on `pos`.
fn text_bounds(tb: &TextBox) -> Bounds {
    let text = plain_text(&tb.content);
    let size = tb.font_size_pt;
    let chars = text.lines().map(|l| l.chars().count()).max().unwrap_or(0);
    let width = 0.5 * size * chars as f64;
    let height = size * (1.25 * (text.lines().count().max(1) - 1) as f64 + 0.72);
    let left = match tb.align {
        TextAlign::Left => tb.pos.x,
        TextAlign::Center => tb.pos.x - 0.5 * width,
        TextAlign::Right => tb.pos.x - width,
    };
    Bounds {
        min: Point2D::new(left, tb.pos.y - 0.5 * height),
        max: Point2D::new(left + width, tb.pos.y + 0.5 * height),
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ItemKind {
    Fragment(usize),
    Text(usize),
}

#[derive(Clone, Copy, Debug)]
struct Item {
    kind: ItemKind,
    bounds: Bounds,
}

/// Straight arrow between two groups of compounds.
struct ReactionArrow<'a> {
    source: &'a SchemeArrow,
    unit: Point2D,
    length: f64,
    /// Items drawn beside the arrow, on the side of its `above_label` / `below_label`.
    above: Vec<Item>,
    below: Vec<Item>,
}

impl ReactionArrow<'_> {
    /// Position of `p` along the arrow (0 = tail, 1 = head) and its signed offset to the left.
    fn project(&self, p: Point2D) -> (f64, f64) {
        let (dx, dy) = (p.x - self.source.start.x, p.y - self.source.start.y);
        (
            (dx * self.unit.x + dy * self.unit.y) / self.length,
            self.unit.x * dy - self.unit.y * dx,
        )
    }

    fn is_steep(&self) -> bool {
        self.unit.y.abs() > self.unit.x.abs()
    }

    /// Whether `above_label` is on the left of the direction of travel. It is literally above a
    /// flat arrow, and on the left side of a steep one.
    fn above_is_left(&self) -> bool {
        self.is_steep() || self.unit.x > 0.0
    }
}

struct SchemeContext<'a> {
    scene: &'a SceneGraph,
    graph: &'a MolGraph,
    opts: &'a ChemfigOptions,
    /// Text box index used as the name below each fragment.
    names: BTreeMap<usize, usize>,
    libraries: Libraries,
}

const fn is_curved(kind: ArrowKind) -> bool {
    matches!(
        kind,
        ArrowKind::CurvedMechanism | ArrowKind::CurvedByproduct | ArrowKind::CurvedFishhook
    )
}

/// Largest gap (pt) between an arrow and a condition, or a structure and its name.
const NEAR_PT: f64 = 36.0;

impl SchemeContext<'_> {
    fn fragment_code(&self, fragment: usize, centered: bool) -> String {
        let code = self.graph.chemfig(fragment, centered);
        match self.names.get(&fragment) {
            Some(&t) => format!("\\chemname{{{code}}}{{{}}}", stack_lines(&self.text_lines(t))),
            None => code,
        }
    }

    fn text_lines(&self, text_box: usize) -> Vec<String> {
        rich_text_lines(&self.scene.text_boxes[text_box].content, self.opts.include_colors)
    }

    /// Lines of code and plain character width of a condition item.
    fn condition(&self, item: &Item) -> (Vec<String>, f64) {
        match item.kind {
            ItemKind::Fragment(f) => (
                vec![self.fragment_code(f, false)],
                item.bounds.max.x - item.bounds.min.x,
            ),
            ItemKind::Text(t) => {
                let text = plain_text(&self.scene.text_boxes[t].content);
                (self.text_lines(t), text_width_pt(&text))
            }
        }
    }

    fn arrow_code(
        &mut self,
        arrow: &ReactionArrow<'_>,
        reversed: bool,
        names: &str,
        reset_style: bool,
    ) -> String {
        let source = arrow.source;
        let half = |items: &[Item], own: Option<&RichText>, own_last: bool| {
            let mut lines = Vec::new();
            let mut width = 0.0_f64;
            for item in items {
                let (item_lines, w) = self.condition(item);
                lines.extend(item_lines);
                width = width.max(w);
            }
            if let Some(label) = own {
                let own_lines = rich_text_lines(label, self.opts.include_colors);
                width = width.max(text_width_pt(&plain_text(label)));
                let at = if own_last { lines.len() } else { 0 };
                lines.splice(at..at, own_lines);
            }
            (stack_lines(&lines), width)
        };
        // The arrow's own label is the line closest to the shaft.
        let (above, w0) = half(&arrow.above, source.above_label.as_ref(), true);
        let (below, w1) = half(&arrow.below, source.below_label.as_ref(), false);

        let mut angle = arrow.unit.y.atan2(arrow.unit.x).to_degrees();
        if reversed {
            angle = if angle > 0.0 { angle - 180.0 } else { angle + 180.0 };
        }
        let right_angle = (angle / 90.0).round() * 90.0;
        if (angle - right_angle).abs() < 3.0 {
            angle = right_angle;
        }
        if angle <= -179.5 {
            angle = 180.0;
        }

        // chemfig keeps labels upright, so its first label is above any flat arrow, and left of an
        // arrow within 90 degrees of pointing right.
        let flipped = angle.abs() > 90.0 + 1e-6;
        let slope = if flipped { angle - 180.0_f64.copysign(angle) } else { angle };
        let first_is_left_of_page = slope > 0.0;
        let above_is_left_of_page = arrow.unit.y > 0.0;
        let swap = arrow.is_steep() && first_is_left_of_page != above_is_left_of_page;
        let (first, second) = if swap { (below, above) } else { (above, below) };
        let anchor = |is_first: bool| {
            if slope.abs() < 1e-6 {
                String::new()
            } else if arrow.is_steep() {
                // Attach the label by the edge that faces the arrow.
                let on_left = first_is_left_of_page == is_first;
                format!("*{{0.{}}}", if on_left { 0 } else { 180 })
            } else {
                // Upright text beside a slanted shaft touches it with its nearest corner.
                let corner = match (is_first, slope > 0.0) {
                    (true, true) => "south east",
                    (true, false) => "south west",
                    (false, true) => "north west",
                    (false, false) => "north east",
                };
                format!("*{{0.{corner}}}")
            }
        };
        let mut labels = String::new();
        if !first.is_empty() || !second.is_empty() {
            for (code, is_first) in [(&first, true), (&second, false)] {
                let rotation = anchor(is_first);
                if code.is_empty() {
                    if is_first {
                        labels.push_str("[]");
                    }
                    continue;
                }
                // A leading `*` would be read as a rotation, and brackets need a protective group
                // placed after `{rotation}` so `chemfig` still sees `*` as the first token.
                let guard = if rotation.is_empty() && code.starts_with('*') { "{}" } else { "" };
                let _ = if code.contains(['[', ']']) {
                    write!(labels, "[{rotation}{guard}{{{code}}}]")
                } else {
                    write!(labels, "[{rotation}{guard}{code}]")
                };
            }
        }

        let mut tikz = Vec::new();
        if reset_style {
            tikz.push("-CF,double=none,line width=0.4pt,color=black".to_owned());
        }
        let kind = match (source.kind, reversed) {
            (ArrowKind::Equilibrium, _) => "<=>",
            (ArrowKind::Resonance, _) => "<->",
            (ArrowKind::Retrosynthetic, _) => {
                self.libraries.arrows_meta = true;
                tikz.push(if reversed { "{Implies}-" } else { "-{Implies}" }.to_owned());
                tikz.push("double".to_owned());
                tikz.push("double distance=2bp".to_owned());
                "->"
            }
            (_, true) => "<-",
            (_, false) => "->",
        };
        if source.kind == ArrowKind::BlockWide {
            tikz.push("line width=2bp".to_owned());
        }
        if self.opts.include_colors
            && let Some(rgb) = hex_rgb(source.color.as_deref())
        {
            tikz.push(format!("color={}", tikz_color(rgb)));
        }

        let offset = if self.opts.include_settings {
            ARROW_OFFSET_PT
        } else {
            DEFAULT_ARROW_OFFSET_PT
        };
        let label_width = if arrow.is_steep() { 0.0 } else { w0.max(w1) + 8.0 };
        let ratio = (arrow.length.max(label_width) + 2.0 * offset) / COMPOUND_SEP_PT;
        let mut args = vec![
            if angle == 0.0 { String::new() } else { num(angle, 2) },
            if (ratio - 1.0).abs() < 0.05 { String::new() } else { num(ratio, 2) },
            tikz.join(","),
        ];
        while args.last().is_some_and(String::is_empty) {
            args.pop();
        }
        let args = if args.is_empty() {
            String::new()
        } else {
            format!("[{}]", args.join(","))
        };
        format!("\\arrow{names}{{{kind}{labels}}}{args}")
    }

    /// Compounds of one side of an arrow, joined by plus signs.
    fn station_code(&self, items: &[Item]) -> String {
        let mut out = String::new();
        for (i, item) in items.iter().enumerate() {
            if i > 0 {
                out.push_str(" \\+ ");
            }
            match item.kind {
                ItemKind::Fragment(f) => out.push_str(&self.fragment_code(f, true)),
                ItemKind::Text(t) => out.push_str(&stack_lines(&self.text_lines(t))),
            }
        }
        // An arrow may start from or lead to nothing.
        if out.is_empty() { "{}".to_owned() } else { out }
    }
}

fn text_width_pt(text: &str) -> f64 {
    let chars = text.lines().map(|l| l.chars().count()).max().unwrap_or(0);
    LABEL_CHAR_WIDTH_PT * chars as f64
}

/// One arrow of a scheme in drawing order.
#[derive(Clone, Copy, Debug)]
struct Step {
    arrow: usize,
    from: usize,
    to: usize,
    reversed: bool,
    /// `false` when `to` has already been drawn (cyclic scheme).
    draws_compound: bool,
}

/// Depth-first order in which the arrows of each connected scheme are drawn. Every step starts at
/// a station that has been drawn; arrows are walked backwards when only their head has been.
fn plan_steps(ends: &[(usize, usize)], starts: &[usize]) -> Vec<(usize, Vec<Step>)> {
    let mut drawn = BTreeSet::new();
    let mut used = vec![false; ends.len()];
    let mut plans = Vec::new();
    for &start in starts {
        if !drawn.insert(start) {
            continue;
        }
        let mut steps = Vec::new();
        let mut stack = vec![start];
        while let Some(&here) = stack.last() {
            let next = (0..ends.len())
                .filter(|&i| !used[i] && (ends[i].0 == here || ends[i].1 == here))
                .map(|i| {
                    let reversed = ends[i].0 != here;
                    let to = if reversed { ends[i].0 } else { ends[i].1 };
                    Step {
                        arrow: i,
                        from: here,
                        to,
                        reversed,
                        draws_compound: !drawn.contains(&to),
                    }
                })
                .min_by_key(|s| (!s.draws_compound, s.reversed, s.arrow));
            let Some(step) = next else {
                stack.pop();
                continue;
            };
            used[step.arrow] = true;
            if step.draws_compound {
                drawn.insert(step.to);
                stack.push(step.to);
            }
            steps.push(step);
        }
        plans.push((start, steps));
    }
    plans
}

/// Body of the export plus the facts that the preamble and trailing comments need.
struct SchemeBody {
    blocks: Vec<String>,
    notes: Vec<String>,
    libraries: Libraries,
}

fn build_body(scene: &SceneGraph, graph: &MolGraph, opts: &ChemfigOptions) -> SchemeBody {
    let mut notes = Vec::new();
    let mut arrows: Vec<ReactionArrow<'_>> = Vec::new();
    let mut omitted_arrows = 0usize;
    for source in &scene.arrows {
        let (dx, dy) = (source.end.x - source.start.x, source.end.y - source.start.y);
        let length = dx.hypot(dy);
        if is_curved(source.kind) || length < 1e-3 {
            omitted_arrows += 1;
            continue;
        }
        arrows.push(ReactionArrow {
            source,
            unit: Point2D::new(dx / length, dy / length),
            length,
            above: Vec::new(),
            below: Vec::new(),
        });
    }

    let mut has_plus = scene.stamps.iter().any(|s| s.kind == ChemStampKind::PlusSign);
    let mut fragments: Vec<Item> = (0..graph.fragments.len())
        .map(|f| Item {
            kind: ItemKind::Fragment(f),
            bounds: graph.fragment_bounds(f),
        })
        .collect();
    let mut texts: Vec<Item> = Vec::new();
    for (t, tb) in scene.text_boxes.iter().enumerate() {
        match plain_text(&tb.content).trim() {
            "" => {}
            "+" => has_plus = true,
            _ => texts.push(Item {
                kind: ItemKind::Text(t),
                bounds: text_bounds(tb),
            }),
        }
    }

    // Conditions: anything centered beside an arrow shaft.
    let beside_arrow = |arrows: &[ReactionArrow<'_>], item: &Item| -> Option<(usize, bool)> {
        let c = item.bounds.center();
        arrows
            .iter()
            .enumerate()
            .filter_map(|(i, arrow)| {
                let (t, left) = arrow.project(c);
                let shaft = Point2D::new(
                    arrow.source.start.x + t * arrow.length * arrow.unit.x,
                    arrow.source.start.y + t * arrow.length * arrow.unit.y,
                );
                let gap = item.bounds.distance_to(shaft);
                ((0.0..=1.0).contains(&t) && gap <= NEAR_PT)
                    .then_some((i, (left > 0.0) == arrow.above_is_left(), gap))
            })
            .min_by(|a, b| a.2.total_cmp(&b.2))
            .map(|(i, above, _)| (i, above))
    };
    for list in [&mut fragments, &mut texts] {
        list.retain(|item| match beside_arrow(&arrows, item) {
            Some((i, true)) => {
                arrows[i].above.push(*item);
                false
            }
            Some((i, false)) => {
                arrows[i].below.push(*item);
                false
            }
            None => true,
        });
    }
    for arrow in &mut arrows {
        for side in [&mut arrow.above, &mut arrow.below] {
            side.sort_by(|a, b| b.bounds.center().y.total_cmp(&a.bounds.center().y));
        }
    }

    // Names: the text closest below a structure.
    let mut names: BTreeMap<usize, usize> = BTreeMap::new();
    let mut named: Vec<(f64, usize, usize)> = Vec::new();
    for text in &texts {
        let ItemKind::Text(t) = text.kind else { continue };
        let c = text.bounds.center();
        for item in &fragments {
            let ItemKind::Fragment(f) = item.kind else { continue };
            let gap = item.bounds.min.y - text.bounds.max.y;
            let above = (item.bounds.min.x - 6.0..=item.bounds.max.x + 6.0).contains(&c.x);
            if above && (-4.0..=NEAR_PT).contains(&gap) {
                named.push((gap, f, t));
            }
        }
    }
    named.sort_by(|a, b| a.0.total_cmp(&b.0));
    for (_, f, t) in named {
        if !names.contains_key(&f) && !names.values().any(|&used| used == t) {
            names.insert(f, t);
        }
    }
    texts.retain(|item| !names.values().any(|&t| item.kind == ItemKind::Text(t)));

    let mut ctx = SchemeContext {
        scene,
        graph,
        opts,
        names,
        libraries: Libraries {
            path_morphing: graph.uses_wavy,
            arrows_meta: false,
        },
    };
    let mut blocks = Vec::new();
    if arrows.is_empty() {
        sort_reading_order(&mut fragments);
        let codes: Vec<String> = fragments
            .iter()
            .filter_map(|item| match item.kind {
                ItemKind::Fragment(f) => Some(ctx.fragment_code(f, fragments.len() > 1)),
                ItemKind::Text(_) => None,
            })
            .collect();
        if has_plus && codes.len() > 1 {
            blocks.push(format!(
                "\\schemestart\n  {}\n\\schemestop",
                codes.join(" \\+ ")
            ));
        } else if !codes.is_empty() {
            blocks.push(codes.join("\\qquad\n"));
        }
        note_unplaced_text(scene, &texts, &mut notes);
    } else {
        // Text in line with an arrow (`HCl`, `[M]`) is a compound; other text has no place.
        let (inline, loose): (Vec<Item>, Vec<Item>) = texts.into_iter().partition(|item| {
            arrows.iter().any(|a| {
                let (t, _) = a.project(item.bounds.center());
                let end = if t < 0.5 { a.source.start } else { a.source.end };
                let on_axis = Point2D::new(
                    item.bounds.center().x,
                    if a.is_steep() { item.bounds.center().y } else { end.y },
                );
                item.bounds.distance_to(on_axis) <= 12.0
                    && item.bounds.distance_to(end) <= 2.0 * NEAR_PT
            })
        });
        note_unplaced_text(scene, &loose, &mut notes);
        let mut items = fragments;
        items.extend(inline);
        blocks = scheme_blocks(&mut ctx, &arrows, items);
    }

    let omitted = [
        ("curved arrow", omitted_arrows),
        ("shape", scene.shapes.len()),
        (
            "stamp",
            scene.stamps.iter().filter(|s| s.kind != ChemStampKind::PlusSign).count(),
        ),
        ("ring fill", scene.ring_fills.len()),
        (
            "radical lobe",
            scene.atoms.iter().filter(|a| a.radical_lobe.is_some()).count(),
        ),
        (
            "atom badge disc",
            scene.atoms.iter().filter(|a| a.badge.is_some()).count(),
        ),
    ];
    let omitted: Vec<String> = omitted
        .iter()
        .filter(|(_, n)| *n > 0)
        .map(|(what, n)| format!("{n} {what}{}", if *n == 1 { "" } else { "s" }))
        .collect();
    if !omitted.is_empty() {
        notes.push(format!("not representable in chemfig, omitted: {}", omitted.join(", ")));
    }
    if graph.delocalized > 0 {
        notes.push(format!(
            "{} aromatic bonds have no alternating structure and are drawn dashed",
            graph.delocalized
        ));
    }
    if !ctx.names.is_empty() {
        // chemfig aligns names on the deepest molecule seen so far; reset it for later figures.
        if let Some(last) = blocks.last_mut() {
            last.push_str("\n\\chemnameinit{}");
        }
    }
    SchemeBody {
        blocks,
        notes,
        libraries: ctx.libraries,
    }
}

fn note_unplaced_text(scene: &SceneGraph, texts: &[Item], notes: &mut Vec<String>) {
    for item in texts {
        if let ItemKind::Text(t) = item.kind {
            let tb = &scene.text_boxes[t];
            notes.push(format!(
                "unplaced text {}: {}",
                tb.id,
                comment_text(&plain_text(&tb.content))
            ));
        }
    }
}

/// Top to bottom by rows of overlapping height, then left to right.
fn sort_reading_order(items: &mut [Item]) {
    items.sort_by(|a, b| b.bounds.center().y.total_cmp(&a.bounds.center().y));
    let mut start = 0;
    while start < items.len() {
        let row = items[start].bounds;
        let mut end = start + 1;
        while end < items.len() && items[end].bounds.max.y > row.center().y {
            end += 1;
        }
        items[start..end]
            .sort_by(|a, b| a.bounds.center().x.total_cmp(&b.bounds.center().x));
        start = end;
    }
}

/// Groups compounds and arrow ends into stations, then writes one scheme per connected group.
fn scheme_blocks(
    ctx: &mut SchemeContext<'_>,
    arrows: &[ReactionArrow<'_>],
    mut items: Vec<Item>,
) -> Vec<String> {
    sort_reading_order(&mut items);
    // Set members: tail of arrow i = 2i, head = 2i + 1, then the items.
    let tail = |i: usize| 2 * i;
    let head = |i: usize| 2 * i + 1;
    let item_slot = |k: usize| 2 * arrows.len() + k;
    let mut sets = DisjointSets::new(2 * arrows.len() + items.len());

    // Arrow ends that face an item, with their distance to it.
    let facing = |item: &Item| -> Vec<(usize, f64, f64)> {
        let c = item.bounds.center();
        let mut ends = Vec::new();
        for (i, arrow) in arrows.iter().enumerate() {
            let (t, _) = arrow.project(c);
            let (slot, end) = if t <= 0.0 {
                (tail(i), arrow.source.start)
            } else if t >= 1.0 {
                (head(i), arrow.source.end)
            } else {
                continue;
            };
            // Distance of the item from the extended shaft.
            let along = (t - if t <= 0.0 { 0.0 } else { 1.0 }) * arrow.length;
            let on_axis =
                Point2D::new(end.x + along * arrow.unit.x, end.y + along * arrow.unit.y);
            ends.push((slot, item.bounds.distance_to(end), item.bounds.distance_to(on_axis)));
        }
        ends
    };
    let mut nearest_item: BTreeMap<usize, (f64, usize)> = BTreeMap::new();
    let mut detached = Vec::new();
    for (k, item) in items.iter().enumerate() {
        let ends = facing(item);
        // Every compound joins the arrow end closest to it.
        match ends.iter().min_by(|a, b| (a.1 + a.2).total_cmp(&(b.1 + b.2))) {
            Some(&(slot, _, _)) => {
                sets.union(item_slot(k), slot);
            }
            None => detached.push(k),
        }
        for (slot, distance, off_axis) in ends {
            if off_axis <= 20.0
                && distance <= 80.0
                && nearest_item.get(&slot).is_none_or(|&(d, _)| distance < d)
            {
                nearest_item.insert(slot, (distance, k));
            }
        }
    }
    // Every arrow end joins the compound directly in front of it, which links `A -> B -> C`.
    for (slot, (_, k)) in nearest_item {
        sets.union(slot, item_slot(k));
    }
    // `A -> B + C -> D`: the next arrow on the same line continues the scheme.
    for (i, arrow) in arrows.iter().enumerate() {
        let next = arrows
            .iter()
            .enumerate()
            .filter(|&(j, _)| j != i)
            .filter_map(|(j, other)| {
                let (t, off) = arrow.project(other.source.start);
                (t > 1.0 && off.abs() <= 20.0).then_some((j, t))
            })
            .min_by(|a, b| a.1.total_cmp(&b.1));
        if let Some((j, _)) = next {
            sets.union(head(i), tail(j));
        }
    }

    let mut stations: BTreeMap<usize, Vec<Item>> = BTreeMap::new();
    for (k, item) in items.iter().enumerate() {
        if !detached.contains(&k) {
            stations.entry(sets.find(item_slot(k))).or_default().push(*item);
        }
    }
    let slots = items.len() + 2 * arrows.len();
    let ends: Vec<(usize, usize)> = (0..arrows.len())
        .map(|i| {
            let (from, to) = (sets.find(tail(i)), sets.find(head(i)));
            // chemfig cannot draw an arrow from a compound to itself, so it leads to nothing.
            (from, if from == to { slots + i } else { to })
        })
        .collect();

    // Begin at stations that no arrow leads to; cycles begin at their first arrow.
    let mut order: Vec<usize> = (0..arrows.len()).collect();
    order.sort_by(|&a, &b| {
        let (p, q) = (arrows[a].source.start, arrows[b].source.start);
        let row = |p: Point2D| (-p.y / (2.0 * NEAR_PT)).round();
        row(p).total_cmp(&row(q)).then(p.x.total_cmp(&q.x))
    });
    let is_product = |station: usize| ends.iter().any(|&(_, to)| to == station);
    let mut starts: Vec<usize> = order.iter().map(|&i| ends[i].0).collect();
    starts.sort_by_key(|&s| is_product(s));

    let mut blocks = Vec::new();
    for (start, mut steps) in plan_steps(&ends, &starts) {
        let mut last = start;
        let is_chain = steps.iter().all(|s| {
            let follows = s.from == last && s.draws_compound;
            last = s.to;
            follows
        });
        // chemfig draws arrows between two existing compounds at the very end, on top of the style
        // of the last arrow it read, and their own styles add up. So they are written last, plain
        // ones first, and each one after a styled one starts from a full reset.
        let is_styled = |step: &Step| {
            let a = arrows[step.arrow].source;
            (ctx.opts.include_colors && a.color.is_some())
                || matches!(a.kind, ArrowKind::Retrosynthetic | ArrowKind::BlockWide)
        };
        steps.sort_by_key(|s| (!s.draws_compound, !s.draws_compound && is_styled(s)));
        let resets: Vec<bool> = (0..steps.len())
            .map(|k| k > 0 && !steps[k - 1].draws_compound && is_styled(&steps[k - 1]))
            .collect();
        let mut code = String::from("\\schemestart\n  ");
        let empty = Vec::new();
        code.push_str(&ctx.station_code(stations.get(&start).unwrap_or(&empty)));
        for (k, step) in steps.iter().enumerate() {
            let names = if is_chain {
                String::new()
            } else {
                // The first arrow names the compound it starts from; later ones refer to it.
                let known = if k == 0 { "" } else { "@" };
                let target = if step.draws_compound { "" } else { "@" };
                format!("({known}s{}--{target}s{})", step.from, step.to)
            };
            let arrow = ctx.arrow_code(&arrows[step.arrow], step.reversed, &names, resets[k]);
            let _ = write!(code, "\n  {arrow}");
            if step.draws_compound {
                let _ = write!(
                    code,
                    "\n  {}",
                    ctx.station_code(stations.get(&step.to).unwrap_or(&empty))
                );
            }
        }
        code.push_str("\n\\schemestop");
        blocks.push(code);
    }
    for k in detached {
        blocks.push(ctx.station_code(&items[k..=k]));
    }
    blocks
}

/// Exports `scene` as LaTeX `chemfig` source. See the [module documentation](self) for the mapping
/// and for how invalid scenes are reported.
#[must_use]
pub fn export_chemfig(scene: &SceneGraph, opts: &ChemfigOptions) -> String {
    let mut libraries = Libraries::default();
    let mut content = String::new();
    let checked = scene.validate().map_err(|e| format!("invalid scene: {e}"));
    match checked.and_then(|()| bundled_style(scene)) {
        Err(reason) => {
            let _ = writeln!(content, "% export failed, {}", comment_text(&reason));
        }
        Ok(style) => {
            let graph = MolGraph::new(scene, &style, opts.include_colors);
            let body = build_body(scene, &graph, opts);
            libraries = body.libraries;
            if opts.include_settings {
                let m = &graph.metrics;
                let _ = writeln!(
                    content,
                    "\\setchemfig{{atom sep={}bp,bond offset={}bp,double bond sep={}bp,\
                     bond style={{line width={}bp}},cram width={}bp,cram dash width={}bp,\
                     cram dash sep={}bp,compound sep={}bp,arrow offset={}bp}}",
                    num(graph.unit, 3),
                    num(m.bond_offset, 2),
                    num(m.double_sep, 2),
                    num(m.line_width, 2),
                    num(m.bold_width, 2),
                    num(m.line_width, 2),
                    num((m.hash_spacing - m.line_width).max(0.5), 2),
                    num(COMPOUND_SEP_PT, 0),
                    num(ARROW_OFFSET_PT, 0),
                );
            }
            content.push_str(&body.blocks.join("\n\\par\\medskip\n"));
            content.push('\n');
            for note in body.notes {
                let _ = writeln!(content, "% {note}");
            }
        }
    }

    let mut library_names = Vec::new();
    if libraries.path_morphing {
        library_names.push("decorations.pathmorphing");
    }
    if libraries.arrows_meta {
        library_names.push("arrows.meta");
    }
    let library_line = if library_names.is_empty() {
        String::new()
    } else {
        format!("\\usetikzlibrary{{{}}}\n", library_names.join(","))
    };
    if opts.standalone {
        format!(
            "\\documentclass[varwidth=\\maxdimen,border=4bp]{{standalone}}\n\\usepackage{{chemfig}}\n\
             {library_line}\\begin{{document}}\n{content}\\end{{document}}\n"
        )
    } else {
        let comment = if library_line.is_empty() {
            String::new()
        } else {
            format!("% {library_line}")
        };
        format!("% Requires in the preamble:\n% \\usepackage{{chemfig}}\n{comment}{content}")
    }
}

// =================================================================================================
// Exact TikZ figure
// =================================================================================================

/// Style sheets by id, so that an export without an explicit style matches the scene's own.
const BUNDLED_STYLES: [(&str, &str); 5] = [
    (
        "acs_journal_14_4pt",
        include_str!("../../../styles/acs_journal_14_4pt.toml"),
    ),
    (
        "nature_research",
        include_str!("../../../styles/nature_research.toml"),
    ),
    (
        "rsc_journal_12_2pt",
        include_str!("../../../styles/rsc_journal_12_2pt.toml"),
    ),
    (
        "slide_16_9_hd",
        include_str!("../../../styles/slide_16_9_hd.toml"),
    ),
    (
        "wiley_angewandte",
        include_str!("../../../styles/wiley_angewandte.toml"),
    ),
];

/// Exports `scene` as a complete LaTeX document with a native `tikzpicture`.
///
/// The figure is produced from the same compiled layout as the SVG and PDF exports, so positions,
/// line weights, arrows, shapes, and text match them at 1:1 scale (`bp` units). It depends on
/// `tikz` only, not on `chemfig`. The style sheet is the bundled one named by
/// [`SceneGraph::style_id`], or the default journal style if the id is unknown.
///
/// TeX cannot represent lengths above 16383 pt, so larger scenes do not compile.
#[must_use]
pub fn export_tikz_standalone(scene: &SceneGraph) -> String {
    let picture = match compile_with_bundled_style(scene) {
        Ok(display) => tikz_picture(&display),
        Err(reason) => format!("% export failed: {}\n", comment_text(&reason)),
    };
    format!(
        "\\documentclass[tikz,border=0bp]{{standalone}}\n\\usepackage[scaled=1]{{helvet}}\n\
         \\renewcommand{{\\familydefault}}{{\\sfdefault}}\n\\begin{{document}}\n{picture}\\end{{document}}\n"
    )
}

/// The bundled style sheet that the scene refers to.
fn bundled_style(scene: &SceneGraph) -> Result<JournalStyle, String> {
    let (id, toml) = BUNDLED_STYLES
        .iter()
        .find(|(id, _)| *id == scene.style_id)
        .unwrap_or(&BUNDLED_STYLES[0]);
    JournalStyle::from_toml_str(id, toml).map_err(|e| e.to_string())
}

fn compile_with_bundled_style(scene: &SceneGraph) -> Result<DisplayScene, String> {
    let style = bundled_style(scene)?;
    compile_scene(scene, &style, &mut FontRegistry::new(), LayoutOptions::default())
        .map_err(|e| e.to_string())
}

fn tikz_picture(display: &DisplayScene) -> String {
    let b = display.bounds;
    let mut out = String::from("\\begin{tikzpicture}[x=1bp,y=1bp,line join=round]\n");
    let mut p = TikzWriter {
        out: &mut out,
        ox: b.min_x,
        oy: b.max_y,
    };
    if [b.min_x, b.min_y, b.max_x, b.max_y].iter().all(|v| v.is_finite()) {
        let (w, h) = (b.max_x - b.min_x, b.max_y - b.min_y);
        let _ = writeln!(
            p.out,
            "  \\path[use as bounding box] (0,0) rectangle ({},{});",
            num(f64::from(w), 2),
            num(f64::from(h), 2)
        );
    }
    // Same paint order as the SVG writer.
    for group in &display.semantic_groups {
        let _ = writeln!(p.out, "  % {}", comment_text(&group.id));
        let paths = |layer: VectorPathLayer| {
            group
                .vector_path_indices
                .iter()
                .filter_map(|&i| display.vector_paths.get(i))
                .filter(move |v| v.layer == layer)
        };
        for &i in &group.backdrop_polygon_indices {
            display.backdrop_polygons.get(i).into_iter().for_each(|x| p.polygon(x));
        }
        for &i in &group.backdrop_line_indices {
            display.backdrop_lines.get(i).into_iter().for_each(|x| p.line(x));
        }
        paths(VectorPathLayer::Backdrop).for_each(|x| p.vector_path(x));
        for &i in &group.line_indices {
            display.lines.get(i).into_iter().for_each(|x| p.line(x));
        }
        paths(VectorPathLayer::Front).for_each(|x| p.vector_path(x));
        for &i in &group.polygon_indices {
            display.polygons.get(i).into_iter().for_each(|x| p.polygon(x));
        }
        for run in group.glyph_run_indices.iter().filter_map(|&i| display.glyph_runs.get(i)) {
            if run.text.trim().is_empty() || !run.font_size_pt.is_finite() {
                continue;
            }
            let Some(at) = p.point([run.x, run.y]) else { continue };
            let size = f64::from(run.font_size_pt);
            let mut font = format!(
                "\\fontsize{{{}bp}}{{{}bp}}\\selectfont",
                num(size, 2),
                num(1.2 * size, 2)
            );
            if matches!(run.font_family, FontFamilyId::StixTwoText | FontFamilyId::StixTwoMath) {
                font.push_str("\\rmfamily");
            }
            if run.bold {
                font.push_str("\\bfseries");
            }
            if run.italic {
                font.push_str("\\itshape");
            }
            let _ = writeln!(
                p.out,
                "  \\node[anchor=base west,inner sep=0pt,outer sep=0pt,{},font={font}] at {at} {{{}}};",
                paint("text", run.color_rgba),
                node_text(&run.text)
            );
        }
    }
    out.push_str("\\end{tikzpicture}\n");
    out
}

/// Text of a TikZ node. TeX ignores spaces at the start of a node, and runs after a subscript often
/// begin with one, so outer spaces become unbreakable.
fn node_text(text: &str) -> String {
    let inner = text.trim_matches(' ');
    let lead = text.len() - text.trim_start_matches(' ').len();
    let trail = text.len() - lead - inner.len();
    format!("{}{}{}", "~".repeat(lead), escape_latex(inner), "~".repeat(trail))
}

/// `what=<color>` plus an opacity option for translucent colors.
fn paint(what: &str, rgba: u32) -> String {
    let [r, g, b, a] = rgba.to_be_bytes();
    let color = tikz_color([r, g, b]);
    if a == 0xFF {
        format!("{what}={color}")
    } else {
        format!("{what}={color},{what} opacity={}", num(f64::from(a) / 255.0, 3))
    }
}

/// Writes display primitives (y-down) as TikZ paths with the origin at the bottom left.
struct TikzWriter<'a> {
    out: &'a mut String,
    ox: f32,
    oy: f32,
}

impl TikzWriter<'_> {
    fn point(&self, p: [f32; 2]) -> Option<String> {
        let (x, y) = (f64::from(p[0] - self.ox), f64::from(self.oy - p[1]));
        (x.is_finite() && y.is_finite()).then(|| format!("({},{})", num(x, 2), num(y, 2)))
    }

    fn stroke(rgba: u32, width: f32, cap: LineCap, dashed: bool) -> String {
        let cap = match cap {
            LineCap::Round => ",line cap=round",
            LineCap::Butt => "",
            LineCap::Square => ",line cap=rect",
        };
        let dash = if dashed { ",dash pattern=on 2.4bp off 1.8bp" } else { "" };
        format!(
            "{},line width={}bp{cap}{dash}",
            paint("draw", rgba),
            num(f64::from(width), 2)
        )
    }

    fn line(&mut self, l: &DisplayLine) {
        if let (Some(a), Some(b)) = (self.point([l.x1, l.y1]), self.point([l.x2, l.y2])) {
            let style = Self::stroke(l.color_rgba, l.width_pt, l.cap, l.dashed);
            let _ = writeln!(self.out, "  \\path[{style}] {a} -- {b};");
        }
    }

    fn polygon(&mut self, poly: &DisplayPolygon) {
        let points: Option<Vec<String>> = poly.points.iter().map(|&p| self.point(p)).collect();
        if let Some(points) = points.filter(|p| p.len() >= 3) {
            let _ = writeln!(
                self.out,
                "  \\path[{}] {} -- cycle;",
                paint("fill", poly.color_rgba),
                points.join(" -- ")
            );
        }
    }

    fn vector_path(&mut self, path: &DisplayVectorPath) {
        let mut style = Vec::new();
        if let Some(rgba) = path.fill_rgba {
            style.push(paint("fill", rgba));
        }
        if let Some(rgba) = path.stroke_rgba
            && path.stroke_width_pt.is_finite()
            && path.stroke_width_pt > 0.0
        {
            style.push(Self::stroke(rgba, path.stroke_width_pt, path.stroke_cap, path.dashed));
        }
        let mut code = String::new();
        let mut at = [0.0_f32; 2];
        for &verb in &path.verbs {
            let segment = match verb {
                PathVerb::MoveTo(p) => {
                    at = p;
                    self.point(p).map(|p| format!(" {p}"))
                }
                PathVerb::LineTo(p) => {
                    at = p;
                    self.point(p).map(|p| format!(" -- {p}"))
                }
                PathVerb::QuadTo(c, p) => {
                    // Exact cubic form of a quadratic curve.
                    let toward = |from: [f32; 2]| {
                        [
                            from[0] + (c[0] - from[0]) * 2.0 / 3.0,
                            from[1] + (c[1] - from[1]) * 2.0 / 3.0,
                        ]
                    };
                    let curve = self.curve(toward(at), toward(p), p);
                    at = p;
                    curve
                }
                PathVerb::CurveTo(c1, c2, p) => {
                    at = p;
                    self.curve(c1, c2, p)
                }
                PathVerb::Close => Some(" -- cycle".to_owned()),
            };
            let Some(segment) = segment else { return };
            code.push_str(&segment);
        }
        if !code.is_empty() && !style.is_empty() {
            let _ = writeln!(self.out, "  \\path[{}]{code};", style.join(","));
        }
    }

    fn curve(&self, c1: [f32; 2], c2: [f32; 2], p: [f32; 2]) -> Option<String> {
        Some(format!(
            " .. controls {} and {} .. {}",
            self.point(c1)?,
            self.point(c2)?,
            self.point(p)?
        ))
    }
}

// =================================================================================================
// Overleaf / LaTeX `compounds.sty` Atomic Macro Generator
// =================================================================================================

/// Specification for one compound's symbolic LaTeX macros in Overleaf `compounds.sty`.
///
/// Manuscripts reference immutable symbolic keys (`\cmpd{cmpd_001}`, `\yield{cmpd_001}`,
/// `\hrms{cmpd_001}`, `\expblock{cmpd_001}`) so atomic compound renumbering updates a single
/// deterministic `.sty` file with minimal line-by-line diffs.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct LatexCompoundMacro {
    /// Immutable symbolic identifier (e.g., `"cmpd_001"`).
    pub compound_id: String,
    /// Manuscript display number rendered in bold by `\cmpd{<id>}` (e.g., `"4b"`).
    pub display_label: String,
    /// Optional compound name rendered in the header of `\expblock{<id>}`.
    pub name: Option<String>,
    /// Optional isolated yield rendered by `\yield{<id>}` (e.g., `"90%"` or `"165 mg, 90%"`).
    pub yield_text: Option<String>,
    /// Optional experimental HRMS clause rendered by `\hrms{<id>}`.
    pub hrms_text: Option<String>,
    /// Optional full experimental / characterization text rendered by `\expblock{<id>}`.
    pub experimental_block: Option<String>,
}

impl LatexCompoundMacro {
    /// Creates a minimal macro entry mapping `compound_id` to bold `display_label`.
    #[must_use]
    pub fn new(compound_id: impl Into<String>, display_label: impl Into<String>) -> Self {
        Self {
            compound_id: compound_id.into(),
            display_label: display_label.into(),
            name: None,
            yield_text: None,
            hrms_text: None,
            experimental_block: None,
        }
    }

    /// Builds a complete Overleaf macro entry from a [`chem_model::si_docx::CompoundExperimentalEntry`].
    #[must_use]
    pub fn from_experimental_entry(
        compound_id: impl Into<String>,
        entry: &chem_model::si_docx::CompoundExperimentalEntry,
    ) -> Self {
        let name = (!entry.name.trim().is_empty()).then(|| entry.name.trim().to_owned());
        let yield_text = entry
            .appearance_and_yield
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_owned);
        let hrms_text = entry.hrms.as_ref().map(|h| {
            let method = h.method.trim();
            let method_part = if method.is_empty() {
                String::new()
            } else {
                format!(" ({method})")
            };
            format!(
                "HRMS{method_part} m/z: {} calcd for {} {:.4}; found {:.4}.",
                h.adduct.trim(),
                h.formula.trim(),
                h.calculated_mz,
                h.found_mz
            )
        });

        let mut parts = Vec::new();
        if let Some(proc_text) = entry.procedure.as_deref().map(str::trim).filter(|s| !s.is_empty())
        {
            parts.push(ensure_sentence_period(proc_text));
        }
        if let Some(ref y) = yield_text {
            parts.push(ensure_sentence_period(y));
        }
        if let Some(mp) = entry
            .melting_point
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
        {
            parts.push(format!("mp {}.", mp.trim_end_matches('.')));
        }
        if let Some(ref rf) = entry.rf {
            match rf.eluent.as_deref().map(str::trim).filter(|s| !s.is_empty()) {
                Some(el) => parts.push(format!("Rf = {:.2} ({el}).", rf.value)),
                None => parts.push(format!("Rf = {:.2}.", rf.value)),
            }
        }
        if let Some(ref nmr) = entry.nmr_1h {
            parts.push(format_nmr_1d_plain("1H", false, nmr, 2));
        }
        if let Some(ref nmr) = entry.nmr_13c {
            parts.push(format_nmr_1d_plain("13C", nmr.proton_decoupled, nmr, 1));
        }
        if let Some(ref nmr) = entry.nmr_19f {
            parts.push(format_nmr_1d_plain("19F", nmr.proton_decoupled, nmr, 1));
        }
        if let Some(ref nmr) = entry.nmr_31p {
            parts.push(format_nmr_1d_plain("31P", nmr.proton_decoupled, nmr, 1));
        }
        if let Some(ref h) = hrms_text {
            parts.push(h.clone());
        }

        Self {
            compound_id: compound_id.into(),
            display_label: entry.label.trim().to_owned(),
            name,
            yield_text,
            hrms_text,
            experimental_block: (!parts.is_empty()).then(|| parts.join(" ")),
        }
    }
}

fn ensure_sentence_period(s: &str) -> String {
    let t = s.trim();
    if t.ends_with('.') {
        t.to_owned()
    } else {
        format!("{t}.")
    }
}

fn format_nmr_1d_plain(
    nucleus: &str,
    decoupled: bool,
    spec: &chem_model::si_docx::Nmr1DSpec,
    decimals: usize,
) -> String {
    let nuc_hdr = if decoupled && nucleus != "1H" {
        format!("{nucleus}{{1H}}")
    } else {
        nucleus.to_owned()
    };
    let elem = nucleus.trim_start_matches(|c: char| c.is_ascii_digit());
    let body = if spec.peaks.is_empty() {
        spec.raw_text
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .unwrap_or("no signals reported")
            .to_owned()
    } else {
        spec.peaks
            .iter()
            .map(|pk| {
                let shift = if let Some((hi, lo)) = pk.shift_range_ppm {
                    let (h, l) = if hi >= lo { (hi, lo) } else { (lo, hi) };
                    format!("{h:.decimals$}--{l:.decimals$}")
                } else {
                    format!("{:.decimals$}", pk.shift_ppm)
                };
                let mut details = Vec::new();
                if let Some(m) = pk.multiplicity.as_deref().map(str::trim).filter(|s| !s.is_empty())
                    && !(elem == "C" && m.eq_ignore_ascii_case("s") && pk.j_hz.is_empty())
                {
                    details.push(m.to_owned());
                }
                let mut js: Vec<f64> = pk.j_hz.iter().copied().filter(|v| *v > 0.0).collect();
                js.sort_by(|a, b| b.total_cmp(a));
                if !js.is_empty() {
                    let j_str = js
                        .iter()
                        .map(|j| format!("{j:.1}"))
                        .collect::<Vec<_>>()
                        .join(", ");
                    details.push(format!("J = {j_str} Hz"));
                }
                if let Some(n) = pk.integral {
                    if (n - n.round()).abs() < 0.05 {
                        details.push(format!("{:.0}{elem}", n.round()));
                    } else {
                        details.push(format!("{n:.1}{elem}"));
                    }
                }
                if let Some(a) = pk.assignment.as_deref().map(str::trim).filter(|s| !s.is_empty()) {
                    details.push(a.to_owned());
                }
                if details.is_empty() {
                    shift
                } else {
                    format!("{shift} ({})", details.join(", "))
                }
            })
            .collect::<Vec<_>>()
            .join(", ")
    };
    format!(
        "{nuc_hdr} NMR ({:.0} MHz, {}): δ {}.",
        spec.frequency_mhz.round(),
        spec.solvent.trim(),
        body.trim_end_matches('.')
    )
}

/// Sanitizes a symbolic macro key (`cmpd_001`) so it contains only TeX-safe `\detokenize` identifier
/// characters (`A-Za-z0-9_:-.`), stripping braces, backslashes, comments, and control codes.
fn sanitize_macro_key(raw: &str) -> String {
    let mut out = String::with_capacity(raw.len());
    for ch in raw.trim().chars() {
        if ch.is_ascii_alphanumeric() || matches!(ch, '_' | '-' | ':' | '.') {
            out.push(ch);
        } else if !out.ends_with('_') && !out.is_empty() {
            out.push('_');
        }
    }
    let clean = out.trim_matches('_');
    if clean.is_empty() {
        "cmpd_unnamed".to_owned()
    } else {
        clean.to_owned()
    }
}

/// Formats chemistry prose into publication LaTeX (italic *J* and *m*/*z*, superscript nuclei
/// `1H`/`13C`/`19F`/`31P` and ion charges, subscript solvent/formula stoichiometry) while
/// strictly escaping all special TeX characters (`%`, `&`, `$`, `_`, `#`, `{`, `}`, `\`).
fn format_chemistry_latex(input: &str) -> String {
    let mut out = String::with_capacity(input.len() + 32);
    let mut plain = String::new();
    let flush = |out: &mut String, buf: &mut String| {
        if !buf.is_empty() {
            out.push_str(&escape_latex(buf));
            buf.clear();
        }
    };

    let mut i = 0usize;
    while i < input.len() {
        let rest = &input[i..];
        let prev_boundary = input[..i]
            .chars()
            .next_back()
            .is_none_or(|c| !c.is_ascii_alphanumeric());

        if prev_boundary {
            // Decoupled & plain NMR nuclei.
            let mut matched_nuc = false;
            for (pat, tex) in [
                ("13C{1H}", "\\textsuperscript{13}C\\{\\textsuperscript{1}H\\}"),
                ("19F{1H}", "\\textsuperscript{19}F\\{\\textsuperscript{1}H\\}"),
                ("31P{1H}", "\\textsuperscript{31}P\\{\\textsuperscript{1}H\\}"),
                ("1H NMR", "\\textsuperscript{1}H NMR"),
                ("13C NMR", "\\textsuperscript{13}C NMR"),
                ("19F NMR", "\\textsuperscript{19}F NMR"),
                ("31P NMR", "\\textsuperscript{31}P NMR"),
            ] {
                if rest.starts_with(pat)
                    && rest[pat.len()..]
                        .chars()
                        .next()
                        .is_none_or(|c| !c.is_ascii_alphanumeric())
                {
                    flush(&mut out, &mut plain);
                    out.push_str(tex);
                    i += pat.len();
                    matched_nuc = true;
                    break;
                }
            }
            if matched_nuc {
                continue;
            }

            if rest.starts_with("m/z")
                && rest[3..]
                    .chars()
                    .next()
                    .is_none_or(|c| !c.is_ascii_alphanumeric())
            {
                flush(&mut out, &mut plain);
                out.push_str("\\textit{m}/\\textit{z}");
                i += 3;
                continue;
            }

            if rest.starts_with("J =") || rest.starts_with("J=") {
                flush(&mut out, &mut plain);
                out.push_str("\\textit{J}");
                i += 1;
                continue;
            }

            for (solv, tex) in [
                ("DMSO-d6", "DMSO-\\textit{d}\\textsubscript{6}"),
                ("acetone-d6", "acetone-\\textit{d}\\textsubscript{6}"),
                ("THF-d8", "THF-\\textit{d}\\textsubscript{8}"),
                ("CDCl3", "CDCl\\textsubscript{3}"),
                ("CD3OD", "CD\\textsubscript{3}OD"),
                ("CD2Cl2", "CD\\textsubscript{2}Cl\\textsubscript{2}"),
                ("CD3CN", "CD\\textsubscript{3}CN"),
                ("D2O", "D\\textsubscript{2}O"),
                ("C6D6", "C\\textsubscript{6}D\\textsubscript{6}"),
            ] {
                if rest.starts_with(solv)
                    && rest[solv.len()..]
                        .chars()
                        .next()
                        .is_none_or(|c| !c.is_ascii_alphanumeric())
                {
                    flush(&mut out, &mut plain);
                    out.push_str(tex);
                    i += solv.len();
                    matched_nuc = true;
                    break;
                }
            }
            if matched_nuc {
                continue;
            }
        }

        let ch = rest.chars().next().unwrap_or(' ');
        plain.push(ch);
        i += ch.len_utf8();
    }
    flush(&mut out, &mut plain);
    out
}

/// Generates a clean, deterministic Overleaf `compounds.sty` LaTeX2e package defining:
/// - `\cmpd{cmpd_001}` → `\textbf{4b}`
/// - `\yield{cmpd_001}` → formatted isolated yield
/// - `\hrms{cmpd_001}` → formatted experimental HRMS clause
/// - `\expblock{cmpd_001}` → formatted bold header + full characterization paragraph
///
/// Entries are emitted in canonical `compound_id` order so atomic compound renumbering produces a
/// minimal, conflict-free `.sty` diff in Git and Overleaf.
#[must_use]
pub fn generate_overleaf_compounds_sty(entries: &[LatexCompoundMacro]) -> String {
    let mut ordered: BTreeMap<String, &LatexCompoundMacro> = BTreeMap::new();
    for entry in entries {
        let key = sanitize_macro_key(&entry.compound_id);
        ordered.insert(key, entry);
    }

    let mut out = String::with_capacity(1024 + ordered.len() * 320);
    out.push_str(concat!(
        "% Generated deterministically by BondSmith — Overleaf atomic compound macros.\n",
        "\\NeedsTeXFormat{LaTeX2e}\n",
        "\\ProvidesPackage{compounds}[2026/01/01 BondSmith Atomic Compound Macros]\n\n",
        "\\makeatletter\n",
        "\\newcommand{\\bs@define}[3]{%\n",
        "  \\expandafter\\def\\csname bs@#1@\\detokenize{#2}\\endcsname{#3}%\n",
        "}\n",
        "\\newcommand{\\bs@lookup}[2]{%\n",
        "  \\@ifundefined{bs@#1@\\detokenize{#2}}{%\n",
        "    \\PackageWarning{compounds}{Unknown BondSmith #1 key `\\detokenize{#2}'}%\n",
        "    \\textbf{??}%\n",
        "  }{%\n",
        "    \\csname bs@#1@\\detokenize{#2}\\endcsname%\n",
        "  }%\n",
        "}\n",
        "\\DeclareRobustCommand{\\cmpd}[1]{\\bs@lookup{cmpd}{#1}}\n",
        "\\DeclareRobustCommand{\\yield}[1]{\\bs@lookup{yield}{#1}}\n",
        "\\DeclareRobustCommand{\\hrms}[1]{\\bs@lookup{hrms}{#1}}\n",
        "\\DeclareRobustCommand{\\expblock}[1]{\\bs@lookup{expblock}{#1}}\n\n",
    ));

    for (key, entry) in ordered {
        let label_raw = entry.display_label.trim();
        let label_tex = escape_latex(if label_raw.is_empty() {
            key.as_str()
        } else {
            label_raw
        });
        let cmpd_expansion = format!("\\textbf{{{label_tex}}}");

        let yield_expansion = entry
            .yield_text
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map_or_else(String::new, escape_latex);

        let hrms_expansion = entry
            .hrms_text
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map_or_else(String::new, format_chemistry_latex);

        let header_tex = match entry.name.as_deref().map(str::trim).filter(|s| !s.is_empty()) {
            Some(name) => format!("\\textbf{{{} ({label_tex}).}}", escape_latex(name)),
            None => format!("\\textbf{{{label_tex}.}}"),
        };

        let body_tex = match entry
            .experimental_block
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
        {
            Some(exp) => format!(" {}", format_chemistry_latex(exp)),
            None => {
                let mut auto_parts = Vec::new();
                if !yield_expansion.is_empty() {
                    auto_parts.push(ensure_sentence_period(&yield_expansion));
                }
                if !hrms_expansion.is_empty() {
                    auto_parts.push(ensure_sentence_period(&hrms_expansion));
                }
                if auto_parts.is_empty() {
                    String::new()
                } else {
                    format!(" {}", auto_parts.join(" "))
                }
            }
        };
        let expblock_expansion = format!("{header_tex}{body_tex}");

        let _ = writeln!(out, "% --- {key} ({label_tex}) ---");
        let _ = writeln!(out, "\\bs@define{{cmpd}}{{{key}}}{{{cmpd_expansion}}}");
        let _ = writeln!(out, "\\bs@define{{yield}}{{{key}}}{{{yield_expansion}}}");
        let _ = writeln!(out, "\\bs@define{{hrms}}{{{key}}}{{{hrms_expansion}}}");
        let _ = writeln!(out, "\\bs@define{{expblock}}{{{key}}}{{{expblock_expansion}}}");
    }

    out.push_str("\\makeatother\n\\endinput\n");
    out
}
