//! Provider-neutral context estimation, `/compact` transcript compression, and
//! cross-agent **Chemistry Handoff Capsule** generation.
//!
//! Works 100% offline with zero cloud dependencies (safe in `StrictOffline` mode):
//! - Ground-truth chemistry facts (active compound formula/MW/SMILES, live validation
//!   warnings, active NMR spectrum summary, and study compound list) are pulled directly
//!   from [`ToolContext`] so they are never fabricated during a model switch.
//! - Older turns are deterministically distilled while preserving chemical identifiers
//!   (SMILES, formulas, `δ` ppm shifts, atom labels like `[C4]`, and decisions), and
//!   the most recent turns are kept verbatim.

use serde::{Deserialize, Serialize};
use serde_json::Value;

use crate::config::ProviderKind;
use crate::providers::{ChatMessage, ChatRole};
use crate::tools::{ToolContext, format_structure_warnings_summary};

/// Default number of recent chat turns kept verbatim when compacting or handing off.
pub const DEFAULT_KEEP_RECENT_TURNS: usize = 4;

/// Maximum number of recent chat turns allowed to be kept verbatim.
pub const MAX_KEEP_RECENT_TURNS: usize = 12;

/// Maximum distilled highlight bullets extracted from compacted turns.
const MAX_DISTILLED_HIGHLIGHTS: usize = 14;

/// Maximum character length of one distilled highlight line.
const MAX_HIGHLIGHT_CHARS: usize = 240;

/// Live estimate of how full the active model's context window is.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ContextUsageEstimate {
    pub estimated_tokens: usize,
    pub context_limit: usize,
    pub fill_pct: f32,
    pub message_count: usize,
    pub should_recommend_compact: bool,
}

/// Request payload for [`build_chemistry_handoff_capsule`].
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct HandoffRequest {
    pub from_provider: ProviderKind,
    #[serde(default)]
    pub from_model: String,
    pub to_provider: ProviderKind,
    #[serde(default)]
    pub to_model: String,
    #[serde(default)]
    pub messages: Vec<ChatMessage>,
    #[serde(default)]
    pub keep_recent_turns: Option<usize>,
    #[serde(default)]
    pub note: Option<String>,
}

/// Deterministic provider-neutral handoff capsule produced for `/compact` or
/// mid-conversation model/provider switching.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct HandoffCapsule {
    /// Clean human-readable Markdown summary shown as an inline handoff card in chat.
    pub summary_markdown: String,
    /// Compacted provider-neutral messages ready to seed the next turn on `to_provider`.
    pub compacted_messages: Vec<ChatMessage>,
    /// Number of older turns folded into the capsule summary.
    pub compacted_turn_count: usize,
    /// Number of recent turns preserved verbatim after the capsule lead-in.
    pub preserved_recent_count: usize,
    /// Estimated token count of the original transcript.
    pub tokens_before: usize,
    /// Estimated token count of `compacted_messages`.
    pub tokens_after: usize,
    /// Ground-truth chemistry facts extracted directly from the live workspace state.
    pub pinned_facts: Vec<String>,
    pub from_provider: ProviderKind,
    pub from_model: String,
    pub to_provider: ProviderKind,
    pub to_model: String,
}

/// Returns a conservative context-window size (in tokens) for a `(provider, model)` pair.
#[must_use]
pub fn estimate_context_window(provider: ProviderKind, model: &str) -> usize {
    let lower = model.trim().to_ascii_lowercase();
    if lower.contains("[1m]") || lower.contains("1m") {
        return 1_000_000;
    }
    match provider {
        ProviderKind::GeminiCli | ProviderKind::GeminiApi => 1_000_000,
        ProviderKind::ClaudeCli | ProviderKind::AnthropicApi => 200_000,
        ProviderKind::CodexCli | ProviderKind::OpenAiCompatibleApi => {
            if lower.contains("gemini") {
                1_000_000
            } else if lower.contains("gpt-5")
                || lower.contains("gpt-6")
                || lower.contains("o3")
                || lower.contains("o4")
                || lower.contains("codex")
            {
                272_000
            } else if lower.contains("claude") {
                200_000
            } else {
                128_000
            }
        }
        ProviderKind::OllamaLocal => {
            if lower.contains("qwen3") || lower.contains("llama3.3") || lower.contains("deepseek") {
                65_536
            } else {
                32_768
            }
        }
    }
}

/// Rough, deterministic token estimate (~3.8 chars/token + per-turn framing overhead).
#[must_use]
pub fn estimate_text_tokens(text: &str) -> usize {
    let chars = text.chars().count();
    if chars == 0 {
        return 0;
    }
    (chars.saturating_mul(10)).div_ceil(38)
}

/// Estimates total context usage for a chat transcript plus pinned chemistry/system context.
#[must_use]
pub fn estimate_context_usage(
    provider: ProviderKind,
    model: &str,
    messages: &[ChatMessage],
    pinned_context_chars: usize,
) -> ContextUsageEstimate {
    let context_limit = estimate_context_window(provider, model).max(8_192);
    // ~950 tokens for BondSmith system prompt + tool schema framing.
    let base_prompt_tokens = 950_usize + (pinned_context_chars / 4);
    let transcript_tokens: usize = messages
        .iter()
        .map(|m| estimate_text_tokens(&m.content).saturating_add(12))
        .sum();
    let estimated_tokens = base_prompt_tokens.saturating_add(transcript_tokens);
    let fill_pct = ((estimated_tokens as f64 / context_limit as f64) * 100.0).clamp(0.0, 100.0) as f32;
    let should_recommend_compact = fill_pct >= 65.0 || messages.len() >= 16;

    ContextUsageEstimate {
        estimated_tokens,
        context_limit,
        fill_pct,
        message_count: messages.len(),
        should_recommend_compact,
    }
}

/// Builds a deterministic, grounded **Chemistry Handoff Capsule** for `/compact` or
/// mid-conversation model/provider switching.
#[must_use]
pub fn build_chemistry_handoff_capsule(
    req: &HandoffRequest,
    ctx: Option<&ToolContext>,
) -> HandoffCapsule {
    let clean_messages: Vec<ChatMessage> = req
        .messages
        .iter()
        .filter(|m| m.role != ChatRole::System && !m.content.trim().is_empty())
        .cloned()
        .collect();

    let tokens_before: usize = clean_messages
        .iter()
        .map(|m| estimate_text_tokens(&m.content).saturating_add(12))
        .sum();

    let keep_recent = req
        .keep_recent_turns
        .unwrap_or(DEFAULT_KEEP_RECENT_TURNS)
        .min(MAX_KEEP_RECENT_TURNS);

    let split_idx = if clean_messages.len() > keep_recent {
        clean_messages.len() - keep_recent
    } else {
        0
    };

    let older = &clean_messages[..split_idx];
    let recent = &clean_messages[split_idx..];

    let pinned_facts = ctx.map(extract_pinned_chemistry_facts).unwrap_or_default();
    let highlights = distill_older_turns(older);

    let from_label = format_provider_model(req.from_provider, &req.from_model);
    let to_label = format_provider_model(req.to_provider, &req.to_model);
    let is_switch = req.from_provider != req.to_provider || req.from_model != req.to_model;

    let mut summary_lines = Vec::new();
    if is_switch {
        summary_lines.push(format!(
            "**Chemistry Handoff Capsule** (`{from_label}` → `{to_label}`)"
        ));
    } else {
        summary_lines.push(format!(
            "**Compacted Chemistry Context** (`{to_label}`)"
        ));
    }

    if let Some(note) = req.note.as_deref().map(str::trim).filter(|s| !s.is_empty()) {
        summary_lines.push(format!("_Handoff note:_ {note}"));
    }

    if !pinned_facts.is_empty() {
        summary_lines.push(String::new());
        summary_lines.push("**Pinned Live Chemistry State (Engine-Verified):**".to_owned());
        for fact in &pinned_facts {
            summary_lines.push(format!("- {fact}"));
        }
    }

    if !highlights.is_empty() {
        summary_lines.push(String::new());
        summary_lines.push(format!(
            "**Condensed Prior Discussion ({} turn{}):**",
            older.len(),
            if older.len() == 1 { "" } else { "s" }
        ));
        for h in &highlights {
            summary_lines.push(format!("- {h}"));
        }
    } else if older.is_empty() && !recent.is_empty() {
        summary_lines.push(String::new());
        summary_lines.push(format!(
            "_Preserved all {} recent turn{} verbatim with live canvas context pinned._",
            recent.len(),
            if recent.len() == 1 { "" } else { "s" }
        ));
    }

    let summary_markdown = summary_lines.join("\n");

    let mut compacted_messages = Vec::with_capacity(recent.len() + 2);
    if !pinned_facts.is_empty() || !highlights.is_empty() || is_switch {
        let mut lead_in = String::from(
            "[BondSmith Chemistry Handoff Capsule — continue seamlessly from this verified context; \
             always verify any new masses, formulas, or NMR peaks via BondSmith tools]\n\n",
        );
        lead_in.push_str(&summary_markdown);
        compacted_messages.push(ChatMessage {
            role: ChatRole::User,
            content: lead_in,
        });
        compacted_messages.push(ChatMessage {
            role: ChatRole::Assistant,
            content: format!(
                "Context handoff received ({to_label}). I have the pinned live chemistry state and prior discussion summary and am ready to continue."
            ),
        });
    }
    compacted_messages.extend(recent.iter().cloned());

    let tokens_after: usize = compacted_messages
        .iter()
        .map(|m| estimate_text_tokens(&m.content).saturating_add(12))
        .sum();

    HandoffCapsule {
        summary_markdown,
        compacted_messages,
        compacted_turn_count: older.len(),
        preserved_recent_count: recent.len(),
        tokens_before,
        tokens_after,
        pinned_facts,
        from_provider: req.from_provider,
        from_model: req.from_model.clone(),
        to_provider: req.to_provider,
        to_model: req.to_model.clone(),
    }
}

fn format_provider_model(provider: ProviderKind, model: &str) -> String {
    let trimmed = model.trim();
    if trimmed.is_empty() {
        provider.display_name().to_owned()
    } else {
        format!("{} · {}", provider.display_name(), trimmed)
    }
}

/// Extracts strictly grounded, engine-verified facts from [`ToolContext`].
fn extract_pinned_chemistry_facts(ctx: &ToolContext) -> Vec<String> {
    let mut facts = Vec::new();

    if let Some(scene) = ctx.active_scene.as_ref() {
        let atoms = scene.atoms.len();
        let bonds = scene.bonds.len();
        let arrows = scene.arrows.len();
        let mut line = format!("Canvas scene: {atoms} atoms, {bonds} bonds");
        if arrows > 0 {
            line.push_str(&format!(", {arrows} reaction arrow(s)"));
        }
        facts.push(line);
    }

    if let Some(v) = ctx.active_study_summary.as_ref()
        && let Some(active_id) = v.get("active_compound_id").and_then(Value::as_str)
        && let Some(compounds) = v.get("compounds").and_then(Value::as_array)
    {
        if let Some(active) = compounds
            .iter()
            .find(|c| c.get("id").and_then(Value::as_str) == Some(active_id))
        {
            let label = active
                .get("label")
                .or_else(|| active.get("name"))
                .and_then(Value::as_str)
                .unwrap_or(active_id);
            let formula = active.get("formula").and_then(Value::as_str);
            let smiles = active.get("smiles").and_then(Value::as_str);
            let mw = active
                .get("molecular_weight")
                .or_else(|| active.get("mw"))
                .and_then(Value::as_f64);
            let mut desc = format!("Active compound: {label}");
            if let Some(f) = formula.filter(|s| !s.is_empty()) {
                desc.push_str(&format!(" ({f}"));
                if let Some(m) = mw {
                    desc.push_str(&format!(", MW {m:.2}"));
                }
                desc.push(')');
            }
            if let Some(s) = smiles.filter(|s| !s.is_empty()) {
                desc.push_str(&format!(", SMILES `{}`", truncate_chars(s, 96)));
            }
            facts.push(desc);
        }
        if compounds.len() > 1 {
            facts.push(format!("Study contains {} compounds total", compounds.len()));
        }
    }

    if !ctx.live_warnings.is_empty() {
        let summary = format_structure_warnings_summary(&ctx.live_warnings);
        if let Some(first_line) = summary.lines().next() {
            facts.push(format!(
                "Live structure validation: {}",
                truncate_chars(first_line.trim(), 180)
            ));
        }
    }

    if let Some(nmr) = ctx.live_nmr_snapshot.as_ref() {
        let nucleus = if nmr.nucleus.trim().is_empty() {
            "1H"
        } else {
            nmr.nucleus.trim()
        };
        let solvent = if nmr.solvent.trim().is_empty() {
            "unspecified solvent"
        } else {
            nmr.solvent.trim()
        };
        let freq = if nmr.spectrometer_mhz > 0.0 {
            format!("{:.1} MHz", nmr.spectrometer_mhz)
        } else {
            "NMR".to_owned()
        };
        let title = nmr
            .experiment_title
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .unwrap_or("active spectrum");
        facts.push(format!(
            "Active spectrum: {nucleus} {freq} in {solvent} ({title}, {} points)",
            nmr.intensity.len()
        ));
    }

    facts
}

/// Deterministically distills older user/assistant turns into concise, high-signal bullets.
fn distill_older_turns(older: &[ChatMessage]) -> Vec<String> {
    if older.is_empty() {
        return Vec::new();
    }

    let mut bullets = Vec::new();
    for msg in older {
        if bullets.len() >= MAX_DISTILLED_HIGHLIGHTS {
            break;
        }
        let prefix = match msg.role {
            ChatRole::User => "User asked",
            ChatRole::Assistant => "Assistant noted",
            ChatRole::System => continue,
        };
        let snippet = extract_salient_sentence(&msg.content);
        if snippet.is_empty() {
            continue;
        }
        // Avoid duplicating previous handoff wrappers verbatim when compacting repeatedly.
        if snippet.starts_with("[BondSmith Chemistry Handoff Capsule")
            || snippet.starts_with("Context handoff received")
        {
            continue;
        }
        bullets.push(format!("{prefix}: {snippet}"));
    }

    if older.len() > bullets.len() && bullets.len() >= MAX_DISTILLED_HIGHLIGHTS {
        let omitted = older.len() - bullets.len();
        bullets.push(format!("({omitted} additional earlier turns condensed)"));
    }
    bullets
}

fn extract_salient_sentence(content: &str) -> String {
    // Strip fenced code blocks (often bulky JSON or SVG) while keeping prose/headings.
    let mut cleaned_lines = Vec::new();
    let mut in_fence = false;
    for raw in content.lines() {
        let trimmed = raw.trim();
        if trimmed.starts_with("```") {
            in_fence = !in_fence;
            continue;
        }
        if in_fence || trimmed.is_empty() {
            continue;
        }
        let plain = trimmed
            .trim_start_matches('#')
            .trim_start_matches(['-', '*', '•'])
            .trim();
        if !plain.is_empty() {
            cleaned_lines.push(plain);
        }
    }
    if cleaned_lines.is_empty() {
        return String::new();
    }
    // Prefer a line carrying concrete chemistry signals (δ, ppm, SMILES, J =, MW, warning, etc.)
    // when the first line is generic filler.
    let chosen = cleaned_lines
        .iter()
        .take(4)
        .find(|line| {
            let l = line.to_ascii_lowercase();
            line.contains('δ')
                || l.contains("ppm")
                || l.contains("smiles")
                || l.contains("hrms")
                || l.contains("nmr")
                || l.contains("mw")
                || l.contains("warning")
                || l.contains("scheme")
        })
        .copied()
        .unwrap_or(cleaned_lines[0]);

    truncate_chars(chosen, MAX_HIGHLIGHT_CHARS)
}

fn truncate_chars(s: &str, max_chars: usize) -> String {
    let mut out = String::new();
    for (count, ch) in s.chars().enumerate() {
        if count >= max_chars {
            out.push('…');
            return out;
        }
        out.push(ch);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use chem_model::SceneGraph;

    #[test]
    fn context_window_limits_reflect_provider_and_1m_tags() {
        assert_eq!(
            estimate_context_window(ProviderKind::ClaudeCli, "claude-sonnet-5-5"),
            200_000
        );
        assert_eq!(
            estimate_context_window(ProviderKind::ClaudeCli, "claude-opus-5-5[1m]"),
            1_000_000
        );
        assert_eq!(
            estimate_context_window(ProviderKind::GeminiCli, "gemini-3.1-pro"),
            1_000_000
        );
        assert_eq!(
            estimate_context_window(ProviderKind::CodexCli, "gpt-5.4-codex"),
            272_000
        );
        assert_eq!(
            estimate_context_window(ProviderKind::OllamaLocal, "qwen3:14b"),
            65_536
        );
    }

    #[test]
    fn handoff_capsule_pins_live_chemistry_state_and_compacts_older_turns() {
        let scene = SceneGraph::new("acs-1996");

        let mut ctx = ToolContext::new();
        ctx.active_scene = Some(scene);
        ctx.active_study_summary = Some(serde_json::json!({
            "active_compound_id": "cmpd_1",
            "compounds": [{
                "id": "cmpd_1",
                "label": "3a (4-fluorobiphenyl)",
                "formula": "C12H9F",
                "molecular_weight": 172.20,
                "smiles": "Fc1ccc(-c2ccccc2)cc1"
            }]
        }));

        let messages = vec![
            ChatMessage {
                role: ChatRole::User,
                content: "Check the 1H NMR shift at δ 7.55 ppm for compound 3a.".into(),
            },
            ChatMessage {
                role: ChatRole::Assistant,
                content: "The doublet of doublets at δ 7.55 ppm matches the ortho-to-aryl protons on 3a (MW 172.20).".into(),
            },
            ChatMessage {
                role: ChatRole::User,
                content: "Now draft a Suzuki-Miyaura scheme with Pd(PPh3)4.".into(),
            },
            ChatMessage {
                role: ChatRole::Assistant,
                content: "Drafted the Suzuki-Miyaura reaction scheme on the canvas.".into(),
            },
            ChatMessage {
                role: ChatRole::User,
                content: "Compute HRMS [M+H]+ for 3a.".into(),
            },
            ChatMessage {
                role: ChatRole::Assistant,
                content: "Calculated HRMS [M+H]+ = 173.0761.".into(),
            },
        ];

        let capsule = build_chemistry_handoff_capsule(
            &HandoffRequest {
                from_provider: ProviderKind::ClaudeCli,
                from_model: "claude-sonnet-5-5".into(),
                to_provider: ProviderKind::CodexCli,
                to_model: "gpt-5.4-codex".into(),
                messages,
                keep_recent_turns: Some(2),
                note: Some("Continue HRMS table formatting".into()),
            },
            Some(&ctx),
        );

        assert_eq!(capsule.compacted_turn_count, 4);
        assert_eq!(capsule.preserved_recent_count, 2);
        assert!(
            capsule
                .pinned_facts
                .iter()
                .any(|f| f.contains("3a (4-fluorobiphenyl)") && f.contains("Fc1ccc(-c2ccccc2)cc1"))
        );
        assert!(capsule.summary_markdown.contains("Chemistry Handoff Capsule"));
        assert!(capsule.summary_markdown.contains("δ 7.55 ppm"));
        // 2 capsule framing messages + 2 recent verbatim messages
        assert_eq!(capsule.compacted_messages.len(), 4);
        assert_eq!(
            capsule.compacted_messages[2].content,
            "Compute HRMS [M+H]+ for 3a."
        );
    }
}
