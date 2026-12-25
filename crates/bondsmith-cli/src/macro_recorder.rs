//! Deterministic Macro Recorder, `.chem-macro.json` serializer, 1D/2D replay executor,
//! and shell / Python 3 replay script emitters.

use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use chem_model::to_canonical_json_string;
use nmr_dsp::pipeline2d::{Apodization2D, DspRecipe2D, Pipeline2D, Processed2D};
use nmr_dsp::{
    Apodization, BaselineMethod, DigitalFilterMode, DspRecipe1D, NmrDspError, PhaseParams,
    Pipeline1D, Processed1D,
};
use serde::{Deserialize, Serialize};
use spectra_io::Bruker1D;
use spectra_io::bruker2d::Bruker2D;
use thiserror::Error;

/// Current `.chem-macro.json` schema version.
pub const MACRO_SCHEMA_VERSION: u32 = 1;

const fn default_schema_version() -> u32 {
    MACRO_SCHEMA_VERSION
}

/// Errors returned while parsing, saving, compiling, or replaying a [`BondSmithMacro`].
#[derive(Debug, Error)]
pub enum MacroError {
    #[error("I/O error at `{path}`: {source}")]
    Io {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },
    #[error("JSON error: {0}")]
    Json(#[from] serde_json::Error),
    #[error("unsupported macro schema version {0} (expected {MACRO_SCHEMA_VERSION})")]
    UnsupportedSchemaVersion(u32),
    #[error("unsupported or malformed spectrometer CLI command `{command}`: {reason}")]
    InvalidCliCommand { command: String, reason: String },
    #[error("NMR DSP execution error: {0}")]
    Dsp(#[from] NmrDspError),
}

/// A single typed action recorded inside a [`BondSmithMacro`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "step", content = "params", rename_all = "snake_case")]
pub enum MacroStep {
    /// Spectrometer console CLI command string (e.g. `"lb 0.3; si 65536; efp; apk; abs; sref"`).
    SpectroscopyCli(String),
    /// Explicit deterministic 1D NMR DSP recipe.
    ApplyRecipe1D(DspRecipe1D),
    /// Explicit deterministic 2D NMR DSP recipe.
    ApplyRecipe2D(DspRecipe2D),
    /// Run hardened automatic 1D phase correction (`apk`).
    AutoPhase,
    /// Enable Fulmer/IUPAC deuterated solvent chemical-shift referencing (`sref`).
    SolventRef,
    /// Execute pre-submission spectroscopic & characterization integrity audit.
    RunAudit,
    /// Compile multi-page Supporting Information outputs (PDF / DOCX / LaTeX `.sty`).
    CompileSi,
    /// Export chemical structure scene(s) to binary `.cdx` interchange format (`VjCD0100`).
    ExportCdx,
}

/// Serializable, deterministic BondSmith macro stored as canonical `.chem-macro.json`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BondSmithMacro {
    #[serde(default = "default_schema_version")]
    pub schema_version: u32,
    pub name: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub description: Option<String>,
    #[serde(default)]
    pub steps: Vec<MacroStep>,
}

impl BondSmithMacro {
    /// Creates an empty macro with the given display name.
    #[must_use]
    pub fn new(name: impl Into<String>) -> Self {
        Self {
            schema_version: MACRO_SCHEMA_VERSION,
            name: name.into(),
            description: None,
            steps: Vec::new(),
        }
    }

    /// Attaches an optional human-readable description.
    #[must_use]
    pub fn with_description(mut self, description: impl Into<String>) -> Self {
        self.description = Some(description.into());
        self
    }

    /// Appends one typed [`MacroStep`] to the recording.
    pub fn record(&mut self, step: MacroStep) -> &mut Self {
        self.steps.push(step);
        self
    }

    /// Serializes this macro to canonical, recursively key-sorted pretty `.chem-macro.json`.
    pub fn to_canonical_json(&self) -> Result<String, MacroError> {
        Ok(to_canonical_json_string(self)?)
    }

    /// Deserializes and validates a `.chem-macro.json` payload.
    pub fn from_json_str(json: &str) -> Result<Self, MacroError> {
        let m: Self = serde_json::from_str(json)?;
        if m.schema_version != MACRO_SCHEMA_VERSION {
            return Err(MacroError::UnsupportedSchemaVersion(m.schema_version));
        }
        Ok(m)
    }

    /// Atomically saves this macro as canonical `.chem-macro.json`.
    pub fn save(&self, path: impl AsRef<Path>) -> Result<(), MacroError> {
        let dest = path.as_ref();
        if let Some(parent) = dest.parent()
            && !parent.as_os_str().is_empty()
        {
            fs::create_dir_all(parent).map_err(|source| MacroError::Io {
                path: parent.to_path_buf(),
                source,
            })?;
        }
        let payload = self.to_canonical_json()?;
        let tmp_name = format!(
            ".{}.tmp-{}",
            dest.file_name()
                .and_then(|n| n.to_str())
                .unwrap_or("macro"),
            std::process::id()
        );
        let tmp_path = dest.with_file_name(tmp_name);
        fs::write(&tmp_path, payload.as_bytes()).map_err(|source| MacroError::Io {
            path: tmp_path.clone(),
            source,
        })?;
        fs::rename(&tmp_path, dest).map_err(|source| {
            let _ = fs::remove_file(&tmp_path);
            MacroError::Io {
                path: dest.to_path_buf(),
                source,
            }
        })?;
        Ok(())
    }

    /// Loads a `.chem-macro.json` file from disk.
    pub fn load(path: impl AsRef<Path>) -> Result<Self, MacroError> {
        let path = path.as_ref();
        let text = fs::read_to_string(path).map_err(|source| MacroError::Io {
            path: path.to_path_buf(),
            source,
        })?;
        Self::from_json_str(&text)
    }
}

/// Stateful recorder helper that accumulates typed [`MacroStep`] actions into a [`BondSmithMacro`].
#[derive(Clone, Debug, PartialEq)]
pub struct MacroRecorder {
    macro_def: BondSmithMacro,
    recording: bool,
}

impl MacroRecorder {
    /// Starts a new active recording session.
    #[must_use]
    pub fn start(name: impl Into<String>) -> Self {
        Self {
            macro_def: BondSmithMacro::new(name),
            recording: true,
        }
    }

    /// Pauses recording without discarding previously recorded steps.
    pub fn pause(&mut self) {
        self.recording = false;
    }

    /// Resumes recording.
    pub fn resume(&mut self) {
        self.recording = true;
    }

    /// Returns `true` when recording is active.
    #[must_use]
    pub const fn is_recording(&self) -> bool {
        self.recording
    }

    /// Records `step` if recording is active.
    pub fn record(&mut self, step: MacroStep) {
        if self.recording {
            self.macro_def.record(step);
        }
    }

    /// Stops recording and returns the completed [`BondSmithMacro`].
    #[must_use]
    pub fn finish(self) -> BondSmithMacro {
        self.macro_def
    }
}

/// Deterministically compiles the 1D-relevant steps of `macro_def` into a single [`DspRecipe1D`].
///
/// Starts from `base_recipe` (or `DspRecipe1D::default()`) and folds every `ApplyRecipe1D`,
/// `SpectroscopyCli`, `AutoPhase`, and `SolventRef` step in exact recorded order.
pub fn compile_macro_to_recipe_1d(
    macro_def: &BondSmithMacro,
    base_recipe: Option<DspRecipe1D>,
) -> Result<DspRecipe1D, MacroError> {
    let mut recipe = base_recipe.unwrap_or_default();
    for step in &macro_def.steps {
        match step {
            MacroStep::ApplyRecipe1D(r) => {
                recipe = r.clone();
            }
            MacroStep::SpectroscopyCli(cmd) => {
                apply_cli_command_1d(&mut recipe, cmd)?;
            }
            MacroStep::AutoPhase => {
                recipe.manual_phase = None;
            }
            MacroStep::SolventRef => {
                recipe.auto_reference = true;
            }
            MacroStep::ApplyRecipe2D(_)
            | MacroStep::RunAudit
            | MacroStep::CompileSi
            | MacroStep::ExportCdx => {}
        }
    }
    Ok(recipe)
}

/// Deterministically compiles the 2D-relevant steps of `macro_def` into an optional [`DspRecipe2D`].
pub fn compile_macro_to_recipe_2d(
    macro_def: &BondSmithMacro,
) -> Result<Option<DspRecipe2D>, MacroError> {
    let mut recipe: Option<DspRecipe2D> = None;
    for step in &macro_def.steps {
        match step {
            MacroStep::ApplyRecipe2D(r) => {
                recipe = Some(r.clone());
            }
            MacroStep::SpectroscopyCli(cmd) => {
                apply_cli_command_2d(&mut recipe, cmd)?;
            }
            MacroStep::ApplyRecipe1D(_)
            | MacroStep::AutoPhase
            | MacroStep::SolventRef
            | MacroStep::RunAudit
            | MacroStep::CompileSi
            | MacroStep::ExportCdx => {}
        }
    }
    Ok(recipe)
}

/// Deterministically replays `macro_def` on a 1D [`Bruker1D`] dataset through `pipeline`.
///
/// Produces bit-identical (`L2 == 0.0 <= 1e-12`) output compared to calling
/// `Pipeline1D::process_bruker` directly with the compiled [`DspRecipe1D`].
pub fn replay_macro_1d(
    macro_def: &BondSmithMacro,
    exp: &Bruker1D,
    pipeline: &mut Pipeline1D,
) -> Result<Processed1D, MacroError> {
    let recipe = compile_macro_to_recipe_1d(macro_def, Some(DspRecipe1D::for_experiment(exp)))?;
    Ok(pipeline.process_bruker(exp, &recipe)?)
}

/// Deterministically replays `macro_def` on a 2D [`Bruker2D`] dataset through `pipeline`.
pub fn replay_macro_2d(
    macro_def: &BondSmithMacro,
    exp: &Bruker2D,
    pipeline: &mut Pipeline2D,
) -> Result<Arc<Processed2D>, MacroError> {
    let recipe = compile_macro_to_recipe_2d(macro_def)?;
    Ok(pipeline.process_bruker2d(exp, recipe.as_ref())?)
}

fn apply_cli_command_1d(recipe: &mut DspRecipe1D, raw: &str) -> Result<(), MacroError> {
    for segment in raw.split([';', '\n']) {
        let trimmed = segment.trim();
        if trimmed.is_empty() {
            continue;
        }
        let tokens: Vec<&str> = trimmed.split_whitespace().collect();
        let verb = tokens[0].to_ascii_lowercase();
        match verb.as_str() {
            "lb" | "em" => {
                let lb = if let Some(arg) = tokens.get(1) {
                    parse_f64_arg(trimmed, arg)?
                } else {
                    match recipe.apodization {
                        Apodization::Em { lb_hz } => lb_hz,
                        _ => 0.3,
                    }
                };
                recipe.apodization = Apodization::Em { lb_hz: lb };
            }
            "gm" => {
                let lb = parse_f64_arg(
                    trimmed,
                    tokens.get(1).ok_or_else(|| MacroError::InvalidCliCommand {
                        command: trimmed.to_owned(),
                        reason: "expected `gm <lb_hz> <gb>`".to_owned(),
                    })?,
                )?;
                let gb = parse_f64_arg(
                    trimmed,
                    tokens.get(2).ok_or_else(|| MacroError::InvalidCliCommand {
                        command: trimmed.to_owned(),
                        reason: "expected `gm <lb_hz> <gb>`".to_owned(),
                    })?,
                )?;
                recipe.apodization = Apodization::Gm { lb_hz: lb, gb };
            }
            "sin" => {
                let ssb = tokens
                    .get(1)
                    .map(|a| parse_f64_arg(trimmed, a))
                    .transpose()?
                    .unwrap_or(2.0);
                recipe.apodization = Apodization::Sine { ssb };
            }
            "qsin" => {
                let ssb = tokens
                    .get(1)
                    .map(|a| parse_f64_arg(trimmed, a))
                    .transpose()?
                    .unwrap_or(2.0);
                recipe.apodization = Apodization::Qsine { ssb };
            }
            "si" | "zf" => {
                let raw_n = tokens.get(1).ok_or_else(|| MacroError::InvalidCliCommand {
                    command: trimmed.to_owned(),
                    reason: "expected integer size after `si`/`zf`".to_owned(),
                })?;
                let n = parse_si_size(trimmed, raw_n)?;
                recipe.zero_fill_size = Some(n);
            }
            "efp" => {
                if matches!(recipe.apodization, Apodization::None) {
                    recipe.apodization = Apodization::Em { lb_hz: 0.3 };
                }
                if let Some(mode) = tokens.get(1) {
                    if mode.eq_ignore_ascii_case("exact") || mode.eq_ignore_ascii_case("mode_a_exact")
                    {
                        recipe.digital_filter = DigitalFilterMode::ModeAConvdtaExact;
                    } else if mode.eq_ignore_ascii_case("none") || mode.eq_ignore_ascii_case("off")
                    {
                        recipe.digital_filter = DigitalFilterMode::None;
                    }
                }
            }
            "ft" => {
                if tokens
                    .get(1)
                    .is_some_and(|a| a.eq_ignore_ascii_case("no_apod"))
                {
                    recipe.apodization = Apodization::None;
                }
            }
            "apk" | "apk0" => {
                recipe.manual_phase = None;
            }
            "pk" => {
                if let Some(arg0) = tokens.get(1) {
                    let ph0 = parse_f64_arg(trimmed, arg0)?;
                    let ph1 = tokens
                        .get(2)
                        .map(|a| parse_f64_arg(trimmed, a))
                        .transpose()?
                        .unwrap_or(0.0);
                    let pivot = tokens
                        .get(3)
                        .map(|a| parse_f64_arg(trimmed, a))
                        .transpose()?
                        .unwrap_or(0.0);
                    recipe.manual_phase = Some(PhaseParams {
                        ph0_deg: ph0,
                        ph1_deg: ph1,
                        pivot_frac: pivot,
                    });
                }
            }
            "phc0" => {
                let ph0 = parse_f64_arg(
                    trimmed,
                    tokens.get(1).ok_or_else(|| MacroError::InvalidCliCommand {
                        command: trimmed.to_owned(),
                        reason: "expected angle in degrees after `phc0`".to_owned(),
                    })?,
                )?;
                let mut cur = recipe.manual_phase.unwrap_or(PhaseParams {
                    ph0_deg: 0.0,
                    ph1_deg: 0.0,
                    pivot_frac: 0.0,
                });
                cur.ph0_deg = ph0;
                recipe.manual_phase = Some(cur);
            }
            "phc1" => {
                let ph1 = parse_f64_arg(
                    trimmed,
                    tokens.get(1).ok_or_else(|| MacroError::InvalidCliCommand {
                        command: trimmed.to_owned(),
                        reason: "expected angle in degrees after `phc1`".to_owned(),
                    })?,
                )?;
                let mut cur = recipe.manual_phase.unwrap_or(PhaseParams {
                    ph0_deg: 0.0,
                    ph1_deg: 0.0,
                    pivot_frac: 0.0,
                });
                cur.ph1_deg = ph1;
                recipe.manual_phase = Some(cur);
            }
            "abs" | "absn" => {
                if tokens
                    .get(1)
                    .is_some_and(|a| a.eq_ignore_ascii_case("off") || a.eq_ignore_ascii_case("none"))
                {
                    recipe.baseline = BaselineMethod::None;
                } else {
                    recipe.baseline = BaselineMethod::default();
                }
            }
            "sref" => {
                recipe.auto_reference = !tokens
                    .get(1)
                    .is_some_and(|a| a.eq_ignore_ascii_case("off") || a.eq_ignore_ascii_case("false"));
            }
            "sr" => {
                let delta = parse_f64_arg(
                    trimmed,
                    tokens.get(1).ok_or_else(|| MacroError::InvalidCliCommand {
                        command: trimmed.to_owned(),
                        reason: "expected chemical shift delta (ppm) after `sr`".to_owned(),
                    })?,
                )?;
                recipe.manual_shift_delta_ppm = delta;
            }
            "fcor" => {
                let arg = tokens.get(1).ok_or_else(|| MacroError::InvalidCliCommand {
                    command: trimmed.to_owned(),
                    reason: "expected float or `off` after `fcor`".to_owned(),
                })?;
                if arg.eq_ignore_ascii_case("off") || arg.eq_ignore_ascii_case("none") {
                    recipe.fcor = None;
                } else {
                    recipe.fcor = Some(parse_f64_arg(trimmed, arg)?);
                }
            }
            "dc" => {
                let on = tokens
                    .get(1)
                    .is_none_or(|a| !a.eq_ignore_ascii_case("off") && !a.eq_ignore_ascii_case("false"));
                recipe.dc_offset = on;
            }
            // 2D-only console directives are no-ops during 1D compilation.
            "xfb" | "symj" | "syma" => {}
            _ => {
                return Err(MacroError::InvalidCliCommand {
                    command: trimmed.to_owned(),
                    reason: format!("unrecognized command verb `{verb}`"),
                });
            }
        }
    }
    Ok(())
}

fn apply_cli_command_2d(recipe_opt: &mut Option<DspRecipe2D>, raw: &str) -> Result<(), MacroError> {
    for segment in raw.split([';', '\n']) {
        let trimmed = segment.trim();
        if trimmed.is_empty() {
            continue;
        }
        let tokens: Vec<&str> = trimmed.split_whitespace().collect();
        let verb = tokens[0].to_ascii_lowercase();
        match verb.as_str() {
            "xfb" => {
                let _ = recipe_opt.get_or_insert_with(DspRecipe2D::default);
            }
            "syma" | "symj" => {
                let r = recipe_opt.get_or_insert_with(DspRecipe2D::default);
                r.symmetrize_homonuclear = true;
            }
            "qsin" => {
                let ssb = tokens
                    .get(1)
                    .map(|a| parse_f64_arg(trimmed, a))
                    .transpose()?
                    .unwrap_or(2.0);
                let shift_deg = if ssb > 1.0 { 180.0 / ssb } else { 0.0 };
                let r = recipe_opt.get_or_insert_with(DspRecipe2D::default);
                r.f2_apod = Apodization2D::Qsine { shift_deg };
                r.f1_apod = Apodization2D::Qsine { shift_deg };
            }
            "abs" | "absn" => {
                let r = recipe_opt.get_or_insert_with(DspRecipe2D::default);
                r.baseline_f2 = true;
            }
            _ => {}
        }
    }
    Ok(())
}

fn parse_f64_arg(cmd: &str, token: &str) -> Result<f64, MacroError> {
    let val: f64 = token.parse().map_err(|_| MacroError::InvalidCliCommand {
        command: cmd.to_owned(),
        reason: format!("expected finite number, got `{token}`"),
    })?;
    if !val.is_finite() {
        return Err(MacroError::InvalidCliCommand {
            command: cmd.to_owned(),
            reason: format!("non-finite numeric argument `{token}`"),
        });
    }
    Ok(val)
}

fn parse_si_size(cmd: &str, token: &str) -> Result<usize, MacroError> {
    let up = token.trim().to_ascii_uppercase();
    let parsed = if let Some(prefix) = up.strip_suffix('K') {
        prefix
            .parse::<usize>()
            .ok()
            .and_then(|k| k.checked_mul(1024))
    } else {
        up.parse::<usize>().ok()
    };
    let n = parsed.ok_or_else(|| MacroError::InvalidCliCommand {
        command: cmd.to_owned(),
        reason: format!("invalid zero-fill size `{token}`"),
    })?;
    if n < 2 {
        return Err(MacroError::InvalidCliCommand {
            command: cmd.to_owned(),
            reason: format!("zero-fill size must be >= 2 (got {n})"),
        });
    }
    Ok(n)
}

/// Emits a deterministic POSIX bash replay script invoking the headless `bondsmith` CLI.
#[must_use]
pub fn emit_cli_shell_script(
    macro_def: &BondSmithMacro,
    input_dir: &str,
    macro_path: &str,
    out_json: Option<&str>,
) -> String {
    let mut out = String::new();
    let _ = writeln!(out, "#!/usr/bin/env bash");
    let _ = writeln!(out, "# Generated deterministically by BondSmith Macro Recorder");
    let _ = writeln!(out, "# Macro: {}", sanitize_comment(&macro_def.name));
    if let Some(ref desc) = macro_def.description {
        let _ = writeln!(out, "# Description: {}", sanitize_comment(desc));
    }
    let _ = writeln!(out, "set -euo pipefail");
    let _ = writeln!(out);
    let _ = writeln!(out, "BONDSMITH_BIN=\"${{BONDSMITH_BIN:-bondsmith}}\"");
    let _ = writeln!(out, "INPUT_DIR={}", shell_quote(input_dir));
    let _ = writeln!(out, "MACRO_FILE={}", shell_quote(macro_path));
    if let Some(oj) = out_json {
        let _ = writeln!(out, "OUT_JSON={}", shell_quote(oj));
    }
    let _ = writeln!(out);
    let _ = writeln!(out, "# Recorded macro steps ({}):", macro_def.steps.len());
    for (idx, step) in macro_def.steps.iter().enumerate() {
        let _ = writeln!(out, "#   {}. {}", idx + 1, describe_step(step));
    }
    let _ = writeln!(out);

    let has_dsp = macro_def.steps.iter().any(|s| {
        matches!(
            s,
            MacroStep::SpectroscopyCli(_)
                | MacroStep::ApplyRecipe1D(_)
                | MacroStep::ApplyRecipe2D(_)
                | MacroStep::AutoPhase
                | MacroStep::SolventRef
        )
    });
    if has_dsp || macro_def.steps.is_empty() {
        if out_json.is_some() {
            let _ = writeln!(
                out,
                "\"$BONDSMITH_BIN\" batch \"$INPUT_DIR\" --macro \"$MACRO_FILE\" --out-json \"$OUT_JSON\""
            );
        } else {
            let _ = writeln!(
                out,
                "\"$BONDSMITH_BIN\" batch \"$INPUT_DIR\" --macro \"$MACRO_FILE\""
            );
        }
    }

    for step in &macro_def.steps {
        match step {
            MacroStep::RunAudit => {
                let _ = writeln!(
                    out,
                    "\"$BONDSMITH_BIN\" audit \"${{STUDY_FILE:-study.chemz}}\" --json"
                );
            }
            MacroStep::CompileSi => {
                let _ = writeln!(
                    out,
                    "\"$BONDSMITH_BIN\" compile-si \"${{STUDY_FILE:-study.chemz}}\" --out-pdf \"${{SI_PDF:-supporting_info.pdf}}\""
                );
            }
            MacroStep::ExportCdx => {
                let _ = writeln!(
                    out,
                    "# ExportCdx step: recorded for headless structure archival"
                );
            }
            _ => {}
        }
    }
    out
}

/// Emits a self-contained, deterministic Python 3 replay script invoking `bondsmith`.
#[must_use]
pub fn emit_python_replay_script(
    macro_def: &BondSmithMacro,
    input_dir: &str,
    out_json: Option<&str>,
) -> String {
    let macro_json = macro_def
        .to_canonical_json()
        .unwrap_or_else(|_| "{}".to_owned());
    let json_literal = serde_json::to_string(&macro_json).unwrap_or_else(|_| "\"{}\"".to_owned());
    let input_lit = serde_json::to_string(input_dir).unwrap_or_else(|_| "\".\"".to_owned());
    let out_lit = out_json
        .map(|s| serde_json::to_string(s).unwrap_or_else(|_| "None".to_owned()))
        .unwrap_or_else(|| "None".to_owned());

    let mut out = String::new();
    let _ = writeln!(out, "#!/usr/bin/env python3");
    let _ = writeln!(
        out,
        "\"\"\"Deterministic BondSmith replay script for macro: {}.\"\"\"",
        sanitize_comment(&macro_def.name)
    );
    let _ = writeln!(out, "from __future__ import annotations");
    let _ = writeln!(out, "import json");
    let _ = writeln!(out, "import os");
    let _ = writeln!(out, "import pathlib");
    let _ = writeln!(out, "import subprocess");
    let _ = writeln!(out, "import sys");
    let _ = writeln!(out, "import tempfile");
    let _ = writeln!(out);
    let _ = writeln!(out, "MACRO_JSON = {json_literal}");
    let _ = writeln!(out, "DEFAULT_INPUT_DIR = {input_lit}");
    let _ = writeln!(out, "DEFAULT_OUT_JSON = {out_lit}");
    let _ = writeln!(out);
    let _ = writeln!(out, "def replay(input_dir: str = DEFAULT_INPUT_DIR, out_json: str | None = DEFAULT_OUT_JSON) -> dict:");
    let _ = writeln!(out, "    bondsmith_bin = os.environ.get(\"BONDSMITH_BIN\", \"bondsmith\")");
    let _ = writeln!(out, "    macro_payload = json.loads(MACRO_JSON)");
    let _ = writeln!(out, "    with tempfile.TemporaryDirectory(prefix=\"bondsmith-macro-\") as tmp:");
    let _ = writeln!(out, "        macro_path = pathlib.Path(tmp) / \"replay.chem-macro.json\"");
    let _ = writeln!(out, "        macro_path.write_text(json.dumps(macro_payload, indent=2, sort_keys=True) + \"\\n\", encoding=\"utf-8\")");
    let _ = writeln!(out, "        cmd = [bondsmith_bin, \"batch\", input_dir, \"--macro\", str(macro_path)]");
    let _ = writeln!(out, "        if out_json:");
    let _ = writeln!(out, "            cmd.extend([\"--out-json\", out_json])");
    let _ = writeln!(out, "        proc = subprocess.run(cmd, check=True, capture_output=True, text=True)");
    let _ = writeln!(out, "        if out_json:");
    let _ = writeln!(out, "            return json.loads(pathlib.Path(out_json).read_text(encoding=\"utf-8\"))");
    let _ = writeln!(out, "        return json.loads(proc.stdout) if proc.stdout.strip() else {{\"status\": \"ok\"}}");
    let _ = writeln!(out);
    let _ = writeln!(out, "if __name__ == \"__main__\":");
    let _ = writeln!(out, "    target = sys.argv[1] if len(sys.argv) > 1 else DEFAULT_INPUT_DIR");
    let _ = writeln!(out, "    result = replay(target)");
    let _ = writeln!(out, "    print(json.dumps(result, indent=2, sort_keys=True))");
    out
}

fn describe_step(step: &MacroStep) -> String {
    match step {
        MacroStep::SpectroscopyCli(cmd) => format!("cli({})", sanitize_comment(cmd)),
        MacroStep::ApplyRecipe1D(r) => format!(
            "apply_recipe_1d(apod={:?}, zf={:?}, auto_ref={})",
            r.apodization, r.zero_fill_size, r.auto_reference
        ),
        MacroStep::ApplyRecipe2D(r) => format!(
            "apply_recipe_2d(f2_apod={:?}, f1_apod={:?}, mag={})",
            r.f2_apod, r.f1_apod, r.magnitude_mode
        ),
        MacroStep::AutoPhase => "auto_phase".to_owned(),
        MacroStep::SolventRef => "solvent_ref".to_owned(),
        MacroStep::RunAudit => "run_audit".to_owned(),
        MacroStep::CompileSi => "compile_si".to_owned(),
        MacroStep::ExportCdx => "export_cdx".to_owned(),
    }
}

fn sanitize_comment(s: &str) -> String {
    s.chars()
        .map(|c| if c == '\n' || c == '\r' { ' ' } else { c })
        .collect()
}

fn shell_quote(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('\'');
    for ch in s.chars() {
        if ch == '\'' {
            out.push_str("'\"'\"'");
        } else {
            out.push(ch);
        }
    }
    out.push('\'');
    out
}
