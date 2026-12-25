//! Canonical clean-room keymap loader and collision validator (`keymaps/*.toml`).

use std::collections::BTreeMap;
use std::fmt;
use std::fs;
use std::path::{Path, PathBuf};

use serde::{Deserialize, Serialize};
use thiserror::Error;

/// Keymap dispatch scope.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum KeyScope {
    Global,
    DrawHoverAtom,
    DrawHoverBond,
    DrawOpenSpace,
    Spectra,
}

impl fmt::Display for KeyScope {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let s = match self {
            Self::Global => "Global",
            Self::DrawHoverAtom => "DrawHoverAtom",
            Self::DrawHoverBond => "DrawHoverBond",
            Self::DrawOpenSpace => "DrawOpenSpace",
            Self::Spectra => "Spectra",
        };
        f.write_str(s)
    }
}

/// Canonical normalized chord representation for collision detection.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct NormalizedChord {
    pub ctrl: bool,
    pub alt: bool,
    pub shift: bool,
    pub primary_mod: bool,
    pub key: String,
}

impl fmt::Display for NormalizedChord {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut parts = Vec::new();
        if self.ctrl {
            parts.push("Ctrl");
        }
        if self.alt {
            parts.push("Alt");
        }
        if self.shift {
            parts.push("Shift");
        }
        if self.primary_mod {
            parts.push("Mod");
        }
        parts.push(&self.key);
        f.write_str(&parts.join("+"))
    }
}

/// A single keybinding entry inside a keymap TOML file.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct KeyBinding {
    pub scope: KeyScope,
    pub chord: String,
    pub action: String,
    pub description: String,
    #[serde(default)]
    pub hold_action: Option<String>,
    #[serde(default)]
    pub repeat_behavior: Option<String>,
}

/// A parsed keymap file (`organic_hover.toml`, `classic_organic.toml`, or `spectroscopy.toml`).
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Keymap {
    pub schema_version: u32,
    pub id: String,
    pub name: String,
    pub bindings: Vec<KeyBinding>,
}

/// Detailed description of a shortcut collision.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct KeymapCollision {
    pub scope: KeyScope,
    pub chord: NormalizedChord,
    pub first_keymap: String,
    pub first_action: String,
    pub second_keymap: String,
    pub second_action: String,
    pub kind: CollisionKind,
}

/// Whether the collision occurred within one scope or against the Global scope.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CollisionKind {
    IntraScope,
    ShadowsGlobal,
}

impl fmt::Display for KeymapCollision {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.kind {
            CollisionKind::IntraScope => write!(
                f,
                "intra-scope collision in `{}` for `{}`: `{}` ({}) vs `{}` ({})",
                self.scope,
                self.chord,
                self.first_action,
                self.first_keymap,
                self.second_action,
                self.second_keymap
            ),
            CollisionKind::ShadowsGlobal => write!(
                f,
                "scope `{}` shadows Global chord `{}`: Global `{}` ({}) vs `{}` ({})",
                self.scope,
                self.chord,
                self.first_action,
                self.first_keymap,
                self.second_action,
                self.second_keymap
            ),
        }
    }
}

/// Errors returned while loading or validating keymaps.
#[derive(Debug, Error)]
pub enum KeymapError {
    #[error("I/O error reading keymap `{path}`: {source}")]
    Io {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },
    #[error("TOML parse error in keymap `{path}`: {source}")]
    Parse {
        path: String,
        #[source]
        source: toml::de::Error,
    },
    #[error("invalid chord `{chord}` in keymap `{keymap}`: {reason}")]
    InvalidChord {
        keymap: String,
        chord: String,
        reason: String,
    },
    #[error("keymap `{id}` failed validation: {reason}")]
    Validation { id: String, reason: String },
    #[error("keymap collision check failed with {} collision(s)", .0.len())]
    Collisions(Vec<KeymapCollision>),
}

/// Parses and canonicalizes a chord string such as `Shift+Mod+P`, `Alt+Mod+C`, `+`, or `Space`.
pub fn normalize_chord(keymap_id: &str, raw: &str) -> Result<NormalizedChord, KeymapError> {
    let trimmed = raw.trim();
    if trimmed.is_empty() {
        return Err(KeymapError::InvalidChord {
            keymap: keymap_id.to_owned(),
            chord: raw.to_owned(),
            reason: "empty chord".to_owned(),
        });
    }

    // Special case: bare `+` key without modifiers.
    if trimmed == "+" {
        return Ok(NormalizedChord {
            ctrl: false,
            alt: false,
            shift: false,
            primary_mod: false,
            key: "+".to_owned(),
        });
    }

    let mut ctrl = false;
    let mut alt = false;
    let mut shift = false;
    let mut primary_mod = false;
    let mut key_token: Option<String> = None;

    for token in trimmed.split('+') {
        let tok = token.trim();
        if tok.is_empty() {
            return Err(KeymapError::InvalidChord {
                keymap: keymap_id.to_owned(),
                chord: raw.to_owned(),
                reason: "empty token in chord".to_owned(),
            });
        }

        match tok.to_ascii_lowercase().as_str() {
            "ctrl" | "control" => {
                if ctrl {
                    return Err(KeymapError::InvalidChord {
                        keymap: keymap_id.to_owned(),
                        chord: raw.to_owned(),
                        reason: "duplicate Ctrl modifier".to_owned(),
                    });
                }
                ctrl = true;
            }
            "alt" | "option" | "opt" => {
                if alt {
                    return Err(KeymapError::InvalidChord {
                        keymap: keymap_id.to_owned(),
                        chord: raw.to_owned(),
                        reason: "duplicate Alt modifier".to_owned(),
                    });
                }
                alt = true;
            }
            "shift" => {
                if shift {
                    return Err(KeymapError::InvalidChord {
                        keymap: keymap_id.to_owned(),
                        chord: raw.to_owned(),
                        reason: "duplicate Shift modifier".to_owned(),
                    });
                }
                shift = true;
            }
            "mod" | "cmd" | "command" | "meta" | "super" => {
                if primary_mod {
                    return Err(KeymapError::InvalidChord {
                        keymap: keymap_id.to_owned(),
                        chord: raw.to_owned(),
                        reason: "duplicate Mod modifier".to_owned(),
                    });
                }
                primary_mod = true;
            }
            _ => {
                if key_token.is_some() {
                    return Err(KeymapError::InvalidChord {
                        keymap: keymap_id.to_owned(),
                        chord: raw.to_owned(),
                        reason: format!("multiple non-modifier keys in chord (`{tok}`)"),
                    });
                }
                key_token = Some(canonical_key_name(tok));
            }
        }
    }

    let key = key_token.ok_or_else(|| KeymapError::InvalidChord {
        keymap: keymap_id.to_owned(),
        chord: raw.to_owned(),
        reason: "chord has modifiers but no primary key".to_owned(),
    })?;

    Ok(NormalizedChord {
        ctrl,
        alt,
        shift,
        primary_mod,
        key,
    })
}

fn canonical_key_name(token: &str) -> String {
    match token.to_ascii_lowercase().as_str() {
        "space" => "Space".to_owned(),
        "enter" | "return" => "Enter".to_owned(),
        "backspace" => "Backspace".to_owned(),
        "delete" | "del" => "Delete".to_owned(),
        "esc" | "escape" => "Escape".to_owned(),
        "tab" => "Tab".to_owned(),
        lower if lower.len() == 1 => lower.to_owned(),
        _ => token.to_owned(),
    }
}

impl Keymap {
    /// Parses and validates a keymap from TOML text (including intra-scope collision check).
    pub fn from_toml_str(source_name: &str, input: &str) -> Result<Self, KeymapError> {
        let km: Self = toml::from_str(input).map_err(|source| KeymapError::Parse {
            path: source_name.to_owned(),
            source,
        })?;
        km.validate()?;
        Ok(km)
    }

    /// Loads and validates a keymap from disk.
    pub fn load_from_path(path: &Path) -> Result<Self, KeymapError> {
        let content = fs::read_to_string(path).map_err(|source| KeymapError::Io {
            path: path.to_path_buf(),
            source,
        })?;
        Self::from_toml_str(&path.display().to_string(), &content)
    }

    /// Validates schema metadata, chord syntax, and zero intra-scope / Global collisions.
    pub fn validate(&self) -> Result<(), KeymapError> {
        if self.schema_version != 1 {
            return Err(KeymapError::Validation {
                id: self.id.clone(),
                reason: "unsupported schema_version (expected 1)".to_owned(),
            });
        }
        if self.id.trim().is_empty() || self.name.trim().is_empty() {
            return Err(KeymapError::Validation {
                id: self.id.clone(),
                reason: "id and name must be non-empty".to_owned(),
            });
        }
        if self.bindings.is_empty() {
            return Err(KeymapError::Validation {
                id: self.id.clone(),
                reason: "keymap must contain at least one binding".to_owned(),
            });
        }
        validate_keymap_set(std::slice::from_ref(self))
    }
}

/// Validates a combined set of keymaps (e.g., `organic_hover.toml` + `spectroscopy.toml`),
/// asserting zero intra-scope collisions and zero non-Global chords shadowing a Global chord.
pub fn validate_keymap_set(keymaps: &[Keymap]) -> Result<(), KeymapError> {
    let mut seen: BTreeMap<(KeyScope, NormalizedChord), (String, String)> = BTreeMap::new();
    let mut collisions = Vec::new();

    for km in keymaps {
        for binding in &km.bindings {
            if binding.action.trim().is_empty() {
                return Err(KeymapError::Validation {
                    id: km.id.clone(),
                    reason: format!("empty action for chord `{}`", binding.chord),
                });
            }
            let normalized = normalize_chord(&km.id, &binding.chord)?;
            let key = (binding.scope, normalized.clone());
            if let Some((first_km, first_action)) = seen.get(&key) {
                collisions.push(KeymapCollision {
                    scope: binding.scope,
                    chord: normalized,
                    first_keymap: first_km.clone(),
                    first_action: first_action.clone(),
                    second_keymap: km.id.clone(),
                    second_action: binding.action.clone(),
                    kind: CollisionKind::IntraScope,
                });
            } else {
                seen.insert(key, (km.id.clone(), binding.action.clone()));
            }
        }
    }

    // Verify no non-Global scope chord shadows any Global chord.
    let global_entries: BTreeMap<NormalizedChord, (String, String)> = seen
        .iter()
        .filter(|((scope, _), _)| *scope == KeyScope::Global)
        .map(|((_, chord), val)| (chord.clone(), val.clone()))
        .collect();

    for ((scope, chord), (km_id, action)) in &seen {
        if *scope == KeyScope::Global {
            continue;
        }
        if let Some((global_km, global_action)) = global_entries.get(chord) {
            collisions.push(KeymapCollision {
                scope: *scope,
                chord: chord.clone(),
                first_keymap: global_km.clone(),
                first_action: global_action.clone(),
                second_keymap: km_id.clone(),
                second_action: action.clone(),
                kind: CollisionKind::ShadowsGlobal,
            });
        }
    }

    if collisions.is_empty() {
        Ok(())
    } else {
        Err(KeymapError::Collisions(collisions))
    }
}

/// Returns `true` when a keymap defines draw or global bindings (a mutually exclusive draw preset
/// such as `organic_hover` or `classic_organic`, as opposed to a companion mode keymap such as
/// `spectroscopy`).
fn is_draw_preset_keymap(km: &Keymap) -> bool {
    km.bindings.iter().any(|b| {
        matches!(
            b.scope,
            KeyScope::Global
                | KeyScope::DrawHoverAtom
                | KeyScope::DrawHoverBond
                | KeyScope::DrawOpenSpace
        )
    })
}

/// Loads and cross-validates all `.toml` keymap files in a directory.
///
/// Mutually exclusive draw presets (e.g. `organic_hover`, `classic_organic`) are validated
/// individually paired with all companion mode keymaps (e.g. `spectroscopy`) so alternative draw
/// presets are not falsely flagged for colliding with one another.
pub fn load_keymaps_dir(dir: &Path) -> Result<BTreeMap<String, Keymap>, KeymapError> {
    let entries = fs::read_dir(dir).map_err(|source| KeymapError::Io {
        path: dir.to_path_buf(),
        source,
    })?;

    let mut keymaps = BTreeMap::new();
    for entry in entries {
        let entry = entry.map_err(|source| KeymapError::Io {
            path: dir.to_path_buf(),
            source,
        })?;
        let path = entry.path();
        if path.extension().and_then(|e| e.to_str()) != Some("toml") {
            continue;
        }
        let km = Keymap::load_from_path(&path)?;
        if keymaps.contains_key(&km.id) {
            return Err(KeymapError::Validation {
                id: km.id,
                reason: format!("duplicate keymap id in `{}`", path.display()),
            });
        }
        keymaps.insert(km.id.clone(), km);
    }

    let mut draw_presets = Vec::new();
    let mut companions = Vec::new();
    for km in keymaps.values() {
        if is_draw_preset_keymap(km) {
            draw_presets.push(km.clone());
        } else {
            companions.push(km.clone());
        }
    }

    if draw_presets.is_empty() {
        validate_keymap_set(&companions)?;
    } else {
        for preset in draw_presets {
            let mut active_set = Vec::with_capacity(1 + companions.len());
            active_set.push(preset);
            active_set.extend(companions.iter().cloned());
            validate_keymap_set(&active_set)?;
        }
    }
    Ok(keymaps)
}
