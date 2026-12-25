//! Keymap TOML schema parser and intra-scope / global shortcut collision validator.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

/// One binding entry in `keymaps/*.toml`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct KeymapBinding {
    pub scope: String,
    pub chord: String,
    pub action: String,
    pub description: String,
    #[serde(default)]
    pub repeat_behavior: Option<String>,
    #[serde(default)]
    pub hold_action: Option<String>,
}

/// Parsed keymap document (`keymaps/organic_hover.toml`, `keymaps/classic_organic.toml`, etc.).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct KeymapDocument {
    pub schema_version: u32,
    pub id: String,
    pub name: String,
    pub bindings: Vec<KeymapBinding>,
}

/// Describes an intra-scope or global shortcut collision detected by [`validate_keymap_collisions`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct KeymapCollision {
    pub scope: String,
    pub chord: String,
    pub first_action: String,
    pub second_action: String,
}

/// Parses a `keymaps/*.toml` string into a [`KeymapDocument`].
pub fn parse_keymap_toml(raw: &str) -> Result<KeymapDocument, String> {
    toml::from_str(raw).map_err(|e| format!("failed to parse keymap TOML: {e}"))
}

/// Validates that no two bindings share the same `(scope, chord)` key, and that no non-Global
/// scope shadows a `Global` binding chord.
#[must_use]
pub fn validate_keymap_collisions(doc: &KeymapDocument) -> Vec<KeymapCollision> {
    let mut collisions = Vec::new();
    let mut per_scope: BTreeMap<(String, String), String> = BTreeMap::new();
    let mut globals: BTreeMap<String, String> = BTreeMap::new();

    for binding in &doc.bindings {
        let scope = binding.scope.trim().to_owned();
        let chord = binding.chord.trim().to_owned();
        if let Some(prev) = per_scope.insert((scope.clone(), chord.clone()), binding.action.clone())
        {
            collisions.push(KeymapCollision {
                scope: scope.clone(),
                chord: chord.clone(),
                first_action: prev,
                second_action: binding.action.clone(),
            });
        }
        if scope == "Global" {
            globals.entry(chord).or_insert_with(|| binding.action.clone());
        }
    }

    for binding in &doc.bindings {
        let scope = binding.scope.trim();
        let chord = binding.chord.trim();
        if scope != "Global"
            && let Some(global_action) = globals.get(chord)
        {
            collisions.push(KeymapCollision {
                scope: format!("Global vs {scope}"),
                chord: chord.to_owned(),
                first_action: global_action.clone(),
                second_action: binding.action.clone(),
            });
        }
    }

    collisions
}
