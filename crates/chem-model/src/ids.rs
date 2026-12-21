//! Canonical JS-safe identifiers and NMR-to-structure assignment targets.
//!
//! All 64-bit identifiers (`AtomId`, `BondId`, `SuperatomId`, `ArrowId`, `TextBoxId`,
//! `ShapeId`, `StampId`, `RingFillId`) serialize strictly as prefixed strings
//! (`"a_104"`, `"b_1"`, `"s_7"`, `"arr_1"`, `"txt_1"`, `"shp_1"`, `"stm_1"`, `"rf_1"`)
//! to eliminate JavaScript `2^53 - 1` precision loss across the Rust <-> TypeScript IPC boundary.

use std::fmt;
use std::str::FromStr;

use serde::de::{self, Visitor};
use serde::{Deserialize, Deserializer, Serialize, Serializer};
use thiserror::Error;
use uuid::Uuid;

/// Errors returned when parsing prefixed string IDs.
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum IdParseError {
    #[error("expected `{expected_prefix}<u64>` identifier, got `{input}`")]
    InvalidFormat {
        expected_prefix: &'static str,
        input: String,
    },
}

macro_rules! define_prefixed_id {
    ($(#[$meta:meta])* $name:ident, $prefix:literal) => {
        $(#[$meta])*
        #[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
        pub struct $name(pub u64);

        impl $name {
            /// String prefix used in JSON, TypeScript, and `.chem/` serialization.
            pub const PREFIX: &'static str = $prefix;

            /// Returns the underlying numeric value.
            #[must_use]
            pub const fn raw(self) -> u64 {
                self.0
            }
        }

        impl fmt::Display for $name {
            fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                write!(f, "{}{}", Self::PREFIX, self.0)
            }
        }

        impl FromStr for $name {
            type Err = IdParseError;

            fn from_str(s: &str) -> Result<Self, Self::Err> {
                let Some(digits) = s.strip_prefix(Self::PREFIX) else {
                    return Err(IdParseError::InvalidFormat {
                        expected_prefix: Self::PREFIX,
                        input: s.to_owned(),
                    });
                };
                if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
                    return Err(IdParseError::InvalidFormat {
                        expected_prefix: Self::PREFIX,
                        input: s.to_owned(),
                    });
                }
                let value = digits.parse::<u64>().map_err(|_| IdParseError::InvalidFormat {
                    expected_prefix: Self::PREFIX,
                    input: s.to_owned(),
                })?;
                Ok(Self(value))
            }
        }

        impl Serialize for $name {
            fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
            where
                S: Serializer,
            {
                serializer.collect_str(self)
            }
        }

        impl<'de> Deserialize<'de> for $name {
            fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
            where
                D: Deserializer<'de>,
            {
                struct PrefixedIdVisitor;

                impl Visitor<'_> for PrefixedIdVisitor {
                    type Value = $name;

                    fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                        write!(f, "a prefixed string identifier like `{}104`", $name::PREFIX)
                    }

                    fn visit_str<E>(self, v: &str) -> Result<Self::Value, E>
                    where
                        E: de::Error,
                    {
                        $name::from_str(v).map_err(E::custom)
                    }
                }

                deserializer.deserialize_str(PrefixedIdVisitor)
            }
        }
    };
}

define_prefixed_id!(
    /// Stable atom identifier serialized strictly as `"a_<u64>"` (never a raw JS number).
    AtomId,
    "a_"
);

define_prefixed_id!(
    /// Stable bond identifier serialized strictly as `"b_<u64>"` (never a raw JS number).
    BondId,
    "b_"
);

define_prefixed_id!(
    /// Stable non-destructive superatom group identifier serialized strictly as `"s_<u64>"`.
    SuperatomId,
    "s_"
);

define_prefixed_id!(
    /// Stable reaction/mechanism arrow identifier serialized strictly as `"arr_<u64>"`.
    ArrowId,
    "arr_"
);

define_prefixed_id!(
    /// Stable rich-text box identifier serialized strictly as `"txt_<u64>"`.
    TextBoxId,
    "txt_"
);

define_prefixed_id!(
    /// Stable framing/callout shape identifier serialized strictly as `"shp_<u64>"`.
    ShapeId,
    "shp_"
);

define_prefixed_id!(
    /// Stable chemistry stamp identifier serialized strictly as `"stm_<u64>"`.
    StampId,
    "stm_"
);

define_prefixed_id!(
    /// Stable translucent ring-fill identifier serialized strictly as `"rf_<u64>"`.
    RingFillId,
    "rf_"
);

/// Addresses implicit, exchangeable, or diastereotopic hydrogens attached to a heavy atom
/// without forcing cluttering explicit H atoms into the 2D skeletal graph.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(tag = "kind", content = "index", rename_all = "snake_case")]
pub enum HSlot {
    /// Chemically equivalent attached hydrogens (e.g., `CH3`, achiral `CH2`, `OH`, `NH`).
    All,
    /// Stereospecifically assigned *pro-R* methylene proton.
    ProR,
    /// Stereospecifically assigned *pro-S* methylene proton.
    ProS,
    /// Diastereotopic unassigned slot (`H4a = Group(0)`, `H4b = Group(1)`).
    Group(u8),
}

/// Unified chemical structure target for 1D/2D NMR assignments.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(tag = "target", rename_all = "snake_case")]
pub enum ChemTargetId {
    /// Heavy atom (`13C`, `19F`, `31P`, `15N`) or explicit graph hydrogen.
    HeavyAtom { atom_id: AtomId },
    /// Implicit or diastereotopic hydrogens attached to a skeletal heavy atom.
    AttachedHydrogens { parent: AtomId, slot: HSlot },
    /// Sub-atom inside a collapsible superatom (`Boc`, `TBS`, `CO2Me`), preserved across expand/contract.
    SuperatomSubAtom {
        sup_id: SuperatomId,
        internal: AtomId,
    },
}

/// Spectral entity targeted by an [`AssignmentLink`].
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum SpectralTargetId {
    /// 1D NMR multiplet identifier.
    Multiplet { multiplet_id: String },
    /// Single 1D peak identifier.
    Peak { peak_id: String },
    /// 2D NMR cross-peak identifier (`HSQC`, `HMBC`, `COSY`, `NOESY`).
    CrossPeak { cross_peak_id: String },
}

/// How an assignment link was created.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum AssignmentProvenance {
    Manual,
    AutoHose,
    Auto2DHsqc,
    ImportedNmredata,
}

/// Bidirectional link between chemical structure target(s) and a 1D/2D spectral feature.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AssignmentLink {
    pub id: Uuid,
    pub compound_id: String,
    pub targets: Vec<ChemTargetId>,
    pub spectrum_id: String,
    pub spectral_target: SpectralTargetId,
    pub provenance: AssignmentProvenance,
    pub confidence: f32,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub interchangeable_group: Option<u16>,
}
