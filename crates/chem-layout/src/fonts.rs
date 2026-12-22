//! Bundled permissive font registry (`assets/fonts/`).
//!
//! Only the fonts shipped in `assets/fonts/` are ever registered. System font discovery is
//! disabled explicitly at run time (`CollectionOptions { system_fonts: false }`), so the result
//! is independent of whatever cargo feature unification enables elsewhere in the workspace.
//!
//! `Arimo` (Regular/Bold/Italic/BoldItalic) and `Inter` (Regular/Bold) are embedded with
//! `include_bytes!` so tests and standalone binaries never depend on the current directory.
//! `Liberation Sans`, `STIX Two`, `JetBrains Mono`, and the remaining `Inter` weights are loaded
//! from the asset directory when it can be found (see [`discover_asset_fonts_dir`]).

use std::fmt;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use fontique::{Blob, Collection, CollectionOptions, SourceCache, SourceCacheOptions};
use parley::FontContext;
use serde::{Deserialize, Serialize};

/// Environment variable that overrides the bundled font directory.
pub const FONTS_DIR_ENV_VAR: &str = "BONDSMITH_FONTS_DIR";

static ARIMO_REGULAR: &[u8] = include_bytes!("../../../assets/fonts/arimo/Arimo-Regular.ttf");
static ARIMO_BOLD: &[u8] = include_bytes!("../../../assets/fonts/arimo/Arimo-Bold.ttf");
static ARIMO_ITALIC: &[u8] = include_bytes!("../../../assets/fonts/arimo/Arimo-Italic.ttf");
static ARIMO_BOLD_ITALIC: &[u8] =
    include_bytes!("../../../assets/fonts/arimo/Arimo-BoldItalic.ttf");
static INTER_REGULAR: &[u8] = include_bytes!("../../../assets/fonts/inter/Inter-Regular.ttf");
static INTER_BOLD: &[u8] = include_bytes!("../../../assets/fonts/inter/Inter-Bold.ttf");

/// Relative paths (under `assets/fonts/`) of the fonts loaded from disk when available.
const ASSET_FONT_FILES: &[&str] = &[
    "liberation-sans/LiberationSans-Regular.ttf",
    "liberation-sans/LiberationSans-Bold.ttf",
    "liberation-sans/LiberationSans-Italic.ttf",
    "liberation-sans/LiberationSans-BoldItalic.ttf",
    "stix-two/STIXTwoText-Regular.ttf",
    "stix-two/STIXTwoText-Bold.ttf",
    "stix-two/STIXTwoText-Italic.ttf",
    "stix-two/STIXTwoText-BoldItalic.ttf",
    "stix-two/STIXTwoMath-Regular.ttf",
    "inter/Inter-Italic.ttf",
    "inter/Inter-BoldItalic.ttf",
    "inter/Inter-Medium.ttf",
    "inter/Inter-SemiBold.ttf",
    "jetbrains-mono/JetBrainsMono-Regular.ttf",
    "jetbrains-mono/JetBrainsMono-Bold.ttf",
    "jetbrains-mono/JetBrainsMono-Italic.ttf",
    "jetbrains-mono/JetBrainsMono-Medium.ttf",
];

/// Permissively licensed font families that BondSmith may lay out text with.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum FontFace {
    Arimo,
    LiberationSans,
    StixTwoText,
    StixTwoMath,
    Inter,
    JetBrainsMono,
}

impl FontFace {
    /// The family name as stored in the font's `name` table (and in `styles/*.toml`).
    #[must_use]
    pub const fn family_name(self) -> &'static str {
        match self {
            Self::Arimo => "Arimo",
            Self::LiberationSans => "Liberation Sans",
            Self::StixTwoText => "STIX Two Text",
            Self::StixTwoMath => "STIX Two Math",
            Self::Inter => "Inter",
            Self::JetBrainsMono => "JetBrains Mono",
        }
    }

    /// Resolves a style-sheet family name to a bundled face.
    #[must_use]
    pub fn from_family_name(name: &str) -> Option<Self> {
        [
            Self::Arimo,
            Self::LiberationSans,
            Self::StixTwoText,
            Self::StixTwoMath,
            Self::Inter,
            Self::JetBrainsMono,
        ]
        .into_iter()
        .find(|f| f.family_name().eq_ignore_ascii_case(name.trim()))
    }

    /// Whether this face is embedded in the binary (always available).
    #[must_use]
    pub const fn is_embedded(self) -> bool {
        matches!(self, Self::Arimo | Self::Inter)
    }
}

/// Locates `assets/fonts/` on disk: `$BONDSMITH_FONTS_DIR`, then next to the canonicalized
/// executable (`assets/fonts`, `../Resources/assets/fonts`, `../lib/BondSmith/assets/fonts`,
/// `../share/bondsmith/assets/fonts`), then `$APPDIR/usr/lib/BondSmith/assets/fonts`, then the
/// in-repo directory this crate was compiled from.
#[must_use]
pub fn discover_asset_fonts_dir() -> Option<PathBuf> {
    if cfg!(target_arch = "wasm32") {
        return None; // no disk; also keeps the build folder's name out of the published .wasm
    }
    let looks_valid = |p: &Path| p.join("liberation-sans").is_dir() || p.join("stix-two").is_dir();

    if let Some(dir) = std::env::var_os(FONTS_DIR_ENV_VAR).map(PathBuf::from)
        && looks_valid(&dir)
    {
        return Some(dir);
    }
    if let Ok(exe) = std::env::current_exe() {
        let exe = exe.canonicalize().unwrap_or(exe);
        if let Some(exe_dir) = exe.parent() {
            for rel in [
                "assets/fonts",
                "../Resources/assets/fonts",
                "../lib/BondSmith/assets/fonts",
                "../share/bondsmith/assets/fonts",
            ] {
                let dir = exe_dir.join(rel);
                if looks_valid(&dir) {
                    return Some(dir);
                }
            }
        }
    }
    if let Some(appdir) = std::env::var_os("APPDIR").filter(|v| !v.is_empty()) {
        for rel in [
            "usr/lib/BondSmith/assets/fonts",
            "usr/share/bondsmith/assets/fonts",
        ] {
            let dir = PathBuf::from(&appdir).join(rel);
            if looks_valid(&dir) {
                return Some(dir);
            }
        }
    }
    let dev = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../assets/fonts");
    looks_valid(&dev).then_some(dev)
}

/// Font database restricted to bundled permissive fonts.
pub struct FontRegistry {
    pub(crate) font_cx: FontContext,
    asset_dir: Option<PathBuf>,
    loaded_families: Vec<String>,
}

impl fmt::Debug for FontRegistry {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("FontRegistry")
            .field("asset_dir", &self.asset_dir)
            .field("loaded_families", &self.loaded_families)
            .finish_non_exhaustive()
    }
}

impl Default for FontRegistry {
    fn default() -> Self {
        Self::new()
    }
}

impl FontRegistry {
    /// Embedded fonts plus every bundled asset font that can be found on disk.
    #[must_use]
    pub fn new() -> Self {
        let mut reg = Self::embedded_only();
        if let Some(dir) = discover_asset_fonts_dir() {
            reg.load_asset_dir(&dir);
        }
        reg
    }

    /// Only the fonts compiled into the binary (`Arimo` x4, `Inter` Regular/Bold).
    #[must_use]
    pub fn embedded_only() -> Self {
        let collection = Collection::new(CollectionOptions {
            shared: false,
            system_fonts: false,
        });
        let mut reg = Self {
            font_cx: FontContext {
                collection,
                source_cache: SourceCache::new(SourceCacheOptions::default()),
            },
            asset_dir: None,
            loaded_families: Vec::new(),
        };
        for data in [
            ARIMO_REGULAR,
            ARIMO_BOLD,
            ARIMO_ITALIC,
            ARIMO_BOLD_ITALIC,
            INTER_REGULAR,
            INTER_BOLD,
        ] {
            reg.register(Blob::new(Arc::new(data)));
        }
        reg
    }

    /// Registers every known bundled font file found under `dir` (missing files are skipped).
    /// Returns the number of font files registered.
    pub fn load_asset_dir(&mut self, dir: &Path) -> usize {
        let mut count = 0;
        for rel in ASSET_FONT_FILES {
            if let Ok(bytes) = std::fs::read(dir.join(rel)) {
                self.register(Blob::new(Arc::new(bytes)));
                count += 1;
            }
        }
        if count > 0 {
            self.asset_dir = Some(dir.to_path_buf());
        }
        count
    }

    fn register(&mut self, blob: Blob<u8>) {
        let families = self.font_cx.collection.register_fonts(blob, None);
        for (family_id, _) in families {
            if let Some(name) = self.font_cx.collection.family_name(family_id) {
                let name = name.to_owned();
                if !self.loaded_families.contains(&name) {
                    self.loaded_families.push(name);
                }
            }
        }
    }

    /// Family names currently registered (never contains system fonts).
    #[must_use]
    pub fn family_names(&self) -> &[String] {
        &self.loaded_families
    }

    /// Whether a bundled face is registered.
    #[must_use]
    pub fn has_face(&self, face: FontFace) -> bool {
        self.loaded_families
            .iter()
            .any(|n| n.eq_ignore_ascii_case(face.family_name()))
    }

    /// Directory the non-embedded asset fonts were loaded from, if any.
    #[must_use]
    pub fn asset_dir(&self) -> Option<&Path> {
        self.asset_dir.as_deref()
    }

    /// Returns `face` when registered, otherwise the metric-compatible embedded fallback.
    #[must_use]
    pub fn resolve_face(&self, face: FontFace) -> FontFace {
        if self.has_face(face) {
            face
        } else if face == FontFace::JetBrainsMono || face == FontFace::Inter {
            if self.has_face(FontFace::Inter) {
                FontFace::Inter
            } else {
                FontFace::Arimo
            }
        } else {
            FontFace::Arimo
        }
    }
}
