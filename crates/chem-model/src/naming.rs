//! Offline chemical name engine: curated dictionary, systematic name parser, and
//! structure-to-name generator (pure Rust, no network, no JVM).
//!
//! Everything goes through one internal molecular graph ([`Mol`]): the SMILES reader/writer, the
//! name parser, the [`SceneGraph`] converter, and the constitution/stereo equivalence test. A name
//! is only returned by [`structure_to_name`] when it parses back to the same graph, and
//! [`parse_iupac_to_smiles`] returns `None` instead of guessing whenever a name is ambiguous
//! (e.g. `dibromobenzene` without locants).

mod depict;

pub use depict::{Depiction, scene_from_smiles, scene_to_smiles};

use std::cmp::Ordering;
use std::collections::hash_map::DefaultHasher;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fmt::Write as _;
use std::hash::{Hash, Hasher};
use std::sync::OnceLock;

use serde::{Deserialize, Serialize};

use crate::ids::AtomId;
use crate::scene::{BondOrder, BondStereo, SceneAtom, SceneBond, SceneGraph};

// =================================================================================================
// Public API
// =================================================================================================

/// One curated dictionary row.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct NamedChemical {
    /// Preferred display name.
    pub canonical_name: &'static str,
    /// Synonyms, abbreviations and trade names (matched case-insensitively).
    pub aliases: &'static [&'static str],
    /// CAS Registry Number, present only when cross-checked against the structure.
    pub cas: Option<&'static str>,
    /// Canonical isomeric SMILES.
    pub smiles: &'static str,
    /// Coarse grouping (`drug`, `solvent`, `reagent`, ...).
    pub category: &'static str,
}

/// Ranked autocomplete hit returned by [`search_chemicals`].
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NameLookupHit {
    pub canonical_name: String,
    pub aliases: Vec<String>,
    pub cas: Option<String>,
    pub smiles: String,
    pub category: String,
    /// Higher is better; see [`search_chemicals`] for the tiers.
    pub score: u32,
    /// `exact_cas`, `exact_name`, `exact_alias`, `prefix` or `substring`.
    pub match_kind: String,
}

/// Result of [`resolve_name_or_cas`].
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NameResolution {
    /// Curated name, or the whitespace-normalized query for systematic names.
    pub canonical_name: String,
    pub cas: Option<String>,
    pub smiles: String,
    /// `curated_cas`, `curated_name`, `curated_alias`, `systematic_iupac` or `curated_prefix`.
    pub source: String,
    pub category: Option<String>,
}

/// Validates the format and check digit of a CAS Registry Number (`NNNNNNN-NN-N`).
///
/// A valid check digit does not prove that the number has been assigned.
#[must_use]
pub fn is_valid_cas_number(s: &str) -> bool {
    let mut parts = s.split('-');
    let (Some(a), Some(b), Some(c), None) =
        (parts.next(), parts.next(), parts.next(), parts.next())
    else {
        return false;
    };
    let digits_only = |p: &str| p.bytes().all(|x| x.is_ascii_digit());
    if !(2..=7).contains(&a.len()) || b.len() != 2 || c.len() != 1 {
        return false;
    }
    if !digits_only(a) || !digits_only(b) || !digits_only(c) || a.starts_with('0') {
        return false;
    }
    let sum: u32 = a
        .bytes()
        .chain(b.bytes())
        .rev()
        .zip(1u32..)
        .map(|(d, weight)| u32::from(d - b'0') * weight)
        .sum();
    sum % 10 == u32::from(c.as_bytes()[0] - b'0')
}

/// Parses a systematic (or semi-systematic) organic name into SMILES.
///
/// Independent of [`CURATED_NAMES`]. Returns `None` for names that are unsupported, ambiguous
/// (`dibromobenzene`), chemically impossible, or that carry a stereodescriptor which cannot be
/// placed on the structure.
#[must_use]
pub fn parse_iupac_to_smiles(name: &str) -> Option<String> {
    parse_systematic(name).map(|mol| write_smiles(&mol))
}

/// Resolves a CAS number, trivial name, alias, abbreviation or systematic name.
///
/// Order: exact CAS, exact curated name, exact alias, systematic parser, then a curated prefix
/// match when exactly one entry starts with the query. A CAS-shaped query that is not in the
/// dictionary returns `None`.
#[must_use]
pub fn resolve_name_or_cas(query: &str) -> Option<NameResolution> {
    let key = search_key(query);
    if key.is_empty() || key.len() > MAX_NAME_BYTES {
        return None;
    }
    let index = curated_index();
    if let Some(cas) = cas_shaped(&key) {
        return index
            .by_cas
            .get(cas)
            .map(|&i| curated_resolution(i, "curated_cas"));
    }
    if let Some(&(i, is_alias)) = index.by_name.get(key.as_str()) {
        let source = if is_alias {
            "curated_alias"
        } else {
            "curated_name"
        };
        return Some(curated_resolution(i, source));
    }
    if let Some(mol) = parse_systematic(query) {
        let known = index
            .find_structure(&mol, StereoMode::Exact)
            .map(|i| &CURATED_NAMES[i]);
        return Some(NameResolution {
            canonical_name: query.split_whitespace().collect::<Vec<_>>().join(" "),
            cas: known.and_then(|k| k.cas).map(str::to_owned),
            smiles: known.map_or_else(|| write_smiles(&mol), |k| k.smiles.to_owned()),
            source: "systematic_iupac".to_owned(),
            category: known.map(|k| k.category.to_owned()),
        });
    }
    if key.chars().count() < MIN_PREFIX_CHARS {
        return None;
    }
    let entries: BTreeSet<usize> = index
        .names
        .iter()
        .filter(|(_, name, _)| name.starts_with(&key))
        .map(|&(i, _, _)| i)
        .collect();
    match (entries.first(), entries.len()) {
        (Some(&i), 1) => Some(curated_resolution(i, "curated_prefix")),
        _ => None,
    }
}

/// Ranked autocomplete over the curated dictionary.
///
/// Rank: exact CAS, exact name, exact alias, prefix (name, alias, then CAS), substring. Within a
/// tier the closest match in length wins.
#[must_use]
pub fn search_chemicals(query: &str, limit: usize) -> Vec<NameLookupHit> {
    let key = search_key(query);
    if key.is_empty() || limit == 0 || key.len() > MAX_NAME_BYTES {
        return Vec::new();
    }
    let mut hits = ranked_matches(&key);
    if hits.is_empty()
        && let Some(core) = strip_stereo_prefix(&key)
    {
        hits = ranked_matches(core);
    }
    hits.truncate(limit);
    hits.into_iter()
        .map(|(i, score, match_kind)| {
            let entry = &CURATED_NAMES[i];
            NameLookupHit {
                canonical_name: entry.canonical_name.to_owned(),
                aliases: entry.aliases.iter().map(|&a| a.to_owned()).collect(),
                cas: entry.cas.map(str::to_owned),
                smiles: entry.smiles.to_owned(),
                category: entry.category.to_owned(),
                score,
                match_kind: match_kind.to_owned(),
            }
        })
        .collect()
}

/// Names a structure.
///
/// The curated dictionary is tried first, by graph equivalence, so any valid SMILES or Kekulé form
/// works. An entry only matches when its stereochemistry agrees: a flat drawing of alanine is not
/// called L-alanine. Everything else gets a systematic name generated from the graph.
///
/// `canonical_smiles` is ignored when it describes a different constitution than `scene`, and
/// `inchikey` is only used when neither the drawing nor the SMILES can be read.
/// Returns `None` outside coverage (mixtures, generic atoms, radicals, unusual charges, ...).
/// A generated name is only returned when it parses back to the same structure, including its
/// stereochemistry.
#[must_use]
pub fn structure_to_name(
    scene: &SceneGraph,
    canonical_smiles: Option<&str>,
    inchikey: Option<&str>,
) -> Option<String> {
    let in_range = |m: &Mol| m.atoms.len() <= MAX_MATCH_ATOMS;
    let drawn = mol_from_scene(scene).filter(in_range);
    let supplied = canonical_smiles
        .map(str::trim)
        .filter(|s| s.len() <= MAX_SMILES_BYTES)
        .and_then(parse_smiles)
        .filter(in_range)
        .map(normalized)
        .filter(|m| {
            drawn
                .as_ref()
                .is_none_or(|d| isomorphic(d, m, StereoMode::Ignore))
        });
    let index = curated_index();
    // The drawing is the source of truth; the SMILES only wins when it carries extra stereochemistry.
    let mol = match (drawn, supplied) {
        (Some(d), Some(s)) if d.stereo_element_count() >= s.stereo_element_count() => Some(d),
        (d, s) => s.or(d),
    };
    if let Some(i) = mol
        .as_ref()
        .and_then(|m| index.find_structure(m, StereoMode::Dictionary))
    {
        return Some(CURATED_NAMES[i].canonical_name.to_owned());
    }
    if mol.is_none() {
        let i = *index.by_inchikey.get(inchikey?.trim())?;
        return Some(CURATED_NAMES[i].canonical_name.to_owned());
    }
    generate_name(&mol?)
}

// =================================================================================================
// Curated index and search
// =================================================================================================

const MAX_NAME_BYTES: usize = 1_200;
const MAX_SMILES_BYTES: usize = 4_000;
const MAX_MATCH_ATOMS: usize = 200;
/// Shortest query accepted for a prefix guess in [`resolve_name_or_cas`].
const MIN_PREFIX_CHARS: usize = 4;
const MAX_NAMING_ATOMS: usize = 160;

struct CuratedIndex {
    by_cas: HashMap<&'static str, usize>,
    /// Normalized name -> `(entry, is_alias)`.
    by_name: HashMap<String, (usize, bool)>,
    by_inchikey: HashMap<&'static str, usize>,
    /// `(entry, normalized name, is_alias)`.
    names: Vec<(usize, String, bool)>,
    structures: Vec<Option<Mol>>,
    by_hash: HashMap<u64, Vec<usize>>,
}

impl CuratedIndex {
    fn find_structure(&self, mol: &Mol, mode: StereoMode) -> Option<usize> {
        if mol.atoms.len() > MAX_MATCH_ATOMS {
            return None;
        }
        let candidates = self.by_hash.get(&mol.constitution_hash())?;
        candidates.iter().copied().find(|&i| {
            self.structures[i]
                .as_ref()
                .is_some_and(|s| isomorphic(mol, s, mode))
        })
    }
}

fn curated_index() -> &'static CuratedIndex {
    static INDEX: OnceLock<CuratedIndex> = OnceLock::new();
    INDEX.get_or_init(|| {
        let mut index = CuratedIndex {
            by_cas: HashMap::new(),
            by_name: HashMap::new(),
            by_inchikey: HashMap::new(),
            names: Vec::new(),
            structures: Vec::with_capacity(CURATED_NAMES.len()),
            by_hash: HashMap::new(),
        };
        for (i, entry) in CURATED_NAMES.iter().enumerate() {
            if let Some(cas) = entry.cas {
                index.by_cas.entry(cas).or_insert(i);
            }
            let key = search_key(entry.canonical_name);
            index.by_name.insert(key.clone(), (i, false));
            index.names.push((i, key, false));
            let structure = parse_smiles(entry.smiles).map(normalized);
            if let Some(s) = &structure {
                index
                    .by_hash
                    .entry(s.constitution_hash())
                    .or_default()
                    .push(i);
            }
            index.structures.push(structure);
        }
        for (i, entry) in CURATED_NAMES.iter().enumerate() {
            for alias in entry.aliases {
                let key = search_key(alias);
                index.by_name.entry(key.clone()).or_insert((i, true));
                index.names.push((i, key, true));
            }
        }
        for (i, key) in CURATED_INCHIKEYS.iter().enumerate() {
            if !key.is_empty() {
                index.by_inchikey.entry(key).or_insert(i);
            }
        }
        // Prefer stereo-specified rows when several rows share one constitution.
        for list in index.by_hash.values_mut() {
            list.sort_by_key(|&i| {
                std::cmp::Reverse(
                    index.structures[i]
                        .as_ref()
                        .map_or(0, Mol::stereo_element_count),
                )
            });
        }
        index
    })
}

fn curated_resolution(i: usize, source: &str) -> NameResolution {
    let entry = &CURATED_NAMES[i];
    NameResolution {
        canonical_name: entry.canonical_name.to_owned(),
        cas: entry.cas.map(str::to_owned),
        smiles: entry.smiles.to_owned(),
        source: source.to_owned(),
        category: Some(entry.category.to_owned()),
    }
}

/// Case-folds a query and normalizes typographic dashes, primes and whitespace.
fn search_key(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.trim().chars() {
        match c {
            '\u{2010}'..='\u{2015}' | '\u{2212}' => out.push('-'),
            '\u{2032}' | '\u{2019}' | '\u{2018}' | '\u{00b4}' | '`' => out.push('\''),
            '\u{2033}' | '\u{201d}' | '"' => out.push_str("''"),
            '·' | '•' | '∙' | '⋅' => out.push('·'),
            c if c.is_whitespace() => {
                if !out.ends_with(' ') {
                    out.push(' ');
                }
            }
            c => out.extend(c.to_lowercase()),
        }
    }
    out
}

fn strip_stereo_prefix(key: &str) -> Option<&str> {
    let mut rest = key;
    let mut stripped = false;
    while let Some(after) = ["(r)-", "(s)-", "(e)-", "(z)-", "(+)-", "(-)-"]
        .into_iter()
        .find_map(|p| rest.strip_prefix(p))
    {
        rest = after.trim_start();
        stripped = true;
    }
    (stripped && !rest.is_empty()).then_some(rest)
}

fn cas_shaped(key: &str) -> Option<&str> {
    let k = key
        .strip_prefix("cas ")
        .or_else(|| key.strip_prefix("cas:"))
        .or_else(|| key.strip_prefix("cas-"))
        .unwrap_or(key)
        .trim();
    let mut parts = k.split('-');
    let ok = matches!(
        (parts.next(), parts.next(), parts.next(), parts.next()),
        (Some(a), Some(b), Some(c), None)
            if (2..=7).contains(&a.len()) && b.len() == 2 && c.len() == 1
    ) && k.bytes().all(|b| b.is_ascii_digit() || b == b'-');
    ok.then_some(k)
}

/// Best match per entry as `(entry, score, match kind)`, best first.
fn ranked_matches(key: &str) -> Vec<(usize, u32, &'static str)> {
    let index = curated_index();
    let key_len = key.chars().count();
    let mut best: BTreeMap<usize, (u32, &'static str)> = BTreeMap::new();
    // A tier's score drops by one per unmatched character, never into the next tier.
    let mut offer = |i: usize, tier: u32, text_len: usize, kind: &'static str| {
        let slack = u32::try_from(text_len.saturating_sub(key_len)).map_or(99, |n| n.min(99));
        let slot = best.entry(i).or_insert((0, kind));
        if tier - slack > slot.0 {
            *slot = (tier - slack, kind);
        }
    };
    let cas_key = key.strip_prefix("cas ").unwrap_or(key);
    if cas_key.len() >= 3 && cas_key.bytes().all(|b| b.is_ascii_digit() || b == b'-') {
        for (i, entry) in CURATED_NAMES.iter().enumerate() {
            match entry.cas {
                Some(cas) if cas == cas_key => offer(i, 1000, 0, "exact_cas"),
                Some(cas) if cas.starts_with(cas_key) => offer(i, 500, cas.len(), "prefix"),
                _ => {}
            }
        }
    }
    for (i, name, is_alias) in &index.names {
        let len = name.chars().count();
        let step = 100 * u32::from(*is_alias);
        if name == key {
            let kind = if *is_alias {
                "exact_alias"
            } else {
                "exact_name"
            };
            offer(*i, 900 - step, len, kind);
        } else if name.starts_with(key) {
            offer(*i, 700 - step, len, "prefix");
        } else if key_len >= 2 && name.contains(key) {
            offer(*i, 300 - step, len, "substring");
        }
    }
    let mut hits: Vec<_> = best.into_iter().map(|(i, (s, k))| (i, s, k)).collect();
    hits.sort_by(|a, b| {
        b.1.cmp(&a.1).then_with(|| {
            CURATED_NAMES[a.0]
                .canonical_name
                .cmp(CURATED_NAMES[b.0].canonical_name)
        })
    });
    hits
}

// =================================================================================================
// Molecular graph
// =================================================================================================

/// Element symbols indexed by atomic number (`*` = 0).
const ELEMENTS: [&str; 104] = [
    "*", "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S",
    "Cl", "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge",
    "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "In", "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd",
    "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm",
    "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr",
];

const H: u8 = 1;
const B: u8 = 5;
const C: u8 = 6;
const N: u8 = 7;
const O: u8 = 8;
const F: u8 = 9;
const SI: u8 = 14;
const P: u8 = 15;
const S: u8 = 16;
const CL: u8 = 17;
const SE: u8 = 34;
const BR: u8 = 35;
const I: u8 = 53;

/// Bond order code for a not-yet-localized aromatic bond.
const AROM: u8 = 5;

/// Placeholder neighbor for an implicit hydrogen or lone pair in a chirality list.
const IMPLICIT: usize = usize::MAX;

fn atomic_number(symbol: &str) -> Option<u8> {
    ELEMENTS
        .iter()
        .position(|e| *e == symbol)
        .and_then(|z| u8::try_from(z).ok())
}

#[derive(Clone, Debug, PartialEq)]
struct Atom {
    z: u8,
    charge: i8,
    isotope: u16,
    /// Attached hydrogens that are not graph atoms.
    h: u8,
    radical: bool,
    arom: bool,
    /// Neighbors such that, seen from the first, the other three run counter-clockwise.
    chiral: Option<[usize; 4]>,
}

impl Atom {
    const fn new(z: u8, h: u8) -> Self {
        Self {
            z,
            charge: 0,
            isotope: 0,
            h,
            radical: false,
            arom: false,
            chiral: None,
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
struct Bond {
    a: usize,
    b: usize,
    order: u8,
    /// `(neighbor of a, neighbor of b, same side)` for a double bond of known geometry.
    ez: Option<(usize, usize, bool)>,
}

impl Bond {
    const fn other(&self, x: usize) -> usize {
        if self.a == x { self.b } else { self.a }
    }
}

#[derive(Clone, Debug, Default, PartialEq)]
struct Mol {
    atoms: Vec<Atom>,
    bonds: Vec<Bond>,
    /// Bond indices per atom.
    adj: Vec<Vec<usize>>,
}

impl Mol {
    fn add_atom(&mut self, atom: Atom) -> usize {
        self.atoms.push(atom);
        self.adj.push(Vec::new());
        self.atoms.len() - 1
    }

    fn add_bond(&mut self, a: usize, b: usize, order: u8) -> usize {
        self.bonds.push(Bond {
            a,
            b,
            order,
            ez: None,
        });
        let i = self.bonds.len() - 1;
        self.adj[a].push(i);
        self.adj[b].push(i);
        i
    }

    fn neighbors(&self, x: usize) -> impl Iterator<Item = (usize, u8)> + '_ {
        self.adj[x]
            .iter()
            .map(move |&b| (self.bonds[b].other(x), self.bonds[b].order))
    }

    fn degree(&self, x: usize) -> usize {
        self.adj[x].len()
    }

    fn bond_between(&self, a: usize, b: usize) -> Option<usize> {
        self.adj[a]
            .iter()
            .copied()
            .find(|&i| self.bonds[i].other(a) == b)
    }

    fn order_between(&self, a: usize, b: usize) -> u8 {
        self.bond_between(a, b).map_or(0, |i| self.bonds[i].order)
    }

    /// Copies `other` into `self`, returning the index offset.
    fn merge(&mut self, other: &Self) -> usize {
        let off = self.atoms.len();
        let shift = |x: usize| if x == IMPLICIT { x } else { x + off };
        for a in &other.atoms {
            let mut a = a.clone();
            a.chiral = a.chiral.map(|c| c.map(shift));
            self.atoms.push(a);
            self.adj.push(Vec::new());
        }
        for b in &other.bonds {
            let i = self.add_bond(b.a + off, b.b + off, b.order);
            self.bonds[i].ez = b.ez.map(|(x, y, c)| (x + off, y + off, c));
        }
        off
    }

    /// Induced subgraph over `keep` (stereo is not carried over). Returns the old->new map.
    fn subgraph(&self, keep: &[usize]) -> (Self, HashMap<usize, usize>) {
        let mut out = Self::default();
        let mut map = HashMap::new();
        for &i in keep {
            let mut a = self.atoms[i].clone();
            a.chiral = None;
            map.insert(i, out.add_atom(a));
        }
        for b in &self.bonds {
            if let (Some(&x), Some(&y)) = (map.get(&b.a), map.get(&b.b)) {
                out.add_bond(x, y, b.order);
            }
        }
        (out, map)
    }

    fn component_count(&self) -> usize {
        let mut seen = vec![false; self.atoms.len()];
        let mut count = 0;
        for start in 0..self.atoms.len() {
            if seen[start] {
                continue;
            }
            count += 1;
            seen[start] = true;
            let mut stack = vec![start];
            while let Some(x) = stack.pop() {
                for (y, _) in self.neighbors(x) {
                    if !seen[y] {
                        seen[y] = true;
                        stack.push(y);
                    }
                }
            }
        }
        count
    }

    fn stereo_element_count(&self) -> usize {
        self.atoms.iter().filter(|a| a.chiral.is_some()).count()
            + self.bonds.iter().filter(|b| b.ez.is_some()).count()
    }

    /// Ring membership per bond (a bond is in a ring iff it is not a bridge).
    fn ring_bonds(&self) -> Vec<bool> {
        let n = self.atoms.len();
        let mut in_ring = vec![true; self.bonds.len()];
        let (mut disc, mut low) = (vec![usize::MAX; n], vec![0usize; n]);
        let mut time = 0;
        for root in 0..n {
            if disc[root] != usize::MAX {
                continue;
            }
            disc[root] = time;
            low[root] = time;
            time += 1;
            // (atom, bond to parent, next adjacency slot)
            let mut stack = vec![(root, usize::MAX, 0usize)];
            while let Some(top) = stack.last_mut() {
                let (x, via, slot) = *top;
                if let Some(&b) = self.adj[x].get(slot) {
                    top.2 += 1;
                    if b == via {
                        continue;
                    }
                    let y = self.bonds[b].other(x);
                    if disc[y] == usize::MAX {
                        disc[y] = time;
                        low[y] = time;
                        time += 1;
                        stack.push((y, b, 0));
                    } else {
                        low[x] = low[x].min(disc[y]);
                    }
                } else {
                    stack.pop();
                    if via != usize::MAX {
                        let parent = self.bonds[via].other(x);
                        low[parent] = low[parent].min(low[x]);
                        if low[x] > disc[parent] {
                            in_ring[via] = false;
                        }
                    }
                }
            }
        }
        in_ring
    }

    /// Smallest ring through each ring bond (deduplicated), as ordered atom cycles.
    fn small_rings(&self, max_len: usize) -> Vec<Vec<usize>> {
        let in_ring = self.ring_bonds();
        let mut seen = BTreeSet::new();
        let mut rings = Vec::new();
        for (bi, bond) in self.bonds.iter().enumerate() {
            if !in_ring[bi] {
                continue;
            }
            // BFS from a to b without using this bond.
            let mut prev = HashMap::from([(bond.a, bond.a)]);
            let mut frontier = vec![bond.a];
            let mut depth = 1;
            while !frontier.is_empty() && !prev.contains_key(&bond.b) && depth < max_len {
                let mut next = Vec::new();
                for x in frontier {
                    for &b in &self.adj[x] {
                        let y = self.bonds[b].other(x);
                        if b != bi && !prev.contains_key(&y) {
                            prev.insert(y, x);
                            next.push(y);
                        }
                    }
                }
                frontier = next;
                depth += 1;
            }
            if !prev.contains_key(&bond.b) {
                continue;
            }
            let mut ring = vec![bond.b];
            let mut x = bond.b;
            while x != bond.a {
                x = prev[&x];
                ring.push(x);
            }
            let key: BTreeSet<usize> = ring.iter().copied().collect();
            if seen.insert(key) {
                rings.push(ring);
            }
        }
        rings
    }

    /// Whether a delocalized atom still needs a double bond when bonds are localized.
    fn needs_pi_bond(&self, x: usize) -> bool {
        let a = &self.atoms[x];
        if !a.arom || self.neighbors(x).any(|(_, o)| matches!(o, 2 | 3)) {
            return false;
        }
        let sigma = self.degree(x) + usize::from(a.h);
        match (a.z, a.charge) {
            (C, 0) => sigma == 3,
            (N | P, 0) => sigma == 2,
            (N | P, 1) => sigma == 3,
            (O | S | SE, 1) => sigma == 2,
            _ => false,
        }
    }

    /// Localizes aromatic bonds into alternating single/double bonds. `false` when impossible.
    fn kekulize(&mut self) -> bool {
        if !self.bonds.iter().any(|b| b.order == AROM) && !self.atoms.iter().any(|a| a.arom) {
            return true;
        }
        let n = self.atoms.len();
        let need: Vec<bool> = (0..n).map(|x| self.needs_pi_bond(x)).collect();
        let options: Vec<Vec<usize>> = (0..n)
            .map(|x| {
                if !need[x] {
                    return Vec::new();
                }
                self.neighbors(x)
                    .filter(|&(y, o)| o == AROM && need[y])
                    .map(|(y, _)| y)
                    .collect()
            })
            .collect();
        let mut mate = vec![usize::MAX; n];
        let mut budget = 200_000usize;
        if !match_pi(&need, &options, &mut mate, &mut budget) {
            return false;
        }
        for b in &mut self.bonds {
            if b.order == AROM {
                b.order = if mate[b.a] == b.b { 2 } else { 1 };
            }
        }
        for a in &mut self.atoms {
            a.arom = false;
        }
        true
    }

    /// Bond codes that do not depend on which Kekulé structure was drawn: a single or double
    /// bond lying on an alternating cycle is reported as [`AROM`].
    fn resonance_codes(&self) -> Vec<u8> {
        let mut codes: Vec<u8> = self.bonds.iter().map(|b| b.order).collect();
        let in_ring = self.ring_bonds();
        // The partner over the only double bond of each candidate atom.
        let mate: Vec<Option<usize>> = (0..self.atoms.len())
            .map(|x| {
                let mut doubles = self.adj[x].iter().filter(|&&b| self.bonds[b].order == 2);
                match (doubles.next(), doubles.next()) {
                    (Some(&b), None) if in_ring[b] => Some(self.bonds[b].other(x)),
                    _ => None,
                }
            })
            .collect();
        for limit in [3usize, 7, 16] {
            for bi in 0..self.bonds.len() {
                let (u, v) = (self.bonds[bi].a, self.bonds[bi].b);
                // A bond is variable when an alternating cycle runs through it. Single bonds need
                // their own search: the cycle found for a neighbouring double bond may miss them.
                let mut path = match (codes[bi], mate[u], mate[v]) {
                    (2, Some(m), _) if m == v => vec![u, v],
                    (1, Some(before), Some(after)) if in_ring[bi] => vec![before, u, v, after],
                    _ => continue,
                };
                let mut used = vec![false; self.atoms.len()];
                for &x in &path {
                    used[x] = true;
                }
                let mut budget = 20_000usize;
                if self.alternating_cycle(&mate, &in_ring, &mut path, &mut used, limit, &mut budget)
                {
                    for k in 0..path.len() {
                        let (x, y) = (path[k], path[(k + 1) % path.len()]);
                        if let Some(b) = self.bond_between(x, y) {
                            codes[b] = AROM;
                        }
                    }
                }
            }
        }
        codes
    }

    fn alternating_cycle(
        &self,
        mate: &[Option<usize>],
        in_ring: &[bool],
        path: &mut Vec<usize>,
        used: &mut [bool],
        limit: usize,
        budget: &mut usize,
    ) -> bool {
        if *budget == 0 {
            return false;
        }
        *budget -= 1;
        let (start, last) = (path[0], path[path.len() - 1]);
        for &b in &self.adj[last] {
            if self.bonds[b].order != 1 || !in_ring[b] {
                continue;
            }
            let w = self.bonds[b].other(last);
            if w == start && path.len() > 2 {
                return true;
            }
            if used[w] || path.len() / 2 >= limit {
                continue;
            }
            let Some(x) = mate[w].filter(|&x| !used[x]) else {
                continue;
            };
            path.extend([w, x]);
            used[w] = true;
            used[x] = true;
            if self.alternating_cycle(mate, in_ring, path, used, limit, budget) {
                return true;
            }
            used[w] = false;
            used[x] = false;
            path.truncate(path.len() - 2);
        }
        false
    }

    /// Iterated neighborhood hash; equal values mark constitutionally equivalent atoms.
    fn color_atoms(&self, codes: &[u8]) -> Vec<u64> {
        let hash = |v: &dyn Fn(&mut DefaultHasher)| {
            let mut h = DefaultHasher::new();
            v(&mut h);
            h.finish()
        };
        let mut colors: Vec<u64> = self
            .atoms
            .iter()
            .enumerate()
            .map(|(i, a)| {
                hash(&|h| {
                    (a.z, a.charge, a.isotope, a.h, a.radical, self.degree(i)).hash(h);
                })
            })
            .collect();
        let mut classes = distinct(&colors);
        for _ in 0..self.atoms.len().min(64) {
            let next: Vec<u64> = (0..self.atoms.len())
                .map(|x| {
                    let mut around: Vec<(u8, u64)> = self.adj[x]
                        .iter()
                        .map(|&b| (codes[b], colors[self.bonds[b].other(x)]))
                        .collect();
                    around.sort_unstable();
                    hash(&|h| (colors[x], &around).hash(h))
                })
                .collect();
            colors = next;
            let now = distinct(&colors);
            if now == classes {
                break;
            }
            classes = now;
        }
        colors
    }

    fn constitution_hash(&self) -> u64 {
        let mut colors = self.color_atoms(&self.resonance_codes());
        colors.sort_unstable();
        let mut h = DefaultHasher::new();
        colors.hash(&mut h);
        h.finish()
    }
}

fn distinct(v: &[u64]) -> usize {
    v.iter().collect::<BTreeSet<_>>().len()
}

/// Perfect matching over the atoms that need a double bond (most-constrained atom first).
fn match_pi(need: &[bool], options: &[Vec<usize>], mate: &mut [usize], budget: &mut usize) -> bool {
    if *budget == 0 {
        return false;
    }
    *budget -= 1;
    let free = |mate: &[usize], x: usize| {
        options[x]
            .iter()
            .filter(|&&y| mate[y] == usize::MAX)
            .count()
    };
    let next = (0..need.len())
        .filter(|&x| need[x] && mate[x] == usize::MAX)
        .min_by_key(|&x| free(mate, x));
    let Some(x) = next else {
        return true;
    };
    for &y in &options[x] {
        if mate[y] != usize::MAX {
            continue;
        }
        mate[x] = y;
        mate[y] = x;
        if match_pi(need, options, mate, budget) {
            return true;
        }
        mate[x] = usize::MAX;
        mate[y] = usize::MAX;
    }
    false
}

/// `true` when `b` is an even permutation of `a` (both hold the same four entries).
fn same_parity(a: &[usize; 4], b: &[usize; 4]) -> Option<bool> {
    let mut perm = [0usize; 4];
    for (i, x) in a.iter().enumerate() {
        perm[i] = b.iter().position(|y| y == x)?;
    }
    let inversions = (0..4)
        .flat_map(|i| (i + 1..4).map(move |j| (i, j)))
        .filter(|&(i, j)| perm[i] > perm[j])
        .count();
    Some(inversions % 2 == 0)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum StereoMode {
    /// Constitution only.
    Ignore,
    /// Every stereo element must match in both directions.
    Exact,
    /// Like `Exact`, but a dictionary row without double-bond geometry accepts a drawn geometry.
    Dictionary,
}

/// Graph equivalence of two localized molecules, independent of the Kekulé form drawn.
fn isomorphic(a: &Mol, b: &Mol, mode: StereoMode) -> bool {
    if a.atoms.len() != b.atoms.len() || a.bonds.len() != b.bonds.len() {
        return false;
    }
    let (ca, cb) = (a.resonance_codes(), b.resonance_codes());
    let (colors_a, colors_b) = (a.color_atoms(&ca), b.color_atoms(&cb));
    let sorted = |v: &[u64]| {
        let mut v = v.to_vec();
        v.sort_unstable();
        v
    };
    if sorted(&colors_a) != sorted(&colors_b) {
        return false;
    }
    let order = connected_order(a);
    let mut map = vec![usize::MAX; a.atoms.len()];
    let mut used = vec![false; b.atoms.len()];
    let mut budget = 200_000usize;
    let compatible = |x: usize, y: usize, map: &[usize]| {
        colors_a[x] == colors_b[y]
            && a.adj[x].iter().all(|&e| {
                let n = map[a.bonds[e].other(x)];
                n == usize::MAX || b.bond_between(y, n).is_some_and(|f| cb[f] == ca[e])
            })
    };
    extend_mapping(
        a,
        b,
        &order,
        0,
        &mut map,
        &mut used,
        &mut budget,
        &compatible,
        &mut |map| mode == StereoMode::Ignore || stereo_matches(a, b, map, mode, &ca),
    )
}

/// Atom order in which each atom after the first of a component touches an earlier one.
fn connected_order(m: &Mol) -> Vec<usize> {
    let mut order = Vec::with_capacity(m.atoms.len());
    let mut seen = vec![false; m.atoms.len()];
    for start in 0..m.atoms.len() {
        if seen[start] {
            continue;
        }
        seen[start] = true;
        order.push(start);
        let mut head = order.len() - 1;
        while head < order.len() {
            let x = order[head];
            head += 1;
            for (y, _) in m.neighbors(x) {
                if !seen[y] {
                    seen[y] = true;
                    order.push(y);
                }
            }
        }
    }
    order
}

/// Backtracking graph matcher; `accept` inspects each complete mapping.
#[allow(clippy::too_many_arguments)]
fn extend_mapping(
    a: &Mol,
    b: &Mol,
    order: &[usize],
    depth: usize,
    map: &mut Vec<usize>,
    used: &mut Vec<bool>,
    budget: &mut usize,
    compatible: &dyn Fn(usize, usize, &[usize]) -> bool,
    accept: &mut dyn FnMut(&[usize]) -> bool,
) -> bool {
    if *budget == 0 {
        return false;
    }
    *budget -= 1;
    let Some(&x) = order.get(depth) else {
        return accept(map);
    };
    let anchor = a
        .neighbors(x)
        .map(|(y, _)| map[y])
        .find(|&m| m != usize::MAX);
    let candidates: Vec<usize> = match anchor {
        Some(m) => b.neighbors(m).map(|(y, _)| y).collect(),
        None => (0..b.atoms.len()).collect(),
    };
    for y in candidates {
        if used[y] || !compatible(x, y, map) {
            continue;
        }
        map[x] = y;
        used[y] = true;
        if extend_mapping(
            a,
            b,
            order,
            depth + 1,
            map,
            used,
            budget,
            compatible,
            accept,
        ) {
            return true;
        }
        map[x] = usize::MAX;
        used[y] = false;
    }
    false
}

fn stereo_matches(a: &Mol, b: &Mol, map: &[usize], mode: StereoMode, codes: &[u8]) -> bool {
    for (x, atom) in a.atoms.iter().enumerate() {
        match (atom.chiral, b.atoms[map[x]].chiral) {
            (None, None) => {}
            (Some(p), Some(q)) => {
                let p = p.map(|i| if i == IMPLICIT { i } else { map[i] });
                if same_parity(&p, &q) != Some(true) {
                    return false;
                }
            }
            _ => return false,
        }
    }
    for (i, bond) in a.bonds.iter().enumerate() {
        if codes[i] != 2 {
            continue;
        }
        let (u, v) = (map[bond.a], map[bond.b]);
        let Some(j) = b.bond_between(u, v) else {
            return false;
        };
        match (bond.ez, b.bonds[j].ez) {
            (None, None) => {}
            (Some(_), None) if mode == StereoMode::Dictionary => {}
            (Some((na, nb, cis)), Some((ma, mb, cis_b))) => {
                let (ma, mb) = if b.bonds[j].a == u {
                    (ma, mb)
                } else {
                    (mb, ma)
                };
                let flips = usize::from(map[na] != ma) + usize::from(map[nb] != mb);
                if (cis == cis_b) != (flips % 2 == 0) {
                    return false;
                }
            }
            _ => return false,
        }
    }
    true
}

// =================================================================================================
// SMILES reader and writer
// =================================================================================================

/// Reads SMILES into a localized (Kekulé) graph.
fn parse_smiles(s: &str) -> Option<Mol> {
    let mut mol = parse_smiles_raw(s)?;
    mol.kekulize().then_some(mol)
}

/// Implicit hydrogens for an organic-subset atom carrying `valence` worth of bonds.
fn default_h(z: u8, valence: u8) -> Option<u8> {
    let allowed: &[u8] = match z {
        B => &[3],
        C | SI => &[4],
        N => &[3, 5],
        P => &[3, 5],
        O => &[2],
        S | SE => &[2, 4, 6],
        // Hypervalent halogens (`OI(=O)`, `OCl(=O)(=O)=O`) never carry implied hydrogens.
        CL | BR | I if valence > 1 => return matches!(valence, 3 | 5 | 7).then_some(0),
        F | CL | BR | I => &[1],
        _ => return None,
    };
    allowed.iter().find(|&&v| v >= valence).map(|v| v - valence)
}

/// Reads SMILES, leaving aromatic bonds as [`AROM`].
fn parse_smiles_raw(s: &str) -> Option<Mol> {
    struct Open {
        atom: usize,
        order: Option<u8>,
        dir: i8,
        slot: usize,
    }
    let bytes = s.as_bytes();
    let mut mol = Mol::default();
    let mut explicit_h: Vec<bool> = Vec::new();
    // Chirality mark (+1 '@', -1 '@@') and neighbor order per atom.
    let mut marks: Vec<i8> = Vec::new();
    let mut order: Vec<Vec<usize>> = Vec::new();
    // Direction marks: (center, neighbor) -> neighbor is above (+1) or below (-1) the center.
    let mut dirs: HashMap<(usize, usize), i8> = HashMap::new();
    let mut rings: HashMap<u32, Open> = HashMap::new();
    let mut stack: Vec<usize> = Vec::new();
    let mut prev: Option<usize> = None;
    let mut pending: Option<u8> = None;
    let mut dir: i8 = 0;
    let mut i = 0;
    while i < bytes.len() {
        let c = bytes[i];
        match c {
            b'(' => {
                stack.push(prev?);
                i += 1;
                continue;
            }
            b')' => {
                prev = Some(stack.pop()?);
                i += 1;
                continue;
            }
            b'.' => {
                prev = None;
                pending = None;
                dir = 0;
                i += 1;
                continue;
            }
            b'-' | b'=' | b'#' | b'$' | b':' | b'/' | b'\\' => {
                pending = Some(match c {
                    b'=' => 2,
                    b'#' => 3,
                    b'$' => 4,
                    b':' => AROM,
                    _ => 1,
                });
                dir = match c {
                    b'/' => 1,
                    b'\\' => -1,
                    _ => 0,
                };
                i += 1;
                continue;
            }
            b'0'..=b'9' | b'%' => {
                let digits = if c == b'%' {
                    let slice = s.get(i + 1..i + 3)?;
                    if !slice.bytes().all(|b| b.is_ascii_digit()) {
                        return None;
                    }
                    let d = slice.parse::<u32>().ok()?;
                    i += 3;
                    d
                } else {
                    i += 1;
                    u32::from(c - b'0')
                };
                let here = prev?;
                if let Some(open) = rings.remove(&digits) {
                    let there = open.atom;
                    if there == here || mol.bond_between(here, there).is_some() {
                        return None;
                    }
                    let both_arom = mol.atoms[here].arom && mol.atoms[there].arom;
                    let ord = pending
                        .or(open.order)
                        .unwrap_or(if both_arom { AROM } else { 1 });
                    mol.add_bond(there, here, ord);
                    order[there][open.slot] = here;
                    order[here].push(there);
                    if open.dir != 0 {
                        dirs.insert((there, here), open.dir);
                        dirs.insert((here, there), -open.dir);
                    }
                    if dir != 0 {
                        dirs.insert((here, there), dir);
                        dirs.insert((there, here), -dir);
                    }
                } else {
                    order[here].push(IMPLICIT - 1);
                    rings.insert(
                        digits,
                        Open {
                            atom: here,
                            order: pending,
                            dir,
                            slot: order[here].len() - 1,
                        },
                    );
                }
                pending = None;
                dir = 0;
                continue;
            }
            _ => {}
        }
        // Atom.
        let mut atom = Atom::new(0, 0);
        let mut mark = 0i8;
        let bracket = c == b'[';
        if bracket {
            let close = s[i..].find(']')? + i;
            let inner = &s[i + 1..close];
            (atom, mark) = parse_bracket_atom(inner)?;
            i = close + 1;
        } else {
            let two = s.get(i..i + 2).unwrap_or("");
            let (symbol, len) = match two {
                "Cl" | "Br" => (two, 2),
                _ => (s.get(i..=i)?, 1),
            };
            atom.arom = symbol.bytes().all(|b| b.is_ascii_lowercase());
            atom.z = match symbol {
                "*" => 0,
                "B" | "b" => B,
                "C" | "c" => C,
                "N" | "n" => N,
                "O" | "o" => O,
                "P" | "p" => P,
                "S" | "s" => S,
                "F" => F,
                "I" => I,
                "Cl" => CL,
                "Br" => BR,
                _ => return None,
            };
            i += len;
        }
        let here = mol.add_atom(atom);
        explicit_h.push(bracket);
        marks.push(mark);
        order.push(Vec::new());
        if let Some(p) = prev {
            let both_arom = mol.atoms[here].arom && mol.atoms[p].arom;
            mol.add_bond(p, here, pending.unwrap_or(if both_arom { AROM } else { 1 }));
            order[p].push(here);
            order[here].push(p);
            if dir != 0 {
                dirs.insert((p, here), dir);
                dirs.insert((here, p), -dir);
            }
        }
        if mol.atoms[here].h > 0 || (mark != 0 && bracket) {
            order[here].push(IMPLICIT);
        }
        pending = None;
        dir = 0;
        prev = Some(here);
    }
    if !rings.is_empty() || !stack.is_empty() || mol.atoms.is_empty() || pending.is_some() {
        return None;
    }
    for x in 0..mol.atoms.len() {
        if mol.atoms[x].z == 0 {
            continue;
        }
        let mut valence = 0u8;
        let mut has_pi = false;
        for (_, o) in mol.neighbors(x) {
            valence = valence.saturating_add(if o == AROM { 1 } else { o });
            has_pi |= o == 2;
        }
        let a = &mut mol.atoms[x];
        if explicit_h[x] {
            // An under-valent neutral atom in brackets is a radical (e.g. `[O]` in TEMPO).
            a.radical = matches!(a.z, C | N | O)
                && a.charge == 0
                && !a.arom
                && default_h(a.z, valence.saturating_add(a.h)).is_some_and(|missing| missing > 0);
            continue;
        }
        a.h = if a.arom {
            match a.z {
                C if has_pi => 4u8.checked_sub(valence)?,
                C | B => 3u8.checked_sub(valence)?,
                _ => 0,
            }
        } else {
            default_h(a.z, valence)?
        };
    }
    for x in 0..mol.atoms.len() {
        if marks[x] == 0 {
            continue;
        }
        let mut list = order[x].clone();
        if list.len() == 5 {
            // Four real neighbors: the implicit placeholder does not apply.
            list.retain(|&n| n != IMPLICIT);
        }
        let Ok(mut quad) = <[usize; 4]>::try_from(list) else {
            continue;
        };
        if marks[x] < 0 {
            quad.swap(2, 3);
        }
        mol.atoms[x].chiral = Some(quad);
    }
    for b in 0..mol.bonds.len() {
        let (a, c, ord) = (mol.bonds[b].a, mol.bonds[b].b, mol.bonds[b].order);
        if ord != 2 {
            continue;
        }
        let side = |x: usize, skip: usize| {
            mol.neighbors(x)
                .filter(|&(n, _)| n != skip)
                .find_map(|(n, _)| dirs.get(&(x, n)).map(|&d| (n, d)))
        };
        if let (Some((na, da)), Some((nc, dc))) = (side(a, c), side(c, a)) {
            mol.bonds[b].ez = Some((na, nc, da == dc));
        }
    }
    Some(mol)
}

fn parse_bracket_atom(inner: &str) -> Option<(Atom, i8)> {
    let digits = inner.bytes().take_while(u8::is_ascii_digit).count();
    let isotope = if digits > 0 {
        inner[..digits].parse().ok()?
    } else {
        0
    };
    let rest = &inner[digits..];
    let mut atom = Atom::new(0, 0);
    atom.isotope = isotope;
    let first = rest.chars().next()?;
    let mut len = 1;
    if first == '*' {
        atom.z = 0;
    } else if first.is_ascii_uppercase() {
        let two = rest.get(..2).and_then(atomic_number);
        if let Some(z) = two {
            atom.z = z;
            len = 2;
        } else {
            atom.z = atomic_number(rest.get(..1)?)?;
        }
    } else {
        atom.arom = true;
        if rest.starts_with("se") {
            atom.z = SE;
            len = 2;
        } else if rest.starts_with("as") {
            atom.z = 33;
            len = 2;
        } else if rest.starts_with("te") {
            atom.z = 52;
            len = 2;
        } else {
            atom.z = atomic_number(&first.to_ascii_uppercase().to_string())?;
        }
    }
    let mut tail = &rest[len..];
    let mut mark = 0;
    if let Some(t) = tail.strip_prefix("@@") {
        mark = -1;
        tail = t;
    } else if let Some(t) = tail.strip_prefix('@') {
        mark = 1;
        tail = t;
    }
    if let Some(t) = tail.strip_prefix('H') {
        let n = t.bytes().take_while(u8::is_ascii_digit).count();
        atom.h = if n > 0 { t[..n].parse().ok()? } else { 1 };
        tail = &t[n..];
    }
    // Strip optional Daylight/RDKit atom-map suffix (`:N`, non-empty ASCII digits) at end.
    if let Some((before_colon, map_digits)) = tail.split_once(':') {
        if map_digits.is_empty() || !map_digits.bytes().all(|b| b.is_ascii_digit()) {
            return None;
        }
        tail = before_colon;
    }
    if let Some(sign) = tail.chars().next().filter(|c| matches!(c, '+' | '-')) {
        let run = tail.chars().take_while(|&c| c == sign).count();
        let number = &tail[run..];
        let magnitude: i8 = if run == 1 && !number.is_empty() {
            if !number.bytes().all(|b| b.is_ascii_digit()) {
                return None;
            }
            number.parse().ok()?
        } else if number.is_empty() {
            i8::try_from(run).ok()?
        } else {
            return None;
        };
        atom.charge = if sign == '+' { magnitude } else { -magnitude };
    } else if !tail.is_empty() {
        return None;
    }
    Some((atom, mark))
}

/// Aromatic atoms and bonds for output: planar 5-7 membered rings with 4n+2 pi electrons.
fn aromatic_rings(mol: &Mol) -> (Vec<bool>, Vec<bool>) {
    let in_ring = mol.ring_bonds();
    let mut rings: Vec<Vec<usize>> = mol
        .small_rings(7)
        .into_iter()
        .filter(|ring| {
            let inside = |x: usize| ring.contains(&x);
            let mut electrons = 0;
            for &x in ring {
                let a = &mol.atoms[x];
                let double = mol.neighbors(x).find(|&(_, o)| o == 2);
                let multiple = mol.neighbors(x).any(|(_, o)| o > 2);
                let ring_double = double.is_some_and(|(y, _)| {
                    inside(y) || mol.bond_between(x, y).is_some_and(|b| in_ring[b])
                });
                electrons += match (a.z, a.charge, ring_double) {
                    _ if multiple || a.radical => return false,
                    (C, 0, true) | (N, 0 | 1, true) => 1,
                    (N | O | S | SE, 0, false) if double.is_none() => 2,
                    (C, -1, false) if double.is_none() => 2,
                    _ => return false,
                };
            }
            (5..=7).contains(&ring.len()) && electrons % 4 == 2
        })
        .collect();
    // Drop rings whose double bonds would leave the aromatic set.
    loop {
        let members: BTreeSet<usize> = rings.iter().flatten().copied().collect();
        let before = rings.len();
        rings.retain(|ring| {
            ring.iter().all(|&x| {
                mol.neighbors(x)
                    .all(|(y, o)| o != 2 || members.contains(&y))
            })
        });
        if rings.len() == before {
            break;
        }
    }
    let mut atoms = vec![false; mol.atoms.len()];
    let mut bonds = vec![false; mol.bonds.len()];
    for ring in &rings {
        for k in 0..ring.len() {
            atoms[ring[k]] = true;
            if let Some(b) = mol.bond_between(ring[k], ring[(k + 1) % ring.len()]) {
                bonds[b] = true;
            }
        }
    }
    // A double bond between two aromatic atoms must itself be aromatic.
    let consistent = mol
        .bonds
        .iter()
        .enumerate()
        .all(|(i, b)| b.order != 2 || !(atoms[b.a] || atoms[b.b]) || bonds[i]);
    if consistent {
        (atoms, bonds)
    } else {
        (vec![false; mol.atoms.len()], vec![false; mol.bonds.len()])
    }
}

/// Writes a localized graph as SMILES (aromatic lowercase form, with stereochemistry).
fn write_smiles(mol: &Mol) -> String {
    struct Writer<'a> {
        mol: &'a Mol,
        arom: Vec<bool>,
        arom_bond: Vec<bool>,
        children: Vec<Vec<usize>>,
        /// Ring-closure bonds per atom, in digit order.
        closures: Vec<Vec<usize>>,
        digit: HashMap<usize, u32>,
        free: BTreeSet<u32>,
        up: HashMap<(usize, usize), i8>,
        out: String,
    }

    impl Writer<'_> {
        fn bond_symbol(&self, b: usize, from: usize) -> &'static str {
            let bond = &self.mol.bonds[b];
            let to = bond.other(from);
            match bond.order {
                _ if self.arom_bond[b] => "",
                2 => "=",
                3 => "#",
                4 => "$",
                _ => match self.up.get(&(from, to)) {
                    Some(1) => "/",
                    Some(_) => "\\",
                    None if self.arom[from] && self.arom[to] => "-",
                    None => "",
                },
            }
        }

        fn atom(&mut self, x: usize, parent: Option<usize>) {
            let a = &self.mol.atoms[x];
            let mut valence = 0u8;
            let mut plain = a.charge == 0 && a.isotope == 0 && !a.radical;
            for (_, o) in self.mol.neighbors(x) {
                valence = valence.saturating_add(o);
            }
            plain &= default_h(a.z, valence) == Some(a.h) && a.z != SI && a.z != SE;
            if self.arom[x] && a.z != C && a.h > 0 {
                plain = false;
            }
            let mut order: Vec<usize> = parent.into_iter().collect();
            if let Some(quad) = a.chiral {
                if quad.contains(&IMPLICIT) {
                    order.push(IMPLICIT);
                }
                order.extend(self.closures[x].iter().map(|&b| self.mol.bonds[b].other(x)));
                order.extend(&self.children[x]);
            }
            let tag = match (a.chiral, <[usize; 4]>::try_from(order)) {
                (Some(quad), Ok(order)) => match same_parity(&quad, &order) {
                    Some(true) => "@",
                    Some(false) => "@@",
                    None => "",
                },
                _ => "",
            };
            let symbol = ELEMENTS[usize::from(a.z)];
            let symbol = if self.arom[x] {
                symbol.to_ascii_lowercase()
            } else {
                symbol.to_owned()
            };
            if plain && tag.is_empty() {
                self.out.push_str(&symbol);
                return;
            }
            self.out.push('[');
            if a.isotope > 0 {
                let _ = write!(self.out, "{}", a.isotope);
            }
            self.out.push_str(&symbol);
            self.out.push_str(tag);
            match a.h {
                0 => {}
                1 => self.out.push('H'),
                n => {
                    let _ = write!(self.out, "H{n}");
                }
            }
            match a.charge {
                0 => {}
                1 => self.out.push('+'),
                -1 => self.out.push('-'),
                n => {
                    let _ = write!(self.out, "{n:+}");
                }
            }
            self.out.push(']');
        }

        fn walk(&mut self, x: usize, parent: Option<usize>) {
            self.atom(x, parent);
            for b in self.closures[x].clone() {
                let (digit, opening) = match self.digit.remove(&b) {
                    Some(d) => (d, false),
                    None => {
                        let d = self.free.pop_first().unwrap_or(99);
                        self.digit.insert(b, d);
                        (d, true)
                    }
                };
                if opening {
                    let symbol = self.bond_symbol(b, x);
                    self.out.push_str(symbol);
                } else {
                    self.free.insert(digit);
                }
                if digit > 9 {
                    let _ = write!(self.out, "%{digit}");
                } else {
                    let _ = write!(self.out, "{digit}");
                }
            }
            let children = self.children[x].clone();
            for (k, &y) in children.iter().enumerate() {
                let branch = k + 1 < children.len();
                if branch {
                    self.out.push('(');
                }
                if let Some(b) = self.mol.bond_between(x, y) {
                    let symbol = self.bond_symbol(b, x);
                    self.out.push_str(symbol);
                }
                self.walk(y, Some(x));
                if branch {
                    self.out.push(')');
                }
            }
        }
    }

    let n = mol.atoms.len();
    let (arom, arom_bond) = aromatic_rings(mol);
    let mut children = vec![Vec::new(); n];
    let mut closures = vec![Vec::new(); n];
    let mut rank = vec![usize::MAX; n];
    let mut roots = Vec::new();
    let mut time = 0;
    let mut starts: Vec<usize> = (0..n).collect();
    starts.sort_by_key(|&x| (mol.degree(x) > 1, x));
    let mut bond_seen = vec![false; mol.bonds.len()];
    // Subtree sizes decide which branch is written last (longest chain unparenthesized).
    for &root in &starts {
        if rank[root] != usize::MAX {
            continue;
        }
        roots.push(root);
        rank[root] = time;
        time += 1;
        let mut stack = vec![(root, 0usize)];
        while let Some(top) = stack.last_mut() {
            let (x, slot) = *top;
            let Some(&b) = mol.adj[x].get(slot) else {
                stack.pop();
                continue;
            };
            top.1 += 1;
            if bond_seen[b] {
                continue;
            }
            bond_seen[b] = true;
            let y = mol.bonds[b].other(x);
            if rank[y] == usize::MAX {
                rank[y] = time;
                time += 1;
                children[x].push(y);
                stack.push((y, 0));
            } else {
                closures[x].push(b);
                closures[y].push(b);
            }
        }
    }
    let mut by_rank: Vec<usize> = (0..n).collect();
    by_rank.sort_by_key(|&x| std::cmp::Reverse(rank[x]));
    let mut size = vec![1usize; n];
    for &x in &by_rank {
        children[x].sort_by_key(|&y| (size[y], y));
        size[x] += children[x].iter().map(|&y| size[y]).sum::<usize>();
    }
    let mut writer = Writer {
        mol,
        arom,
        arom_bond,
        children,
        closures,
        digit: HashMap::new(),
        free: (1..99).collect(),
        up: double_bond_marks(mol),
        out: String::new(),
    };
    for (k, &root) in roots.iter().enumerate() {
        if k > 0 {
            writer.out.push('.');
        }
        writer.walk(root, None);
    }
    writer.out
}

/// Assigns consistent up/down marks around stereo double bonds: `(center, neighbor) -> +1/-1`.
fn double_bond_marks(mol: &Mol) -> HashMap<(usize, usize), i8> {
    let mut up: HashMap<(usize, usize), i8> = HashMap::new();
    let mut todo: Vec<usize> = (0..mol.bonds.len())
        .filter(|&b| mol.bonds[b].ez.is_some())
        .collect();
    while !todo.is_empty() {
        let marked = |x: usize, up: &HashMap<(usize, usize), i8>| {
            mol.neighbors(x)
                .find_map(|(n, _)| up.get(&(x, n)).map(|&d| (n, d)))
        };
        // Continue along a conjugated system before starting a new one.
        let pos = todo
            .iter()
            .position(|&b| {
                marked(mol.bonds[b].a, &up).is_some() || marked(mol.bonds[b].b, &up).is_some()
            })
            .unwrap_or(0);
        let b = todo.swap_remove(pos);
        let bond = &mol.bonds[b];
        let Some((na, nb, cis)) = bond.ez else {
            continue;
        };
        let relative = |x: usize, reference: usize, up: &HashMap<(usize, usize), i8>| {
            marked(x, up).map(|(n, d)| if n == reference { d } else { -d })
        };
        let (da, db) = match (relative(bond.a, na, &up), relative(bond.b, nb, &up)) {
            (Some(d), _) => (d, if cis { d } else { -d }),
            (None, Some(d)) => (if cis { d } else { -d }, d),
            (None, None) => (-1, if cis { -1 } else { 1 }),
        };
        for (x, n, d) in [(bond.a, na, da), (bond.b, nb, db)] {
            if marked(x, &up).is_none() {
                up.insert((x, n), d);
                up.insert((n, x), -d);
            }
        }
    }
    up
}

// =================================================================================================
// Normalization and SceneGraph conversion
// =================================================================================================

/// Brings equivalent drawings to one form: charge-separated nitro groups, no pyramidal nitrogen
/// stereo, and no stereo marks on atoms that are not stereogenic.
fn normalized(mut mol: Mol) -> Mol {
    for x in 0..mol.atoms.len() {
        if mol.atoms[x].z != N || mol.atoms[x].charge != 0 {
            continue;
        }
        let oxo: Vec<usize> = mol.adj[x]
            .iter()
            .copied()
            .filter(|&b| {
                let y = mol.bonds[b].other(x);
                mol.bonds[b].order == 2 && mol.atoms[y].z == O && mol.degree(y) == 1
            })
            .collect();
        let valence: u8 = mol.neighbors(x).map(|(_, o)| o).sum();
        if valence == 5 && !oxo.is_empty() {
            let y = mol.bonds[oxo[0]].other(x);
            mol.bonds[oxo[0]].order = 1;
            mol.atoms[x].charge = 1;
            mol.atoms[y].charge = -1;
        }
    }
    if mol.stereo_element_count() == 0 {
        return mol;
    }
    let colors = mol.color_atoms(&mol.resonance_codes());
    // Two ligands are interchangeable when they look alike and neither leads to other stereo.
    let twin = |mol: &Mol, x: usize, skip: Option<usize>| {
        let mut around: Vec<(u64, usize)> = mol
            .neighbors(x)
            .filter(|&(y, _)| Some(y) != skip)
            .map(|(y, _)| (colors[y], y))
            .collect();
        around.sort_unstable();
        around
            .windows(2)
            .any(|w| w[0].0 == w[1].0 && !w.iter().any(|&(_, y)| stereo_beyond(mol, x, y)))
    };
    for x in 0..mol.atoms.len() {
        if mol.atoms[x].chiral.is_some()
            && ((mol.atoms[x].z == N && mol.atoms[x].charge == 0)
                || mol.atoms[x].h > 1
                || twin(&mol, x, None))
        {
            mol.atoms[x].chiral = None;
        }
    }
    for i in 0..mol.bonds.len() {
        let (a, b) = (mol.bonds[i].a, mol.bonds[i].b);
        if mol.bonds[i].ez.is_some() && (twin(&mol, a, Some(b)) || twin(&mol, b, Some(a))) {
            mol.bonds[i].ez = None;
        }
    }
    mol
}

/// Whether any stereo element other than `x` is reachable from its neighbor `start`.
fn stereo_beyond(mol: &Mol, x: usize, start: usize) -> bool {
    let mut seen = vec![false; mol.atoms.len()];
    seen[x] = true;
    seen[start] = true;
    let mut stack = vec![start];
    while let Some(y) = stack.pop() {
        if mol.atoms[y].chiral.is_some() {
            return true;
        }
        for &b in &mol.adj[y] {
            let z = mol.bonds[b].other(y);
            if z != x && mol.bonds[b].ez.is_some() {
                return true;
            }
            if !seen[z] {
                seen[z] = true;
                stack.push(z);
            }
        }
    }
    false
}

/// SMILES of a collapsed group label, attached through its first atom.
fn group_label_smiles(label: &str) -> Option<&'static str> {
    Some(match label {
        "Me" | "CH3" | "H3C" => "C",
        "Et" | "C2H5" => "CC",
        "Pr" | "nPr" | "n-Pr" => "CCC",
        "iPr" | "i-Pr" => "C(C)C",
        "Bu" | "nBu" | "n-Bu" => "CCCC",
        "iBu" | "i-Bu" => "CC(C)C",
        "tBu" | "t-Bu" => "C(C)(C)C",
        "Cy" => "C1CCCCC1",
        "Ph" | "C6H5" => "c1ccccc1",
        "Bn" => "Cc1ccccc1",
        "Vinyl" | "vinyl" => "C=C",
        "Allyl" | "allyl" => "CC=C",
        "OMe" | "MeO" | "OCH3" | "H3CO" => "OC",
        "OEt" | "EtO" => "OCC",
        "OBn" | "BnO" => "OCc1ccccc1",
        "OPh" | "PhO" => "Oc1ccccc1",
        "OAc" | "AcO" => "OC(C)=O",
        "OtBu" | "tBuO" => "OC(C)(C)C",
        "SMe" | "MeS" => "SC",
        "NMe2" | "Me2N" => "N(C)C",
        "NEt2" | "Et2N" => "N(CC)CC",
        "NHMe" | "MeHN" => "NC",
        "NHAc" | "AcHN" => "NC(C)=O",
        "NHBoc" | "BocHN" => "NC(=O)OC(C)(C)C",
        "Ac" => "C(C)=O",
        "Bz" => "C(=O)c1ccccc1",
        "Boc" => "C(=O)OC(C)(C)C",
        "Cbz" => "C(=O)OCc1ccccc1",
        "CHO" | "OHC" => "C=O",
        "CO2H" | "COOH" | "HO2C" | "HOOC" => "C(=O)O",
        "CO2Me" | "COOMe" | "MeO2C" => "C(=O)OC",
        "CO2Et" | "COOEt" | "EtO2C" => "C(=O)OCC",
        "CO2tBu" | "tBuO2C" => "C(=O)OC(C)(C)C",
        "CONH2" | "H2NOC" => "C(N)=O",
        "CN" | "NC" => "C#N",
        "CF3" | "F3C" => "C(F)(F)F",
        "OCF3" | "F3CO" => "OC(F)(F)F",
        "NO2" | "O2N" => "[N+](=O)[O-]",
        "N3" => "N=[N+]=[N-]",
        "NCO" => "N=C=O",
        "NCS" => "N=C=S",
        "SO3H" | "HO3S" => "S(=O)(=O)O",
        "SO2Me" | "MeO2S" | "Ms" => "S(C)(=O)=O",
        "SO2NH2" => "S(N)(=O)=O",
        "SO2Cl" => "S(=O)(=O)Cl",
        "Ts" | "Tos" => "S(=O)(=O)c1ccc(C)cc1",
        "Tf" => "S(=O)(=O)C(F)(F)F",
        "OTs" | "TsO" => "OS(=O)(=O)c1ccc(C)cc1",
        "OMs" | "MsO" => "OS(C)(=O)=O",
        "OTf" | "TfO" => "OS(=O)(=O)C(F)(F)F",
        "TMS" => "[Si](C)(C)C",
        "TES" => "[Si](CC)(CC)CC",
        "TBS" | "TBDMS" => "[Si](C)(C)C(C)(C)C",
        "TIPS" => "[Si](C(C)C)(C(C)C)C(C)C",
        "OTMS" => "O[Si](C)(C)C",
        "OTBS" | "TBSO" => "O[Si](C)(C)C(C)(C)C",
        "PPh2" | "Ph2P" => "P(c1ccccc1)c1ccccc1",
        "B(OH)2" | "(HO)2B" => "B(O)O",
        "Bpin" | "BPin" => "B1OC(C)(C)C(C)(C)O1",
        _ => return None,
    })
}

/// Labels such as `OH`, `H2N` or `CH3` that only repeat the element and its hydrogens.
fn is_plain_atom_label(label: &str, element: &str) -> bool {
    let letters: String = label
        .chars()
        .filter(|c| !c.is_ascii_digit() && !matches!(c, '₀'..='₉' | '+' | '-' | '⁺' | '⁻' | '−'))
        .collect();
    letters == element
        || letters.strip_suffix('H') == Some(element)
        || letters.strip_prefix('H') == Some(element)
}

/// Atoms and bonds of a scene while hydrogens and stereochemistry are still being worked out.
#[derive(Default)]
struct SceneReader {
    mol: Mol,
    /// Drawn hydrogen count, when one was given.
    given_h: Vec<Option<u8>>,
    unpaired: Vec<u8>,
    /// Drawing position; absent inside expanded group labels.
    pos: Vec<Option<(f64, f64)>>,
    /// `(narrow end, wide end, +1 solid / -1 hashed)`.
    wedges: Vec<(usize, usize, i8)>,
    wavy: BTreeSet<usize>,
}

impl SceneReader {
    fn push(
        &mut self,
        atom: Atom,
        given_h: Option<u8>,
        unpaired: u8,
        pos: Option<(f64, f64)>,
    ) -> usize {
        self.given_h.push(given_h);
        self.unpaired.push(unpaired);
        self.pos.push(pos);
        self.mol.add_atom(atom)
    }

    fn scene_atom(&mut self, atom: &SceneAtom, pos: Option<(f64, f64)>) -> Option<usize> {
        let symbol = atom.element.trim();
        let (z, isotope) = match symbol {
            "D" => (H, 2),
            "T" => (H, 3),
            _ => (
                atomic_number(symbol).filter(|&z| z > 0)?,
                atom.isotope.unwrap_or(0),
            ),
        };
        let mut a = Atom::new(z, 0);
        a.isotope = isotope;
        a.charge = atom.formal_charge;
        let h = atom.implicit_h.saturating_add(atom.explicit_h);
        Some(self.push(a, (h > 0).then_some(h), atom.radical_electrons, pos))
    }

    fn group(&mut self, smiles: &str, pos: (f64, f64)) -> Option<usize> {
        let part = parse_smiles(smiles)?;
        let first = self.mol.atoms.len();
        for (k, a) in part.atoms.iter().enumerate() {
            let mut a = a.clone();
            // The outer bond replaces nothing: labels are written with an open valence.
            a.h = 0;
            self.push(a, None, 0, (k == 0).then_some(pos));
        }
        for b in &part.bonds {
            self.mol.add_bond(b.a + first, b.b + first, b.order);
        }
        Some(first)
    }

    fn bond(&mut self, bond: &SceneBond, a: usize, b: usize) -> Option<()> {
        if a == b || self.mol.bond_between(a, b).is_some() {
            return None;
        }
        let order = match bond.order {
            BondOrder::Single => 1,
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
            BondOrder::Quadruple => 4,
            BondOrder::Aromatic => AROM,
        };
        let index = self.mol.add_bond(a, b, order);
        match bond.stereo {
            BondStereo::SolidWedge => self.wedges.push((a, b, 1)),
            BondStereo::HashedWedge => self.wedges.push((a, b, -1)),
            BondStereo::Wavy => {
                self.wavy.insert(index);
            }
            _ => {}
        }
        Some(())
    }
}

fn mol_from_scene(scene: &SceneGraph) -> Option<Mol> {
    if scene.atoms.is_empty()
        || scene.atoms.len() > 2 * MAX_MATCH_ATOMS
        || !scene.ring_crossing_bonds.is_empty()
    {
        return None;
    }
    let mut reader = SceneReader::default();
    let mut index: HashMap<AtomId, usize> = HashMap::new();
    for atom in &scene.atoms {
        let pos = (atom.position.x, atom.position.y);
        let group = scene
            .superatoms
            .iter()
            .find(|s| s.attachment_atom == atom.id);
        let label = group
            .map(|g| g.display_formula.trim())
            .or(atom.label_override.as_deref().map(str::trim))
            .filter(|l| !l.is_empty());
        let at = match (label, group) {
            (Some(l), None) if is_plain_atom_label(l, atom.element.trim()) => {
                reader.scene_atom(atom, Some(pos))?
            }
            (Some(l), _) if group_label_smiles(l).is_some() => {
                reader.group(group_label_smiles(l)?, pos)?
            }
            (_, Some(g)) => {
                let mut inner: HashMap<AtomId, usize> = HashMap::new();
                for a in &g.internal_subgraph.atoms {
                    let at_anchor = a.id == g.internal_subgraph.internal_attachment_atom;
                    let i = reader.scene_atom(a, at_anchor.then_some(pos))?;
                    inner.insert(a.id, i);
                }
                for b in &g.internal_subgraph.bonds {
                    reader.bond(b, *inner.get(&b.begin)?, *inner.get(&b.end)?)?;
                }
                *inner.get(&g.internal_subgraph.internal_attachment_atom)?
            }
            (Some(_), None) => return None,
            (None, None) => reader.scene_atom(atom, Some(pos))?,
        };
        if index.insert(atom.id, at).is_some() {
            return None;
        }
    }
    for bond in &scene.bonds {
        reader.bond(bond, *index.get(&bond.begin)?, *index.get(&bond.end)?)?;
    }
    finish_scene(reader)
}

/// Hydrogens an atom of this charge needs to complete its valence.
fn missing_h(z: u8, charge: i8, valence: u8) -> Option<u8> {
    let target: &[u8] = match (z, charge) {
        (C | SI | 32 | 50, 0) => &[4],
        (C, 1 | -1) => &[3],
        (N | 33, 0) => &[3],
        (N | P, 1) | (B, -1) => &[4],
        (N, -1) | (O | S | SE, 0) if z != S && z != SE => &[2],
        (O | S | SE, 1) | (B, 0) => &[3],
        (O | S | SE, -1) => &[1],
        (O, -2) if valence == 0 => &[0],
        (S | SE, 0) => &[2, 4, 6],
        (P, 0) => &[3, 5],
        (P, -1) if valence == 6 => &[6],
        (CL | BR | I, 0) if valence > 1 => return matches!(valence, 3 | 5 | 7).then_some(0),
        (H | F | CL | BR | I, 0) => &[1],
        (F | CL | BR | I, _) if valence == 0 => &[0],
        _ => return None,
    };
    target.iter().find(|&&v| v >= valence).map(|v| v - valence)
}

fn finish_scene(mut reader: SceneReader) -> Option<Mol> {
    let n = reader.mol.atoms.len();
    let mol = &mut reader.mol;
    for x in 0..n {
        let delocalized = mol.neighbors(x).any(|(_, o)| o == AROM);
        mol.atoms[x].arom = delocalized;
        mol.atoms[x].radical = reader.unpaired[x] > 0;
    }
    // Hydrogen counts.
    let mut bare_nitrogens = Vec::new();
    for x in 0..n {
        let mut valence = 0u8;
        let mut double = false;
        for (_, o) in mol.neighbors(x) {
            valence = valence.saturating_add(if o == AROM { 1 } else { o });
            double |= o == 2;
        }
        let a = &mol.atoms[x];
        let used = valence
            .saturating_add(reader.unpaired[x])
            .saturating_add(u8::from(a.arom && a.z == C && !double));
        let given = reader.given_h[x];
        let organic = matches!(a.z, B | C | N | O | F | P | S | CL | BR | I | SI | SE);
        let fits = |h: u8| {
            !organic || a.radical || missing_h(a.z, a.charge, used.saturating_add(h)) == Some(0)
        };
        let h = match given {
            Some(h) if fits(h) || a.arom => h,
            _ if a.arom && a.z != C => {
                if a.z == N && a.charge == 0 && mol.degree(x) == 2 {
                    bare_nitrogens.push(x);
                }
                0
            }
            _ if organic => missing_h(a.z, a.charge, used)?,
            _ => 0,
        };
        mol.atoms[x].h = h;
    }
    let localized = {
        let mut m = mol.clone();
        if m.kekulize() {
            m
        } else {
            // A pyrrole-type nitrogen was drawn without its hydrogen.
            let mut options = bare_nitrogens.iter().filter_map(|&x| {
                let mut m = mol.clone();
                m.atoms[x].h = 1;
                m.kekulize().then_some(m)
            });
            let first = options.next()?;
            if !options.all(|m| isomorphic(&first, &m, StereoMode::Ignore)) {
                return None;
            }
            first
        }
    };
    let mut mol = localized;
    let unclear = read_wedges(&mut mol, &reader);
    read_double_bond_geometry(&mut mol, &reader);
    let (mol, map) = fold_hydrogens(&mol);
    let unclear: Vec<usize> = unclear.iter().filter_map(|x| map.get(x).copied()).collect();
    // An undecipherable wedge only matters on a real stereocenter.
    if unclear.iter().any(|&x| cip_order(&mol, x).is_some()) {
        return None;
    }
    Some(normalized(mol))
}

/// Sets tetrahedral configurations from wedges; returns centers whose wedges are contradictory.
fn read_wedges(mol: &mut Mol, reader: &SceneReader) -> Vec<usize> {
    let mut unclear = Vec::new();
    let centers: BTreeSet<usize> = reader.wedges.iter().map(|w| w.0).collect();
    for x in centers {
        let Some((cx, cy)) = reader.pos[x] else {
            continue;
        };
        let implicit = usize::from(mol.degree(x) == 3);
        if mol.degree(x) + implicit != 4
            || mol.adj[x].iter().any(|b| reader.wavy.contains(b))
            || mol
                .neighbors(x)
                .any(|(_, o)| o != 1 && matches!(mol.atoms[x].z, C | N | SI))
        {
            continue;
        }
        // (angle, neighbor, mark), counter-clockwise as seen by the reader (y points up).
        let mut around = Vec::new();
        for (y, _) in mol.neighbors(x) {
            let Some((px, py)) = reader.pos[y] else {
                continue;
            };
            let mark = reader
                .wedges
                .iter()
                .find(|w| w.0 == x && w.1 == y)
                .map_or(0, |w| w.2);
            around.push(((py - cy).atan2(px - cx), y, mark));
        }
        if around.len() + implicit != 4 || around.iter().any(|a| !a.0.is_finite()) {
            unclear.push(x);
            continue;
        }
        around.sort_by(|a, b| a.0.total_cmp(&b.0));
        let ids: Vec<usize> = around.iter().map(|a| a.1).collect();
        // Three bonds squeezed into one half of the plane leave the open side to the hydrogen, so
        // it lies in the plane instead of behind the wedge (common in bridged rings).
        let open_side = (ids.len() == 3)
            .then(|| {
                (0..3).find(|&k| {
                    let gap = around[(k + 1) % 3].0 - around[k].0;
                    let gap = if k == 2 {
                        gap + std::f64::consts::TAU
                    } else {
                        gap
                    };
                    gap > std::f64::consts::PI + 0.1
                })
            })
            .flatten();
        let mut votes = Vec::new();
        for (k, &(_, _, mark)) in around.iter().enumerate() {
            if mark == 0 {
                continue;
            }
            let mut quad = match (ids.len(), open_side) {
                (3, Some(gap)) if k == (gap + 2) % 3 => {
                    [ids[k], ids[gap], IMPLICIT, ids[(gap + 1) % 3]]
                }
                // The hydrogen or lone pair sits on the far side of the wedge.
                (3, _) => [IMPLICIT, ids[0], ids[2], ids[1]],
                _ => [ids[k], ids[(k + 1) % 4], ids[(k + 2) % 4], ids[(k + 3) % 4]],
            };
            if mark < 0 {
                quad.swap(2, 3);
            }
            votes.push(quad);
        }
        if votes
            .iter()
            .all(|v| same_parity(v, &votes[0]) == Some(true))
        {
            mol.atoms[x].chiral = votes.first().copied();
        } else {
            unclear.push(x);
        }
    }
    unclear
}

fn read_double_bond_geometry(mol: &mut Mol, reader: &SceneReader) {
    let in_ring = mol.ring_bonds();
    let small = mol.small_rings(7);
    for i in 0..mol.bonds.len() {
        let (a, b) = (mol.bonds[i].a, mol.bonds[i].b);
        let in_small_ring = in_ring[i] && small.iter().any(|r| r.contains(&a) && r.contains(&b));
        if mol.bonds[i].order != 2 || in_small_ring || reader.wavy.contains(&i) {
            continue;
        }
        let (Some(pa), Some(pb)) = (reader.pos[a], reader.pos[b]) else {
            continue;
        };
        // Heaviest-first neighbor whose side of the double bond is clearly drawn.
        let side = |x: usize, other: usize, origin: (f64, f64)| {
            let count = mol.degree(x) + usize::from(mol.atoms[x].h);
            if !matches!(mol.atoms[x].z, C | N)
                || !(2..=3).contains(&count)
                || mol.atoms[x].h > 1
                || mol.adj[x].iter().any(|e| reader.wavy.contains(e))
                || mol.neighbors(x).any(|(y, o)| y != other && o != 1)
            {
                return None;
            }
            mol.neighbors(x)
                .filter(|&(y, _)| y != other)
                .max_by_key(|&(y, _)| (mol.atoms[y].z, y))
                .and_then(|(y, _)| {
                    let (px, py) = reader.pos[y]?;
                    let (ux, uy) = (pb.0 - pa.0, pb.1 - pa.1);
                    let (vx, vy) = (px - origin.0, py - origin.1);
                    let sine = (ux * vy - uy * vx) / (ux.hypot(uy) * vx.hypot(vy));
                    (sine.is_finite() && sine.abs() > 0.1).then_some((y, sine > 0.0))
                })
        };
        if let (Some((na, up_a)), Some((nb, up_b))) = (side(a, b, pa), side(b, a, pb)) {
            mol.bonds[i].ez = Some((na, nb, up_a == up_b));
        }
    }
}

/// Turns drawn protium atoms into hydrogen counts.
fn fold_hydrogens(mol: &Mol) -> (Mol, HashMap<usize, usize>) {
    let plain = |x: usize| {
        let a = &mol.atoms[x];
        a.z == H
            && a.isotope == 0
            && a.charge == 0
            && mol.degree(x) == 1
            && mol.neighbors(x).all(|(y, o)| o == 1 && mol.atoms[y].z != H)
    };
    let keep: Vec<usize> = (0..mol.atoms.len()).filter(|&x| !plain(x)).collect();
    let (mut out, map) = mol.subgraph(&keep);
    for &x in &keep {
        let folded: Vec<usize> = mol
            .neighbors(x)
            .map(|(y, _)| y)
            .filter(|&y| plain(y))
            .collect();
        let new = map[&x];
        out.atoms[new].h = out.atoms[new]
            .h
            .saturating_add(u8::try_from(folded.len()).unwrap_or(u8::MAX));
        if folded.len() <= 1 {
            out.atoms[new].chiral = mol.atoms[x]
                .chiral
                .map(|q| q.map(|i| map.get(&i).copied().unwrap_or(IMPLICIT)));
        }
    }
    for b in &mol.bonds {
        let (Some(&x), Some(&y)) = (map.get(&b.a), map.get(&b.b)) else {
            continue;
        };
        if let (Some((na, nb, same)), Some(e)) = (b.ez, out.bond_between(x, y)) {
            // A folded reference hydrogen is replaced by the other neighbor on that end.
            let resolve = |old: usize, center: usize, partner: usize| match map.get(&old) {
                Some(&i) => Some((i, false)),
                None => mol
                    .neighbors(center)
                    .find(|&(n, _)| n != partner && n != old)
                    .and_then(|(n, _)| map.get(&n).map(|&i| (i, true))),
            };
            if let (Some((ra, fa)), Some((rb, fb))) = (resolve(na, b.a, b.b), resolve(nb, b.b, b.a))
            {
                let same = same ^ fa ^ fb;
                out.bonds[e].ez = Some(if out.bonds[e].a == x {
                    (ra, rb, same)
                } else {
                    (rb, ra, same)
                });
            }
        }
    }
    (out, map)
}

// =================================================================================================
// CIP priorities
// =================================================================================================

/// CIP Rule 2 atomic mass in micro-Daltons (µDa), per IUPAC 2013 P-92.1.4.2.
///
/// Unspecified atoms (`isotope == 0`) use CIAAW standard atomic weights (for monoisotopic
/// elements such as `F`, `P`, `I`, `Na`, this equals the single natural nuclide mass);
/// explicit isotopes (`isotope > 0`) use accurate AME2020 nuclide masses so light-isotope
/// labels (`[11C]`, `[18F]`, `[10B]`, `[1H]`, `[35Cl]`, `[79Br]`) rank strictly below
/// natural-abundance analogues while heavier isotopes (`[13C]`, `[2H]`, `[15N]`, `[18O]`,
/// `[37Cl]`, `[81Br]`) rank strictly above them.
fn cip_mass_uda(z: u8, isotope: u16) -> u32 {
    if isotope == 0 {
        return match z {
            0 => 0,
            1 => 1_008_000,
            2 => 4_002_602,
            3 => 6_940_000,
            4 => 9_012_183,
            5 => 10_810_000,
            6 => 12_011_000,
            7 => 14_007_000,
            8 => 15_999_000,
            9 => 18_998_403,
            10 => 20_179_700,
            11 => 22_989_769,
            12 => 24_305_000,
            13 => 26_981_538,
            14 => 28_085_000,
            15 => 30_973_762,
            16 => 32_060_000,
            17 => 35_450_000,
            18 => 39_948_000,
            19 => 39_098_300,
            20 => 40_078_000,
            26 => 55_845_000,
            29 => 63_546_000,
            30 => 65_380_000,
            32 => 72_630_000,
            33 => 74_921_595,
            34 => 78_971_000,
            35 => 79_904_000,
            46 => 106_420_000,
            47 => 107_868_200,
            50 => 118_710_000,
            52 => 127_600_000,
            53 => 126_904_472,
            78 => 195_084_000,
            79 => 196_966_569,
            80 => 200_592_000,
            other => u32::from(other).saturating_mul(2_000_000),
        };
    }
    match (z, isotope) {
        (1, 1) => 1_007_825,
        (1, 2) => 2_014_102,
        (1, 3) => 3_016_049,
        (5, 10) => 10_012_937,
        (5, 11) => 11_009_305,
        (6, 11) => 11_011_433,
        (6, 12) => 12_000_000,
        (6, 13) => 13_003_355,
        (6, 14) => 14_003_242,
        (7, 13) => 13_005_739,
        (7, 14) => 14_003_074,
        (7, 15) => 15_000_109,
        (8, 15) => 15_003_066,
        (8, 16) => 15_994_915,
        (8, 17) => 16_999_132,
        (8, 18) => 17_999_160,
        (9, 18) => 18_000_938,
        (9, 19) => 18_998_403,
        (11, 23) => 22_989_769,
        (14, 28) => 27_976_927,
        (14, 29) => 28_976_495,
        (14, 30) => 29_973_770,
        (15, 31) => 30_973_762,
        (15, 32) => 31_973_907,
        (16, 32) => 31_972_071,
        (16, 33) => 32_971_459,
        (16, 34) => 33_967_867,
        (16, 35) => 34_969_032,
        (17, 35) => 34_968_853,
        (17, 37) => 36_965_903,
        (35, 79) => 78_918_338,
        (35, 81) => 80_916_290,
        (53, 123) => 122_905_589,
        (53, 125) => 124_904_630,
        (53, 127) => 126_904_472,
        (53, 131) => 130_906_125,
        _ => u32::from(isotope).saturating_mul(1_000_000),
    }
}

/// Node of the hierarchical digraph used by the CIP sequence rules.
struct CipNode {
    /// Atomic number scaled by 60 so that delocalized duplicate atoms can carry a mean value.
    weight: u32,
    /// True atomic or nuclide mass in micro-Daltons (µDa) for CIP Rule 2.
    mass_uda: u32,
    children: Vec<usize>,
}

struct CipTree<'a> {
    mol: &'a Mol,
    codes: &'a [u8],
    nodes: Vec<CipNode>,
}

const MAX_CIP_NODES: usize = 6_000;

impl CipTree<'_> {
    fn leaf(&mut self, weight: u32, mass_uda: u32) -> usize {
        self.nodes.push(CipNode {
            weight,
            mass_uda,
            children: Vec::new(),
        });
        self.nodes.len() - 1
    }

    /// Weight of the duplicate of `y` seen from `x` across a multiple bond.
    fn duplicate_weight(&self, x: usize, y: usize, bond: usize) -> u32 {
        if self.codes[bond] != AROM {
            return u32::from(self.mol.atoms[y].z) * 60;
        }
        let ring: Vec<u32> = self.mol.adj[x]
            .iter()
            .filter(|&&b| self.codes[b] == AROM)
            .map(|&b| u32::from(self.mol.atoms[self.mol.bonds[b].other(x)].z) * 60)
            .collect();
        ring.iter().sum::<u32>() / u32::try_from(ring.len().max(1)).unwrap_or(1)
    }

    /// Mass of the duplicate of `y` seen from `x` across a multiple bond (IUPAC P-92.1.4.2).
    fn duplicate_mass_uda(&self, x: usize, y: usize, bond: usize) -> u32 {
        if self.codes[bond] != AROM {
            let ay = &self.mol.atoms[y];
            return cip_mass_uda(ay.z, ay.isotope);
        }
        let ring: Vec<u64> = self.mol.adj[x]
            .iter()
            .filter(|&&b| self.codes[b] == AROM)
            .map(|&b| {
                let ay = &self.mol.atoms[self.mol.bonds[b].other(x)];
                u64::from(cip_mass_uda(ay.z, ay.isotope))
            })
            .collect();
        let avg = ring.iter().sum::<u64>() / u64::try_from(ring.len().max(1)).unwrap_or(1);
        u32::try_from(avg).unwrap_or(u32::MAX)
    }

    /// Expands `x` reached from the last atom on `path`; `None` when the tree gets too large.
    fn grow(&mut self, x: usize, path: &mut Vec<usize>, depth: usize) -> Option<usize> {
        if self.nodes.len() > MAX_CIP_NODES {
            return None;
        }
        let atom = &self.mol.atoms[x];
        let (hydrogens, parent) = (atom.h, path.last().copied());
        let node = self.leaf(
            u32::from(atom.z) * 60,
            cip_mass_uda(atom.z, atom.isotope),
        );
        if depth == 0 {
            return Some(node);
        }
        path.push(x);
        let mut children = Vec::new();
        for b in self.mol.adj[x].clone() {
            let y = self.mol.bonds[b].other(x);
            for _ in 1..self.mol.bonds[b].order {
                let w = self.duplicate_weight(x, y, b);
                let m = self.duplicate_mass_uda(x, y, b);
                children.push(self.leaf(w, m));
            }
            if Some(y) == parent {
                continue;
            }
            if path.contains(&y) {
                let ay = &self.mol.atoms[y];
                let w = u32::from(ay.z) * 60;
                let m = cip_mass_uda(ay.z, ay.isotope);
                children.push(self.leaf(w, m));
            } else {
                children.push(self.grow(y, path, depth - 1)?);
            }
        }
        path.pop();
        let natural_h_mass = cip_mass_uda(H, 0);
        for _ in 0..hydrogens {
            children.push(self.leaf(60, natural_h_mass));
        }
        self.nodes[node].children = children;
        Some(node)
    }

    fn key(&self, n: usize, by_mass: bool) -> u32 {
        if by_mass {
            self.nodes[n].mass_uda
        } else {
            self.nodes[n].weight
        }
    }

    fn sort_children(&self, memo: &mut HashMap<(usize, usize), Ordering>) -> Vec<Vec<usize>> {
        // Children were created after their parents, so descending index order is bottom-up.
        let mut sorted: Vec<Vec<usize>> = vec![Vec::new(); self.nodes.len()];
        for n in (0..self.nodes.len()).rev() {
            let mut c = self.nodes[n].children.clone();
            c.sort_by(|&a, &b| self.compare(b, a, &sorted, memo));
            sorted[n] = c;
        }
        sorted
    }

    fn compare(
        &self,
        a: usize,
        b: usize,
        sorted: &[Vec<usize>],
        memo: &mut HashMap<(usize, usize), Ordering>,
    ) -> Ordering {
        if let Some(&o) = memo.get(&(a, b)) {
            return o;
        }
        let result = [false, true]
            .into_iter()
            .map(|by_mass| self.compare_by(a, b, sorted, by_mass))
            .find(|o| o.is_ne())
            .unwrap_or(Ordering::Equal);
        memo.insert((a, b), result);
        result
    }

    /// Sphere-by-sphere comparison under one sequence rule.
    fn compare_by(&self, a: usize, b: usize, sorted: &[Vec<usize>], by_mass: bool) -> Ordering {
        let first = self.key(a, by_mass).cmp(&self.key(b, by_mass));
        if first.is_ne() {
            return first;
        }
        let (mut la, mut lb) = (vec![a], vec![b]);
        while !la.is_empty() || !lb.is_empty() {
            for k in 0..la.len().max(lb.len()) {
                let set = |level: &[usize]| -> Vec<u32> {
                    level
                        .get(k)
                        .map(|&n| sorted[n].iter().map(|&c| self.key(c, by_mass)).collect())
                        .unwrap_or_default()
                };
                let o = set(&la).cmp(&set(&lb));
                if o.is_ne() {
                    return o;
                }
            }
            la = la.iter().flat_map(|&n| sorted[n].iter().copied()).collect();
            lb = lb.iter().flat_map(|&n| sorted[n].iter().copied()).collect();
        }
        Ordering::Equal
    }
}

/// Neighbors of `x` (without `skip`) from highest to lowest CIP priority, with a trailing
/// [`IMPLICIT`] for a hydrogen or lone pair. `None` when two of them cannot be told apart by
/// constitution and isotopes alone.
fn cip_sorted(mol: &Mol, x: usize, skip: Option<usize>) -> Option<Vec<usize>> {
    if mol.atoms[x].h > 1 {
        return None;
    }
    let codes = mol.resonance_codes();
    let around: Vec<usize> = mol
        .neighbors(x)
        .map(|(y, _)| y)
        .filter(|&y| Some(y) != skip)
        .collect();
    'depth: for depth in [2usize, 4, 7, 12, 24] {
        let mut tree = CipTree {
            mol,
            codes: &codes,
            nodes: Vec::new(),
        };
        let mut roots = Vec::new();
        for &y in &around {
            roots.push((tree.grow(y, &mut vec![x], depth)?, y));
        }
        if mol.atoms[x].h == 1 {
            // Rank implicit natural hydrogen directly alongside explicit ligands so `[1H]`
            // (1.007825 Da) ranks strictly below implicit natural H (1.008000 Da), while
            // explicit natural H ties with implicit H and returns `None`.
            let h_node = tree.leaf(60, cip_mass_uda(H, 0));
            roots.push((h_node, IMPLICIT));
        }
        let mut memo = HashMap::new();
        let sorted = tree.sort_children(&mut memo);
        roots.sort_by(|a, b| tree.compare(b.0, a.0, &sorted, &mut memo));
        for w in roots.windows(2) {
            if tree.compare(w[0].0, w[1].0, &sorted, &mut memo).is_eq() {
                continue 'depth;
            }
        }
        let mut out: Vec<usize> = roots.iter().map(|r| r.1).collect();
        // Lone pair on trigonal-pyramidal stereocenters (e.g. sulfoxides) has atomic number 0.
        if mol.atoms[x].h == 0 && out.len() < 4 {
            out.push(IMPLICIT);
        }
        return Some(out);
    }
    None
}

/// CIP order of the four ligands of a tetrahedral center.
fn cip_order(mol: &Mol, x: usize) -> Option<[usize; 4]> {
    let a = &mol.atoms[x];
    let valid = match a.z {
        C | SI => a.charge == 0 && mol.neighbors(x).all(|(_, o)| o == 1),
        N => a.charge == 1 && mol.neighbors(x).all(|(_, o)| o == 1),
        // Sulfoxides, sulfinates and phosphorus centers with three or four ligands.
        S | SE => mol.degree(x) == 3 && a.h == 0,
        P => mol.degree(x) + usize::from(a.h) == 4,
        _ => false,
    };
    if !valid || mol.degree(x) < 3 {
        return None;
    }
    <[usize; 4]>::try_from(cip_sorted(mol, x, None)?).ok()
}

/// `R`/`S` label of a configured center.
fn cip_label(mol: &Mol, x: usize) -> Option<u8> {
    let quad = mol.atoms[x].chiral?;
    let [a, b, c, low] = cip_order(mol, x)?;
    // Seen from the lowest ligand, a counter-clockwise a > b > c is clockwise from the far side.
    Some(if same_parity(&quad, &[low, a, b, c])? {
        b'R'
    } else {
        b'S'
    })
}

/// CIP-senior substituents at both ends of a stereogenic double bond (outside small rings).
fn senior_ends(mol: &Mol, bond: usize) -> Option<(usize, usize)> {
    let (a, b) = (mol.bonds[bond].a, mol.bonds[bond].b);
    if mol.bonds[bond].order != 2 {
        return None;
    }
    let senior = |x: usize, other: usize| {
        let ok = match mol.atoms[x].z {
            C => mol.degree(x) + usize::from(mol.atoms[x].h) == 3,
            N => mol.degree(x) == 2 && mol.atoms[x].h == 0,
            _ => false,
        };
        if !ok || mol.degree(x) < 2 {
            return None;
        }
        cip_sorted(mol, x, Some(other)).map(|v| v[0])
    };
    Some((senior(a, b)?, senior(b, a)?))
}

/// `E`/`Z` label of a configured double bond.
fn ez_label(mol: &Mol, bond: usize) -> Option<u8> {
    let (na, nb, same) = mol.bonds[bond].ez?;
    let (sa, sb) = senior_ends(mol, bond)?;
    Some(if same ^ (na != sa) ^ (nb != sb) {
        b'Z'
    } else {
        b'E'
    })
}

/// Atom CIP `(R/S)` labels and double-bond `(E/Z)` labels indexed by SMILES order.
pub type SmilesCipLabels = (Vec<(usize, char)>, Vec<(usize, char)>);

/// Computes pure-Rust CIP `(R/S)` atom labels and `(E/Z)` double-bond labels for `smiles`.
///
/// Returns `(atom_cip_labels, bond_ez_labels)` indexed by SMILES atom/bond order, or `None`
/// if `smiles` fails to parse.
#[must_use]
pub fn smiles_cip_labels(smiles: &str) -> Option<SmilesCipLabels> {
    let mol = parse_smiles(smiles.trim())?;
    let atoms = (0..mol.atoms.len())
        .filter_map(|x| cip_label(&mol, x).map(|c| (x, c as char)))
        .collect();
    let bonds = (0..mol.bonds.len())
        .filter_map(|b| ez_label(&mol, b).map(|c| (b, c as char)))
        .collect();
    Some((atoms, bonds))
}

// =================================================================================================
// Systematic name parser
// =================================================================================================

/// Structure under construction.
///
/// Atom hydrogen counts are not tracked until [`Frag::finish`]. In mancude rings the `arom` flag
/// marks atoms that still need a double bond and ring bonds carry [`AROM`].
#[derive(Clone, Debug, Default)]
struct Frag {
    mol: Mol,
    loc: Vec<(String, usize)>,
    /// Atoms that take substituents cited without a locant.
    slots: Vec<usize>,
    /// Open valences `(atom, bond order)` of radicals and ester/salt anions.
    open: Vec<(usize, u8)>,
    /// `(central atom, hydroxy oxygen)` of each acid group.
    acid: Vec<(usize, usize)>,
    /// Ring atoms that carry the indicated hydrogen unless the name says otherwise.
    defaults: Vec<usize>,
    marks: Vec<StereoMark>,
    /// Number of substituents a linking group must receive (`oxy`, `carbonyl`, ...).
    need: usize,
    /// Atom of a linking group that takes the prefix written directly in front of it.
    link: Option<usize>,
}

/// A stereodescriptor waiting for the complete molecule. `among` is empty when it may apply to
/// any atom.
#[derive(Clone, Debug)]
struct StereoMark {
    among: Vec<usize>,
    located: bool,
    kind: u8,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum Kind {
    Molecule,
    Radical,
    /// Acid residue with open oxygens (`acetate`).
    Anion,
}

/// Default valence left on an atom, or `None` when it is exceeded or ill-formed.
fn free_valence(z: u8, charge: i8, used: u8) -> Option<u8> {
    match (z, charge) {
        (3 | 11 | 19, 1) => (used == 0).then_some(0),
        (F | CL | BR | I, -1) => (used == 0).then_some(0),
        (S | SE, 0) if used > 1 => matches!(used, 2 | 4 | 6).then_some(0),
        (C, -1) => 3u8.checked_sub(used),
        _ => missing_h(z, charge, used),
    }
}

impl Frag {
    /// Builds a fragment from SMILES with one locant per atom (`-` for none, `a|b` for synonyms).
    fn new(smiles: &str, locants: &str) -> Option<Self> {
        let mut mol = parse_smiles_raw(smiles)?;
        let needs: Vec<bool> = (0..mol.atoms.len()).map(|x| mol.needs_pi_bond(x)).collect();
        for (a, need) in mol.atoms.iter_mut().zip(needs) {
            a.arom = need;
            a.h = 0;
        }
        let mut frag = Self {
            mol,
            ..Self::default()
        };
        for (x, names) in locants.split_whitespace().enumerate() {
            for name in names.split('|').filter(|n| *n != "-") {
                frag.loc.push((name.to_owned(), x));
            }
        }
        frag.slots = frag.numbered();
        Some(frag)
    }

    /// Mancude ring: single bonds between ring atoms may become double, and saturated atoms in the
    /// SMILES are only the default place of the indicated hydrogen.
    fn mancude(smiles: &str, locants: &str) -> Option<Self> {
        let hydrogenated: Vec<bool> = parse_smiles_raw(smiles)?
            .atoms
            .iter()
            .map(|a| (a.z == C && !a.arom) || (a.z == N && a.h > 0))
            .collect();
        let mut frag = Self::new(smiles, locants)?;
        let in_ring = frag.mol.ring_bonds();
        for (b, ring) in frag.mol.bonds.iter_mut().zip(in_ring) {
            if ring {
                b.order = AROM;
            }
        }
        frag.defaults = (0..hydrogenated.len())
            .filter(|&x| hydrogenated[x])
            .collect();
        for &x in &frag.defaults {
            frag.mol.atoms[x].arom = true;
        }
        Some(frag)
    }

    fn chain(n: usize) -> Self {
        let mut frag = Self::default();
        for i in 0..n {
            let x = frag.mol.add_atom(Atom::new(C, 0));
            if i > 0 {
                frag.mol.add_bond(x - 1, x, 1);
            }
            frag.loc.push(((i + 1).to_string(), x));
            frag.slots.push(x);
        }
        frag
    }

    /// Atoms with a numeric locant, in locant order.
    fn numbered(&self) -> Vec<usize> {
        let mut out: Vec<(u32, &str, usize)> = self
            .loc
            .iter()
            .filter_map(|(l, x)| {
                let digits = l.bytes().take_while(u8::is_ascii_digit).count();
                Some((l[..digits].parse().ok()?, &l[digits..], *x))
            })
            .collect();
        out.sort_unstable();
        let mut atoms: Vec<usize> = Vec::new();
        for (_, _, x) in out {
            if !atoms.contains(&x) {
                atoms.push(x);
            }
        }
        atoms
    }

    fn find(&self, locant: &str) -> Option<usize> {
        let exact = |l: &str| self.loc.iter().find(|(n, _)| n == l).map(|&(_, x)| x);
        if let Some(x) = exact(locant) {
            return Some(x);
        }
        let position = match locant {
            "o" | "ortho" => "2",
            "m" | "meta" => "3",
            "p" | "para" => "4",
            "o'" => "2'",
            "m'" => "3'",
            "p'" => "4'",
            _ => return None,
        };
        // Only meaningful relative to position 1 of a benzene ring.
        let ring: Option<Vec<usize>> = ["1", "2", "3", "4", "5", "6"]
            .iter()
            .map(|l| exact(l).or_else(|| exact(&format!("{l}'"))))
            .collect();
        let first = ring.map(|r| r[1..].to_vec())?;
        first
            .iter()
            .all(|&x| self.mol.atoms[x].z == C && self.mol.atoms[x].arom)
            .then(|| exact(position).or_else(|| exact(&format!("{position}'"))))?
    }

    fn add(&mut self, at: usize, z: u8, order: u8) -> usize {
        let x = self.mol.add_atom(Atom::new(z, 0));
        self.mol.add_bond(at, x, order);
        x
    }

    /// Copies `other` in; its locants, slots and open valences stay with the caller.
    fn absorb(&mut self, other: &Self) -> usize {
        let off = self.mol.merge(&other.mol);
        self.defaults.extend(other.defaults.iter().map(|x| x + off));
        self.marks.extend(other.marks.iter().map(|m| StereoMark {
            among: m.among.iter().map(|x| x + off).collect(),
            ..m.clone()
        }));
        off
    }

    /// Bonds the open valences of `sub` to `at` (one target per open valence, in order).
    fn join(&mut self, at: &[usize], sub: &Self) -> Option<usize> {
        if at.len() != sub.open.len() {
            return None;
        }
        let off = self.absorb(sub);
        for (&t, &(x, order)) in at.iter().zip(&sub.open) {
            if self.mol.bond_between(t, x + off).is_some() {
                return None;
            }
            self.mol.add_bond(t, x + off, order);
        }
        Some(off)
    }

    fn sigma_valence(&self, x: usize) -> u8 {
        let bonds: u8 = self
            .mol
            .neighbors(x)
            .map(|(_, o)| if o == AROM { 1 } else { o })
            .sum();
        let open: u8 = self.open.iter().filter(|o| o.0 == x).map(|o| o.1).sum();
        bonds + open
    }

    /// Hydrogens of `x` that a substituent could replace.
    fn capacity(&self, x: usize) -> usize {
        let a = &self.mol.atoms[x];
        let pi = u8::from(a.arom && !self.defaults.contains(&x));
        self.vacancy(x, self.sigma_valence(x) + pi)
    }

    /// Unused valence of `x`, counting towards the next higher state of S and P.
    fn vacancy(&self, x: usize, used: u8) -> usize {
        let a = &self.mol.atoms[x];
        if a.z == P && a.charge == 0 && self.mol.neighbors(x).any(|(_, o)| o == 2) {
            return usize::from(5u8.saturating_sub(used));
        }
        missing_h(a.z, a.charge, used).map_or(0, usize::from)
    }

    fn same_as(&self, other: &Self) -> bool {
        let capped = |f: &Self| {
            let mut m = f.mol.clone();
            for (x, a) in m.atoms.iter_mut().enumerate() {
                a.h = u8::from(a.arom && !f.defaults.contains(&x));
                a.arom = false;
            }
            for &(x, order) in &f.open {
                let cap = m.add_atom(Atom::new(0, 0));
                m.add_bond(x, cap, order);
            }
            m
        };
        isomorphic(&capped(self), &capped(other), StereoMode::Ignore)
    }

    /// Completes hydrogens, localizes double bonds and places stereodescriptors.
    fn finish(&self) -> Option<Mol> {
        if !self.open.is_empty()
            || self.mol.atoms.len() > MAX_MATCH_ATOMS
            || self.mol.atoms.is_empty()
        {
            return None;
        }
        let mut mol = self.mol.clone();
        self.localize(&mut mol)?;
        for x in 0..mol.atoms.len() {
            let used: u8 = mol.neighbors(x).map(|(_, o)| o).sum();
            let a = &mut mol.atoms[x];
            a.arom = false;
            a.h = free_valence(a.z, a.charge, used)?;
        }
        place_stereo(&mut mol, &self.marks)?;
        Some(normalized(mol))
    }

    /// Chooses where the mancude rings keep their hydrogens and pairs up the double bonds.
    fn localize(&self, mol: &mut Mol) -> Option<()> {
        let n = mol.atoms.len();
        // Atoms that substituents have already saturated.
        for x in 0..n {
            if !mol.atoms[x].arom {
                continue;
            }
            let mut sigma = 0;
            let mut fixed_pi = false;
            for (_, o) in mol.neighbors(x) {
                sigma += 1;
                fixed_pi |= matches!(o, 2 | 3);
            }
            let limit = if mol.atoms[x].z == C {
                3
            } else {
                2 + usize::from(mol.atoms[x].charge > 0)
            };
            if fixed_pi || sigma > limit {
                mol.atoms[x].arom = false;
            }
        }
        let mut seen = vec![false; n];
        for start in 0..n {
            if seen[start] {
                continue;
            }
            // One ring system at a time.
            let mut part = vec![start];
            seen[start] = true;
            let mut head = 0;
            while head < part.len() {
                for (y, o) in mol.neighbors(part[head]).collect::<Vec<_>>() {
                    if o == AROM && !seen[y] {
                        seen[y] = true;
                        part.push(y);
                    }
                }
                head += 1;
            }
            if part.len() < 3 {
                continue;
            }
            self.localize_system(mol, &part)?;
        }
        for b in &mut mol.bonds {
            if b.order == AROM {
                b.order = 1;
            }
        }
        Some(())
    }

    fn localize_system(&self, mol: &mut Mol, part: &[usize]) -> Option<()> {
        let pi: Vec<usize> = part
            .iter()
            .copied()
            .filter(|&x| mol.atoms[x].arom)
            .collect();
        let solve = |mol: &Mol, without: &[usize]| {
            let mut need = vec![false; mol.atoms.len()];
            for &x in &pi {
                need[x] = !without.contains(&x);
            }
            let options: Vec<Vec<usize>> = (0..mol.atoms.len())
                .map(|x| {
                    if !need[x] {
                        return Vec::new();
                    }
                    mol.neighbors(x)
                        .filter(|&(y, o)| o == AROM && need[y])
                        .map(|(y, _)| y)
                        .collect()
                })
                .collect();
            let mut mate = vec![usize::MAX; mol.atoms.len()];
            match_pi(&need, &options, &mut mate, &mut 20_000).then_some(mate)
        };
        let defaults: Vec<usize> = pi
            .iter()
            .copied()
            .filter(|x| self.defaults.contains(x))
            .collect();
        // The usual indicated hydrogen, else none, else a single hydrogen on nitrogen.
        let mut found = solve(mol, &defaults).or_else(|| solve(mol, &[]));
        if found.is_none() {
            let mut options = Vec::new();
            for &x in pi
                .iter()
                .filter(|&&x| mol.atoms[x].z == N && mol.degree(x) == 2)
            {
                if let Some(mate) = solve(mol, &[x]) {
                    let mut tagged = mol.clone();
                    tagged.atoms[x].h = 1;
                    tagged.atoms[x].arom = false;
                    options.push((mate, tagged));
                }
            }
            let (_, first) = options.first()?;
            if !options[1..]
                .iter()
                .all(|(_, m)| isomorphic(first, m, StereoMode::Ignore))
            {
                return None;
            }
            found = Some(options.swap_remove(0).0);
        }
        let mate = found?;
        for b in &mut mol.bonds {
            if b.order == AROM && mate[b.a] == b.b {
                b.order = 2;
            }
        }
        Some(())
    }
}

/// Applies stereodescriptors; `None` when one does not fit the structure.
fn place_stereo(mol: &mut Mol, marks: &[StereoMark]) -> Option<()> {
    for mark in marks {
        let within = |x: usize| mark.among.is_empty() || mark.among.contains(&x);
        match mark.kind {
            b'R' | b'S' => {
                let open: Vec<(usize, [usize; 4])> = (0..mol.atoms.len())
                    .filter(|&x| within(x) && mol.atoms[x].chiral.is_none())
                    .filter_map(|x| cip_order(mol, x).map(|q| (x, q)))
                    .collect();
                let [(x, [a, b, c, low])] = open[..] else {
                    return None;
                };
                mol.atoms[x].chiral = Some(if mark.kind == b'R' {
                    [low, a, b, c]
                } else {
                    [low, a, c, b]
                });
            }
            b'E' | b'Z' => {
                let small = mol.small_rings(7);
                let mut open: Vec<(usize, (usize, usize))> = Vec::new();
                for i in 0..mol.bonds.len() {
                    let (a, b) = (mol.bonds[i].a, mol.bonds[i].b);
                    let member = if mark.located {
                        within(a) || within(b)
                    } else {
                        within(a) && within(b)
                    };
                    if member
                        && mol.bonds[i].ez.is_none()
                        && !small.iter().any(|r| r.contains(&a) && r.contains(&b))
                        && let Some(ends) = senior_ends(mol, i)
                    {
                        open.push((i, ends));
                    }
                }
                let [(i, (na, nb))] = open[..] else {
                    return None;
                };
                mol.bonds[i].ez = Some((na, nb, mark.kind == b'Z'));
            }
            _ => place_cis_trans(mol, &mark.among, mark.kind == b'c')?,
        }
    }
    Some(())
}

/// Ring atoms, and `(ring position, substituent)` pairs.
type RingWithBranches = (Vec<usize>, Vec<(usize, usize)>);

/// `cis`/`trans` on a disubstituted alkene or on a ring with two single-substituent positions.
fn place_cis_trans(mol: &mut Mol, among: &[usize], cis: bool) -> Option<()> {
    let within = |x: usize| among.is_empty() || among.contains(&x);
    let small = mol.small_rings(8);
    let alkenes: Vec<(usize, usize, usize)> = (0..mol.bonds.len())
        .filter_map(|i| {
            let (a, b) = (mol.bonds[i].a, mol.bonds[i].b);
            let single = |x: usize, other: usize| {
                let mut rest = mol.neighbors(x).filter(|&(y, _)| y != other);
                let (y, _) = rest.next()?;
                (rest.next().is_none() && mol.atoms[x].z == C && mol.atoms[x].h == 1
                    || rest.next().is_none()
                        && mol.atoms[x].z == N
                        && mol.atoms[x].h == 0
                        && mol.degree(x) == 2)
                    .then_some(y)
            };
            if mol.bonds[i].order != 2
                || mol.bonds[i].ez.is_some()
                || !within(a)
                || !within(b)
                || small.iter().any(|r| r.contains(&a) && r.contains(&b))
            {
                return None;
            }
            Some((i, single(a, b)?, single(b, a)?))
        })
        .collect();
    let mut rings: Vec<RingWithBranches> = Vec::new();
    for ring in &small {
        // (ring position, its only exocyclic substituent)
        let carrying: Vec<(usize, usize)> = ring
            .iter()
            .enumerate()
            .filter(|&(_, &x)| {
                mol.atoms[x].z == C
                    && mol.atoms[x].h == 1
                    && mol.degree(x) == 3
                    && within(x)
                    && mol.neighbors(x).all(|(_, o)| o == 1)
            })
            .filter_map(|(k, &x)| {
                mol.neighbors(x)
                    .map(|(y, _)| y)
                    .find(|y| !ring.contains(y))
                    .map(|y| (k, y))
            })
            .collect();
        if carrying.len() == 2 {
            rings.push((ring.clone(), carrying));
        } else if !carrying.is_empty() && !alkenes.is_empty() {
            continue;
        }
    }
    match (&alkenes[..], &rings[..]) {
        (&[(i, na, nb)], []) => {
            mol.bonds[i].ez = Some((na, nb, cis));
            Some(())
        }
        ([], [(ring, carrying)]) => {
            for (which, &(k, sub)) in carrying.iter().enumerate() {
                let (x, n) = (ring[k], ring.len());
                if mol.atoms[x].chiral.is_some() {
                    return None;
                }
                let (next, prev) = (ring[(k + 1) % n], ring[(k + n - 1) % n]);
                // Substituent up, hydrogen down; swapped for the second one when trans.
                let up = [sub, next, prev, IMPLICIT];
                mol.atoms[x].chiral = Some(if which == 1 && !cis {
                    [sub, prev, next, IMPLICIT]
                } else {
                    up
                });
            }
            Some(())
        }
        _ => None,
    }
}

// --- vocabulary -------------------------------------------------------------------------------

/// `(names, SMILES, locants)`; the first atom carries the free valence.
const RADICALS: &[(&str, &str, &str)] = &[
    ("fluoro", "F", "-"),
    ("chloro", "Cl", "-"),
    ("bromo", "Br", "-"),
    ("iodo", "I", "-"),
    ("deuterio", "[2H]", "-"),
    ("hydroxy|hydroxyl", "O", "-"),
    ("nitro", "[N+](=O)[O-]", "-"),
    ("nitroso", "N=O", "-"),
    ("nitrooxy", "O[N+](=O)[O-]", "-"),
    ("cyano", "C#N", "-"),
    ("isocyano", "[N+]#[C-]", "-"),
    ("azido", "N=[N+]=[N-]", "-"),
    ("carboxy", "C(=O)O", "-"),
    ("mercapto|sulfhydryl", "S", "-"),
    ("hydroperoxy", "OO", "-"),
    ("sulfo", "S(=O)(=O)O", "-"),
    ("isocyanato", "N=C=O", "-"),
    ("isothiocyanato", "N=C=S", "-"),
    ("thiocyanato", "SC#N", "-"),
    ("cyanato", "OC#N", "-"),
    ("borono|dihydroxyboranyl|dihydroxyboryl", "B(O)O", "-"),
    ("phosphono", "P(=O)(O)O", "-"),
    ("carbamimidoyl|amidino", "C(=N)N", "- - -"),
    ("ureido|carbamoylamino", "NC(=O)N", "n|1 - - n'|3"),
    ("guanidino|carbamimidamido", "NC(=N)N", "- - - -"),
    ("hydrazinyl|hydrazino", "NN", "1 2"),
    ("isopropyl|i-propyl", "C(C)C", "1 - -"),
    ("isobutyl|i-butyl", "CC(C)C", "1 - - -"),
    ("sec-butyl|s-butyl", "C(C)CC", "- - - -"),
    (
        "tert-butyl|t-butyl|tertbutyl|tertiary butyl",
        "C(C)(C)C",
        "- - - -",
    ),
    ("isopentyl|isoamyl", "CCC(C)C", "- - - - -"),
    ("neopentyl", "CC(C)(C)C", "- - - - -"),
    ("tert-pentyl|tert-amyl|t-amyl", "C(C)(C)CC", "- - - - -"),
    ("normal-propyl", "CCC", "1 2 3"),
    ("normal-butyl", "CCCC", "1 2 3 4"),
    ("n-pentyl|amyl|normal-amyl", "CCCCC", "1 2 3 4 5"),
    ("normal-hexyl", "CCCCCC", "1 2 3 4 5 6"),
    ("normal-heptyl", "CCCCCCC", "1 2 3 4 5 6 7"),
    ("normal-octyl", "CCCCCCCC", "1 2 3 4 5 6 7 8"),
    ("normal-decyl", "CCCCCCCCCC", "1 2 3 4 5 6 7 8 9 10"),
    ("cetyl", "CCCCCCCCCCCCCCCC", "-"),
    ("vinyl", "C=C", "1|alpha 2|beta"),
    ("allyl", "CC=C", "1 2 3"),
    ("propargyl", "CC#C", "1 2 3"),
    ("isopropenyl", "C(C)=C", "- - -"),
    ("methallyl", "CC(C)=C", "- - - -"),
    ("phenyl", "c1ccccc1", "1 2 3 4 5 6"),
    ("benzyl", "Cc1ccccc1", "alpha 1 2 3 4 5 6"),
    (
        "phenethyl|phenylethyl",
        "CCc1ccccc1",
        "alpha beta 1 2 3 4 5 6",
    ),
    ("styryl", "C=Cc1ccccc1", "alpha beta 1 2 3 4 5 6"),
    ("cinnamyl", "C/C=C/c1ccccc1", "- - - 1 2 3 4 5 6"),
    (
        "trityl|triphenylmethyl",
        "C(c1ccccc1)(c1ccccc1)c1ccccc1",
        "-",
    ),
    ("benzhydryl|diphenylmethyl", "C(c1ccccc1)c1ccccc1", "-"),
    ("o-tolyl|2-tolyl", "c1c(C)cccc1", "1 2 - 3 4 5 6"),
    ("m-tolyl|3-tolyl", "c1cc(C)ccc1", "1 2 3 - 4 5 6"),
    ("p-tolyl|4-tolyl", "c1ccc(C)cc1", "1 2 3 4 - 5 6"),
    ("mesityl", "c1c(C)cc(C)cc1C", "-"),
    ("phenacyl", "CC(=O)c1ccccc1", "alpha - - 1 2 3 4 5 6"),
    ("furfuryl", "Cc1ccco1", "- 2 3 4 5 1"),
    (
        "fluorenylmethyl|9-fluorenylmethyl",
        "CC1c2ccccc2-c2ccccc12",
        "-",
    ),
    ("tosyl|p-tosyl", "S(=O)(=O)c1ccc(C)cc1", "-"),
    ("mesyl", "S(C)(=O)=O", "-"),
    ("triflyl|trifluoromethylsulfonyl", "S(=O)(=O)C(F)(F)F", "-"),
    ("nosyl", "S(=O)(=O)c1ccc([N+](=O)[O-])cc1", "-"),
    ("phenoxy", "Oc1ccccc1", "- 1 2 3 4 5 6"),
    ("isopropoxy|i-propoxy", "OC(C)C", "- - - -"),
    ("isobutoxy", "OCC(C)C", "- - - - -"),
    ("sec-butoxy", "OC(C)CC", "- - - - -"),
    ("tert-butoxy|t-butoxy", "OC(C)(C)C", "- - - - -"),
    ("acetoxy", "OC(C)=O", "- - 2 -"),
    ("anilino", "Nc1ccccc1", "n 1 2 3 4 5 6"),
    ("morpholino", "N1CCOCC1", "4 3 2 1 6 5"),
    ("piperidino", "N1CCCCC1", "1 2 3 4 5 6"),
    ("pyrrolidino", "N1CCCC1", "1 2 3 4 5"),
    ("thiomorpholino", "N1CCSCC1", "4 3 2 1 6 5"),
    ("phthalimido", "N1C(=O)c2ccccc2C1=O", "-"),
    ("succinimido", "N1C(=O)CCC1=O", "-"),
    ("trifluoromethyl", "C(F)(F)F", "-"),
    ("difluoromethyl", "C(F)F", "-"),
    ("fluoromethyl", "CF", "-"),
    ("trichloromethyl", "C(Cl)(Cl)Cl", "-"),
    ("dichloromethyl", "C(Cl)Cl", "-"),
    ("chloromethyl", "CCl", "-"),
    ("tribromomethyl", "C(Br)(Br)Br", "-"),
    ("dibromomethyl", "C(Br)Br", "-"),
    ("bromomethyl", "CBr", "-"),
    ("iodomethyl", "CI", "-"),
    ("hydroxymethyl", "CO", "-"),
    ("aminomethyl", "CN", "-"),
    ("cyanomethyl", "CC#N", "-"),
    ("trifluoromethoxy", "OC(F)(F)F", "-"),
    ("difluoromethoxy", "OC(F)F", "-"),
    (
        "trifluoromethylthio|trifluoromethylsulfanyl",
        "SC(F)(F)F",
        "-",
    ),
    ("trifluoroacetyl", "C(=O)C(F)(F)F", "-"),
    ("trimethylsilyl", "[Si](C)(C)C", "-"),
    ("triethylsilyl", "[Si](CC)(CC)CC", "-"),
    ("triisopropylsilyl", "[Si](C(C)C)(C(C)C)C(C)C", "-"),
    (
        "tert-butyldimethylsilyl|t-butyldimethylsilyl",
        "[Si](C)(C)C(C)(C)C",
        "-",
    ),
    (
        "tert-butyldiphenylsilyl|t-butyldiphenylsilyl",
        "[Si](c1ccccc1)(c1ccccc1)C(C)(C)C",
        "-",
    ),
    (
        "diphenylphosphino|diphenylphosphanyl",
        "P(c1ccccc1)c1ccccc1",
        "-",
    ),
    (
        "dicyclohexylphosphino|dicyclohexylphosphanyl",
        "P(C1CCCCC1)C1CCCCC1",
        "-",
    ),
    (
        "pentafluorosulfanyl|pentafluoro-lambda6-sulfanyl",
        "S(F)(F)(F)(F)F",
        "-",
    ),
];

/// Linking groups `(names, SMILES, substituents required, atom that takes them, bond order)`; the
/// first atom carries the free valence.
const LINKS: &[(&str, &str, usize, usize, u8)] = &[
    ("oxy", "O", 1, 0, 1),
    ("thio", "S", 1, 0, 1),
    ("sulfanyl", "S", 0, 0, 1),
    ("selanyl|seleno", "[Se]", 1, 0, 1),
    ("sulfonyl", "S(=O)=O", 1, 0, 1),
    ("sulfinyl", "S=O", 1, 0, 1),
    ("carbonyl", "C=O", 1, 0, 1),
    ("amino", "N", 0, 0, 1),
    ("imino", "N", 1, 0, 2),
    ("carbamoyl|aminocarbonyl", "C(=O)N", 0, 2, 1),
    ("sulfamoyl|aminosulfonyl", "S(=O)(=O)N", 0, 3, 1),
    ("diazenyl|azo", "N=N", 1, 1, 1),
    ("disulfanyl", "SS", 1, 1, 1),
    ("silyl", "[Si]", 0, 0, 1),
    ("phosphino|phosphanyl", "P", 2, 0, 1),
    ("phosphoryl", "P=O", 2, 0, 1),
    ("boranyl|boryl", "B", 2, 0, 1),
    ("stannyl|stannanyl", "[Sn]", 3, 0, 1),
];

/// Divalent substituents on one atom: `(names, SMILES, locants)`.
const YLIDENES: &[(&str, &str, &str)] = &[
    ("oxo|keto", "O", "-"),
    ("thioxo|sulfanylidene", "S", "-"),
    ("imino", "N", "n"),
    ("methylene", "C", "1"),
    ("hydroxyimino", "NO", "-"),
    ("methoxyimino", "NOC", "-"),
    ("hydrazinylidene|hydrazono", "NN", "-"),
    ("diazo", "[N+]=[N-]", "-"),
    ("isopropylidene", "C(C)C", "-"),
    ("benzylidene", "Cc1ccccc1", "alpha 1 2 3 4 5 6"),
    ("benzhydrylidene", "C(c1ccccc1)c1ccccc1", "-"),
];

/// Bridging substituents on two atoms: `(names, SMILES, attachment atoms)`.
const BRIDGES: &[(&str, &str, [usize; 2])] = &[
    ("methylenedioxy", "OCO", [0, 2]),
    ("ethylenedioxy", "OCCO", [0, 3]),
    ("epoxy", "O", [0, 0]),
];

/// Parent structures that take substituents but no suffix.
const PARENTS: &[(&str, &str, &str)] = &[
    ("phenol", "Oc1ccccc1", "- 1 2 3 4 5 6"),
    ("aniline|benzenamine", "Nc1ccccc1", "n 1 2 3 4 5 6"),
    ("anisole", "COc1ccccc1", "alpha - 1 2 3 4 5 6"),
    ("phenetole", "CCOc1ccccc1", "- - - 1 2 3 4 5 6"),
    ("thiophenol", "Sc1ccccc1", "s 1 2 3 4 5 6"),
    ("thioanisole", "CSc1ccccc1", "- - 1 2 3 4 5 6"),
    ("styrene", "C=Cc1ccccc1", "beta alpha 1 2 3 4 5 6"),
    ("cumene", "CC(C)c1ccccc1", "- alpha - 1 2 3 4 5 6"),
    ("mesitylene", "Cc1cc(C)cc(C)c1", "- 1 2 3 - 4 5 - 6"),
    ("durene", "Cc1cc(C)c(C)cc1C", "-"),
    ("o-xylene", "Cc1ccccc1C", "- 1 6 5 4 3 2 -"),
    ("m-xylene", "Cc1cccc(C)c1", "- 1 6 5 4 3 - 2"),
    ("p-xylene", "Cc1ccc(C)cc1", "- 1 2 3 4 - 5 6"),
    ("o-cresol", "Oc1ccccc1C", "- 1 6 5 4 3 2 -"),
    ("m-cresol", "Oc1cccc(C)c1", "- 1 6 5 4 3 - 2"),
    ("p-cresol", "Oc1ccc(C)cc1", "- 1 2 3 4 - 5 6"),
    ("o-toluidine", "Nc1ccccc1C", "n 1 6 5 4 3 2 -"),
    ("m-toluidine", "Nc1cccc(C)c1", "n 1 6 5 4 3 - 2"),
    ("p-toluidine", "Nc1ccc(C)cc1", "n 1 2 3 4 - 5 6"),
    ("o-anisidine", "Nc1ccccc1OC", "n 1 6 5 4 3 2 - -"),
    ("m-anisidine", "Nc1cccc(OC)c1", "n 1 6 5 4 3 - - 2"),
    ("p-anisidine", "Nc1ccc(OC)cc1", "n 1 2 3 4 - - 5 6"),
    ("catechol|pyrocatechol", "Oc1ccccc1O", "- 1 6 5 4 3 2 -"),
    ("resorcinol", "Oc1cccc(O)c1", "- 1 6 5 4 3 - 2"),
    ("hydroquinone", "Oc1ccc(O)cc1", "- 1 2 3 4 - 5 6"),
    (
        "acetophenone",
        "CC(=O)c1ccccc1",
        "alpha - - 1' 2' 3'|3 4'|4 5'|5 6'",
    ),
    (
        "propiophenone",
        "CCC(=O)c1ccccc1",
        "beta alpha - - 1' 2' 3' 4' 5' 6'",
    ),
    (
        "benzophenone",
        "O=C(c1ccccc1)c1ccccc1",
        "- - 1 2 3 4 5 6 1' 2' 3' 4' 5' 6'",
    ),
    ("benzylamine", "NCc1ccccc1", "n alpha 1 2 3 4 5 6"),
    ("phenethylamine", "NCCc1ccccc1", "n alpha beta 1 2 3 4 5 6"),
    (
        "diphenylamine",
        "N(c1ccccc1)c1ccccc1",
        "n 1 2 3 4 5 6 1' 2' 3' 4' 5' 6'",
    ),
    (
        "acetanilide",
        "CC(=O)Nc1ccccc1",
        "alpha - - n 1' 2' 3'|3 4'|4 5'|5 6'",
    ),
    (
        "benzanilide",
        "O=C(Nc1ccccc1)c1ccccc1",
        "- - n 1' 2' 3' 4' 5' 6' 1 2 3 4 5 6",
    ),
    (
        "stilbene",
        "C(=Cc1ccccc1)c1ccccc1",
        "alpha beta 1' 2' 3' 4' 5' 6' 1 2 3 4 5 6",
    ),
    ("acetone", "CC(C)=O", "1 2 3 -"),
    ("ethylene glycol", "OCCO", "- 1 2 -"),
    ("ethylenediamine", "NCCN", "n|n1 1 2 n'|n2"),
    ("ethanolamine", "NCCO", "n 2 1 -"),
    ("acetylene", "C#C", "1 2"),
    ("ethylene", "C=C", "1 2"),
    ("propylene", "CC=C", "3 2 1"),
    ("allene", "C=C=C", "1 2 3"),
    ("ketene", "C=C=O", "2 1 -"),
    ("oxamide", "NC(=O)C(=O)N", "n - - - - n'"),
    ("urea", "NC(=O)N", "1|n - - 3|n'"),
    ("thiourea", "NC(=S)N", "1|n - - 3|n'"),
    ("guanidine", "NC(=N)N", "1|n - 2|n'' 3|n'"),
    ("biguanide", "NC(=N)NC(=N)N", "1 2 - 3 4 - 5"),
    ("hydrazine", "NN", "1|n 2|n'"),
    ("hydroxylamine", "NO", "n o"),
    ("azanium|ammonium", "[N+]", "1|n"),
    ("diazene", "N=N", "1 2"),
    ("carbodiimide|methanediimine", "N=C=N", "n|1 - n'|3"),
    ("silane", "[Si]", "1"),
    ("stannane", "[Sn]", "1"),
    ("borane", "B", "1"),
    ("phosphine|phosphane", "P", "1"),
    ("phosphine oxide", "P=O", "1 -"),
    ("disulfane", "SS", "1 2"),
    ("disiloxane", "[Si]O[Si]", "1 2 3"),
    ("disilane", "[Si][Si]", "1 2"),
    ("disilazane", "[Si]N[Si]", "1 2|n 3"),
    ("boronic acid", "B(O)O", "1 - -"),
    ("phosphonic acid", "P(=O)(O)O", "1 - - -"),
    ("phosphinic acid", "P(=O)O", "1 - -"),
    ("glycine", "NCC(=O)O", "n alpha - - -"),
    ("coumarin", "O=c1ccc2ccccc2o1", "- 2 3 4 4a 5 6 7 8 8a 1"),
    ("succinimide", "O=C1CCC(=O)N1", "- 2 3 4 5 - n|1"),
    ("maleimide", "O=C1C=CC(=O)N1", "- 2 3 4 5 - n|1"),
    (
        "phthalimide",
        "O=C1c2ccccc2C(=O)N1",
        "- 1 7a 4 5 6 7 3a 3 - n|2",
    ),
    (
        "phthalic anhydride",
        "O=C1OC(=O)c2ccccc12",
        "- 1 2 3 - 3a 4 5 6 7 7a",
    ),
    ("uracil", "O=c1cc[nH]c(=O)[nH]1", "- 4 5 6 1 2 - 3"),
    ("thymine", "Cc1c[nH]c(=O)[nH]c1=O", "- 5 6 1 2 - 3 4 -"),
    ("cytosine", "Nc1cc[nH]c(=O)n1", "n4 4 5 6 1 2 - 3"),
];

/// Acid residues used whole in salts and esters: `(names, SMILES, open oxygens)`.
const ANIONS: &[(&str, &str, &[usize])] = &[
    ("carbonate", "OC(=O)O", &[0, 3]),
    ("dicarbonate", "OC(=O)OC(=O)O", &[0, 6]),
    ("chloroformate|carbonochloridate", "OC(=O)Cl", &[0]),
    ("cyanoformate", "OC(=O)C#N", &[0]),
    ("sulfate", "OS(=O)(=O)O", &[0, 4]),
    ("sulfite", "OS(=O)O", &[0, 3]),
    ("phosphate", "OP(=O)(O)O", &[0, 3, 4]),
    ("phosphite", "OP(O)O", &[0, 2, 3]),
    ("borate", "OB(O)O", &[0, 2, 3]),
    ("nitrate", "O[N+](=O)[O-]", &[0]),
    ("nitrite", "ON=O", &[0]),
    ("orthoformate", "OC(O)O", &[0, 2, 3]),
    ("orthoacetate", "OC(C)(O)O", &[0, 3, 4]),
    ("orthosilicate|silicate", "O[Si](O)(O)O", &[0, 2, 3, 4]),
    (
        "triflate|trifluoromethanesulfonate",
        "OS(=O)(=O)C(F)(F)F",
        &[0],
    ),
    ("mesylate", "OS(C)(=O)=O", &[0]),
    ("tosylate|p-toluenesulfonate", "OS(=O)(=O)c1ccc(C)cc1", &[0]),
    ("azodicarboxylate|azodiformate", "OC(=O)N=NC(=O)O", &[0, 7]),
    ("acetylenedicarboxylate", "OC(=O)C#CC(=O)O", &[0, 7]),
];

/// Carboxylic acids with retained names: `(stem, "ic"|"oic" ending, acyl ending, aldehyde SMILES,
/// locants)`. Atoms marked `!` are the acid carbons.
const ACIDS: &[(&str, &str, &str, &str, &str)] = &[
    ("form", "ic", "yl", "C=O", "1! -"),
    ("acet", "ic", "yl", "CC=O", "2|alpha 1! -"),
    ("propion", "ic", "yl", "CCC=O", "3|beta 2|alpha 1! -"),
    ("butyr", "ic", "yl", "CCCC=O", "4|gamma 3|beta 2|alpha 1! -"),
    ("isobutyr", "ic", "yl", "CC(C)C=O", "3 2|alpha - 1! -"),
    (
        "valer",
        "ic",
        "yl",
        "CCCCC=O",
        "5 4|gamma 3|beta 2|alpha 1! -",
    ),
    ("isovaler", "ic", "yl", "CC(C)CC=O", "4 3 - 2|alpha 1! -"),
    ("pival", "ic", "oyl", "CC(C)(C)C=O", "3 2 - - 1! -"),
    ("caproic", "", "", "CCCCCC=O", "6 5 4 3 2 1! -"),
    (
        "laur",
        "ic",
        "oyl",
        "CCCCCCCCCCCC=O",
        "- - - - - - - - - - - 1! -",
    ),
    (
        "palmit",
        "ic",
        "oyl",
        "CCCCCCCCCCCCCCCC=O",
        "- - - - - - - - - - - - - - - 1! -",
    ),
    (
        "stear",
        "ic",
        "oyl",
        "CCCCCCCCCCCCCCCCCC=O",
        "- - - - - - - - - - - - - - - - - 1! -",
    ),
    ("acryl", "ic", "oyl", "C=CC=O", "3|beta 2|alpha 1! -"),
    ("methacryl", "ic", "oyl", "C=C(C)C=O", "3 2 - 1! -"),
    ("croton", "ic", "oyl", "C/C=C/C=O", "4 3 2 1! -"),
    (
        "cinnam",
        "ic",
        "oyl",
        "O=C/C=C/c1ccccc1",
        "- -! alpha beta 1 2 3 4 5 6",
    ),
    ("propiol", "ic", "oyl", "O=CC#C", "- 1! 2 3"),
    ("glycol", "ic", "oyl", "OCC=O", "- 2 1! -"),
    ("lact", "ic", "oyl", "CC(O)C=O", "3 2 - 1! -"),
    ("pyruv", "ic", "oyl", "CC(=O)C=O", "3 2 - 1! -"),
    ("acetoacet", "ic", "yl", "CC(=O)CC=O", "4 3 - 2|alpha 1! -"),
    (
        "mandel",
        "ic",
        "oyl",
        "OC(C=O)c1ccccc1",
        "- alpha -! - 1 2 3 4 5 6",
    ),
    ("carbam", "ic", "oyl", "NC=O", "n -! -"),
    ("oxal", "ic", "yl", "O=CC=O", "- 1! 2! -"),
    ("malon", "ic", "yl", "O=CCC=O", "- 1! 2|alpha 3! -"),
    ("succin", "ic", "yl", "O=CCCC=O", "- 1! 2 3 4! -"),
    ("glutar", "ic", "yl", "O=CCCCC=O", "- 1! 2 3 4 5! -"),
    ("adip", "ic", "oyl", "O=CCCCCC=O", "- 1! 2 3 4 5 6! -"),
    ("male", "ic", "oyl", "O=C/C=C\\C=O", "- 1! 2 3 4! -"),
    ("fumar", "ic", "oyl", "O=C/C=C/C=O", "- 1! 2 3 4! -"),
    (
        "phthal",
        "ic",
        "oyl",
        "O=Cc1ccccc1C=O",
        "- -! 1 6 5 4 3 2 -! -",
    ),
    (
        "isophthal",
        "ic",
        "oyl",
        "O=Cc1cccc(C=O)c1",
        "- -! 1 6 5 4 3 -! - 2",
    ),
    (
        "terephthal",
        "ic",
        "oyl",
        "O=Cc1ccc(C=O)cc1",
        "- -! 1 2 3 4 -! - 5 6",
    ),
    ("benz", "oic", "oyl", "O=Cc1ccccc1", "- alpha! 1 2 3 4 5 6"),
    ("salicyl", "ic", "oyl", "O=Cc1ccccc1O", "- -! 1 6 5 4 3 2 -"),
    (
        "anthranil",
        "ic",
        "oyl",
        "O=Cc1ccccc1N",
        "- -! 1 6 5 4 3 2 n",
    ),
    ("o-tolu", "ic", "oyl", "O=Cc1ccccc1C", "- -! 1 6 5 4 3 2 -"),
    (
        "m-tolu",
        "ic",
        "oyl",
        "O=Cc1cccc(C)c1",
        "- -! 1 6 5 4 3 - 2",
    ),
    (
        "p-tolu",
        "ic",
        "oyl",
        "O=Cc1ccc(C)cc1",
        "- -! 1 2 3 4 - 5 6",
    ),
    (
        "o-anis",
        "ic",
        "oyl",
        "O=Cc1ccccc1OC",
        "- -! 1 6 5 4 3 2 - -",
    ),
    (
        "m-anis",
        "ic",
        "oyl",
        "O=Cc1cccc(OC)c1",
        "- -! 1 6 5 4 3 - - 2",
    ),
    (
        "p-anis|anis",
        "ic",
        "oyl",
        "O=Cc1ccc(OC)cc1",
        "- -! 1 2 3 4 - - 5 6",
    ),
    ("nicotin", "ic", "oyl", "O=Cc1cccnc1", "- -! 3 4 5 6 1 2"),
    ("isonicotin", "ic", "oyl", "O=Cc1ccncc1", "- -! 4 3 2 1 6 5"),
    ("picolin", "ic", "oyl", "O=Cc1ccccn1", "- -! 2 3 4 5 6 1"),
    (
        "1-naphtho",
        "ic",
        "yl",
        "O=Cc1cccc2ccccc12",
        "- -! 1 2 3 4 4a 5 6 7 8 8a",
    ),
    (
        "2-naphtho",
        "ic",
        "yl",
        "O=Cc1ccc2ccccc2c1",
        "- -! 2 3 4 4a 5 6 7 8 8a 1",
    ),
    ("2-furo", "ic", "yl", "O=Cc1ccco1", "- -! 2 3 4 5 1"),
    ("2-theno", "ic", "yl", "O=Cc1cccs1", "- -! 2 3 4 5 1"),
];

/// Ring parents with unlocalized double bonds: `(names, SMILES, locants)`. Upper-case ring atoms
/// and `[nH]` are the default positions of indicated hydrogen.
const MANCUDE: &[(&str, &str, &str)] = &[
    ("benzene", "c1ccccc1", "1 2 3 4 5 6"),
    ("naphthalene", "c1cccc2ccccc12", "1 2 3 4 4a 5 6 7 8 8a"),
    ("pyridine", "n1ccccc1", "1 2 3 4 5 6"),
    ("pyrimidine", "n1cnccc1", "1 2 3 4 5 6"),
    ("pyrazine", "n1ccncc1", "1 2 3 4 5 6"),
    ("pyridazine", "n1ncccc1", "1 2 3 4 5 6"),
    ("1,3,5-triazine|s-triazine", "n1cncnc1", "1 2 3 4 5 6"),
    ("1,2,4-triazine", "n1ncncc1", "1 2 3 4 5 6"),
    ("1,2,3-triazine", "n1nnccc1", "1 2 3 4 5 6"),
    ("1,2,4,5-tetrazine", "n1ncnnc1", "1 2 3 4 5 6"),
    ("pyrrole", "[nH]1cccc1", "1 2 3 4 5"),
    ("furan", "o1cccc1", "1 2 3 4 5"),
    ("thiophene", "s1cccc1", "1 2 3 4 5"),
    ("selenophene", "[se]1cccc1", "1 2 3 4 5"),
    ("imidazole", "[nH]1cncc1", "1 2 3 4 5"),
    ("pyrazole", "[nH]1nccc1", "1 2 3 4 5"),
    ("1,3-oxazole|oxazole", "o1cncc1", "1 2 3 4 5"),
    ("1,2-oxazole|isoxazole", "o1nccc1", "1 2 3 4 5"),
    ("1,3-thiazole|thiazole", "s1cncc1", "1 2 3 4 5"),
    ("1,2-thiazole|isothiazole", "s1nccc1", "1 2 3 4 5"),
    ("1,2,3-triazole|triazole", "[nH]1nncc1", "1 2 3 4 5"),
    ("1,2,4-triazole", "[nH]1ncnc1", "1 2 3 4 5"),
    ("tetrazole|1,2,3,4-tetrazole", "[nH]1nnnc1", "1 2 3 4 5"),
    ("1,2,4-oxadiazole", "o1ncnc1", "1 2 3 4 5"),
    ("1,3,4-oxadiazole", "o1cnnc1", "1 2 3 4 5"),
    ("1,2,5-oxadiazole|furazan", "o1nccn1", "1 2 3 4 5"),
    ("1,2,3-oxadiazole", "o1nncc1", "1 2 3 4 5"),
    ("1,2,4-thiadiazole", "s1ncnc1", "1 2 3 4 5"),
    ("1,3,4-thiadiazole", "s1cnnc1", "1 2 3 4 5"),
    ("1,2,5-thiadiazole", "s1nccn1", "1 2 3 4 5"),
    ("1,2,3-thiadiazole", "s1nncc1", "1 2 3 4 5"),
    ("pyran", "o1Ccccc1", "1 2 3 4 5 6"),
    ("thiopyran", "s1Ccccc1", "1 2 3 4 5 6"),
    ("1,4-dioxin|1,4-dioxine", "o1ccocc1", "1 2 3 4 5 6"),
    ("1,3-dioxole", "o1Cocc1", "1 2 3 4 5"),
    ("1,4-oxazine", "o1Ccncc1", "1 2 3 4 5 6"),
    ("1,3-oxazine", "o1Cnccc1", "1 2 3 4 5 6"),
    ("1,4-thiazine", "s1Ccncc1", "1 2 3 4 5 6"),
    ("1,3-thiazine", "s1Cnccc1", "1 2 3 4 5 6"),
    ("azepine", "[nH]1cccccc1", "1 2 3 4 5 6 7"),
    ("1,4-diazepine", "[nH]1ccnccc1", "1 2 3 4 5 6 7"),
    ("indole", "[nH]1ccc2ccccc12", "1 2 3 3a 4 5 6 7 7a"),
    ("isoindole", "c1[nH]cc2ccccc12", "1 2 3 3a 4 5 6 7 7a"),
    ("indazole", "[nH]1ncc2ccccc12", "1 2 3 3a 4 5 6 7 7a"),
    (
        "benzimidazole|1,3-benzodiazole|benzo[d]imidazole|1,3-benzimidazole",
        "[nH]1cnc2ccccc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "benzotriazole|1,2,3-benzotriazole|benzo[d][1,2,3]triazole",
        "[nH]1nnc2ccccc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "1-benzofuran|benzofuran|benzo[b]furan",
        "o1ccc2ccccc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "2-benzofuran|isobenzofuran|benzo[c]furan",
        "c1occ2ccccc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "1-benzothiophene|benzothiophene|benzo[b]thiophene|thianaphthene",
        "s1ccc2ccccc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "2-benzothiophene|benzo[c]thiophene",
        "c1scc2ccccc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "1,3-benzoxazole|benzoxazole|benzo[d]oxazole",
        "o1cnc2ccccc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "1,2-benzoxazole|1,2-benzisoxazole|benzo[d]isoxazole",
        "o1ncc2ccccc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "1,3-benzothiazole|benzothiazole|benzo[d]thiazole",
        "s1cnc2ccccc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "1,2-benzothiazole|1,2-benzisothiazole|benzo[d]isothiazole",
        "s1ncc2ccccc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "2,1,3-benzothiadiazole|benzo[c][1,2,5]thiadiazole",
        "n1snc2ccccc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "1,2,3-benzoxadiazole|benzo[d][1,2,3]oxadiazole",
        "o1nnc2ccccc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "1,2,3-benzothiadiazole|benzo[d][1,2,3]thiadiazole",
        "s1nnc2ccccc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "2,1,3-benzoxadiazole|benzofurazan|benzo[c][1,2,5]oxadiazole",
        "n1onc2ccccc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "1,3-benzodioxole|benzo[d][1,3]dioxole",
        "o1Coc2ccccc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    ("purine", "n1cnc2c(c1)[nH]cn2", "1 2 3 4 5 6 7 8 9"),
    ("indolizine", "c1ccn2ccccc12", "1 2 3 4 5 6 7 8 8a"),
    (
        "pyrrolo[2,3-b]pyridine|7-azaindole",
        "[nH]1ccc2cccnc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "pyrrolo[3,2-b]pyridine|4-azaindole",
        "[nH]1ccc2ncccc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "pyrrolo[2,3-c]pyridine|6-azaindole",
        "[nH]1ccc2ccncc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "pyrrolo[3,2-c]pyridine|5-azaindole",
        "[nH]1ccc2cnccc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "pyrazolo[3,4-b]pyridine",
        "[nH]1ncc2cccnc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "pyrazolo[4,3-b]pyridine",
        "[nH]1ncc2ncccc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "pyrazolo[4,3-c]pyridine",
        "[nH]1ncc2cnccc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "pyrazolo[3,4-c]pyridine",
        "[nH]1ncc2ccncc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "imidazo[4,5-b]pyridine",
        "[nH]1cnc2ncccc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "imidazo[4,5-c]pyridine",
        "[nH]1cnc2cnccc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "triazolo[4,5-b]pyridine|[1,2,3]triazolo[4,5-b]pyridine|1,2,3-triazolo[4,5-b]pyridine",
        "[nH]1nnc2ncccc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "imidazo[1,2-a]pyridine",
        "n1ccn2ccccc12",
        "1 2 3 4 5 6 7 8 8a",
    ),
    (
        "imidazo[1,5-a]pyridine",
        "c1ncn2ccccc12",
        "1 2 3 4 5 6 7 8 8a",
    ),
    (
        "imidazo[1,2-a]pyrimidine",
        "n1ccn2cccnc12",
        "1 2 3 4 5 6 7 8 8a",
    ),
    (
        "imidazo[1,2-b]pyridazine",
        "n1ccn2ncccc12",
        "1 2 3 4 5 6 7 8 8a",
    ),
    (
        "imidazo[1,2-a]pyrazine",
        "n1ccn2ccncc12",
        "1 2 3 4 5 6 7 8 8a",
    ),
    (
        "[1,2,4]triazolo[1,5-a]pyridine",
        "n1cnn2ccccc12",
        "1 2 3 4 5 6 7 8 8a",
    ),
    (
        "[1,2,4]triazolo[4,3-a]pyridine",
        "n1ncn2ccccc12",
        "1 2 3 4 5 6 7 8 8a",
    ),
    (
        "pyrazolo[1,5-a]pyridine",
        "n1ccc2ccccn12",
        "1 2 3 3a 4 5 6 7 8",
    ),
    (
        "pyrazolo[1,5-a]pyrimidine",
        "n1ccc2ncccn12",
        "1 2 3 3a 4 5 6 7 8",
    ),
    (
        "[1,2,4]triazolo[1,5-a]pyrimidine",
        "n1cnc2ncccn12",
        "1 2 3 3a 4 5 6 7 8",
    ),
    (
        "pyrrolo[2,3-d]pyrimidine|7-deazapurine",
        "n1cncc2cc[nH]c12",
        "1 2 3 4 4a 5 6 7 7a",
    ),
    (
        "pyrrolo[3,2-d]pyrimidine",
        "n1cncc2[nH]ccc12",
        "1 2 3 4 4a 5 6 7 7a",
    ),
    (
        "pyrazolo[3,4-d]pyrimidine",
        "[nH]1ncc2cncnc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "pyrazolo[4,3-d]pyrimidine",
        "[nH]1ncc2ncncc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "thieno[2,3-d]pyrimidine",
        "n1cncc2ccsc12",
        "1 2 3 4 4a 5 6 7 7a",
    ),
    (
        "thieno[3,2-d]pyrimidine",
        "n1cncc2sccc12",
        "1 2 3 4 4a 5 6 7 7a",
    ),
    (
        "thieno[2,3-b]pyridine",
        "s1ccc2cccnc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "thieno[3,2-b]pyridine",
        "s1ccc2ncccc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "thieno[3,2-c]pyridine",
        "s1ccc2cnccc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "thieno[2,3-c]pyridine",
        "s1ccc2ccncc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "furo[2,3-b]pyridine",
        "o1ccc2cccnc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "furo[3,2-b]pyridine",
        "o1ccc2ncccc12",
        "1 2 3 3a 4 5 6 7 7a",
    ),
    (
        "thieno[3,2-b]thiophene",
        "s1ccc2sccc12",
        "1 2 3 3a 4 5 6 6a",
    ),
    (
        "thieno[2,3-b]thiophene",
        "s1ccc2ccsc12",
        "1 2 3 3a 4 5 6 6a",
    ),
    ("quinoline", "n1cccc2ccccc12", "1 2 3 4 4a 5 6 7 8 8a"),
    ("isoquinoline", "c1nccc2ccccc12", "1 2 3 4 4a 5 6 7 8 8a"),
    ("quinazoline", "n1cncc2ccccc12", "1 2 3 4 4a 5 6 7 8 8a"),
    ("quinoxaline", "n1ccnc2ccccc12", "1 2 3 4 4a 5 6 7 8 8a"),
    ("cinnoline", "n1nccc2ccccc12", "1 2 3 4 4a 5 6 7 8 8a"),
    ("phthalazine", "c1nncc2ccccc12", "1 2 3 4 4a 5 6 7 8 8a"),
    (
        "1,5-naphthyridine",
        "n1cccc2ncccc12",
        "1 2 3 4 4a 5 6 7 8 8a",
    ),
    (
        "1,6-naphthyridine",
        "n1cccc2cnccc12",
        "1 2 3 4 4a 5 6 7 8 8a",
    ),
    (
        "1,7-naphthyridine",
        "n1cccc2ccncc12",
        "1 2 3 4 4a 5 6 7 8 8a",
    ),
    (
        "1,8-naphthyridine",
        "n1cccc2cccnc12",
        "1 2 3 4 4a 5 6 7 8 8a",
    ),
    (
        "2,6-naphthyridine",
        "c1nccc2cnccc12",
        "1 2 3 4 4a 5 6 7 8 8a",
    ),
    (
        "2,7-naphthyridine",
        "c1nccc2ccncc12",
        "1 2 3 4 4a 5 6 7 8 8a",
    ),
    ("pteridine", "n1cncc2nccnc12", "1 2 3 4 4a 5 6 7 8 8a"),
    (
        "pyrido[2,3-d]pyrimidine",
        "n1cncc2cccnc12",
        "1 2 3 4 4a 5 6 7 8 8a",
    ),
    (
        "pyrido[3,2-d]pyrimidine",
        "n1cncc2ncccc12",
        "1 2 3 4 4a 5 6 7 8 8a",
    ),
    (
        "pyrido[3,4-d]pyrimidine",
        "n1cncc2ccncc12",
        "1 2 3 4 4a 5 6 7 8 8a",
    ),
    (
        "pyrido[4,3-d]pyrimidine",
        "n1cncc2cnccc12",
        "1 2 3 4 4a 5 6 7 8 8a",
    ),
    (
        "chromene|1-benzopyran",
        "o1Cccc2ccccc12",
        "1 2 3 4 4a 5 6 7 8 8a",
    ),
    (
        "isochromene|2-benzopyran",
        "C1occc2ccccc12",
        "1 2 3 4 4a 5 6 7 8 8a",
    ),
    (
        "thiochromene|1-benzothiopyran",
        "s1Cccc2ccccc12",
        "1 2 3 4 4a 5 6 7 8 8a",
    ),
    (
        "1,4-benzodioxin|1,4-benzodioxine|benzo[b][1,4]dioxin|benzo[b][1,4]dioxine",
        "o1ccoc2ccccc12",
        "1 2 3 4 4a 5 6 7 8 8a",
    ),
    (
        "1,4-benzoxazine|benzo[b][1,4]oxazine",
        "o1Ccnc2ccccc12",
        "1 2 3 4 4a 5 6 7 8 8a",
    ),
    (
        "1,3-benzoxazine|benzo[e][1,3]oxazine",
        "o1Cncc2ccccc12",
        "1 2 3 4 4a 5 6 7 8 8a",
    ),
    (
        "3,1-benzoxazine|benzo[d][1,3]oxazine",
        "n1coCc2ccccc12",
        "1 2 3 4 4a 5 6 7 8 8a",
    ),
    (
        "1,4-benzothiazine|benzo[b][1,4]thiazine",
        "s1Ccnc2ccccc12",
        "1 2 3 4 4a 5 6 7 8 8a",
    ),
    (
        "pyrido[1,2-a]pyrimidine",
        "n1Cccn2ccccc12",
        "1 2 3 4 5 6 7 8 9 9a",
    ),
    (
        "1-benzazepine|benzo[b]azepine",
        "[nH]1ccccc2ccccc12",
        "1 2 3 4 5 5a 6 7 8 9 9a",
    ),
    (
        "1,4-benzodiazepine|benzo[e][1,4]diazepine",
        "[nH]1ccncc2ccccc12",
        "1 2 3 4 5 5a 6 7 8 9 9a",
    ),
    (
        "1,5-benzodiazepine|benzo[b][1,4]diazepine",
        "[nH]1cccnc2ccccc12",
        "1 2 3 4 5 5a 6 7 8 9 9a",
    ),
    ("indene", "C1ccc2ccccc12", "1 2 3 3a 4 5 6 7 7a"),
    ("azulene", "c1ccc2cccccc12", "1 2 3 3a 4 5 6 7 8 8a"),
    (
        "anthracene",
        "c1cccc2cc3ccccc3cc12",
        "1 2 3 4 4a 10 10a 5 6 7 8 8a 9 9a",
    ),
    (
        "phenanthrene",
        "c1cccc2c3ccccc3ccc12",
        "1 2 3 4 4a 4b 5 6 7 8 8a 9 10 10a",
    ),
    (
        "acridine",
        "c1cccc2nc3ccccc3cc12",
        "1 2 3 4 4a 10 10a 5 6 7 8 8a 9 9a",
    ),
    (
        "phenazine",
        "c1cccc2nc3ccccc3nc12",
        "1 2 3 4 4a 5 5a 6 7 8 9 9a 10 10a",
    ),
    (
        "phenothiazine",
        "c1cccc2sc3ccccc3[nH]c12",
        "1 2 3 4 4a 5 5a 6 7 8 9 9a 10 10a",
    ),
    (
        "phenoxazine",
        "c1cccc2oc3ccccc3[nH]c12",
        "1 2 3 4 4a 5 5a 6 7 8 9 9a 10 10a",
    ),
    (
        "xanthene",
        "c1cccc2oc3ccccc3Cc12",
        "1 2 3 4 4a 10 10a 5 6 7 8 8a 9 9a",
    ),
    (
        "thioxanthene",
        "c1cccc2sc3ccccc3Cc12",
        "1 2 3 4 4a 10 10a 5 6 7 8 8a 9 9a",
    ),
    (
        "carbazole",
        "c1cccc2c3ccccc3[nH]c12",
        "1 2 3 4 4a 4b 5 6 7 8 8a 9 9a",
    ),
    (
        "pyrido[3,4-b]indole|beta-carboline",
        "c1nccc2c3ccccc3[nH]c12",
        "1 2 3 4 4a 4b 5 6 7 8 8a 9 9a",
    ),
    (
        "fluorene",
        "c1cccc2c3ccccc3Cc12",
        "1 2 3 4 4a 4b 5 6 7 8 8a 9 9a",
    ),
    (
        "dibenzofuran|dibenzo[b,d]furan",
        "c1cccc2oc3ccccc3c12",
        "1 2 3 4 4a 5 5a 6 7 8 9 9a 9b",
    ),
    (
        "dibenzothiophene|dibenzo[b,d]thiophene",
        "c1cccc2sc3ccccc3c12",
        "1 2 3 4 4a 5 5a 6 7 8 9 9a 9b",
    ),
    (
        "dibenzo[b,f]azepine|dibenz[b,f]azepine",
        "c1cccc2[nH]c3ccccc3ccc12",
        "1 2 3 4 4a 5 5a 6 7 8 9 9a 10 11 11a",
    ),
    (
        "benzo[b][1]benzazepine",
        "c1cccc2ccc3ccccc3[nH]c12",
        "1 2 3 4 4a 5 6 6a 7 8 9 10 10a 11 11a",
    ),
    (
        "acenaphthylene",
        "c1cc2cccc3cccc1c23",
        "1 2 2a 3 4 5 5a 6 7 8 8a 8b",
    ),
    (
        "pyrene",
        "c1ccc2ccc3cccc4ccc1c2c34",
        "1 2 3 3a 4 5 5a 6 7 8 8a 9 10 10a 10b 10c",
    ),
    (
        "chrysene",
        "c1cccc2c3ccc4ccccc4c3ccc12",
        "1 2 3 4 4a 4b 5 6 6a 7 8 9 10 10a 10b 11 12 12a",
    ),
    (
        "triphenylene",
        "c1cccc2c3ccccc3c3ccccc3c12",
        "1 2 3 4 4a 4b 5 6 7 8 8a 8b 9 10 11 12 12a 12b",
    ),
    (
        "1,10-phenanthroline",
        "n1cccc2ccc3cccnc3c12",
        "1 2 3 4 4a 5 6 6a 7 8 9 10 10a 10b",
    ),
];

/// Ring parents with fixed bonds: `(names, SMILES, locants)`.
const FIXED_RINGS: &[(&str, &str, &str)] = &[
    ("aziridine", "N1CC1", "1 2 3"),
    ("oxirane", "O1CC1", "1 2 3"),
    ("thiirane", "S1CC1", "1 2 3"),
    ("azetidine", "N1CCC1", "1 2 3 4"),
    ("oxetane", "O1CCC1", "1 2 3 4"),
    ("thietane", "S1CCC1", "1 2 3 4"),
    ("pyrrolidine", "N1CCCC1", "1 2 3 4 5"),
    ("oxolane", "O1CCCC1", "1 2 3 4 5"),
    ("thiolane", "S1CCCC1", "1 2 3 4 5"),
    ("imidazolidine", "N1CNCC1", "1 2 3 4 5"),
    ("pyrazolidine", "N1NCCC1", "1 2 3 4 5"),
    ("1,3-oxazolidine|oxazolidine", "O1CNCC1", "1 2 3 4 5"),
    ("1,3-thiazolidine|thiazolidine", "S1CNCC1", "1 2 3 4 5"),
    ("1,2-oxazolidine|isoxazolidine", "O1NCCC1", "1 2 3 4 5"),
    ("1,3-dioxolane", "O1COCC1", "1 2 3 4 5"),
    ("1,3-dithiolane", "S1CSCC1", "1 2 3 4 5"),
    ("1,3-oxathiolane", "O1CSCC1", "1 2 3 4 5"),
    ("1,3,2-dioxaborolane", "O1BOCC1", "1 2 3 4 5"),
    ("1,3,2-dioxaborinane", "O1BOCCC1", "1 2 3 4 5 6"),
    ("piperidine", "N1CCCCC1", "1 2 3 4 5 6"),
    ("piperazine", "N1CCNCC1", "1 2 3 4 5 6"),
    ("morpholine", "O1CCNCC1", "1 2 3 4 5 6"),
    ("thiomorpholine", "S1CCNCC1", "1 2 3 4 5 6"),
    ("oxane", "O1CCCCC1", "1 2 3 4 5 6"),
    ("thiane", "S1CCCCC1", "1 2 3 4 5 6"),
    ("1,3-diazinane", "N1CNCCC1", "1 2 3 4 5 6"),
    ("1,3-dioxane", "O1COCCC1", "1 2 3 4 5 6"),
    ("1,4-dioxane", "O1CCOCC1", "1 2 3 4 5 6"),
    ("1,3-dithiane", "S1CSCCC1", "1 2 3 4 5 6"),
    ("1,4-dithiane", "S1CCSCC1", "1 2 3 4 5 6"),
    ("1,3-oxazinane", "O1CNCCC1", "1 2 3 4 5 6"),
    ("1,4-oxathiane", "O1CCSCC1", "1 2 3 4 5 6"),
    ("1,3,5-trioxane", "O1COCOC1", "1 2 3 4 5 6"),
    ("1,3,5-trithiane", "S1CSCSC1", "1 2 3 4 5 6"),
    ("1,3,5-triazinane", "N1CNCNC1", "1 2 3 4 5 6"),
    ("azepane", "N1CCCCCC1", "1 2 3 4 5 6 7"),
    ("oxepane", "O1CCCCCC1", "1 2 3 4 5 6 7"),
    ("1,4-diazepane", "N1CCNCCC1", "1 2 3 4 5 6 7"),
    ("1,4-oxazepane", "O1CCNCCC1", "1 2 3 4 5 6 7"),
    ("azocane", "N1CCCCCCC1", "1 2 3 4 5 6 7 8"),
    ("indane|indan", "C1CCc2ccccc12", "1 2 3 3a 4 5 6 7 7a"),
    ("tetralin", "C1CCCc2ccccc12", "1 2 3 4 4a 5 6 7 8 8a"),
    ("indoline", "N1CCc2ccccc12", "1 2 3 3a 4 5 6 7 7a"),
    ("isoindoline", "C1NCc2ccccc12", "1 2 3 3a 4 5 6 7 7a"),
    (
        "chroman|chromane",
        "O1CCCc2ccccc12",
        "1 2 3 4 4a 5 6 7 8 8a",
    ),
    (
        "isochroman|isochromane",
        "C1OCCc2ccccc12",
        "1 2 3 4 4a 5 6 7 8 8a",
    ),
    (
        "acenaphthene",
        "C1Cc2cccc3cccc1c23",
        "1 2 2a 3 4 5 5a 6 7 8 8a 8b",
    ),
    (
        "biphenyl|1,1'-biphenyl|[1,1'-biphenyl]",
        "c1(-c2ccccc2)ccccc1",
        "1 1' 2' 3' 4' 5' 6' 2 3 4 5 6",
    ),
    (
        "2,2'-bipyridine|2,2'-bipyridyl",
        "n1c(-c2ncccc2)cccc1",
        "1 2 2' 1' 6' 5' 4' 3' 3 4 5 6",
    ),
    (
        "4,4'-bipyridine|4,4'-bipyridyl",
        "n1ccc(-c2ccncc2)cc1",
        "1 2 3 4 4' 3' 2' 1' 6' 5' 5 6",
    ),
    ("adamantane", "C12CC3CC(C1)CC(C2)C3", "1 2 3 4 5 9 6 7 8 10"),
    ("quinuclidine", "N12CCC(CC1)CC2", "1 2 3 4 5 6 7 8"),
    ("toluene", "Cc1ccccc1", "alpha 1 2 3 4 5 6"),
];

/// Semi-systematic polycyclic ring names accepted by the parser (the generator emits systematic
/// von Baeyer or hydrogenated fused-ring IUPAC names).
const PARSER_RINGS: &[(&str, &str, &str)] = &[
    ("norbornane", "C12CCC(C1)CC2", "1 2 3 4 7 5 6"),
    (
        "norbornene|norborn-2-ene|2-norbornene",
        "C12C=CC(C1)CC2",
        "1 2 3 4 7 5 6",
    ),
    ("decalin", "C1CCCC2CCCCC12", "1 2 3 4 4a 5 6 7 8 8a"),
    ("hydrindane", "C1CCC2CCCCC12", "1 2 3 3a 4 5 6 7 7a"),
    ("tropane", "CN1C2CCC1CCC2", "- 8 1 7 6 5 4 3 2"),
    ("nortropane", "N1C2CCC1CCC2", "8|n 1 7 6 5 4 3 2"),
];

/// Irregular radical names of ring parents: `(radical, ring name)`; they need a locant.
const RING_RADICALS: &[(&str, &str)] = &[
    ("naphthyl", "naphthalene"),
    ("anthryl", "anthracene"),
    ("phenanthryl", "phenanthrene"),
    ("pyridyl", "pyridine"),
    ("pyrimidyl", "pyrimidine"),
    ("quinolyl", "quinoline"),
    ("isoquinolyl", "isoquinoline"),
    ("thienyl", "thiophene"),
    ("furyl", "furan"),
    ("piperidyl", "piperidine"),
    ("biphenylyl", "biphenyl"),
    ("fluorenyl", "fluorene"),
    ("adamantyl", "adamantane"),
    ("norbornyl", "norbornane"),
];

const STEMS: &[(&str, usize)] = &[
    ("meth", 1),
    ("eth", 2),
    ("prop", 3),
    ("but", 4),
    ("pent", 5),
    ("hex", 6),
    ("hept", 7),
    ("oct", 8),
    ("non", 9),
    ("dec", 10),
    ("undec", 11),
    ("dodec", 12),
    ("tridec", 13),
    ("tetradec", 14),
    ("pentadec", 15),
    ("hexadec", 16),
    ("heptadec", 17),
    ("octadec", 18),
    ("nonadec", 19),
    ("icos", 20),
    ("eicos", 20),
    ("henicos", 21),
    ("heneicos", 21),
    ("docos", 22),
    ("tricos", 23),
    ("tetracos", 24),
    ("pentacos", 25),
    ("hexacos", 26),
    ("heptacos", 27),
    ("octacos", 28),
    ("nonacos", 29),
    ("triacont", 30),
];

const MULTIPLIERS: &[(&str, usize)] = &[
    ("di", 2),
    ("tri", 3),
    ("tetra", 4),
    ("penta", 5),
    ("hexa", 6),
    ("hepta", 7),
    ("octa", 8),
    ("nona", 9),
    ("deca", 10),
    ("undeca", 11),
    ("dodeca", 12),
    ("trideca", 13),
    ("tetradeca", 14),
    ("pentadeca", 15),
    ("hexadeca", 16),
    ("heptadeca", 17),
    ("octadeca", 18),
    ("nonadeca", 19),
    ("icosa", 20),
    ("henicosa", 21),
    ("bis", 2),
    ("tris", 3),
    ("tetrakis", 4),
    ("tetr", 4),
    ("pent", 5),
    ("hex", 6),
];

/// What a suffix does to the parent.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Suffix {
    /// Oxidized carbon ending; `bool` is `true` for the `carbo-` forms that add the carbon.
    Acyl(AcylEnd, bool),
    /// `=X` or `-X` on the locant atom.
    Atom(u8, u8),
    Imine,
    Yl,
    Ylidene,
    /// `-S(=O)2-`, `-S(=O)-`, `-P(=O)(O)-`, `-B(O)-` acids and derivatives.
    HeteroAcid(HeteroAcid, AcylEnd),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum AcylEnd {
    Acid,
    Anion,
    Acyl,
    Amide,
    Amido,
    Nitrile,
    Aldehyde,
    Hydrazide,
    Amidine,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum HeteroAcid {
    Sulfonic,
    Sulfinic,
    Phosphonic,
    Boronic,
}

const SUFFIXES: &[(&str, Suffix)] = &[
    ("carboxylic acid", Suffix::Acyl(AcylEnd::Acid, true)),
    ("carboxylate", Suffix::Acyl(AcylEnd::Anion, true)),
    ("carbonyl", Suffix::Acyl(AcylEnd::Acyl, true)),
    ("carboxamide", Suffix::Acyl(AcylEnd::Amide, true)),
    ("carboxamido", Suffix::Acyl(AcylEnd::Amido, true)),
    ("carbonitrile", Suffix::Acyl(AcylEnd::Nitrile, true)),
    ("carbaldehyde", Suffix::Acyl(AcylEnd::Aldehyde, true)),
    ("carboxaldehyde", Suffix::Acyl(AcylEnd::Aldehyde, true)),
    ("carbohydrazide", Suffix::Acyl(AcylEnd::Hydrazide, true)),
    ("carboximidamide", Suffix::Acyl(AcylEnd::Amidine, true)),
    ("oic acid", Suffix::Acyl(AcylEnd::Acid, false)),
    ("oate", Suffix::Acyl(AcylEnd::Anion, false)),
    ("oyl", Suffix::Acyl(AcylEnd::Acyl, false)),
    ("amide", Suffix::Acyl(AcylEnd::Amide, false)),
    ("amido", Suffix::Acyl(AcylEnd::Amido, false)),
    ("nitrile", Suffix::Acyl(AcylEnd::Nitrile, false)),
    ("al", Suffix::Acyl(AcylEnd::Aldehyde, false)),
    ("hydrazide", Suffix::Acyl(AcylEnd::Hydrazide, false)),
    ("ohydrazide", Suffix::Acyl(AcylEnd::Hydrazide, false)),
    ("imidamide", Suffix::Acyl(AcylEnd::Amidine, false)),
    (
        "sulfonic acid",
        Suffix::HeteroAcid(HeteroAcid::Sulfonic, AcylEnd::Acid),
    ),
    (
        "sulfonate",
        Suffix::HeteroAcid(HeteroAcid::Sulfonic, AcylEnd::Anion),
    ),
    (
        "sulfonyl",
        Suffix::HeteroAcid(HeteroAcid::Sulfonic, AcylEnd::Acyl),
    ),
    (
        "sulfonamide",
        Suffix::HeteroAcid(HeteroAcid::Sulfonic, AcylEnd::Amide),
    ),
    (
        "sulfonamido",
        Suffix::HeteroAcid(HeteroAcid::Sulfonic, AcylEnd::Amido),
    ),
    (
        "sulfonohydrazide",
        Suffix::HeteroAcid(HeteroAcid::Sulfonic, AcylEnd::Hydrazide),
    ),
    (
        "sulfinic acid",
        Suffix::HeteroAcid(HeteroAcid::Sulfinic, AcylEnd::Acid),
    ),
    (
        "sulfinate",
        Suffix::HeteroAcid(HeteroAcid::Sulfinic, AcylEnd::Anion),
    ),
    (
        "sulfinyl",
        Suffix::HeteroAcid(HeteroAcid::Sulfinic, AcylEnd::Acyl),
    ),
    (
        "sulfinamide",
        Suffix::HeteroAcid(HeteroAcid::Sulfinic, AcylEnd::Amide),
    ),
    (
        "phosphonic acid",
        Suffix::HeteroAcid(HeteroAcid::Phosphonic, AcylEnd::Acid),
    ),
    (
        "phosphonate",
        Suffix::HeteroAcid(HeteroAcid::Phosphonic, AcylEnd::Anion),
    ),
    (
        "boronic acid",
        Suffix::HeteroAcid(HeteroAcid::Boronic, AcylEnd::Acid),
    ),
    (
        "boronate",
        Suffix::HeteroAcid(HeteroAcid::Boronic, AcylEnd::Anion),
    ),
    ("ol", Suffix::Atom(O, 1)),
    ("thiol", Suffix::Atom(S, 1)),
    ("amine", Suffix::Atom(N, 1)),
    ("one", Suffix::Atom(O, 2)),
    ("thione", Suffix::Atom(S, 2)),
    ("imine", Suffix::Imine),
    ("yl", Suffix::Yl),
    ("ylidene", Suffix::Ylidene),
];

/// Splits `a|b|c` name lists and yields those that `text` starts with.
fn matching<'a>(names: &'a str, text: &'a str) -> impl Iterator<Item = &'a str> {
    names.split('|').filter(move |n| text.starts_with(n))
}

// --- grammar ----------------------------------------------------------------------------------

/// Reads `2,4-`, `N,N'-`, `4a-`, `ortho-`...; returns the locants and the position after them.
/// The terminating hyphen is required unless a parenthesis follows (`2(1H)-one`).
fn read_locants(s: &str, at: usize) -> Option<(Vec<String>, usize)> {
    let bytes = s.as_bytes();
    let mut pos = at;
    let mut out = Vec::new();
    loop {
        let start = pos;
        for word in ["alpha", "beta", "gamma", "omega", "ortho", "meta", "para"] {
            if s[pos..].starts_with(word) {
                pos += word.len();
                break;
            }
        }
        if pos == start {
            while bytes.get(pos).is_some_and(u8::is_ascii_digit) {
                pos += 1;
            }
            if pos > start {
                // Fusion letters (`4a`), but not indicated hydrogen (`4h`).
                if bytes.get(pos).is_some_and(|c| (b'a'..=b'd').contains(c))
                    && bytes
                        .get(pos + 1)
                        .is_none_or(|c| matches!(c, b',' | b'-' | b'\'' | b'('))
                {
                    pos += 1;
                }
            } else if bytes
                .get(pos)
                .is_some_and(|c| matches!(c, b'n' | b'o' | b'm' | b'p' | b's'))
            {
                pos += 1;
                if bytes[start] == b'n' {
                    while bytes.get(pos).is_some_and(u8::is_ascii_digit) {
                        pos += 1;
                    }
                }
            } else {
                return None;
            }
        }
        while bytes.get(pos) == Some(&b'\'') {
            pos += 1;
        }
        out.push(s[start..pos].to_owned());
        match bytes.get(pos) {
            Some(b',') => pos += 1,
            Some(b'-') => return Some((out, pos + 1)),
            Some(b'(') => return Some((out, pos)),
            _ => return None,
        }
    }
}

/// Reads `6-n-` or `1-n,4-n-` as `n6` or `n1`, `n4`.
fn read_nitrogen_locants(s: &str, at: usize) -> Option<(Vec<String>, usize)> {
    let mut out = Vec::new();
    let mut pos = at;
    loop {
        let digits = s[pos..].bytes().take_while(u8::is_ascii_digit).count();
        let rest = s[pos + digits..].strip_prefix("-n")?;
        if digits == 0 {
            return None;
        }
        out.push(format!("n{}", &s[pos..pos + digits]));
        pos += digits + 3;
        match rest.bytes().next()? {
            b',' => {}
            b'-' => return Some((out, pos)),
            _ => return None,
        }
    }
}

/// Reads `1h-`, `2h,4h-` or, in parentheses, `(1h)-`.
fn read_indicated(s: &str, at: usize) -> Option<(Vec<String>, usize)> {
    let bytes = s.as_bytes();
    let bracketed = bytes.get(at) == Some(&b'(');
    let mut pos = at + usize::from(bracketed);
    let mut out = Vec::new();
    loop {
        let start = pos;
        while bytes.get(pos).is_some_and(u8::is_ascii_digit) {
            pos += 1;
        }
        if pos == start {
            return None;
        }
        if bytes.get(pos).is_some_and(|c| (b'a'..=b'd').contains(c)) {
            pos += 1;
        }
        out.push(s[start..pos].to_owned());
        if bytes.get(pos) != Some(&b'h') {
            return None;
        }
        pos += 1;
        match bytes.get(pos) {
            Some(b',') => pos += 1,
            Some(b')') if bracketed => {
                pos += 1;
                return Some((out, pos + usize::from(bytes.get(pos) == Some(&b'-'))));
            }
            Some(b'-') if !bracketed => return Some((out, pos + 1)),
            _ => return None,
        }
    }
}

/// End of the bracket group opening at `at`.
fn matching_bracket(s: &str, at: usize) -> Option<usize> {
    let mut stack = Vec::new();
    for (i, c) in s.bytes().enumerate().skip(at) {
        match c {
            b'(' => stack.push(b')'),
            b'[' => stack.push(b']'),
            b'{' => stack.push(b'}'),
            b')' | b']' | b'}' => {
                if stack.pop() != Some(c) {
                    return None;
                }
                if stack.is_empty() {
                    return Some(i);
                }
            }
            _ => {}
        }
    }
    None
}

/// Every reading of a multiplier at `at`, including none.
fn multipliers(s: &str, at: usize) -> impl Iterator<Item = (Option<usize>, usize)> {
    let text = s[at..].to_owned();
    std::iter::once((None, at)).chain(
        MULTIPLIERS
            .iter()
            // `pentadecyl` is a C15 chain, not five decyl groups.
            .filter(move |(m, _)| {
                text.starts_with(m)
                    && !STEMS.iter().any(|(stem, _)| {
                        stem.len() > m.len() && stem.starts_with(m) && text.starts_with(stem)
                    })
            })
            .map(move |&(m, n)| (Some(n), at + m.len())),
    )
}

/// Leading stereodescriptors of a name part: `(position after them, descriptors, racemic)`.
struct StereoPrefix {
    end: usize,
    marks: Vec<(Option<String>, u8)>,
}

fn read_stereo(s: &str) -> Option<StereoPrefix> {
    let mut out = StereoPrefix {
        end: 0,
        marks: Vec::new(),
    };
    loop {
        let rest = &s[out.end..];
        if let Some(r) = rest
            .strip_prefix("cis-")
            .or_else(|| rest.strip_prefix("trans-"))
        {
            let kind = if rest.starts_with("cis") { b'c' } else { b't' };
            out.marks.push((None, kind));
            out.end = s.len() - r.len();
            continue;
        }
        let racemic = ["(+-)-", "(+/-)-", "rac-", "dl-", "(rs)-", "(±)-"]
            .iter()
            .find(|p| rest.starts_with(**p));
        if let Some(p) = racemic {
            out.end += p.len();
            continue;
        }
        // An optical-rotation sign is redundant next to R/S and meaningless without it.
        if rest.starts_with("(+)-") || rest.starts_with("(-)-") {
            let has_label = out.marks.iter().any(|m| matches!(m.1, b'R' | b'S'))
                || rest[4..].starts_with('(')
                    && rest[4..].find(')').is_some_and(|e| {
                        rest[5..4 + e]
                            .bytes()
                            .all(|c| c.is_ascii_digit() || b"rs,".contains(&c))
                    });
            if !has_label {
                return None;
            }
            out.end += 4;
            continue;
        }
        let close = if rest.starts_with('(') {
            rest.find(')')
        } else {
            None
        };
        let Some(close) = close else {
            return Some(out);
        };
        let inner = &rest[1..close];
        let mut marks = Vec::new();
        for item in inner.split(',') {
            let Some(kind @ (b'r' | b's' | b'e' | b'z')) = item.bytes().last() else {
                return Some(out);
            };
            let locant = &item[..item.len() - 1];
            let digits = locant.bytes().take_while(u8::is_ascii_digit).count();
            let tail = locant[digits..].trim_end_matches('\'');
            if (digits == 0 && !locant.is_empty())
                || !(tail.is_empty()
                    || (tail.len() == 1 && (b'a'..=b'd').contains(&tail.as_bytes()[0])))
            {
                return Some(out);
            }
            marks.push((
                (!locant.is_empty()).then(|| locant.to_owned()),
                kind.to_ascii_uppercase(),
            ));
        }
        out.marks.extend(marks);
        out.end += close + 1;
        if s[out.end..].starts_with('-') {
            out.end += 1;
        }
    }
}

#[derive(Clone, Debug)]
enum GroupKind {
    Substituent(Frag),
    /// `oxo`, `methylidene`, ... on one atom.
    Ylidene(Frag),
    /// Two attachment points.
    Bridge(Frag),
    Hydro,
    /// `perfluoro` and friends.
    Per(u8),
    Indicated,
}

/// One cited prefix.
#[derive(Clone, Debug)]
struct Group {
    locants: Vec<String>,
    count: usize,
    bracketed: bool,
    /// Written after a hyphen, so it does not continue the previous prefix.
    separate: bool,
    kind: GroupKind,
}

impl Group {
    /// A single unbracketed carbon radical that can carry the prefixes in front of it.
    fn is_host(&self) -> bool {
        matches!(&self.kind, GroupKind::Substituent(f) | GroupKind::Ylidene(f)
            if self.locants.is_empty() && self.count == 1 && !self.bracketed && !f.loc.is_empty()
                && f.mol.atoms.iter().any(|a| a.z == C))
    }

    fn is_plain_alkyl(&self) -> bool {
        matches!(&self.kind, GroupKind::Substituent(f)
            if f.mol.atoms.iter().all(|a| a.z == C && !a.arom)
                && f.mol.bonds.len() + 1 == f.mol.atoms.len()
                && f.mol.bonds.iter().all(|b| b.order == 1))
    }

    /// Attached through a saturated chain carbon.
    fn is_alkyl_like(&self) -> bool {
        matches!(&self.kind, GroupKind::Substituent(f) if f.open.first().is_some_and(|&(x, _)| {
            f.mol.atoms[x].z == C
                && f.mol.neighbors(x).all(|(_, o)| o == 1)
                && !f.mol.small_rings(8).iter().any(|r| r.contains(&x))
        }))
    }

    /// Whether this prefix belongs to the unlocated radical written directly after it, as in
    /// `phenylmethyl`, rather than being a neighbor of it, as in `ethylmethylamine`.
    fn nests_into(&self, next: &Self) -> bool {
        next.is_host()
            && !next.separate
            && !self.is_plain_alkyl()
            && !(self.is_alkyl_like() && next.is_alkyl_like())
    }
}

struct Base {
    frag: Frag,
    kind: Kind,
    end: usize,
    /// The cited leading locant was used for the free valence of a ring radical.
    ring_radical: bool,
}

/// Work limit shared by one top-level parse.
struct NameParser {
    budget: std::cell::Cell<usize>,
    memo: std::cell::RefCell<HashMap<(String, Kind), Option<Frag>>>,
}

/// Parses a complete name into a finished molecule.
fn parse_systematic(name: &str) -> Option<Mol> {
    if name.len() > MAX_NAME_BYTES {
        return None;
    }
    // Lower-case `n-butyl` is the unbranched radical; `N-butyl` is a locant.
    let mut name = name.to_owned();
    for alkyl in [
        "propyl", "butyl", "pentyl", "hexyl", "heptyl", "octyl", "decyl", "amyl",
    ] {
        let from = format!("n-{alkyl}");
        let mut at = 0;
        while let Some(i) = name[at..].find(&from).map(|i| i + at) {
            let starts_word = !name[..i].ends_with(|c: char| c.is_alphanumeric());
            if starts_word {
                name.insert_str(i + 1, "ormal");
            }
            at = i + from.len();
        }
    }
    let mut key = search_key(&name);
    for (from, to) in [
        ("α", "alpha"),
        ("β", "beta"),
        ("γ", "gamma"),
        ("ω", "omega"),
        ("sulph", "sulf"),
    ] {
        key = key.replace(from, to);
    }
    if key.contains("tricyclo[") {
        key = normalize_tricyclo_superscripts(&key);
    }
    if !key.is_ascii() && !key.starts_with("(±)") {
        return None;
    }
    let key = key.replace("(±)-", "(+-)-");
    if !key.is_ascii() || key.len() < 4 {
        return None;
    }
    let parser = NameParser {
        budget: std::cell::Cell::new(250_000),
        memo: std::cell::RefCell::new(HashMap::new()),
    };
    let mol = parser.name(&uninvert(&key)?)?.finish()?;
    // The written SMILES must describe the same molecule.
    let back = normalized(parse_smiles(&write_smiles(&mol))?);
    isomorphic(&mol, &back, StereoMode::Exact).then_some(mol)
}

/// `benzoic acid, 2-chloro-` -> `2-chlorobenzoic acid`.
fn uninvert(key: &str) -> Option<String> {
    let mut segments = key.split(", ");
    let parent = segments.next()?;
    let mut prefix = String::new();
    let mut ester = String::new();
    for s in segments {
        if s.ends_with('-') {
            prefix.insert_str(0, s);
        } else if s.ends_with(" ester") && ester.is_empty() {
            ester = format!(" {s}");
        } else {
            return None;
        }
    }
    Some(format!("{prefix}{parent}{ester}"))
}

/// Class names that take one radical per open valence: `(names, SMILES, atom)`.
const CLASS_WORDS: &[(&str, &str)] = &[
    ("fluoride", "F"),
    ("chloride", "Cl"),
    ("bromide", "Br"),
    ("iodide", "I"),
    ("cyanide", "C#N"),
    ("isocyanide", "[N+]#[C-]"),
    ("azide", "N=[N+]=[N-]"),
    ("isocyanate", "N=C=O"),
    ("isothiocyanate", "N=C=S"),
    ("thiocyanate", "SC#N"),
    ("cyanate", "OC#N"),
    ("alcohol", "O"),
    ("mercaptan", "S"),
    ("hydroperoxide", "OO"),
    ("amine", "N"),
];

/// Class names that join two radicals: `(name, SMILES, joined atoms)`.
const JOINING_WORDS: &[(&str, &str, [usize; 2])] = &[
    ("ether", "O", [0, 0]),
    ("ketone", "C=O", [0, 0]),
    ("sulfide", "S", [0, 0]),
    ("thioether", "S", [0, 0]),
    ("selenide", "[Se]", [0, 0]),
    ("sulfoxide", "S=O", [0, 0]),
    ("sulfone", "S(=O)=O", [0, 0]),
    ("disulfide", "SS", [0, 1]),
    ("diselenide", "[Se][Se]", [0, 1]),
    ("peroxide", "OO", [0, 1]),
];

/// Radicals that commonly end up glued to an ester name.
const ALKYL_WORDS: &[&str] = &[
    "methyl",
    "ethyl",
    "propyl",
    "isopropyl",
    "butyl",
    "isobutyl",
    "tert-butyl",
    "pentyl",
    "hexyl",
    "octyl",
    "vinyl",
    "allyl",
    "phenyl",
    "benzyl",
    "cyclohexyl",
];

impl NameParser {
    fn spend(&self, amount: usize) -> bool {
        let left = self.budget.get();
        self.budget.set(left.saturating_sub(amount));
        left > amount
    }

    fn name(&self, s: &str) -> Option<Frag> {
        for (word, acid, n) in [
            (" hydrochloride", "Cl", 1),
            (" monohydrochloride", "Cl", 1),
            (" dihydrochloride", "Cl", 2),
            (" hydrobromide", "Br", 1),
            (" hydroiodide", "I", 1),
        ] {
            if let Some(rest) = s.strip_suffix(word) {
                let mut frag = self.name(rest)?;
                for _ in 0..n {
                    frag.absorb(&Frag::new(acid, "-")?);
                }
                return Some(frag);
            }
        }
        self.unit(s, Kind::Molecule)
            .or_else(|| self.functional_class(s))
            .or_else(|| self.modified(s))
            .or_else(|| {
                // A bare anion such as `2-hydroxybenzoate`. `ethylacetate` is far more likely to be
                // a run-together ester than an anion, so it is not guessed at.
                let bare = s
                    .strip_prefix("di")
                    .or_else(|| s.strip_prefix("tri"))
                    .unwrap_or(s);
                let run_together = ALKYL_WORDS.iter().any(|w| {
                    bare.strip_prefix(w).is_some_and(|rest| {
                        let word = &s[..s.len() - rest.len()];
                        self.functional_class(&format!("{word} {rest}")).is_some()
                    })
                });
                if run_together {
                    return None;
                }
                let mut ion = self.unit(s, Kind::Anion)?;
                for (x, _) in std::mem::take(&mut ion.open) {
                    ion.mol.atoms[x].charge = -1;
                }
                Some(ion)
            })
    }

    /// Two-word names: esters, salts, halides, ethers, ketones, ...
    fn functional_class(&self, s: &str) -> Option<Frag> {
        let words = split_words(s);
        let (last, front) = words.split_last()?;
        if front.is_empty() {
            return None;
        }
        // Salts.
        let mut cations = Vec::new();
        let mut front = front;
        while let Some((first, rest)) = front.split_first() {
            let (count, name) = match first.strip_prefix("di") {
                Some(r) if r == "sodium" || r == "potassium" => (2, r),
                _ => (1, *first),
            };
            let z = match name {
                "lithium" => 3u8,
                "sodium" => 11,
                "potassium" => 19,
                _ => break,
            };
            cations.extend(std::iter::repeat_n(z, count));
            front = rest;
        }
        let radicals = |words: &[&str], total: usize| -> Option<Vec<Frag>> {
            let mut out = Vec::new();
            for w in words {
                let (frag, count) = self.word_radical(w, total)?;
                out.extend(std::iter::repeat_n(frag, count));
            }
            Some(out)
        };
        if let Some(anion) = self.unit(last, Kind::Anion) {
            let mut frag = anion;
            let open = std::mem::take(&mut frag.open);
            // `ethyl hydrogen malonate`
            let acidic: usize = front
                .iter()
                .map(|w| match *w {
                    "hydrogen" => 1,
                    "dihydrogen" => 2,
                    _ => 0,
                })
                .sum();
            let words: Vec<&str> = front
                .iter()
                .copied()
                .filter(|w| !w.ends_with("hydrogen"))
                .collect();
            let subs = if words.is_empty() {
                Vec::new()
            } else {
                radicals(&words, open.len())?
            };
            if subs.len() + cations.len() + acidic != open.len() {
                return None;
            }
            for (sub, &(x, _)) in subs.iter().zip(&open) {
                frag.join(&[x], sub)?;
            }
            for (z, &(x, _)) in cations.iter().zip(&open[subs.len()..]) {
                frag.mol.atoms[x].charge = -1;
                let mut ion = Atom::new(*z, 0);
                ion.charge = 1;
                frag.mol.add_atom(ion);
            }
            return Some(frag);
        }
        if !cations.is_empty() {
            return None;
        }
        if let Some(&(_, smiles)) = CLASS_WORDS
            .iter()
            .find(|(w, _)| w == last || last.strip_prefix("di") == Some(w))
        {
            let [word] = front else {
                return None;
            };
            // `tetrabutylammonium bromide`
            if matches!(*last, "fluoride" | "chloride" | "bromide" | "iodide")
                && let Some(mut salt) = self.unit(word, Kind::Molecule)
                && salt
                    .mol
                    .atoms
                    .iter()
                    .map(|a| i32::from(a.charge))
                    .sum::<i32>()
                    == 1
            {
                let mut ion = Frag::new(smiles, "-")?;
                ion.mol.atoms[0].charge = -1;
                salt.absorb(&ion);
                return Some(salt);
            }
            let mut frag = self.unit(word, Kind::Radical)?;
            let open = std::mem::take(&mut frag.open);
            if last.starts_with("di") && open.len() != 2 {
                return None;
            }
            for (x, order) in open {
                if order != 1 {
                    return None;
                }
                let mut piece = Frag::new(smiles, "-")?;
                piece.open.push((0, 1));
                frag.join(&[x], &piece)?;
            }
            return Some(frag);
        }
        if let Some(&(_, smiles, ends)) = JOINING_WORDS.iter().find(|(w, _, _)| w == last) {
            let subs = radicals(front, 2)?;
            if subs.len() != 2 {
                return None;
            }
            let mut frag = Frag::new(smiles, "-")?;
            for (sub, end) in subs.iter().zip(ends) {
                frag.join(&[end], sub)?;
            }
            return Some(frag);
        }
        None
    }

    /// `diethyl` -> (ethyl, 2). A multiplied radical fills every open valence.
    fn word_radical(&self, word: &str, total: usize) -> Option<(Frag, usize)> {
        for (count, pos) in multipliers(word, 0) {
            let count = count.unwrap_or(1);
            if count > total {
                continue;
            }
            let rest = &word[pos..];
            let inner = if rest.starts_with(['(', '['])
                && matching_bracket(rest, 0) == Some(rest.len() - 1)
            {
                &rest[1..rest.len() - 1]
            } else {
                rest
            };
            if let Some(f) = self
                .unit(inner, Kind::Radical)
                .filter(|f| f.open.len() == 1 && f.open[0].1 == 1)
            {
                return Some((f, count));
            }
        }
        None
    }

    /// Names that modify a complete one: anhydrides, oxides, oximes, `... acid methyl ester`.
    fn modified(&self, s: &str) -> Option<Frag> {
        let (left, word) = s.rsplit_once(' ')?;
        match word {
            "anhydride" => {
                let acid = self.unit(&format!("{left} acid"), Kind::Molecule)?;
                match acid.acid[..] {
                    [(c, o)] => {
                        let mut frag = acid.clone();
                        let off = frag.absorb(&acid);
                        frag.drop_atom_after_bonding(o, c + off, o + off)
                    }
                    [(_, o1), (c2, o2)] => acid.clone().drop_atom_after_bonding(o1, c2, o2),
                    _ => None,
                }
            }
            "ester" => {
                let (acid, radical) = left.split_once(" acid ")?;
                let mut frag = self.unit(&format!("{acid} acid"), Kind::Molecule)?;
                if radical == "pinacol" {
                    let [(b, o1), (b2, o2)] = frag.acid[..] else {
                        return None;
                    };
                    if b != b2 {
                        return None;
                    }
                    let c1 = frag.add(o1, C, 1);
                    let c2 = frag.add(o2, C, 1);
                    frag.mol.add_bond(c1, c2, 1);
                    for c in [c1, c1, c2, c2] {
                        frag.add(c, C, 1);
                    }
                    return Some(frag);
                }
                let sites = frag.acid.clone();
                let (sub, count) = self.word_radical(radical, sites.len())?;
                if count != sites.len() {
                    return None;
                }
                for (_, o) in sites {
                    frag.join(&[o], &sub)?;
                }
                Some(frag)
            }
            "oxime" => {
                let mut frag = self.unit(left, Kind::Molecule)?;
                let carbonyl: Vec<usize> = (0..frag.mol.atoms.len())
                    .filter(|&x| {
                        frag.mol.atoms[x].z == O
                            && frag.mol.neighbors(x).any(|(c, o)| {
                                o == 2
                                    && frag.mol.atoms[c].z == C
                                    && frag
                                        .mol
                                        .neighbors(c)
                                        .all(|(y, _)| y == x || frag.mol.atoms[y].z == C)
                            })
                    })
                    .collect();
                let [x] = carbonyl[..] else {
                    return None;
                };
                frag.mol.atoms[x].z = N;
                frag.add(x, O, 1);
                Some(frag)
            }
            _ => {
                let (locants, count) = match word.strip_suffix("oxide")? {
                    "" => (None, 1),
                    "di" => (None, 2),
                    prefix => {
                        let (l, end) = read_locants(prefix, 0)?;
                        let count = match &prefix[end..] {
                            "" => 1,
                            "di" => 2,
                            _ => return None,
                        };
                        (Some(l), count)
                    }
                };
                let mut frag = self.unit(left, Kind::Molecule)?;
                let hetero: Vec<usize> = (0..frag.mol.atoms.len())
                    .filter(|&x| match frag.mol.atoms[x].z {
                        S => frag.mol.degree(x) == 2 && frag.sigma_valence(x) == 2,
                        P => frag.mol.degree(x) == 3,
                        N => {
                            frag.mol.atoms[x].arom
                                || frag.mol.degree(x) == 3
                                || frag.mol.neighbors(x).any(|(_, o)| o == 2)
                        }
                        _ => false,
                    })
                    .collect();
                let targets: Vec<usize> = match &locants {
                    Some(l) if l.len() == count && l.iter().all(|l| l == "n") => {
                        let n: Vec<usize> = hetero
                            .iter()
                            .copied()
                            .filter(|&x| frag.mol.atoms[x].z == N)
                            .collect();
                        (n.len() == count).then_some(n)?
                    }
                    Some(l) if l.len() == count => {
                        l.iter().map(|l| frag.find(l)).collect::<Option<_>>()?
                    }
                    None if hetero.len() == 1 => vec![hetero[0]; count],
                    _ => return None,
                };
                for x in targets {
                    if !hetero.contains(&x) {
                        return None;
                    }
                    if frag.mol.atoms[x].z == N {
                        let o = frag.add(x, O, 1);
                        frag.mol.atoms[o].charge = -1;
                        frag.mol.atoms[x].charge = 1;
                    } else {
                        frag.add(x, O, 2);
                    }
                }
                Some(frag)
            }
        }
    }

    /// One word (or bracket content) consisting of prefixes and a parent.
    fn unit(&self, s: &str, want: Kind) -> Option<Frag> {
        let key = (s.to_owned(), want);
        if let Some(hit) = self.memo.borrow().get(&key) {
            return hit.clone();
        }
        let result = self.unit_uncached(s, want);
        self.memo.borrow_mut().insert(key, result.clone());
        result
    }

    fn unit_uncached(&self, s: &str, want: Kind) -> Option<Frag> {
        let stereo = read_stereo(s)?;
        let body = &s[stereo.end..];
        let mut found: Vec<Frag> = Vec::new();
        self.search(body, 0, &mut Vec::new(), want, &mut found);
        if self.budget.get() == 0 {
            return None;
        }
        let first = found.first()?;
        if !found[1..].iter().all(|f| f.same_as(first)) {
            return None;
        }
        let mut frag = first.clone();
        for (locant, kind) in stereo.marks {
            let among = match &locant {
                Some(l) => {
                    let x = frag.find(l)?;
                    if matches!(kind, b'E' | b'Z') {
                        // The double bond that starts here: prefer the higher-numbered partner.
                        let next = l
                            .parse::<usize>()
                            .ok()
                            .and_then(|n| frag.find(&(n + 1).to_string()));
                        match next {
                            Some(y) if frag.mol.order_between(x, y) == 2 => vec![x, y],
                            _ => vec![x],
                        }
                    } else {
                        vec![x]
                    }
                }
                // Outside brackets the descriptor may refer to any part of the name.
                None if want == Kind::Radical => (0..frag.mol.atoms.len()).collect(),
                None => Vec::new(),
            };
            let located = locant.is_some() && among.len() == 1;
            frag.marks.push(StereoMark {
                among,
                located,
                kind,
            });
        }
        Some(frag)
    }

    fn search(
        &self,
        s: &str,
        pos: usize,
        groups: &mut Vec<Group>,
        want: Kind,
        found: &mut Vec<Frag>,
    ) {
        if pos >= s.len() || groups.len() > 36 || found.len() > 12 || !self.spend(1) {
            return;
        }
        for base in self.bases(s, pos, groups.is_empty()) {
            if base.end == s.len()
                && base.kind == want
                && let Some(frag) = self.assemble(base.frag, groups)
            {
                found.push(frag);
            }
        }
        for (group, end) in self.groups(s, pos) {
            let next = end + usize::from(s[end..].starts_with('-'));
            let linked = if s[..pos].ends_with('-') {
                None
            } else {
                groups.last().and_then(|p| self.link(p, &group))
            };
            // `methyl` + `thio` -> `methylthio`
            if let Some(joined) = linked
                && let Some(previous) = groups.pop()
            {
                groups.push(joined);
                self.search(s, next, groups, want, found);
                groups.pop();
                groups.push(previous);
                continue;
            }
            if matches!(&group.kind, GroupKind::Substituent(f) | GroupKind::Ylidene(f) if f.need > 0)
            {
                continue;
            }
            // `1h-indol-3-yl` + `methyl`: hydrogen positions belong to the ring radical.
            if let Some((state, ring)) = hydrogenated_ring(groups, &group) {
                let held = groups.split_off(state);
                groups.push(ring);
                self.search(s, next, groups, want, found);
                groups.truncate(state);
                groups.extend(held);
                continue;
            }
            // `3-phenylmethoxy`: position 3 of the parent carries the whole group.
            if let Some(joined) = groups.last().and_then(|p| self.nest_located(p, &group))
                && let Some(previous) = groups.pop()
            {
                groups.push(joined);
                self.search(s, next, groups, want, found);
                groups.pop();
                groups.push(previous);
            }
            groups.push(group);
            self.search(s, next, groups, want, found);
            groups.pop();
        }
    }

    /// Joins an unhyphenated prefix onto the linking group after it.
    fn link(&self, left: &Group, link: &Group) -> Option<Group> {
        // `benzylidene` + `amino` fills both hydrogens at once.
        let (sub, width) = match &left.kind {
            GroupKind::Substituent(sub) => (sub, 1),
            GroupKind::Ylidene(sub) if left.count == 1 => (sub, 2),
            _ => return None,
        };
        let (GroupKind::Substituent(center) | GroupKind::Ylidene(center)) = &link.kind else {
            return None;
        };
        let x = center.link?;
        if link.bracketed || !link.locants.is_empty() || link.count != 1 {
            return None;
        }
        let used = if left.count > 1 && left.locants.len() <= 1 {
            left.count
        } else {
            1
        };
        if left.count > 1 && used == 1
            || used * width > center.capacity(x)
            || center.need > used * width
        {
            return None;
        }
        let mut frag = center.clone();
        frag.need = 0;
        frag.link = None;
        frag.slots.clear();
        let mut off = 0;
        for _ in 0..used {
            off = frag.join(&[x], sub)?;
        }
        if used == 1 {
            // `4-chlorophenylthio`: the ring keeps its numbering.
            frag.loc.retain(|(l, _)| l == "n");
            frag.loc
                .extend(sub.loc.iter().map(|(l, a)| (l.clone(), a + off)));
            frag.slots.extend(sub.slots.iter().map(|x| x + off));
        }
        Some(Group {
            locants: left.locants.clone(),
            count: 1,
            bracketed: false,
            separate: left.separate,
            kind: if frag.open[0].1 == 2 {
                GroupKind::Ylidene(frag)
            } else {
                GroupKind::Substituent(frag)
            },
        })
    }

    /// Nests a located prefix into a one-carbon radical that has no locants of its own.
    fn nest_located(&self, left: &Group, host: &Group) -> Option<Group> {
        let GroupKind::Substituent(frag) = &host.kind else {
            return None;
        };
        if left.locants.len() != 1
            || left.count != 1
            || frag.slots.len() != 1
            || !left.nests_into(host)
        {
            return None;
        }
        let bare = Group {
            locants: Vec::new(),
            ..left.clone()
        };
        let frag = self.attach_all(frag.clone(), &[bare])?;
        Some(Group {
            locants: left.locants.clone(),
            count: 1,
            bracketed: true,
            separate: left.separate,
            kind: GroupKind::Substituent(frag),
        })
    }

    /// Prefixes that start at `pos`.
    fn groups(&self, s: &str, pos: usize) -> Vec<(Group, usize)> {
        let mut out = Vec::new();
        if let Some((locants, end)) = read_indicated(s, pos) {
            out.push((
                Group {
                    count: locants.len(),
                    locants,
                    bracketed: false,
                    separate: true,
                    kind: GroupKind::Indicated,
                },
                end,
            ));
        }
        let (locants, start) = match read_locants(s, pos) {
            Some((l, end)) if s.as_bytes()[end - 1] == b'-' => (l, end),
            _ => (Vec::new(), pos),
        };
        if start >= s.len() {
            return out;
        }
        let push =
            |out: &mut Vec<(Group, usize)>, locants: &[String], count, bracketed, kind, end| {
                out.push((
                    Group {
                        locants: locants.to_vec(),
                        count,
                        bracketed,
                        separate: s[..pos].ends_with('-'),
                        kind,
                    },
                    end,
                ));
            };
        // Ring radicals that need the locant for themselves (`2-pyridyl`).
        if locants.len() == 1 {
            for b in self.bases(s, pos, true) {
                if b.ring_radical && b.kind == Kind::Radical && b.end < s.len() {
                    push(
                        &mut out,
                        &[],
                        1,
                        false,
                        GroupKind::Substituent(b.frag),
                        b.end,
                    );
                }
            }
        }
        // `1-N,4-N-dimethyl`: nitrogens named by the atom that carries them.
        if let Some((on_nitrogen, end)) = read_nitrogen_locants(s, pos) {
            for (count, at) in multipliers(s, end) {
                let n = count.unwrap_or(1);
                if on_nitrogen.len() == n {
                    self.substituents(s, pos, at, &on_nitrogen, n, &mut out);
                }
            }
        }
        // Radicals whose own name starts with locants (`1,3-thiazol-2-yl`).
        if !locants.is_empty() {
            let mut own = Vec::new();
            self.bases_with(s, pos, &[], &mut own);
            for b in own {
                if b.kind == Kind::Radical && b.end < s.len() && matches!(b.frag.open[..], [(_, 1)])
                {
                    push(
                        &mut out,
                        &[],
                        1,
                        false,
                        GroupKind::Substituent(b.frag),
                        b.end,
                    );
                }
            }
        }
        for (word, z) in [("perfluoro", F), ("perchloro", CL)] {
            if s[start..].starts_with(word) && locants.is_empty() {
                push(
                    &mut out,
                    &[],
                    1,
                    false,
                    GroupKind::Per(z),
                    start + word.len(),
                );
            }
        }
        for (count, at) in multipliers(s, start) {
            let text = &s[at..];
            let n = count.unwrap_or(1);
            if !locants.is_empty()
                && locants.len() != n
                && locants.len() != 1
                && !(locants.len() == 2 && n == 1)
            {
                continue;
            }
            if text.starts_with("hydro") && !text.starts_with("hydroxy") && count.is_some() {
                push(&mut out, &locants, n, false, GroupKind::Hydro, at + 5);
            }
            for &(names, smiles, own) in YLIDENES {
                for w in matching(names, text) {
                    if let Some(mut frag) = Frag::new(smiles, own) {
                        frag.open.push((0, 2));
                        push(
                            &mut out,
                            &locants,
                            n,
                            false,
                            GroupKind::Ylidene(frag),
                            at + w.len(),
                        );
                    }
                }
            }
            if n == 1 && locants.len() == 2 {
                for &(names, smiles, ends) in BRIDGES {
                    for w in matching(names, text) {
                        if let Some(mut frag) = Frag::new(smiles, "-") {
                            frag.open.extend(ends.map(|e| (e, 1)));
                            push(
                                &mut out,
                                &locants,
                                1,
                                false,
                                GroupKind::Bridge(frag),
                                at + w.len(),
                            );
                        }
                    }
                }
            }
            if locants.len() == 2 && n == 1 {
                continue;
            }
            self.substituents(s, pos, at, &locants, n, &mut out);
        }
        out
    }

    /// Bracketed and simple radicals at `at`, cited `count` times.
    fn substituents(
        &self,
        s: &str,
        pos: usize,
        at: usize,
        locants: &[String],
        count: usize,
        out: &mut Vec<(Group, usize)>,
    ) {
        let mut push = |count, bracketed, kind, end| {
            out.push((
                Group {
                    locants: locants.to_vec(),
                    count,
                    bracketed,
                    separate: s[..pos].ends_with('-'),
                    kind,
                },
                end,
            ));
        };
        let by_order = |frag: Frag| match frag.open[..] {
            [(_, 2)] => Some(GroupKind::Ylidene(frag)),
            [(_, 1)] => Some(GroupKind::Substituent(frag)),
            _ => None,
        };
        if s[at..].starts_with(['(', '[', '{'])
            && let Some(close) = matching_bracket(s, at)
        {
            let inner = &s[at + 1..close];
            if let Some(kind) = self.unit(inner, Kind::Radical).and_then(by_order) {
                push(count, true, kind, close + 1);
            } else if count == 1
                && let Some((frag, n)) = self.word_radical(inner, 12)
            {
                // `chloro(triphenyl)silane`
                push(n, true, GroupKind::Substituent(frag), close + 1);
            } else if let Some(&(_, smiles, _)) = YLIDENES
                .iter()
                .find(|(names, _, _)| names.split('|').any(|w| w == inner))
                && let Some(mut frag) = Frag::new(smiles, "-")
            {
                frag.open.push((0, 2));
                push(count, true, GroupKind::Ylidene(frag), close + 1);
            }
        }
        for b in self.bases(s, at, false) {
            if b.kind == Kind::Radical
                && b.end < s.len()
                && let Some(kind) = by_order(b.frag)
            {
                push(count, false, kind, b.end);
            }
        }
    }

    /// Parent structures and unbranched radicals that start at `pos`. With `lead`, a locant cited
    /// in front of the parent (`2-butanol`) is also tried.
    fn bases(&self, s: &str, pos: usize, lead: bool) -> Vec<Base> {
        let mut out = Vec::new();
        self.bases_with(s, pos, &[], &mut out);
        // `2-butanol` may follow other prefixes too (`3-methyl-2-butanol`).
        if (lead || pos > 0 && s.as_bytes()[pos - 1] == b'-')
            && let Some((locants, end)) = read_locants(s, pos)
            && s.as_bytes()[end - 1] == b'-'
            && end < s.len()
        {
            self.bases_with(s, end, &locants, &mut out);
        }
        out
    }

    fn bases_with(&self, s: &str, pos: usize, lead: &[String], out: &mut Vec<Base>) {
        let text = &s[pos..];
        if lead.is_empty() {
            for &(names, smiles, locants) in RADICALS {
                for w in matching(names, text) {
                    if let Some(mut frag) = Frag::new(smiles, locants) {
                        frag.open.push((0, 1));
                        frag.slots.retain(|&x| x != 0 || frag.mol.atoms[0].z == C);
                        push_base(out, frag, Kind::Radical, pos + w.len());
                    }
                }
            }
            for &(names, smiles, need, site, order) in LINKS {
                for w in matching(names, text) {
                    if let Some(mut frag) = Frag::new(smiles, "-") {
                        frag.open.push((0, order));
                        frag.slots = vec![site];
                        frag.need = need;
                        frag.link = Some(site);
                        if frag.mol.atoms[site].z == N {
                            frag.loc.push(("n".to_owned(), site));
                        }
                        push_base(out, frag, Kind::Radical, pos + w.len());
                    }
                }
            }
            for &(names, smiles, locants) in PARENTS {
                for w in matching(names, text) {
                    if let Some(mut frag) = Frag::new(smiles, locants) {
                        frag.acid = acid_sites(&frag.mol, w);
                        push_base(out, frag, Kind::Molecule, pos + w.len());
                    }
                }
            }
            // `amine` as a parent needs at least one substituent.
            if text.starts_with("amine")
                && let Some(mut frag) = Frag::new("N", "n")
            {
                frag.slots = vec![0];
                frag.need = 1;
                push_base(out, frag, Kind::Molecule, pos + 5);
            }
            for &(names, smiles, open) in ANIONS {
                for w in matching(names, text) {
                    if let Some(mut frag) = Frag::new(smiles, "-") {
                        frag.open = open.iter().map(|&x| (x, 1)).collect();
                        push_base(out, frag, Kind::Anion, pos + w.len());
                    }
                }
            }
            for entry in ACIDS {
                retained_acid(s, pos, entry, out);
            }
        }
        for &(names, smiles, locants) in MANCUDE {
            for w in matching_stem(names, text) {
                if let Some(frag) = Frag::mancude(smiles, locants) {
                    self.suffixes(s, pos + w, &frag, lead, true, out);
                }
            }
        }
        for &(names, smiles, locants) in FIXED_RINGS {
            for w in matching_stem(names, text) {
                if let Some(frag) = Frag::new(smiles, locants) {
                    self.suffixes(s, pos + w, &frag, lead, true, out);
                }
            }
        }
        for &(names, smiles, locants) in PARSER_RINGS {
            for w in matching_stem(names, text) {
                if let Some(frag) = Frag::new(smiles, locants) {
                    self.suffixes(s, pos + w, &frag, lead, true, out);
                }
            }
        }
        for &(radical, ring) in RING_RADICALS {
            if let [locant] = lead
                && text.starts_with(radical)
                && let Some(mut frag) = ring_parent(ring)
                && let Some(x) = frag.find(locant)
            {
                frag.open.push((x, 1));
                out.push(Base {
                    frag,
                    kind: Kind::Radical,
                    end: pos + radical.len(),
                    ring_radical: true,
                });
            }
        }
        self.hydrides(s, pos, lead, out);
    }

    /// Chains, monocycles, von Baeyer bicycles and spiro rings with their unsaturation.
    fn hydrides(&self, s: &str, start: usize, lead: &[String], out: &mut Vec<Base>) {
        // Replacement prefixes: `8-aza`, `1,4-diaza`, `2-oxa-5-aza`.
        let mut hetero: Vec<(String, u8)> = Vec::new();
        let mut pos = start;
        let mut lead = lead;
        let mut first = true;
        loop {
            let (locants, at) = if first && !lead.is_empty() {
                (lead.to_vec(), pos)
            } else {
                match read_locants(s, pos) {
                    Some((l, e)) if s.as_bytes()[e - 1] == b'-' => (l, e),
                    _ => break,
                }
            };
            let mut hit = None;
            for (count, p) in multipliers(s, at) {
                for (w, z) in [
                    ("oxa", O),
                    ("thia", S),
                    ("aza", N),
                    ("sila", SI),
                    ("phospha", P),
                    ("bora", B),
                    ("selena", SE),
                ] {
                    // `tetraoxa` and the elided `tetroxa` are both in use.
                    if s[p..].starts_with(w) && count.unwrap_or(1) == locants.len() {
                        hit = Some((z, p + w.len()));
                    }
                }
            }
            let Some((z, end)) = hit else {
                break;
            };
            hetero.extend(locants.into_iter().map(|l| (l, z)));
            if first {
                lead = &[];
            }
            first = false;
            pos = end + usize::from(s[end..].starts_with('-'));
        }
        let text = &s[pos..];
        for &(stem, n) in STEMS {
            if text.starts_with(stem) {
                let frag = Frag::chain(n);
                self.unsaturation(s, pos + stem.len(), frag, &hetero, lead, false, out);
            }
        }
        if let Some(rest) = text.strip_prefix("cyclo") {
            for &(stem, n) in STEMS {
                if n >= 3 && rest.starts_with(stem) {
                    let mut frag = Frag::chain(n);
                    frag.mol.add_bond(n - 1, 0, 1);
                    self.unsaturation(s, pos + 5 + stem.len(), frag, &hetero, lead, true, out);
                }
            }
        }
        for (word, spiro) in [("bicyclo[", false), ("spiro[", true)] {
            let Some(rest) = text.strip_prefix(word) else {
                continue;
            };
            let Some(close) = rest.find(']') else {
                continue;
            };
            let sizes: Option<Vec<usize>> =
                rest[..close].split('.').map(|p| p.parse().ok()).collect();
            let after = pos + word.len() + close + 1;
            let Some(sizes) = sizes else {
                continue;
            };
            for &(stem, n) in STEMS {
                if !s[after..].starts_with(stem) {
                    continue;
                }
                if let Some(frag) = polycycle(&sizes, n, spiro) {
                    self.unsaturation(s, after + stem.len(), frag, &hetero, lead, true, out);
                }
            }
        }
        if let Some(rest) = text.strip_prefix("tricyclo[")
            && let Some(close) = rest.find(']')
            && let Some((a, b, c, d, x, y)) = parse_tricyclo_spec(&rest[..close])
        {
            let after = pos + "tricyclo[".len() + close + 1;
            for &(stem, n) in STEMS {
                if !s[after..].starts_with(stem) {
                    continue;
                }
                if let Some(frag) = tricycle(a, b, c, d, x, y, n) {
                    self.unsaturation(s, after + stem.len(), frag, &hetero, lead, true, out);
                }
            }
        }
        if let Some(rest) = text.strip_prefix("dispiro[")
            && let Some(close) = rest.find(']')
            && let Some(sizes) = rest[..close]
                .split('.')
                .map(|p| p.parse::<usize>().ok())
                .collect::<Option<Vec<usize>>>()
            && let [a, b, c, d] = sizes[..]
        {
            let after = pos + "dispiro[".len() + close + 1;
            for &(stem, n) in STEMS {
                if !s[after..].starts_with(stem) {
                    continue;
                }
                if let Some(frag) = dispiro_cycle(a, b, c, d, n) {
                    self.unsaturation(s, after + stem.len(), frag, &hetero, lead, true, out);
                }
            }
        }
    }

    /// `an(e)`, `-2-en(e)`, `a-1,3-dien(e)`, `-1-en-3-yn(e)` and then the suffix.
    #[allow(clippy::too_many_arguments)]
    fn unsaturation(
        &self,
        s: &str,
        pos: usize,
        mut frag: Frag,
        hetero: &[(String, u8)],
        lead: &[String],
        ring: bool,
        out: &mut Vec<Base>,
    ) {
        for (l, z) in hetero {
            let Some(x) = frag.find(l) else {
                return;
            };
            frag.mol.atoms[x].z = *z;
        }
        if let [(locant, z)] = hetero
            && *z == N
        {
            let x = frag.find(locant);
            frag.loc.extend(x.map(|x| ("n".to_owned(), x)));
        }
        let text = &s[pos..];
        // Direct radicals: `ethyl`, `ethylidene`, `ethoxy`.
        self.suffixes(s, pos, &frag, lead, ring, out);
        if text.starts_with("oxy") && !ring && lead.is_empty() {
            push_base(out, frag.alkoxy(), Kind::Radical, pos + 3);
        }
        if text.starts_with("an") {
            self.suffixes(s, pos + 2, &frag, lead, ring, out);
        }
        // Multiple bonds.
        let mut states = vec![(pos, frag, lead.to_vec(), false)];
        for (ending, order) in [("en", 2u8), ("yn", 3u8)] {
            let mut next = Vec::new();
            for (p, f, lead, _) in &states {
                let p = p + usize::from(s[*p..].starts_with('a') && !s[*p..].starts_with("an"));
                let dash = p + usize::from(s[p..].starts_with('-'));
                let (own, at) = match read_locants(s, dash) {
                    Some((l, e)) if s.as_bytes()[e - 1] == b'-' => (l, e),
                    _ => (Vec::new(), p),
                };
                for (count, at) in multipliers(s, at) {
                    if !s[at..].starts_with(ending) {
                        continue;
                    }
                    let end = at + ending.len();
                    let count = count.unwrap_or(1);
                    let (locants, lead) = if own.is_empty() && !lead.is_empty() {
                        (lead.clone(), Vec::new())
                    } else {
                        (own.clone(), lead.clone())
                    };
                    if let Some(f) = add_multiple_bonds(f, &locants, count, order) {
                        next.push((end, f, lead, true));
                    }
                }
            }
            for (end, f, lead, _) in &next {
                self.suffixes(s, *end, f, lead, ring, out);
                // `prop-2-enoxy`
                if s[*end..].starts_with("oxy") && !ring && lead.is_empty() {
                    push_base(out, f.alkoxy(), Kind::Radical, end + 3);
                }
            }
            states.extend(next);
        }
    }

    /// Records the bare parent and every suffix that can follow it at `pos`.
    fn suffixes(
        &self,
        s: &str,
        pos: usize,
        frag: &Frag,
        lead: &[String],
        ring: bool,
        out: &mut Vec<Base>,
    ) {
        if lead.is_empty() {
            let mut bare = frag.clone();
            if !bare.loc.iter().any(|(l, _)| l == "n") {
                let nitrogens: Vec<usize> = (0..bare.mol.atoms.len())
                    .filter(|&x| bare.mol.atoms[x].z == N)
                    .collect();
                if let [x] = nitrogens[..] {
                    bare.loc.push(("n".to_owned(), x));
                }
            }
            push_base(out, bare.clone(), Kind::Molecule, pos);
            if s[pos..].starts_with('e') {
                push_base(out, bare, Kind::Molecule, pos + 1);
            }
        }
        for skip in [0, 1] {
            if skip == 1 && !s[pos..].starts_with('e') {
                continue;
            }
            let p = pos + skip;
            let dash = p + usize::from(s[p..].starts_with('-'));
            let (own, mut at) = match read_locants(s, dash) {
                Some((l, e)) => (l, e),
                None => (Vec::new(), dash),
            };
            let mut frag = frag.clone();
            if s[at..].starts_with('(') {
                let Some((added, e)) = read_indicated(s, at) else {
                    continue;
                };
                if frag.indicate(&added).is_none() {
                    continue;
                }
                at = e;
            }
            let locants = if own.is_empty() { lead } else { &own };
            if !own.is_empty() && !lead.is_empty() {
                continue;
            }
            for (count, at) in multipliers(s, at) {
                for &(name, suffix) in SUFFIXES {
                    if !s[at..].starts_with(name) || !self.spend(1) {
                        continue;
                    }
                    if let Some((f, kind)) =
                        apply_suffix(&frag, locants, count.unwrap_or(1), suffix, ring)
                    {
                        let explicit = own.is_empty() && !lead.is_empty();
                        out.push(Base {
                            frag: f,
                            kind,
                            end: at + name.len(),
                            ring_radical: explicit && ring && suffix == Suffix::Yl,
                        });
                    }
                }
            }
        }
    }

    // --- assembly ---------------------------------------------------------------------------

    /// Attaches the cited prefixes to the parent.
    fn assemble(&self, base: Frag, groups: &[Group]) -> Option<Frag> {
        if !self.spend(5) {
            return None;
        }
        let mut frag = base;
        // Hydrogenation state first.
        frag.saturate_all(groups)?;
        let groups: Vec<Group> = groups
            .iter()
            .filter(|g| !matches!(g.kind, GroupKind::Indicated | GroupKind::Hydro))
            .cloned()
            .collect();
        let need = std::mem::take(&mut frag.need);
        let cited: usize = groups.iter().map(|g| g.count).sum();
        let located = groups.iter().filter(|g| !g.locants.is_empty()).count();
        let direct = if located == 0 || located == groups.len() {
            if need > 0 && cited < need {
                None
            } else {
                self.attach_all(frag.clone(), &groups)
            }
        } else {
            self.attach_relative(&frag, &groups)
        };
        // Implicit brackets: `4-chlorophenylacetic acid` = `(4-chlorophenyl)acetic acid`.
        if located > 0 {
            return direct.or_else(|| self.attach_folded(frag, &groups, need));
        }
        // Unlocated runs nest too (`phenylmethylamine`), except alkyl on whatever follows
        // (`ethylmethylamine`).
        let nests = groups.windows(2).any(|w| w[0].nests_into(&w[1]));
        if nests {
            self.attach_folded(frag, &groups, need)
        } else {
            direct
        }
    }

    fn attach_folded(&self, frag: Frag, groups: &[Group], need: usize) -> Option<Frag> {
        let folded = self.fold(groups)?;
        let cited = folded.iter().map(|g| g.count).sum::<usize>();
        (folded.iter().all(|g| g.locants.is_empty()) && cited >= need)
            .then(|| self.attach_all(frag, &folded))?
    }

    /// `p-bromochlorobenzene`: the unlocated group takes position 1.
    fn attach_relative(&self, frag: &Frag, groups: &[Group]) -> Option<Frag> {
        let [a, b] = groups else {
            return None;
        };
        let relative = |g: &Group| matches!(&g.locants[..], [l] if matches!(l.as_str(), "o" | "m" | "p" | "ortho" | "meta" | "para"));
        if !relative(a) || !b.locants.is_empty() || a.count != 1 || b.count != 1 {
            return None;
        }
        if frag.mol.atoms.len() != 6 {
            return None;
        }
        let first = Group {
            locants: vec!["1".to_owned()],
            ..b.clone()
        };
        self.attach_all(frag.clone(), &[first, a.clone()])
    }

    /// Nests every run of prefixes into the unlocated radical that follows it.
    fn fold(&self, groups: &[Group]) -> Option<Vec<Group>> {
        let mut waiting: Vec<Group> = Vec::new();
        for g in groups {
            let (GroupKind::Substituent(host) | GroupKind::Ylidene(host)) = &g.kind else {
                waiting.push(g.clone());
                continue;
            };
            let continues = waiting.last().is_some_and(|w| !w.locants.is_empty())
                || waiting.last().is_some_and(|w| w.nests_into(g));
            if !g.is_host() || !continues {
                waiting.push(g.clone());
                continue;
            }
            let frag = self.attach_all(host.clone(), &waiting)?;
            // The nested radical can itself continue into the next one.
            waiting = vec![Group {
                kind: if matches!(g.kind, GroupKind::Ylidene(_)) {
                    GroupKind::Ylidene(frag)
                } else {
                    GroupKind::Substituent(frag)
                },
                ..g.clone()
            }];
        }
        Some(waiting)
    }

    fn attach_all(&self, mut frag: Frag, groups: &[Group]) -> Option<Frag> {
        // Locants first, so that the remaining free positions are known.
        for g in groups.iter().filter(|g| !g.locants.is_empty()) {
            let mut locants = g.locants.clone();
            // `p-dichloro` = 1,4-dichloro
            if g.count == 2
                && let [l] = &locants[..]
                && matches!(l.as_str(), "o" | "m" | "p" | "ortho" | "meta" | "para")
                && frag.mol.atoms.len() == 6
                && frag.find("1").is_some_and(|x| frag.capacity(x) > 0)
            {
                locants.insert(0, "1".to_owned());
            }
            let at: Vec<usize> = locants
                .iter()
                .map(|l| frag.find(l))
                .collect::<Option<_>>()?;
            match &g.kind {
                GroupKind::Substituent(sub) => {
                    if at.len() != g.count {
                        return None;
                    }
                    for x in at {
                        if frag.room(x) == 0 {
                            return None;
                        }
                        frag.join(&[x], sub)?;
                    }
                }
                GroupKind::Ylidene(sub) => {
                    if at.len() != g.count {
                        return None;
                    }
                    for x in at {
                        frag.join(&[x], sub)?;
                    }
                }
                GroupKind::Bridge(sub) => {
                    let single = sub.mol.atoms.len() == 1;
                    if at.len() != 2 || (single && frag.mol.bond_between(at[0], at[1]).is_none()) {
                        return None;
                    }
                    frag.join(&at, sub)?;
                }
                _ => return None,
            }
        }
        for g in groups.iter().filter(|g| g.locants.is_empty()) {
            frag = match &g.kind {
                GroupKind::Per(z) => {
                    let sub = {
                        let mut f = Frag::default();
                        f.mol.add_atom(Atom::new(*z, 0));
                        f.open.push((0, 1));
                        f
                    };
                    let carbons: Vec<usize> = frag
                        .slots
                        .iter()
                        .copied()
                        .filter(|&x| frag.mol.atoms[x].z == C)
                        .collect();
                    let mut filled = 0;
                    for x in carbons {
                        for _ in 0..frag.capacity(x) {
                            frag.join(&[x], &sub)?;
                            filled += 1;
                        }
                    }
                    (filled > 0).then_some(frag)?
                }
                GroupKind::Substituent(sub) => self.spread(&frag, sub, g.count, 1)?,
                GroupKind::Ylidene(sub) => self.spread(&frag, sub, g.count, 2)?,
                _ => return None,
            };
        }
        Some(frag)
    }

    /// Places `count` copies on unnamed positions, if there is only one distinct way to do it.
    fn spread(&self, frag: &Frag, sub: &Frag, count: usize, size: usize) -> Option<Frag> {
        // `methylacetamide` could be meant either way.
        let alkyl = sub.mol.atoms.iter().all(|a| a.z == C && !a.arom);
        if alkyl
            && frag.loc.iter().any(|(l, x)| {
                l.starts_with('n') && !frag.slots.contains(x) && frag.capacity(*x) > 0
            })
        {
            return None;
        }
        let slots: Vec<(usize, usize)> = frag
            .slots
            .iter()
            .map(|&x| (x, frag.capacity(x) / size))
            .filter(|s| s.1 > 0)
            .collect();
        let total: usize = slots.iter().map(|s| s.1).sum();
        if total < count {
            return None;
        }
        let mut plans: Vec<Vec<usize>> = Vec::new();
        distribute(&slots, count, &mut Vec::new(), &mut plans, 400);
        if plans.len() >= 400 {
            return None;
        }
        let mut first: Option<Frag> = None;
        for plan in plans {
            if !self.spend(20) {
                return None;
            }
            let mut f = frag.clone();
            for x in plan {
                f.join(&[x], sub)?;
            }
            match &first {
                None => first = Some(f),
                Some(g) if !g.same_as(&f) => return None,
                Some(_) => {}
            }
        }
        first
    }
}

/// Applies the hydrogen prefixes at the end of `groups` to the unlocated ring radical after them.
/// Returns how many groups stay in front, and the updated radical.
fn hydrogenated_ring(groups: &[Group], next: &Group) -> Option<(usize, Group)> {
    let GroupKind::Substituent(frag) = &next.kind else {
        return None;
    };
    let is_state = |g: &&Group| matches!(g.kind, GroupKind::Hydro | GroupKind::Indicated);
    let count = groups.iter().rev().take_while(is_state).count();
    if count == 0 || next.bracketed || !next.locants.is_empty() {
        return None;
    }
    let keep = groups.len() - count;
    let mut frag = frag.clone();
    frag.saturate_all(&groups[keep..])?;
    Some((
        keep,
        Group {
            kind: GroupKind::Substituent(frag),
            ..next.clone()
        },
    ))
}

/// All ways to put `count` items on slots with limited room.
fn distribute(
    slots: &[(usize, usize)],
    count: usize,
    chosen: &mut Vec<usize>,
    out: &mut Vec<Vec<usize>>,
    cap: usize,
) {
    if out.len() >= cap {
        return;
    }
    if count == 0 {
        out.push(chosen.clone());
        return;
    }
    let Some((&(x, room), rest)) = slots.split_first() else {
        return;
    };
    for take in (0..=room.min(count)).rev() {
        chosen.extend(std::iter::repeat_n(x, take));
        distribute(rest, count - take, chosen, out, cap);
        chosen.truncate(chosen.len() - take);
    }
}

fn split_words(s: &str) -> Vec<&str> {
    let mut out = Vec::new();
    let (mut depth, mut start) = (0i32, 0);
    for (i, c) in s.bytes().enumerate() {
        match c {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            b' ' if depth == 0 => {
                out.push(&s[start..i]);
                start = i + 1;
            }
            _ => {}
        }
    }
    out.push(&s[start..]);
    out.retain(|w| !w.is_empty());
    out
}

fn push_base(out: &mut Vec<Base>, frag: Frag, kind: Kind, end: usize) {
    out.push(Base {
        frag,
        kind,
        end,
        ring_radical: false,
    });
}

/// Lengths of parent names (without the final `e`) found at the start of `text`.
fn matching_stem<'a>(names: &'a str, text: &'a str) -> impl Iterator<Item = usize> {
    names
        .split('|')
        .map(|n| n.strip_suffix('e').unwrap_or(n))
        .filter(move |n| text.starts_with(n))
        .map(str::len)
}

fn ring_parent(name: &str) -> Option<Frag> {
    let named = |names: &str| names.split('|').any(|n| n == name);
    if let Some(e) = MANCUDE.iter().find(|e| named(e.0)) {
        return Frag::mancude(e.1, e.2);
    }
    if let Some(e) = FIXED_RINGS.iter().find(|e| named(e.0)) {
        return Frag::new(e.1, e.2);
    }
    let e = PARSER_RINGS.iter().find(|e| named(e.0))?;
    Frag::new(e.1, e.2)
}

/// Hydroxy oxygens of `boronic acid`-like parents.
fn acid_sites(mol: &Mol, name: &str) -> Vec<(usize, usize)> {
    if !name.ends_with("ic acid") {
        return Vec::new();
    }
    mol.neighbors(0)
        .filter(|&(y, o)| o == 1 && mol.atoms[y].z == O && mol.degree(y) == 1)
        .map(|(y, _)| (0, y))
        .collect()
}

/// Skeleton of `bicyclo[a.b.c]` or `spiro[a.b]` with von Baeyer numbering.
fn polycycle(sizes: &[usize], n: usize, spiro: bool) -> Option<Frag> {
    let mut frag = Frag::chain(n);
    match (sizes, spiro) {
        (&[a, b, c], false) if a >= b && b >= c && b >= 1 && a + b + c + 2 == n => {
            // Main bridgeheads: position 1 and a + 2.
            let (head, last) = (a + 1, a + b + 1);
            frag.mol.add_bond(last, 0, 1);
            if c == 0 {
                frag.mol.add_bond(0, head, 1);
            } else {
                // Atoms of the main bridge continue from the bridgehead nearer to C1.
                let cut = frag.mol.bond_between(last, last + 1)?;
                frag.mol.bonds[cut] = Bond {
                    a: 0,
                    b: last + 1,
                    order: 1,
                    ez: None,
                };
                frag.mol.add_bond(n - 1, head, 1);
                frag.rebuild_adjacency();
            }
        }
        (&[a, b], true) if a <= b && a >= 2 && a + b + 1 == n => {
            // 1..=a, spiro atom a + 1, then the larger ring.
            frag.mol.add_bond(a, 0, 1);
            frag.mol.add_bond(n - 1, a, 1);
        }
        _ => return None,
    }
    Some(frag)
}

/// Normalizes Unicode superscript bridge locants inside `tricyclo[...]` to ASCII `^x,y`.
fn normalize_tricyclo_superscripts(input: &str) -> String {
    let mut out = String::with_capacity(input.len());
    let mut in_super = false;
    for ch in input.chars() {
        let mapped = match ch {
            '⁰' => Some('0'),
            '¹' => Some('1'),
            '²' => Some('2'),
            '³' => Some('3'),
            '⁴' => Some('4'),
            '⁵' => Some('5'),
            '⁶' => Some('6'),
            '⁷' => Some('7'),
            '⁸' => Some('8'),
            '⁹' => Some('9'),
            '˒' | '‚' => Some(','),
            _ => None,
        };
        if let Some(ascii) = mapped {
            if !in_super {
                out.push('^');
                in_super = true;
            }
            out.push(ascii);
        } else {
            in_super = false;
            out.push(ch);
        }
    }
    out
}

/// Parses `a.b.c.d^x,y`, `a.b.c.d^{x,y}`, or `a.b.c.d(x,y)` from inside `tricyclo[...]`.
fn parse_tricyclo_spec(inner: &str) -> Option<(usize, usize, usize, usize, usize, usize)> {
    let mut parts = inner.split('.');
    let a: usize = parts.next()?.parse().ok()?;
    let b: usize = parts.next()?.parse().ok()?;
    let c: usize = parts.next()?.parse().ok()?;
    let tail = parts.next()?;
    if parts.next().is_some() {
        return None;
    }
    let digits = tail.bytes().take_while(u8::is_ascii_digit).count();
    if digits == 0 {
        return None;
    }
    let d: usize = tail[..digits].parse().ok()?;
    let rest = &tail[digits..];
    let loc_pair = rest
        .strip_prefix("^{")
        .and_then(|s| s.strip_suffix('}'))
        .or_else(|| rest.strip_prefix('^'))
        .or_else(|| rest.strip_prefix('(').and_then(|s| s.strip_suffix(')')))?;
    let (xs, ys) = loc_pair.split_once(',')?;
    let x: usize = xs.parse().ok()?;
    let y: usize = ys.parse().ok()?;
    Some((a, b, c, d, x, y))
}

/// Skeleton of `tricyclo[a.b.c.d^{x,y}]` with von Baeyer numbering.
fn tricycle(
    a: usize,
    b: usize,
    c: usize,
    d: usize,
    x: usize,
    y: usize,
    n: usize,
) -> Option<Frag> {
    let main_n = a.checked_add(b)?.checked_add(c)?.checked_add(2)?;
    if a < b || b < c || b < 1 || main_n.checked_add(d)? != n {
        return None;
    }
    if x < 1 || y <= x || y > main_n {
        return None;
    }
    let mut frag = polycycle(&[a, b, c], main_n, false)?;
    let (u, v) = (x - 1, y - 1);
    if d == 0 {
        if frag.mol.bond_between(u, v).is_some() {
            return None;
        }
        frag.mol.add_bond(u, v, 1);
    } else {
        let first = frag.mol.add_atom(Atom::new(C, 0));
        frag.loc.push(((main_n + 1).to_string(), first));
        frag.slots.push(first);
        frag.mol.add_bond(u, first, 1);
        let mut prev = first;
        for k in 1..d {
            let cur = frag.mol.add_atom(Atom::new(C, 0));
            frag.loc.push(((main_n + 1 + k).to_string(), cur));
            frag.slots.push(cur);
            frag.mol.add_bond(prev, cur, 1);
            prev = cur;
        }
        frag.mol.add_bond(prev, v, 1);
    }
    Some(frag)
}

/// Skeleton of `dispiro[a.b.c.d]` with IUPAC linear dispiro numbering.
fn dispiro_cycle(a: usize, b: usize, c: usize, d: usize, n: usize) -> Option<Frag> {
    if a < 2 || c < 2 || b + d < 2 {
        return None;
    }
    if a.checked_add(b)?.checked_add(c)?.checked_add(d)?.checked_add(2)? != n {
        return None;
    }
    let mut frag = Frag::chain(n);
    let s1 = a;
    let s2 = a + b + 1;
    // First terminal ring: 0..=s1
    frag.mol.add_bond(s1, 0, 1);
    // Second terminal ring: (s2+1)..=(s2+c) attached back to s2
    frag.mol.add_bond(s2 + c, s2, 1);
    if d == 0 {
        if frag.mol.bond_between(s1, s2).is_some() {
            return None;
        }
        frag.mol.add_bond(s2, s1, 1);
    } else {
        // Re-route the chain continuation after s2+c so it starts from s2 and closes onto s1.
        let cut = frag.mol.bond_between(s2 + c, s2 + c + 1)?;
        frag.mol.bonds[cut] = Bond {
            a: s2,
            b: s2 + c + 1,
            order: 1,
            ez: None,
        };
        frag.mol.add_bond(n - 1, s1, 1);
        frag.rebuild_adjacency();
    }
    Some(frag)
}

fn add_multiple_bonds(frag: &Frag, locants: &[String], count: usize, order: u8) -> Option<Frag> {
    let n = frag.slots.len();
    // Partner of position `i` (1-based): the next atom, or atom 1 in a ring.
    let set = |f: &mut Frag, l: &str| -> Option<()> {
        let i: usize = l.parse().ok()?;
        let x = f.find(l)?;
        let y = f
            .find(&(i + 1).to_string())
            .filter(|&y| f.mol.bond_between(x, y).is_some())
            .or_else(|| (i == n).then(|| f.find("1")).flatten())?;
        let b = f.mol.bond_between(x, y)?;
        if f.mol.bonds[b].order != 1 {
            return None;
        }
        f.mol.bonds[b].order = order;
        (f.sigma_valence(x) <= 4 && f.sigma_valence(y) <= 4).then_some(())
    };
    if !locants.is_empty() {
        if locants.len() != count {
            return None;
        }
        let mut f = frag.clone();
        for l in locants {
            set(&mut f, l)?;
        }
        return Some(f);
    }
    if count != 1 {
        // `cyclopentadiene`, `butadiene` and similar need locants here.
        return None;
    }
    let options: Vec<Frag> = (1..=n)
        .filter_map(|i| {
            let mut f = frag.clone();
            set(&mut f, &i.to_string()).map(|()| f)
        })
        .collect();
    let first = options.first()?;
    options[1..]
        .iter()
        .all(|f| f.same_as(first))
        .then(|| first.clone())
}

impl Frag {
    /// The chain attached through an oxygen on its first atom.
    fn alkoxy(&self) -> Self {
        let mut f = self.clone();
        let o = f.add(0, O, 1);
        f.open.push((o, 1));
        f
    }

    fn rebuild_adjacency(&mut self) {
        let bonds = std::mem::take(&mut self.mol.bonds);
        self.mol.adj = vec![Vec::new(); self.mol.atoms.len()];
        for b in bonds {
            self.mol.add_bond(b.a, b.b, b.order);
        }
    }

    /// Room for a locant-cited substituent. A ring nitrogen may give up its double bond.
    fn room(&self, x: usize) -> usize {
        let a = &self.mol.atoms[x];
        if a.arom && a.z == N && a.charge == 0 {
            return 3usize.saturating_sub(usize::from(self.sigma_valence(x)));
        }
        self.vacancy(x, self.sigma_valence(x))
    }

    /// Applies the `hydro` and indicated-hydrogen prefixes; other prefixes are left alone.
    fn saturate_all(&mut self, groups: &[Group]) -> Option<()> {
        // Indicated hydrogen replaces the default position, so it has to come first.
        for g in groups
            .iter()
            .filter(|g| matches!(g.kind, GroupKind::Indicated))
        {
            self.indicate(&g.locants)?;
        }
        for g in groups.iter().filter(|g| matches!(g.kind, GroupKind::Hydro)) {
            self.hydrogenate(&g.locants, g.count)?;
        }
        Some(())
    }

    /// Fixes the indicated or added hydrogen positions.
    fn indicate(&mut self, locants: &[String]) -> Option<()> {
        for x in std::mem::take(&mut self.defaults) {
            self.mol.atoms[x].arom = true;
        }
        for l in locants {
            let x = self.find(l)?;
            if !matches!(self.mol.atoms[x].z, C | N | P) {
                return None;
            }
            self.mol.atoms[x].arom = false;
        }
        Some(())
    }

    fn hydrogenate(&mut self, locants: &[String], count: usize) -> Option<()> {
        if locants.is_empty() {
            // Only a complete saturation is unambiguous (`tetrahydrofuran`).
            let pi: Vec<usize> = (0..self.mol.atoms.len())
                .filter(|&x| self.mol.atoms[x].arom && !self.defaults.contains(&x))
                .collect();
            if pi.len() != count {
                return None;
            }
            for x in pi {
                self.mol.atoms[x].arom = false;
            }
            return Some(());
        }
        if locants.len() != count {
            return None;
        }
        for l in locants {
            let x = self.find(l)?;
            if !self.mol.atoms[x].arom {
                return None;
            }
            self.mol.atoms[x].arom = false;
        }
        Some(())
    }

    /// Bonds `from` to `to` and removes the atom `gone` (water loss in anhydrides).
    fn drop_atom_after_bonding(mut self, from: usize, to: usize, gone: usize) -> Option<Self> {
        self.mol.add_bond(from, to, 1);
        let keep: Vec<usize> = (0..self.mol.atoms.len()).filter(|&x| x != gone).collect();
        let ez: Vec<_> = self.mol.bonds.iter().map(|b| (b.a, b.b, b.ez)).collect();
        let (mut mol, map) = self.mol.subgraph(&keep);
        for (a, b, geometry) in ez {
            if let (Some((na, nb, same)), Some(&x), Some(&y)) = (geometry, map.get(&a), map.get(&b))
                && let Some(i) = mol.bond_between(x, y)
            {
                let (na, nb) = (*map.get(&na)?, *map.get(&nb)?);
                // Geometry inside the newly closed ring is implied.
                mol.bonds[i].ez = Some(if mol.bonds[i].a == x {
                    (na, nb, same)
                } else {
                    (nb, na, same)
                });
            }
        }
        let small = mol.small_rings(7);
        for i in 0..mol.bonds.len() {
            let (a, b) = (mol.bonds[i].a, mol.bonds[i].b);
            if small.iter().any(|r| r.contains(&a) && r.contains(&b)) {
                mol.bonds[i].ez = None;
            }
        }
        Some(Self {
            mol,
            marks: self
                .marks
                .iter()
                .map(|m| StereoMark {
                    among: m.among.iter().filter_map(|x| map.get(x).copied()).collect(),
                    ..m.clone()
                })
                .collect(),
            defaults: self
                .defaults
                .iter()
                .filter_map(|x| map.get(x).copied())
                .collect(),
            ..Self::default()
        })
    }

    /// Lets the nitrogen locant added last also be cited as `N4` for its parent atom `x`.
    fn number_nitrogen(&mut self, x: usize) {
        let position = self
            .loc
            .iter()
            .find(|(l, y)| *y == x && l.starts_with(|c: char| c.is_ascii_digit()))
            .map(|l| l.0.clone());
        if let (Some(l), Some((last, n))) = (position, self.loc.last().cloned())
            && last.starts_with('n')
        {
            self.loc.push((format!("n{l}"), n));
        }
    }

    /// Turns the aldehyde-like carbon `c` (with oxygen `o`) into the requested acid derivative.
    fn acyl(&mut self, c: usize, o: usize, end: AcylEnd, index: usize) -> Option<()> {
        let n_label = |k: usize| format!("n{}", "'".repeat(k));
        match end {
            AcylEnd::Aldehyde => {}
            AcylEnd::Acid => {
                let h = self.add(c, O, 1);
                self.acid.push((c, h));
            }
            AcylEnd::Anion => {
                let h = self.add(c, O, 1);
                self.open.push((h, 1));
            }
            AcylEnd::Acyl => self.open.push((c, 1)),
            AcylEnd::Amide => {
                let n = self.add(c, N, 1);
                self.loc.push((n_label(index), n));
            }
            AcylEnd::Amido => {
                let n = self.add(c, N, 1);
                self.loc.push((n_label(index), n));
                self.open.push((n, 1));
            }
            AcylEnd::Nitrile => {
                self.mol.atoms[o].z = N;
                let b = self.mol.bond_between(c, o)?;
                self.mol.bonds[b].order = 3;
            }
            AcylEnd::Hydrazide => {
                let n = self.add(c, N, 1);
                let m = self.add(n, N, 1);
                self.loc.push(("n".to_owned(), n));
                self.loc.push(("n'".to_owned(), m));
            }
            AcylEnd::Amidine => {
                self.mol.atoms[o].z = N;
                let n = self.add(c, N, 1);
                self.loc.push(("n".to_owned(), n));
                self.loc.push(("n'".to_owned(), o));
            }
        }
        Some(())
    }

    fn hetero_acid(
        &mut self,
        x: usize,
        acid: HeteroAcid,
        end: AcylEnd,
        index: usize,
    ) -> Option<()> {
        let (z, oxo, hydroxy) = match acid {
            HeteroAcid::Sulfonic => (S, 2, 1),
            HeteroAcid::Sulfinic => (S, 1, 1),
            HeteroAcid::Phosphonic => (P, 1, 2),
            HeteroAcid::Boronic => (B, 0, 2),
        };
        let center = self.add(x, z, 1);
        for _ in 0..oxo {
            self.add(center, O, 2);
        }
        match end {
            AcylEnd::Acyl => self.open.push((center, 1)),
            AcylEnd::Amide | AcylEnd::Amido | AcylEnd::Hydrazide => {
                self.acyl(center, center, end, index)?;
            }
            _ => {
                for _ in 0..hydroxy {
                    let o = self.add(center, O, 1);
                    if end == AcylEnd::Anion {
                        self.open.push((o, 1));
                    } else {
                        self.acid.push((center, o));
                    }
                }
            }
        }
        Some(())
    }
}

/// `acetic acid`, `benzoate`, `propionyl`, `butyramide`, `acetonitrile`, `benzaldehyde`, ...
fn retained_acid(s: &str, pos: usize, entry: &(&str, &str, &str, &str, &str), out: &mut Vec<Base>) {
    let &(stems, ic, yl, smiles, locants) = entry;
    if ic.is_empty() {
        return;
    }
    for stem in matching(stems, &s[pos..]) {
        let at = pos + stem.len();
        let o = if ic == "oic" { "o" } else { "" };
        let endings = [
            (format!("{ic} acid"), AcylEnd::Acid),
            (format!("{o}ate"), AcylEnd::Anion),
            (yl.to_owned(), AcylEnd::Acyl),
            ("amide".to_owned(), AcylEnd::Amide),
            ("amido".to_owned(), AcylEnd::Amido),
            ("onitrile".to_owned(), AcylEnd::Nitrile),
            ("aldehyde".to_owned(), AcylEnd::Aldehyde),
            ("ohydrazide".to_owned(), AcylEnd::Hydrazide),
            ("amidine".to_owned(), AcylEnd::Amidine),
        ];
        for (ending, end) in endings {
            // `phthalimide`, `carbamide` and the like are not regular derivatives.
            if !s[at..].starts_with(&ending) {
                continue;
            }
            let clean = locants.replace('!', "");
            let Some(mut frag) = Frag::new(smiles, &clean) else {
                continue;
            };
            let centers: Vec<usize> = locants
                .split_whitespace()
                .enumerate()
                .filter(|(_, l)| l.contains('!'))
                .map(|(x, _)| x)
                .collect();
            let mono = stem == "form";
            let mut ok = true;
            for (k, &c) in centers.iter().enumerate() {
                let oxygen = frag
                    .mol
                    .neighbors(c)
                    .find(|&(y, o)| o == 2 && frag.mol.atoms[y].z == O)
                    .map(|(y, _)| y);
                ok &= oxygen.is_some_and(|o| frag.acyl(c, o, end, k).is_some());
                if !mono {
                    frag.slots.retain(|&x| x != c);
                }
            }
            if ok {
                let kind = match end {
                    AcylEnd::Anion => Kind::Anion,
                    AcylEnd::Acyl | AcylEnd::Amido => Kind::Radical,
                    _ => Kind::Molecule,
                };
                push_base(out, frag, kind, at + ending.len());
            }
        }
    }
}

fn apply_suffix(
    frag: &Frag,
    locants: &[String],
    count: usize,
    suffix: Suffix,
    ring: bool,
) -> Option<(Frag, Kind)> {
    let kind = match suffix {
        Suffix::Yl | Suffix::Ylidene => Kind::Radical,
        Suffix::Acyl(end, _) | Suffix::HeteroAcid(_, end) => match end {
            AcylEnd::Anion => Kind::Anion,
            AcylEnd::Acyl | AcylEnd::Amido => Kind::Radical,
            _ => Kind::Molecule,
        },
        _ => Kind::Molecule,
    };
    if let Suffix::Acyl(end, false) = suffix {
        // Chain ends only; the locants are implied.
        if ring || !locants.is_empty() || !(1..=2).contains(&count) {
            return None;
        }
        let n = frag.slots.len();
        let mut f = frag.clone();
        let ends = if count == 2 { vec![0, n - 1] } else { vec![0] };
        if count == 2 && n < 2 {
            return None;
        }
        for (k, &c) in ends.iter().enumerate() {
            if f.mol.atoms[c].z != C || f.sigma_valence(c) > 1 {
                return None;
            }
            let o = f.add(c, O, 2);
            f.acyl(c, o, end, k)?;
            f.slots.retain(|&x| x != c || n == 1);
        }
        return Some((f, kind));
    }
    let place = |atoms: &[usize]| -> Option<Frag> {
        let mut f = frag.clone();
        for (k, &x) in atoms.iter().enumerate() {
            let double = matches!(suffix, Suffix::Atom(_, 2) | Suffix::Imine | Suffix::Ylidene);
            if f.room(x) < if double && !f.mol.atoms[x].arom { 2 } else { 1 } {
                return None;
            }
            let label = |f: &mut Frag, n: usize| {
                f.loc.push((format!("n{}", "'".repeat(k)), n));
                f.number_nitrogen(x);
            };
            match suffix {
                Suffix::Acyl(end, _) => {
                    let c = f.add(x, C, 1);
                    let o = f.add(c, O, 2);
                    f.acyl(c, o, end, k)?;
                    f.number_nitrogen(x);
                }
                Suffix::HeteroAcid(acid, end) => {
                    f.hetero_acid(x, acid, end, k)?;
                    f.number_nitrogen(x);
                }
                Suffix::Atom(z, order) => {
                    let y = f.add(x, z, order);
                    if z == N {
                        f.loc.retain(|(l, _)| k > 0 || l != "n");
                        label(&mut f, y);
                    }
                }
                Suffix::Imine => {
                    let y = f.add(x, N, 2);
                    label(&mut f, y);
                }
                Suffix::Yl => f.open.push((x, 1)),
                Suffix::Ylidene => f.open.push((x, 2)),
            }
        }
        Some(f)
    };
    if matches!(suffix, Suffix::Yl | Suffix::Ylidene) && count != 1 {
        return None;
    }
    if !locants.is_empty() {
        if locants.len() != count {
            return None;
        }
        let atoms: Vec<usize> = locants
            .iter()
            .map(|l| frag.find(l))
            .collect::<Option<_>>()?;
        return Some((place(&atoms)?, kind));
    }
    // Chain radicals start at position 1; everything else needs a unique position.
    if matches!(suffix, Suffix::Yl | Suffix::Ylidene) && !ring {
        return Some((place(&[*frag.slots.first()?])?, kind));
    }
    let ketone = matches!(suffix, Suffix::Atom(O | S, 2));
    let explicit_alkene = ring && frag.mol.bonds.iter().any(|b| b.order == 2);
    let slots: Vec<(usize, usize)> = frag
        .slots
        .iter()
        .copied()
        .filter(|&x| frag.capacity(x) > usize::from(ketone && !frag.mol.atoms[x].arom))
        // An unlocated `-one` on a chain of three or more is not an aldehyde.
        .filter(|&x| !ketone || ring || frag.slots.len() < 3 || frag.mol.degree(x) > 1)
        .map(|x| (x, 1))
        .collect();
    if explicit_alkene
        && count == 1
        && slots
            .first()
            .is_some_and(|s| Some(&s.0) == frag.slots.first())
    {
        // `cyclohex-2-enone`: the characteristic group is at position 1.
        return Some((place(&[slots[0].0])?, kind));
    }
    let mut plans = Vec::new();
    distribute(&slots, count, &mut Vec::new(), &mut plans, 200);
    if plans.is_empty() || plans.len() >= 200 {
        return None;
    }
    let mut first: Option<Frag> = None;
    for plan in plans {
        let f = place(&plan)?;
        match &first {
            None => first = Some(f),
            Some(g) if !g.same_as(&f) => return None,
            Some(_) => {}
        }
    }
    Some((first?, kind))
}

// =================================================================================================
// Systematic name generator
// =================================================================================================

/// Locant: number plus optional fusion letter.
type Loc = (u32, String);

fn loc_of(label: &str) -> Loc {
    let digits = label.bytes().take_while(u8::is_ascii_digit).count();
    (
        label[..digits].parse().unwrap_or(0),
        label[digits..].to_owned(),
    )
}

fn loc_text(l: &Loc) -> String {
    format!("{}{}", l.0, l.1)
}

fn loc_list(locs: &[Loc]) -> String {
    locs.iter().map(loc_text).collect::<Vec<_>>().join(",")
}

/// Characteristic groups in order of seniority.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Class {
    Acid,
    Sulfonic,
    Ester,
    SulfonicEster,
    AcylHalide,
    SulfonylHalide,
    Amide,
    Sulfonamide,
    Nitrile,
    Aldehyde,
    Ketone,
    Alcohol,
    Thiol,
    Amine,
}

const CLASSES: [Class; 14] = [
    Class::Acid,
    Class::Sulfonic,
    Class::Ester,
    Class::SulfonicEster,
    Class::AcylHalide,
    Class::SulfonylHalide,
    Class::Amide,
    Class::Sulfonamide,
    Class::Nitrile,
    Class::Aldehyde,
    Class::Ketone,
    Class::Alcohol,
    Class::Thiol,
    Class::Amine,
];

impl Class {
    /// `(ending on a chain that includes the carbon, ending on a separate parent)`.
    const fn endings(self) -> (&'static str, &'static str) {
        match self {
            Self::Acid => ("oic acid", "carboxylic acid"),
            Self::Sulfonic => ("", "sulfonic acid"),
            Self::Ester => ("oate", "carboxylate"),
            Self::SulfonicEster => ("", "sulfonate"),
            Self::AcylHalide => ("oyl", "carbonyl"),
            Self::SulfonylHalide => ("", "sulfonyl"),
            Self::Amide => ("amide", "carboxamide"),
            Self::Sulfonamide => ("", "sulfonamide"),
            Self::Nitrile => ("nitrile", "carbonitrile"),
            Self::Aldehyde => ("al", "carbaldehyde"),
            Self::Ketone => ("", "one"),
            Self::Alcohol => ("", "ol"),
            Self::Thiol => ("", "thiol"),
            Self::Amine => ("", "amine"),
        }
    }

    /// The group's carbon can end a chain.
    const fn on_carbon(self) -> bool {
        matches!(
            self,
            Self::Acid
                | Self::Ester
                | Self::AcylHalide
                | Self::Amide
                | Self::Nitrile
                | Self::Aldehyde
        )
    }
}

/// One occurrence of a characteristic group.
#[derive(Clone, Debug)]
struct Occurrence {
    /// Acid carbon, sulfur, or the heteroatom itself.
    center: usize,
    /// Parent atom next to the center (the center itself for ketones).
    anchor: Option<usize>,
    /// Group atoms expressed by the suffix.
    atoms: Vec<usize>,
    /// `(atom, attached to)` for ester alkyls and nitrogen substituents.
    extra: Vec<(usize, usize)>,
    halogen: u8,
}

/// Parent hydride with one numbering.
#[derive(Clone, Debug)]
struct Parent {
    atoms: Vec<(Loc, usize)>,
    /// `3,4-dihydro-1H-`
    lead: String,
    /// Name without a final `e`.
    stem: String,
    final_e: bool,
    /// Indicated hydrogen the ring system always needs.
    indicated: Vec<Loc>,
    /// Hydrogen that is only there because of a suffix or prefix (`1H-pyridin-2-one`).
    added: Vec<Loc>,
    unsaturated: Vec<Loc>,
    ring: bool,
    /// Seniority; larger is better.
    rank: Vec<i64>,
    /// Locants may be dropped when only one position is cited.
    symmetric: bool,
}

impl Parent {
    fn loc(&self, x: usize) -> Option<&Loc> {
        self.atoms.iter().find(|a| a.1 == x).map(|a| &a.0)
    }

    fn contains(&self, x: usize) -> bool {
        self.loc(x).is_some()
    }

    fn is_benzene(&self) -> bool {
        self.ring && self.stem == "benzen"
    }
}

/// A substituent prefix.
#[derive(Clone, Debug, PartialEq, Eq)]
struct Prefix {
    text: String,
    /// Needs enclosing marks when cited.
    compound: bool,
}

impl Prefix {
    fn simple(text: &str) -> Self {
        Self {
            text: text.to_owned(),
            compound: false,
        }
    }

    fn compound(text: String) -> Self {
        Self {
            text,
            compound: true,
        }
    }

    fn cited(&self) -> String {
        if self.compound {
            enclose(&self.text)
        } else {
            self.text.clone()
        }
    }

    /// Alphanumerical order ignores locants, enclosing marks and italic prefixes.
    fn order_key(&self) -> String {
        let text = self.text.trim_start_matches("tert-").replace("(tert-", "(");
        let mut out = String::new();
        let mut depth_stereo = false;
        for (i, c) in text.char_indices() {
            // Stereodescriptors like `(1S)-` do not count.
            if c == '(' {
                let close = text[i..].find(')').map_or(0, |e| i + e);
                let inner = &text[(i + 1).min(text.len())..close.max(i + 1).min(text.len())];
                depth_stereo = !inner.is_empty()
                    && inner.split(',').all(|p| {
                        p.ends_with(['R', 'S', 'E', 'Z'])
                            && p[..p.len() - 1]
                                .chars()
                                .all(|c| c.is_ascii_digit() || c.is_ascii_lowercase())
                    });
            } else if c == ')' {
                depth_stereo = false;
            } else if !depth_stereo && c.is_ascii_lowercase() {
                out.push(c);
            }
        }
        out
    }
}

/// Wraps in the next kind of enclosing mark: `( )`, `[ ]`, `{ }`, `( )`, ...
fn enclose(text: &str) -> String {
    // Marks that belong to ring names (`imidazo[1,2-a]`, `bicyclo[2.2.1]`) or stereodescriptors do
    // not count as nesting.
    let bytes = text.as_bytes();
    let (mut depth, mut deepest) = (0usize, 0usize);
    let mut skipped = Vec::new();
    for (i, &c) in bytes.iter().enumerate() {
        match c {
            b'(' | b'[' | b'{' => {
                let inner = matching_bracket(text, i).map_or("", |e| &text[i + 1..e]);
                let literal = match c {
                    b'(' => inner.split(',').all(|p| {
                        p.ends_with(['R', 'S', 'E', 'Z'])
                            && p[..p.len() - 1]
                                .bytes()
                                .all(|c| c.is_ascii_digit() || c.is_ascii_lowercase())
                    }),
                    b'[' => {
                        inner.starts_with(|n: char| n.is_ascii_digit())
                            && inner.len() <= 16
                            && !inner.contains("yl")
                            && inner.bytes().all(|c| {
                                c.is_ascii_digit()
                                    || c.is_ascii_lowercase()
                                    || b",.-'^()".contains(&c)
                            })
                    }
                    _ => false,
                };
                skipped.push(literal);
                if !literal {
                    depth += 1;
                    deepest = deepest.max(depth);
                }
            }
            b')' | b']' | b'}' if skipped.pop() == Some(false) => depth -= 1,
            _ => {}
        }
    }
    match deepest % 3 {
        0 => format!("({text})"),
        1 => format!("[{text}]"),
        _ => format!("{{{text}}}"),
    }
}

fn multiplier(n: usize, compound: bool) -> Option<&'static str> {
    Some(match (n, compound) {
        (1, _) => "",
        (2, false) => "di",
        (3, false) => "tri",
        (4, false) => "tetra",
        (5, false) => "penta",
        (6, false) => "hexa",
        (7, false) => "hepta",
        (8, false) => "octa",
        (9, false) => "nona",
        (10, false) => "deca",
        (11, false) => "undeca",
        (12, false) => "dodeca",
        (13, false) => "trideca",
        (14, false) => "tetradeca",
        (15, false) => "pentadeca",
        (16, false) => "hexadeca",
        (17, false) => "heptadeca",
        (18, false) => "octadeca",
        (2, true) => "bis",
        (3, true) => "tris",
        (4, true) => "tetrakis",
        _ => return None,
    })
}

/// Multiplier and prefix, avoiding misreadings such as `didecyl` for C12 stems.
fn multiplied(prefix: &Prefix, n: usize) -> Option<String> {
    if n == 1 {
        return Some(prefix.cited());
    }
    if prefix.compound {
        return Some(format!("{}{}", multiplier(n, true)?, prefix.cited()));
    }
    let text = format!("{}{}", multiplier(n, false)?, prefix.text);
    // `disulfanyl` and `tridecyl` mean something else.
    if prefix.text == "sulfanyl" || (n >= 3 && prefix.text.starts_with("dec")) {
        return Some(format!("{}({})", multiplier(n, true)?, prefix.text));
    }
    Some(text)
}

/// A prefix with its ring or chain locants and its nitrogen locants.
type CitedPrefix = (Prefix, Vec<Loc>, Vec<String>);

struct Namer<'a> {
    mol: &'a Mol,
    in_ring: Vec<bool>,
    /// Ring system index per atom.
    system: Vec<Option<usize>>,
    systems: Vec<Vec<usize>>,
    labels: Vec<Option<u8>>,
    geometry: Vec<Option<u8>>,
    budget: std::cell::Cell<usize>,
    ring_memo: std::cell::RefCell<HashMap<usize, Vec<Parent>>>,
    prefix_memo: std::cell::RefCell<HashMap<(usize, usize), Option<Prefix>>>,
}

fn generate_name(mol: &Mol) -> Option<String> {
    let n = mol.atoms.len();
    if n == 0
        || n > MAX_NAMING_ATOMS
        || mol.component_count() != 1
        || mol.atoms.iter().any(|a| a.radical || a.z == 0)
    {
        return None;
    }
    let bonds_in_ring = mol.ring_bonds();
    let in_ring: Vec<bool> = (0..n)
        .map(|x| mol.adj[x].iter().any(|&b| bonds_in_ring[b]))
        .collect();
    let mut system = vec![None; n];
    let mut systems: Vec<Vec<usize>> = Vec::new();
    for start in 0..n {
        if !in_ring[start] || system[start].is_some() {
            continue;
        }
        let id = systems.len();
        let mut part = vec![start];
        system[start] = Some(id);
        let mut head = 0;
        while head < part.len() {
            for &b in &mol.adj[part[head]] {
                let y = mol.bonds[b].other(part[head]);
                if bonds_in_ring[b] && system[y].is_none() {
                    system[y] = Some(id);
                    part.push(y);
                }
            }
            head += 1;
        }
        systems.push(part);
    }
    let mut labels = vec![None; n];
    for (x, slot) in labels.iter_mut().enumerate() {
        if mol.atoms[x].chiral.is_some() {
            *slot = Some(cip_label(mol, x)?);
        }
    }
    let geometry = (0..mol.bonds.len()).map(|b| ez_label(mol, b)).collect();
    let namer = Namer {
        mol,
        in_ring,
        system,
        systems,
        labels,
        geometry,
        budget: std::cell::Cell::new(120_000),
        ring_memo: std::cell::RefCell::default(),
        prefix_memo: std::cell::RefCell::default(),
    };
    let name = namer.molecule()?;
    if namer.budget.get() == 0 {
        return None;
    }
    // Only names that lead back to the same structure are worth showing.
    let back = parse_systematic(&name)?;
    let mode = if mol
        .bonds
        .iter()
        .zip(&namer.geometry)
        .any(|(b, g)| b.ez.is_some() && g.is_none())
    {
        StereoMode::Dictionary
    } else {
        StereoMode::Exact
    };
    isomorphic(mol, &back, mode).then_some(name)
}

impl Namer<'_> {
    fn z(&self, x: usize) -> u8 {
        self.mol.atoms[x].z
    }

    /// Terminal doubly bonded oxygen (or `z`) on `x`.
    fn double_to(&self, x: usize, z: u8) -> Option<usize> {
        self.mol
            .neighbors(x)
            .find(|&(y, o)| {
                o == 2 && self.z(y) == z && self.mol.degree(y) == 1 && self.mol.atoms[y].charge == 0
            })
            .map(|(y, _)| y)
    }

    fn others(&self, x: usize, skip: &[usize]) -> Vec<usize> {
        self.mol
            .neighbors(x)
            .map(|(y, _)| y)
            .filter(|y| !skip.contains(y))
            .collect()
    }

    fn is_hydroxy(&self, x: usize) -> bool {
        self.z(x) == O
            && self.mol.degree(x) == 1
            && self.mol.atoms[x].h == 1
            && self.mol.atoms[x].charge == 0
    }

    fn is_nitrile_carbon(&self, x: usize) -> bool {
        self.z(x) == C
            && self
                .mol
                .neighbors(x)
                .any(|(y, o)| o == 3 && self.z(y) == N && self.mol.degree(y) == 1)
    }

    /// Acyl center: acyclic carbon with a terminal `=O`, returned with its oxygen.
    fn acyl_oxygen(&self, x: usize) -> Option<usize> {
        (self.z(x) == C && !self.in_ring[x]).then(|| self.double_to(x, O))?
    }

    fn is_carboxy(&self, x: usize) -> bool {
        self.acyl_oxygen(x)
            .is_some_and(|o| self.others(x, &[o]).iter().any(|&y| self.is_hydroxy(y)))
    }

    /// Characteristic groups of one class.
    fn occurrences(&self, class: Class) -> Vec<Occurrence> {
        let mut out = Vec::new();
        for x in 0..self.mol.atoms.len() {
            if self.mol.atoms[x].charge != 0 {
                continue;
            }
            match class {
                Class::Acid | Class::Ester | Class::AcylHalide | Class::Amide | Class::Aldehyde => {
                    let Some(o) = self.acyl_oxygen(x) else {
                        continue;
                    };
                    let rest = self.others(x, &[o]);
                    let carbons: Vec<usize> =
                        rest.iter().copied().filter(|&y| self.z(y) == C).collect();
                    let hetero: Vec<usize> =
                        rest.iter().copied().filter(|&y| self.z(y) != C).collect();
                    if carbons.len() > 1 {
                        continue;
                    }
                    let anchor = carbons.first().copied();
                    let mut found = Occurrence {
                        center: x,
                        anchor,
                        atoms: vec![o],
                        extra: Vec::new(),
                        halogen: 0,
                    };
                    let matches = match (class, &hetero[..]) {
                        (Class::Aldehyde, []) => self.mol.atoms[x].h > 0,
                        (Class::Acid, &[y]) => self.is_hydroxy(y),
                        (Class::Ester, &[y]) => {
                            self.z(y) == O && self.mol.degree(y) == 2 && {
                                let r = self.others(y, &[x]);
                                found.extra = r.iter().map(|&r| (r, y)).collect();
                                r.len() == 1
                                    && self.z(r[0]) == C
                                    && self.acyl_oxygen(r[0]).is_none()
                            }
                        }
                        (Class::AcylHalide, &[y]) => {
                            found.halogen = self.z(y);
                            matches!(self.z(y), F | CL | BR | I)
                        }
                        (Class::Amide, &[y]) => {
                            found.extra = self.others(y, &[x]).iter().map(|&r| (r, y)).collect();
                            self.z(y) == N
                                && !self.in_ring[y]
                                && self.mol.atoms[y].charge == 0
                                && self.mol.neighbors(y).all(|(_, o)| o == 1)
                        }
                        _ => false,
                    };
                    if matches {
                        found.atoms.extend(hetero);
                        out.push(found);
                    }
                }
                Class::Nitrile => {
                    if self.is_nitrile_carbon(x) {
                        let n: Vec<usize> = self
                            .mol
                            .neighbors(x)
                            .filter(|&(_, o)| o == 3)
                            .map(|(y, _)| y)
                            .collect();
                        let anchor = self.others(x, &n).first().copied();
                        if anchor.is_some_and(|a| self.z(a) != C) {
                            continue;
                        }
                        out.push(Occurrence {
                            center: x,
                            anchor,
                            atoms: n,
                            extra: Vec::new(),
                            halogen: 0,
                        });
                    }
                }
                Class::Sulfonic
                | Class::SulfonicEster
                | Class::SulfonylHalide
                | Class::Sulfonamide => {
                    if self.z(x) != S || self.in_ring[x] || self.mol.degree(x) != 4 {
                        continue;
                    }
                    let oxo: Vec<usize> = self
                        .mol
                        .neighbors(x)
                        .filter(|&(y, o)| o == 2 && self.z(y) == O)
                        .map(|(y, _)| y)
                        .collect();
                    let rest = self.others(x, &oxo);
                    let [a, b] = rest[..] else {
                        continue;
                    };
                    for (anchor, y) in [(a, b), (b, a)] {
                        if self.z(anchor) != C || oxo.len() != 2 {
                            continue;
                        }
                        let r = self.others(y, &[x]);
                        let ok = match class {
                            Class::Sulfonic => self.is_hydroxy(y),
                            Class::SulfonicEster => {
                                self.z(y) == O
                                    && r.len() == 1
                                    && self.z(r[0]) == C
                                    && self.acyl_oxygen(r[0]).is_none()
                            }
                            Class::SulfonylHalide => matches!(self.z(y), F | CL | BR | I),
                            _ => {
                                self.z(y) == N
                                    && !self.in_ring[y]
                                    && self.mol.neighbors(y).all(|(_, o)| o == 1)
                            }
                        };
                        if ok {
                            let mut atoms = oxo.clone();
                            atoms.extend([x, y]);
                            out.push(Occurrence {
                                center: x,
                                anchor: Some(anchor),
                                atoms,
                                extra: r.iter().map(|&r| (r, y)).collect(),
                                halogen: self.z(y),
                            });
                        }
                    }
                }
                Class::Ketone => {
                    if self.z(x) != C {
                        continue;
                    }
                    if let Some(o) = self.double_to(x, O) {
                        let rest = self.others(x, &[o]);
                        // Outside rings: C(=O) between carbons, or acylated ring nitrogen.
                        let fits = self.in_ring[x]
                            || (rest.len() == 2
                                && rest.iter().all(|&y| {
                                    self.z(y) == C || (self.z(y) == N && self.in_ring[y])
                                })
                                && rest.iter().any(|&y| self.z(y) == C));
                        if fits {
                            out.push(Occurrence {
                                center: x,
                                anchor: Some(x),
                                atoms: vec![o],
                                extra: Vec::new(),
                                halogen: 0,
                            });
                        }
                    }
                }
                Class::Alcohol | Class::Thiol => {
                    let z = if class == Class::Alcohol { O } else { S };
                    if self.z(x) == z && self.mol.degree(x) == 1 && self.mol.atoms[x].h == 1 {
                        let a = self.others(x, &[])[0];
                        if self.z(a) == C {
                            out.push(Occurrence {
                                center: x,
                                anchor: Some(a),
                                atoms: vec![x],
                                extra: Vec::new(),
                                halogen: 0,
                            });
                        }
                    }
                }
                Class::Amine => {
                    if self.z(x) != N
                        || self.in_ring[x]
                        || self.mol.neighbors(x).any(|(_, o)| o != 1)
                    {
                        continue;
                    }
                    let around = self.others(x, &[]);
                    if around.iter().any(|&y| {
                        self.z(y) != C || self.acyl_oxygen(y).is_some() || self.is_nitrile_carbon(y)
                    }) {
                        continue;
                    }
                    for &a in &around {
                        out.push(Occurrence {
                            center: x,
                            anchor: Some(a),
                            atoms: vec![x],
                            extra: around
                                .iter()
                                .filter(|&&y| y != a)
                                .map(|&y| (y, x))
                                .collect(),
                            halogen: 0,
                        });
                    }
                }
            }
        }
        out
    }

    // --- parents ------------------------------------------------------------------------------

    /// Carbon that may be a member of a chain in this role.
    fn chain_carbon(&self, x: usize, class: Option<Class>) -> bool {
        self.z(x) == C
            && !self.in_ring[x]
            && self.mol.atoms[x].charge == 0
            && (class == Some(Class::Nitrile) || !self.is_nitrile_carbon(x))
            && (class == Some(Class::Acid) || !self.is_carboxy(x))
            // Carbons that only connect heteroatoms (isocyanate, carbamate, urea).
            && !(self.mol.atoms[x].h == 0
                && self.mol.neighbors(x).all(|(y, _)| self.z(y) != C)
                && self.mol.neighbors(x).any(|(_, o)| o > 1))
    }

    /// All chains, optionally restricted to those containing `through`.
    fn chains(&self, class: Option<Class>, through: Option<usize>) -> Vec<Vec<usize>> {
        self.chains_in(class, through, None, false)
    }

    /// Scoped acyclic carbon chain enumeration. Restricting to the connected component of
    /// `through` (excluding `avoid`) keeps prefix naming linear/polynomial on large (`>60`-atom)
    /// protected intermediates.
    fn chains_in(
        &self,
        class: Option<Class>,
        through: Option<usize>,
        avoid: Option<usize>,
        start_at_through: bool,
    ) -> Vec<Vec<usize>> {
        let n = self.mol.atoms.len();
        let allowed: Vec<bool> = (0..n)
            .map(|x| {
                Some(x) != avoid
                    && (self.chain_carbon(x, class) || Some(x) == through)
                    && !self.in_ring[x]
            })
            .collect();
        let starts: Vec<usize> = match through {
            Some(t) if !allowed[t] => return Vec::new(),
            Some(t) if start_at_through => vec![t],
            Some(t) => {
                // Collect only the acyclic-carbon connected component containing `t`.
                let mut seen = vec![false; n];
                seen[t] = true;
                let mut comp = vec![t];
                let mut head = 0;
                while head < comp.len() {
                    let x = comp[head];
                    head += 1;
                    for (y, _) in self.mol.neighbors(x) {
                        if allowed[y] && !seen[y] {
                            seen[y] = true;
                            comp.push(y);
                        }
                    }
                }
                comp
            }
            None => (0..n).filter(|&x| allowed[x]).collect(),
        };
        let mut out = Vec::new();
        for start in starts {
            let mut stack = vec![vec![start]];
            while let Some(path) = stack.pop() {
                let last = path[path.len() - 1];
                for (y, _) in self.mol.neighbors(last) {
                    if allowed[y] && !path.contains(&y) {
                        let mut longer = path.clone();
                        longer.push(y);
                        stack.push(longer);
                    }
                }
                if through.is_none_or(|t| path.contains(&t)) {
                    out.push(path);
                }
                if out.len() > 20_000 || out.last().is_some_and(|p| p.len() > 30) {
                    // No numeral for the main chain: give up on the whole name.
                    self.budget.set(0);
                    return Vec::new();
                }
            }
        }
        out
    }

    fn chain_parent(&self, path: &[usize]) -> Option<Parent> {
        let n = path.len();
        let stem = STEMS.iter().find(|s| s.1 == n)?.0;
        let atoms: Vec<(Loc, usize)> = path
            .iter()
            .enumerate()
            .map(|(i, &x)| ((u32::try_from(i + 1).unwrap_or(0), String::new()), x))
            .collect();
        let (enes, ynes) = self.multiple_bonds(&atoms, false);
        let unsaturated: Vec<Loc> = {
            let mut v = [enes.clone(), ynes.clone()].concat();
            v.sort();
            v
        };
        Some(Parent {
            stem: hydride_stem(stem, &enes, &ynes, n)?,
            final_e: true,
            lead: String::new(),
            indicated: Vec::new(),
            added: Vec::new(),
            ring: false,
            rank: vec![
                0,
                i64::try_from(n).unwrap_or(0),
                i64::try_from(unsaturated.len()).unwrap_or(0),
                i64::try_from(enes.len()).unwrap_or(0),
            ],
            unsaturated,
            atoms,
            symmetric: n <= 2,
        })
    }

    /// Locants of double and triple bonds between consecutive skeleton atoms.
    fn multiple_bonds(&self, atoms: &[(Loc, usize)], ring: bool) -> (Vec<Loc>, Vec<Loc>) {
        let (mut enes, mut ynes) = (Vec::new(), Vec::new());
        let n = atoms.len();
        for i in 0..n {
            let j = if i + 1 < n {
                i + 1
            } else if ring && n > 2 {
                0
            } else {
                continue;
            };
            match self.mol.order_between(atoms[i].1, atoms[j].1) {
                2 => enes.push(atoms[i].0.clone()),
                3 => ynes.push(atoms[i].0.clone()),
                _ => {}
            }
        }
        (enes, ynes)
    }

    /// Every numbering of a ring system.
    fn ring_parents(&self, id: usize) -> Vec<Parent> {
        if let Some(hit) = self.ring_memo.borrow().get(&id) {
            return hit.clone();
        }
        let found = self.number_ring(id);
        self.ring_memo.borrow_mut().insert(id, found.clone());
        found
    }

    fn number_ring(&self, id: usize) -> Vec<Parent> {
        let system = &self.systems[id];
        if system
            .iter()
            .any(|&x| self.mol.atoms[x].charge != 0 || self.mol.atoms[x].isotope != 0)
        {
            return Vec::new();
        }
        let (sub, map) = self.mol.subgraph(system);
        let mut back = vec![0; system.len()];
        for (&old, &new) in &map {
            back[new] = old;
        }
        let saturated = sub.bonds.iter().all(|b| b.order == 1);
        let mut out = Vec::new();
        let hetero = |z: u8| sub.atoms.iter().filter(|a| a.z == z).count();
        let count = |n: usize| i64::try_from(n).unwrap_or(0);
        let hetero_total = sub.atoms.iter().filter(|a| a.z != C).count();
        let rank = vec![
            1,
            i64::from(hetero_total > 0),
            i64::from(hetero(N) > 0),
            count(sub.bonds.len()) - count(sub.atoms.len()),
            count(sub.atoms.len()),
            count(hetero_total),
            count(hetero(O)),
            count(hetero(S)),
            count(sub.bonds.iter().filter(|b| b.order == 2).count()),
        ];
        let numbered = |labels: &str, mapping: &[usize]| -> Vec<(Loc, usize)> {
            let mut atoms: Vec<(Loc, usize)> = labels
                .split_whitespace()
                .enumerate()
                .map(|(i, l)| (loc_of(l), back[mapping[i]]))
                .collect();
            atoms.sort();
            atoms
        };
        if saturated {
            for (name, labels, template) in &templates().saturated {
                for mapping in skeleton_matches(template, &sub) {
                    out.push(Parent {
                        atoms: numbered(labels, &mapping),
                        lead: String::new(),
                        stem: name.strip_suffix('e').unwrap_or(name).to_owned(),
                        final_e: name.ends_with('e'),
                        indicated: Vec::new(),
                        added: Vec::new(),
                        unsaturated: Vec::new(),
                        ring: true,
                        rank: rank.clone(),
                        symmetric: false,
                    });
                }
                if !out.is_empty() {
                    return out;
                }
            }
        }
        let monocycle = sub.atoms.len() == sub.bonds.len();
        let carbocycle = hetero_total == 0;
        for (name, labels, template, needs_h) in &templates().mancude {
            for mapping in skeleton_matches(template, &sub) {
                // Ring atoms that could take part in a double bond but do not.
                let mut spare: Vec<(Loc, usize)> = labels
                    .split_whitespace()
                    .enumerate()
                    .filter(|&(i, _)| {
                        template.atoms[i].arom && sub.neighbors(mapping[i]).all(|(_, o)| o != 2)
                    })
                    .map(|(i, l)| (loc_of(l), back[mapping[i]]))
                    .collect();
                spare.sort();
                if carbocycle && monocycle && !spare.is_empty() {
                    break;
                }
                // Positions with an exocyclic double bond need no hydrogen prefix.
                let mut hydro: Vec<Loc> = spare
                    .into_iter()
                    .filter(|&(_, x)| self.mol.neighbors(x).all(|(_, o)| o == 1))
                    .map(|(l, _)| l)
                    .collect();
                let mut indicated = Vec::new();
                if hydro.len() % 2 == 1 {
                    indicated.push(hydro.remove(0));
                }
                let mut lead = String::new();
                if !hydro.is_empty() {
                    let Some(m) = multiplier(hydro.len(), false) else {
                        continue;
                    };
                    let _ = write!(lead, "{}-{m}hydro", loc_list(&hydro));
                }
                if !indicated.is_empty() {
                    let dash = if lead.is_empty() { "" } else { "-" };
                    let _ = write!(lead, "{dash}{}H-", loc_list(&indicated));
                }
                out.push(Parent {
                    atoms: numbered(labels, &mapping),
                    lead,
                    stem: name.strip_suffix('e').unwrap_or(name).to_owned(),
                    final_e: name.ends_with('e'),
                    indicated: if *needs_h {
                        indicated.clone()
                    } else {
                        Vec::new()
                    },
                    added: if *needs_h { Vec::new() } else { indicated },
                    unsaturated: hydro,
                    ring: true,
                    rank: rank.clone(),
                    symmetric: *name == "benzene",
                });
            }
            if !out.is_empty() {
                return out;
            }
        }
        if carbocycle && monocycle {
            let Some(cycle) = self
                .mol
                .small_rings(sub.atoms.len())
                .into_iter()
                .find(|r| r.len() == system.len() && system.contains(&r[0]))
            else {
                return out;
            };
            let Some(&(stem, n)) = STEMS.iter().find(|s| s.1 == cycle.len()) else {
                return out;
            };
            for start in 0..n {
                for forward in [true, false] {
                    let atoms: Vec<(Loc, usize)> = (0..n)
                        .map(|i| {
                            let k = if forward {
                                (start + i) % n
                            } else {
                                (start + n - i) % n
                            };
                            ((u32::try_from(i + 1).unwrap_or(0), String::new()), cycle[k])
                        })
                        .collect();
                    self.push_hydride(
                        &atoms,
                        &format!("cyclo{stem}"),
                        rank.clone(),
                        true,
                        &mut out,
                    );
                }
            }
            return out;
        }
        self.von_baeyer(&sub, &back, &rank, &mut out);
        out
    }

    fn push_hydride(
        &self,
        atoms: &[(Loc, usize)],
        stem: &str,
        rank: Vec<i64>,
        cycle: bool,
        out: &mut Vec<Parent>,
    ) {
        let (enes, ynes) = self.multiple_bonds(atoms, cycle);
        let Some(text) = hydride_stem(stem, &enes, &ynes, atoms.len().max(3)) else {
            return;
        };
        let mut unsaturated = [enes, ynes].concat();
        unsaturated.sort();
        out.push(Parent {
            atoms: atoms.to_vec(),
            lead: String::new(),
            stem: text,
            final_e: true,
            indicated: Vec::new(),
            added: Vec::new(),
            symmetric: cycle && unsaturated.is_empty(),
            unsaturated,
            ring: true,
            rank,
        });
    }

    /// Bicyclic, tricyclic, and spiro/dispiro skeletons, with replacement prefixes for heteroatoms.
    fn von_baeyer(&self, sub: &Mol, back: &[usize], rank: &[i64], out: &mut Vec<Parent>) {
        let n = sub.atoms.len();
        let Some(&(stem, _)) = STEMS.iter().find(|s| s.1 == n) else {
            return;
        };
        // The name of a delocalized system would depend on the Kekulé structure that was drawn.
        if sub.resonance_codes().contains(&AROM) {
            return;
        }
        let mut templates_to_try: Vec<(String, Frag)> = Vec::new();
        if sub.bonds.len() == n + 1 {
            for a in (1..n).rev() {
                for b in 1..=a {
                    if a + b + 2 <= n && n - a - b - 2 <= b {
                        let c = n - a - b - 2;
                        if let Some(t) = polycycle(&[a, b, c], n, false) {
                            templates_to_try.push((format!("bicyclo[{a}.{b}.{c}]"), t));
                        }
                    }
                }
                if a >= 2 && n > 2 * a && n - a > a {
                    let b = n - a - 1;
                    if let Some(t) = polycycle(&[a, b], n, true) {
                        templates_to_try.push((format!("spiro[{a}.{b}]"), t));
                    }
                }
            }
        } else if sub.bonds.len() == n + 2 && n <= 14 {
            // Dispiro cages (`dispiro[a.b.c.d]`) when at least two degree-4 spiro atoms exist.
            let deg4 = (0..n).filter(|&x| sub.degree(x) == 4).count();
            if deg4 >= 2 {
                for a in 2..=n.saturating_sub(4) {
                    for c in a..=n.saturating_sub(a + 2) {
                        let rem = n.saturating_sub(a + c + 2);
                        if rem < 2 {
                            continue;
                        }
                        for b in 0..=rem {
                            let d = rem - b;
                            if let Some(t) = dispiro_cycle(a, b, c, d, n) {
                                templates_to_try.push((format!("dispiro[{a}.{b}.{c}.{d}]"), t));
                            }
                        }
                    }
                }
            }
            // Tricyclic von Baeyer cages (`tricyclo[a.b.c.d^x,y]`).
            for a in (1..n).rev() {
                for b in (1..=a).rev() {
                    for c in (0..=b).rev() {
                        let main_n = a + b + c + 2;
                        if main_n > n {
                            continue;
                        }
                        let d = n - main_n;
                        if d > c {
                            continue;
                        }
                        for x in 1..main_n {
                            for y in (x + 1)..=main_n {
                                if let Some(t) = tricycle(a, b, c, d, x, y, n) {
                                    templates_to_try
                                        .push((format!("tricyclo[{a}.{b}.{c}.{d}^{x},{y}]"), t));
                                }
                            }
                        }
                    }
                }
            }
        } else {
            return;
        }
        let mut bare = sub.clone();
        for a in &mut bare.atoms {
            a.z = C;
        }
        let mut best: Option<Vec<Loc>> = None;
        for (word, template) in templates_to_try {
            for mapping in skeleton_matches(&template.mol, &bare) {
                let atoms: Vec<(Loc, usize)> = (0..n)
                    .map(|i| {
                        (
                            (u32::try_from(i + 1).unwrap_or(0), String::new()),
                            back[mapping[i]],
                        )
                    })
                    .collect();
                let mut replaced = String::new();
                let mut hetero: Vec<Loc> = Vec::new();
                for (z, w) in [
                    (O, "oxa"),
                    (S, "thia"),
                    (N, "aza"),
                    (SI, "sila"),
                    (B, "bora"),
                ] {
                    let locs: Vec<Loc> = atoms
                        .iter()
                        .filter(|a| self.z(a.1) == z)
                        .map(|a| a.0.clone())
                        .collect();
                    if locs.is_empty() {
                        continue;
                    }
                    let Some(m) = multiplier(locs.len(), false) else {
                        return;
                    };
                    let dash = if replaced.is_empty() { "" } else { "-" };
                    let _ = write!(replaced, "{dash}{}-{m}{w}", loc_list(&locs));
                    hetero.extend(locs);
                }
                hetero.sort();
                if best.as_ref().is_some_and(|b| hetero > *b) {
                    continue;
                }
                if best.as_ref().is_none_or(|b| hetero < *b) {
                    out.clear();
                    best = Some(hetero);
                }
                self.push_hydride(
                    &atoms,
                    &format!("{replaced}{word}{stem}"),
                    rank.to_vec(),
                    false,
                    out,
                );
            }
            if !out.is_empty() {
                return;
            }
        }
    }

    // --- prefixes -----------------------------------------------------------------------------

    /// Prefix for the branch starting at `x`, seen from `from`.
    fn prefix(&self, x: usize, from: usize) -> Option<Prefix> {
        if let Some(hit) = self.prefix_memo.borrow().get(&(x, from)) {
            return hit.clone();
        }
        let found = self.work_out_prefix(x, from);
        self.prefix_memo
            .borrow_mut()
            .insert((x, from), found.clone());
        found
    }

    fn work_out_prefix(&self, x: usize, from: usize) -> Option<Prefix> {
        let left = self.budget.get();
        if left == 0 {
            return None;
        }
        self.budget.set(left - 1);
        let atom = &self.mol.atoms[x];
        let order = self.mol.order_between(x, from);
        if order == 2 {
            return self.double_prefix(x, from);
        }
        if order != 1 {
            return None;
        }
        let rest = self.others(x, &[from]);
        if atom.charge == 1 && atom.z == N {
            let minus = rest
                .iter()
                .any(|&y| self.z(y) == O && self.mol.atoms[y].charge == -1);
            let oxo = self.double_to(x, O).is_some();
            return (minus && oxo && rest.len() == 2).then(|| Prefix::simple("nitro"));
        }
        if atom.charge != 0 {
            return None;
        }
        if self.in_ring[x] {
            return self.radical(x, from);
        }
        match atom.z {
            H if atom.isotope == 2 => Some(Prefix::simple("deuterio")),
            F => Some(Prefix::simple("fluoro")),
            CL if rest.is_empty() => Some(Prefix::simple("chloro")),
            BR if rest.is_empty() => Some(Prefix::simple("bromo")),
            I if rest.is_empty() => Some(Prefix::simple("iodo")),
            O => match rest[..] {
                [] => Some(Prefix::simple("hydroxy")),
                [y] if self.z(y) == C => Some(alkoxy(&self.prefix(y, x)?)),
                [y] if self.z(y) == SI => Some(Prefix::compound(format!(
                    "{}oxy",
                    self.prefix(y, x)?.cited()
                ))),
                _ => None,
            },
            S => self.sulfur_prefix(x, &rest),
            // Hydrazine derivatives other than azo and nitroso compounds are not covered.
            N if self.z(from) == N && !self.in_ring[from] && self.mol.atoms[x].charge == 0 => {
                let keeps = self
                    .mol
                    .neighbors(x)
                    .any(|(y, o)| o == 2 && matches!(self.z(y), N | O));
                keeps.then(|| self.nitrogen_prefix(x, &rest))?
            }
            N => self.nitrogen_prefix(x, &rest),
            C => {
                if self.is_nitrile_carbon(x) {
                    return Some(Prefix::simple("cyano"));
                }
                if self.is_carboxy(x) {
                    return Some(Prefix::simple("carboxy"));
                }
                if let Some(o) = self.acyl_oxygen(x) {
                    return self.acyl_prefix(x, o, from);
                }
                self.radical(x, from)
            }
            B if rest.len() == 2 && rest.iter().all(|&y| self.is_hydroxy(y)) => {
                Some(Prefix::simple("borono"))
            }
            SI if rest.len() == 3 => {
                let run = self.run(&rest, x)?;
                let name = match run.as_str() {
                    "tert-butyl(dimethyl)" => "tert-butyldimethylsilyl".to_owned(),
                    "tert-butyl(diphenyl)" => "tert-butyldiphenylsilyl".to_owned(),
                    "tris(propan-2-yl)" => "triisopropylsilyl".to_owned(),
                    _ => format!("{run}silyl"),
                };
                Some(Prefix::compound(name))
            }
            P if rest.len() == 2 && self.mol.degree(x) == 3 => Some(Prefix::compound(format!(
                "{}phosphanyl",
                self.run(&rest, x)?
            ))),
            _ => None,
        }
    }

    /// Unlocated prefixes cited one after another: `tert-butyl(dimethyl)`.
    fn run(&self, atoms: &[usize], center: usize) -> Option<String> {
        let mut all: Vec<Prefix> = atoms
            .iter()
            .map(|&y| self.prefix(y, center))
            .collect::<Option<_>>()?;
        all.sort_by_key(|p| (p.order_key(), p.text.clone()));
        let mut parts: Vec<(Prefix, usize)> = Vec::new();
        for p in all {
            match parts.last_mut() {
                Some((q, n)) if *q == p => *n += 1,
                _ => parts.push((p, 1)),
            }
        }
        let mut out = String::new();
        for (i, (p, n)) in parts.iter().enumerate() {
            let text = multiplied(p, *n)?;
            if i > 0 && !p.compound {
                let _ = write!(out, "({text})");
            } else {
                out.push_str(&text);
            }
        }
        Some(out)
    }

    fn sulfur_prefix(&self, x: usize, rest: &[usize]) -> Option<Prefix> {
        let oxo: Vec<usize> = rest
            .iter()
            .copied()
            .filter(|&y| self.z(y) == O && self.mol.order_between(x, y) == 2)
            .collect();
        let others: Vec<usize> = rest.iter().copied().filter(|y| !oxo.contains(y)).collect();
        match (oxo.len(), &others[..]) {
            (0, []) => Some(Prefix::simple("sulfanyl")),
            (2, &[y]) if self.is_hydroxy(y) => Some(Prefix::simple("sulfo")),
            (2, &[y]) if self.z(y) == N && !self.in_ring[y] => {
                let subs = self.others(y, &[x]);
                if self.mol.neighbors(y).any(|(_, o)| o != 1) {
                    return None;
                }
                Some(self.on_nitrogen(&subs, y, "sulfamoyl")?)
            }
            (n @ 0..=2, &[y]) => {
                let link = ["sulfanyl", "sulfinyl", "sulfonyl"][n];
                Some(Prefix::compound(format!(
                    "{}{link}",
                    self.prefix(y, x)?.cited()
                )))
            }
            _ => None,
        }
    }

    /// `amino`, `dimethylamino`, `ethyl(methyl)carbamoyl`, ...
    fn on_nitrogen(&self, subs: &[usize], n: usize, word: &str) -> Option<Prefix> {
        if subs.is_empty() {
            return Some(Prefix::simple(word));
        }
        Some(Prefix::compound(format!("{}{word}", self.run(subs, n)?)))
    }

    fn nitrogen_prefix(&self, x: usize, rest: &[usize]) -> Option<Prefix> {
        let double = self.mol.neighbors(x).find(|&(_, o)| o == 2).map(|(y, _)| y);
        if let Some(y) = double {
            let beyond = self.others(y, &[x]);
            return match (self.z(y), &beyond[..]) {
                (O, []) => Some(Prefix::simple("nitroso")),
                (C, &[t]) if self.mol.order_between(y, t) == 2 && self.mol.degree(t) == 1 => {
                    match self.z(t) {
                        O => Some(Prefix::simple("isocyanato")),
                        S => Some(Prefix::simple("isothiocyanato")),
                        _ => None,
                    }
                }
                (N, &[t]) if self.mol.atoms[y].charge == 1 && self.mol.atoms[t].charge == -1 => {
                    Some(Prefix::simple("azido"))
                }
                (N, &[t]) if self.mol.atoms[y].charge == 0 => Some(Prefix::compound(format!(
                    "{}diazenyl",
                    self.prefix(t, y)?.cited()
                ))),
                (C, _) => Some(Prefix::compound(format!(
                    "{}amino",
                    self.double_prefix(y, x)?.cited()
                ))),
                _ => None,
            };
        }
        if let &[y] = rest
            && self.acyl_oxygen(y).is_some()
        {
            // `acetyl` -> `acetamido`
            let acyl = self.prefix(y, x)?;
            for (from, to) in [
                ("formyl", "formamido"),
                ("acetyl", "acetamido"),
                ("benzoyl", "benzamido"),
                ("anoyl", "anamido"),
                ("enoyl", "enamido"),
            ] {
                if let Some(head) = acyl.text.strip_suffix(from) {
                    return Some(Prefix {
                        text: format!("{head}{to}"),
                        compound: acyl.compound,
                    });
                }
            }
        }
        self.on_nitrogen(rest, x, "amino")
    }

    /// Groups written as acyl prefixes: `acetyl`, `methoxycarbonyl`, `carbamoyl`, ...
    fn acyl_prefix(&self, x: usize, o: usize, from: usize) -> Option<Prefix> {
        let rest = self.others(x, &[o, from]);
        let y = match rest[..] {
            [] => return Some(Prefix::simple("formyl")),
            [y] => y,
            _ => return None,
        };
        if self.mol.order_between(x, y) != 1 {
            return None;
        }
        match self.z(y) {
            C if self.in_ring[y] => {
                let ring = self.best(
                    self.ring_parents(self.system[y]?),
                    &[y],
                    "carbonyl",
                    Vec::new(),
                    &[x],
                )?;
                if let Some(head) = ring.strip_suffix("benzenecarbonyl") {
                    let text = format!("{head}benzoyl");
                    return Some(Prefix {
                        compound: !head.is_empty(),
                        text,
                    });
                }
                Some(Prefix::compound(ring))
            }
            C => {
                let chains: Vec<Parent> = self
                    .chains_in(None, Some(x), Some(from), true)
                    .iter()
                    .filter_map(|p| self.chain_parent(p))
                    .collect();
                let text = self.best(chains, &[], "oyl", vec![o], &[from])?;
                let text = text.replace("ethanoyl", "acetyl");
                Some(Prefix {
                    compound: !is_plain_radical(&text),
                    text,
                })
            }
            N if !self.in_ring[y] && self.mol.neighbors(y).all(|(_, o)| o == 1) => {
                self.on_nitrogen(&self.others(y, &[x]), y, "carbamoyl")
            }
            _ => Some(Prefix::compound(format!(
                "{}carbonyl",
                self.prefix(y, x)?.cited()
            ))),
        }
    }

    fn double_prefix(&self, x: usize, from: usize) -> Option<Prefix> {
        let rest = self.others(x, &[from]);
        if self.mol.atoms[x].charge != 0 {
            return None;
        }
        match (self.z(x), &rest[..]) {
            (O, []) => Some(Prefix::simple("oxo")),
            (S, []) => Some(Prefix::simple("sulfanylidene")),
            (N, []) => Some(Prefix::simple("imino")),
            (N, &[y]) if self.is_hydroxy(y) => Some(Prefix::compound("hydroxyimino".to_owned())),
            (N, &[y]) if self.z(y) != N => Some(Prefix::compound(format!(
                "{}imino",
                self.prefix(y, x)?.cited()
            ))),
            (C, _) => self.radical(x, from),
            _ => None,
        }
    }

    /// Hydrocarbyl or ring radical attached through `x`.
    fn radical(&self, x: usize, from: usize) -> Option<Prefix> {
        let ending = if self.mol.order_between(x, from) == 2 {
            "ylidene"
        } else {
            "yl"
        };
        let parents = if self.in_ring[x] {
            if self.system[from].is_some() && self.system[from] == self.system[x] {
                return None;
            }
            self.ring_parents(self.system[x]?)
        } else {
            let chains: Vec<Vec<usize>> = self.chains_in(None, Some(x), Some(from), false);
            let longest = chains.iter().map(Vec::len).max()?;
            chains
                .iter()
                .filter(|p| p.len() == longest)
                .filter_map(|p| self.chain_parent(p))
                .collect()
        };
        let text = self.best(parents, &[x], ending, Vec::new(), &[from])?;
        let text = match text.as_str() {
            "2-methylpropan-2-yl" => return Some(Prefix::simple("tert-butyl")),
            "phenylmethyl" => return Some(Prefix::simple("benzyl")),
            "phenylmethylidene" => return Some(Prefix::simple("benzylidene")),
            _ => text,
        };
        Some(Prefix {
            compound: !is_plain_radical(&text),
            text,
        })
    }

    // --- composition --------------------------------------------------------------------------

    /// Names `parents` (alternative skeletons and numberings) with a suffix on `sites` and picks
    /// the preferred one. `consumed` atoms are already expressed; `outside` is the rest of the
    /// molecule.
    fn best(
        &self,
        parents: Vec<Parent>,
        sites: &[usize],
        ending: &str,
        consumed: Vec<usize>,
        outside: &[usize],
    ) -> Option<String> {
        let choices = parents
            .into_iter()
            .map(|parent| Choice {
                parent,
                sites: sites.to_vec(),
                ending: ending.to_owned(),
                in_chain: matches!(ending, "oyl"),
                consumed: consumed.clone(),
                extra: Vec::new(),
            })
            .collect();
        self.pick(choices, outside)
    }

    fn pick(&self, choices: Vec<Choice>, outside: &[usize]) -> Option<String> {
        let top = choices
            .iter()
            .map(|c| (c.sites.len(), c.parent.rank.clone()))
            .max()?;
        let mut best: Option<(ChoiceKey, String)> = None;
        for c in choices {
            if (c.sites.len(), &c.parent.rank) != (top.0, &top.1) {
                continue;
            }
            // One unnameable numbering means the branch itself is outside coverage.
            let found = self.compose(&c, outside)?;
            if best.as_ref().is_none_or(|b| found < *b) {
                best = Some(found);
            }
        }
        best.map(|b| b.1)
    }

    /// Full name of one choice with its ranking key.
    fn compose(&self, c: &Choice, outside: &[usize]) -> Option<(ChoiceKey, String)> {
        let p = &c.parent;
        let mut cited: BTreeMap<(String, String), CitedPrefix> = BTreeMap::new();
        for (loc, x) in &p.atoms {
            for (y, _) in self.mol.neighbors(*x) {
                if p.contains(y) || c.consumed.contains(&y) || outside.contains(&y) {
                    continue;
                }
                let prefix = self.prefix(y, *x)?;
                let slot = cited
                    .entry((prefix.order_key(), prefix.text.clone()))
                    .or_insert((prefix, Vec::new(), Vec::new()));
                slot.1.push(loc.clone());
            }
        }
        for (label, y, n) in &c.extra {
            let prefix = self.prefix(*y, *n)?;
            let slot = cited
                .entry((prefix.order_key(), prefix.text.clone()))
                .or_insert((prefix, Vec::new(), Vec::new()));
            slot.2.push(label.clone());
        }
        let mut site_locs: Vec<Loc> = c.sites.iter().filter_map(|&x| p.loc(x).cloned()).collect();
        site_locs.sort();
        let numbered: usize = cited.values().map(|v| v.1.len()).sum();
        let single = p.atoms.len() == 1;
        // `chlorobenzene`, `cyclohexanol`, `ethanamine`
        let suffix_sites = if c.in_chain { 0 } else { site_locs.len() };
        let bare = single
            || (p.symmetric && !c.in_chain && numbered + suffix_sites <= 1)
            || (p.symmetric && !p.ring && p.atoms.len() == 2 && c.in_chain && numbered == 0);

        // Stereodescriptors of this skeleton.
        let mut stereo: Vec<(Loc, char)> = Vec::new();
        for (loc, x) in &p.atoms {
            if let Some(l) = self.labels[*x] {
                stereo.push((loc.clone(), char::from(l)));
            }
            for &b in &self.mol.adj[*x] {
                let y = self.mol.bonds[b].other(*x);
                if let Some(g) = self.geometry[b] {
                    let later = p.loc(y).is_none_or(|l| l > loc);
                    if later && !outside.contains(&y) {
                        stereo.push((loc.clone(), char::from(g)));
                    }
                }
            }
        }
        stereo.sort();
        let mut text = String::new();
        if !stereo.is_empty() {
            let items: Vec<String> = stereo
                .iter()
                .map(|(l, d)| {
                    if single {
                        d.to_string()
                    } else {
                        format!("{}{d}", loc_text(l))
                    }
                })
                .collect();
            let _ = write!(text, "({})-", items.join(","));
        }
        let start = text.len();
        let mut all_locs: Vec<Loc> = Vec::new();
        let mut ordered: Vec<Loc> = Vec::new();
        for (prefix, locs, on_nitrogen) in cited.values() {
            let mut locs = locs.clone();
            locs.sort();
            let total = locs.len() + on_nitrogen.len();
            let mut labels: Vec<String> = on_nitrogen.clone();
            labels.sort();
            // `N-methyl-1-phenylmethanamine`: once N is cited, the lone carbon needs its locant too.
            if !bare || (single && !c.extra.is_empty()) {
                labels.extend(locs.iter().map(loc_text));
            }
            all_locs.extend(locs.iter().cloned());
            ordered.extend(locs);
            let word = multiplied(prefix, total)?;
            if labels.is_empty() {
                // Later unlocated prefixes are enclosed: `bromo(chloro)methane`.
                if text.len() > start && !prefix.compound {
                    let _ = write!(text, "({word})");
                } else {
                    text.push_str(&word);
                }
            } else {
                if labels.len() != total {
                    return None;
                }
                if text.len() > start {
                    text.push('-');
                }
                let _ = write!(text, "{}-{word}", labels.join(","));
            }
        }
        all_locs.sort();
        let lead_digit = |s: &str| s.starts_with(|ch: char| ch.is_ascii_digit());
        if text.len() > start && (lead_digit(&p.lead) || (p.lead.is_empty() && lead_digit(&p.stem)))
        {
            text.push('-');
        }
        text.push_str(&p.lead);
        if lead_digit(&p.stem) && !p.lead.is_empty() && !p.lead.ends_with('-') {
            text.push('-');
        }
        let body = finish_parent(p, &c.ending, &site_locs, c.in_chain, bare)?;
        text.push_str(&body);
        let key = ChoiceKey {
            indicated: p.indicated.clone(),
            sites: site_locs,
            added: p.added.clone(),
            unsaturated: p.unsaturated.clone(),
            fewer: std::cmp::Reverse(numbered),
            prefixes: all_locs,
            ordered,
        };
        Some((key, text))
    }

    // --- whole molecule -----------------------------------------------------------------------

    fn molecule(&self) -> Option<String> {
        if let Some(name) = self.special_parent() {
            return Some(name);
        }
        for class in CLASSES {
            // Amidines, guanidines and hydrazides would outrank everything from nitriles down.
            if class == Class::Nitrile && self.has_unnamed_senior_group() {
                return None;
            }
            let groups = self.occurrences(class);
            if groups.is_empty() {
                continue;
            }
            // Acyclic imides, anhydrides and similar are left to other tools.
            let choices = self.choices(class, &groups);
            if choices.is_empty() {
                continue;
            }
            let name = self.pick(choices, &[])?;
            return self.with_class_word(class, &groups, name);
        }
        let mut parents: Vec<Parent> = (0..self.systems.len())
            .flat_map(|i| self.ring_parents(i))
            .collect();
        if parents.is_empty() {
            if !self.systems.is_empty() {
                return None;
            }
            parents = self
                .chains(None, None)
                .iter()
                .filter_map(|p| self.chain_parent(p))
                .collect();
        }
        self.best(parents, &[], "", Vec::new(), &[])
    }

    fn has_unnamed_senior_group(&self) -> bool {
        (0..self.mol.atoms.len()).any(|x| {
            if self.z(x) != C || self.in_ring[x] {
                return false;
            }
            let to = |z: u8, order: u8| {
                self.mol
                    .neighbors(x)
                    .filter(|&(y, o)| o == order && self.z(y) == z)
                    .count()
            };
            let amidine = to(N, 2) == 1 && to(N, 1) >= 1;
            let ketene = to(O, 2) == 1 && to(C, 2) == 1;
            amidine || ketene
        })
    }

    /// Skeletons that carry at least one of the principal groups as suffix.
    fn choices(&self, class: Class, groups: &[Occurrence]) -> Vec<Choice> {
        let (chain_ending, ending) = class.endings();
        let mut out: Vec<Choice> = Vec::new();
        let chains: Vec<Parent> = self
            .chains(Some(class), None)
            .iter()
            .filter_map(|p| self.chain_parent(p))
            .collect();
        let rings = (0..self.systems.len()).flat_map(|i| self.ring_parents(i));
        for parent in rings.chain(chains) {
            let mut used: Vec<&Occurrence> = Vec::new();
            let on_ends = class.on_carbon() && !parent.ring;
            let ends = [parent.atoms[0].1, parent.atoms[parent.atoms.len() - 1].1];
            if on_ends {
                used.extend(groups.iter().filter(|g| ends.contains(&g.center)));
            }
            let in_chain = !used.is_empty();
            if in_chain && used.len() == 1 && used[0].center != ends[0] {
                continue;
            }
            if !in_chain {
                for g in groups {
                    if g.anchor.is_some_and(|a| parent.contains(a))
                        && !(parent.contains(g.center) && class != Class::Ketone)
                        && !used.iter().any(|u| u.center == g.center)
                    {
                        used.push(g);
                    }
                }
                // Chain acids use `-oic acid` unless three or more groups surround the chain.
                if used.is_empty() || (on_ends && used.len() < 3) {
                    continue;
                }
            }
            if class == Class::AcylHalide || class == Class::SulfonylHalide {
                let same = used.iter().all(|u| u.halogen == used[0].halogen);
                if !same || used.len() != groups.len() {
                    continue;
                }
            }
            let consumed: Vec<usize> = used
                .iter()
                .flat_map(|g| {
                    let center = if parent.contains(g.center) {
                        None
                    } else {
                        Some(g.center)
                    };
                    g.atoms.iter().copied().chain(center)
                })
                .collect();
            let mut extra = Vec::new();
            if matches!(class, Class::Amide | Class::Sulfonamide | Class::Amine) {
                for g in &used {
                    let site = if in_chain {
                        g.center
                    } else {
                        g.anchor.unwrap_or(g.center)
                    };
                    let label = if used.len() == 1 {
                        "N".to_owned()
                    } else {
                        parent
                            .loc(site)
                            .map_or_else(|| "N".to_owned(), |l| format!("N{}", loc_text(l)))
                    };
                    extra.extend(g.extra.iter().map(|&(y, n)| (label.clone(), y, n)));
                }
            }
            let sites = used
                .iter()
                .map(|g| {
                    if in_chain {
                        g.center
                    } else {
                        g.anchor.unwrap_or(g.center)
                    }
                })
                .collect();
            out.push(Choice {
                sites,
                ending: if in_chain { chain_ending } else { ending }.to_owned(),
                in_chain,
                consumed,
                extra,
                parent,
            });
        }
        out
    }

    /// Adds ester alkyl names or the halide word.
    fn with_class_word(&self, class: Class, groups: &[Occurrence], name: String) -> Option<String> {
        match class {
            Class::Ester | Class::SulfonicEster => {
                // Which ester groups did the suffix use? Only unambiguous cases are named.
                let esters = groups.len();
                let used = if name.contains("dioate")
                    || name.contains("dicarboxylate")
                    || name.contains("disulfonate")
                {
                    2
                } else if name.contains("tricarboxylate") {
                    3
                } else {
                    1
                };
                let mut alkyls: Vec<Prefix> = groups
                    .iter()
                    .map(|g| self.prefix(g.extra.first()?.0, g.extra.first()?.1))
                    .collect::<Option<_>>()?;
                alkyls.sort_by_key(|p| (p.order_key(), p.text.clone()));
                if used == esters {
                    let mut words: Vec<String> = Vec::new();
                    let mut i = 0;
                    while i < alkyls.len() {
                        let n = alkyls[i..].iter().take_while(|a| **a == alkyls[i]).count();
                        words.push(if n == 1 {
                            alkyls[i].text.clone()
                        } else {
                            multiplied(&alkyls[i], n)?
                        });
                        i += n;
                    }
                    return Some(format!("{} {name}", words.join(" ")));
                }
                // The suffix covers some esters only: keep the reading that parses back.
                alkyls.dedup();
                if used != 1 {
                    return None;
                }
                alkyls
                    .iter()
                    .map(|a| format!("{} {name}", a.text))
                    .find(|full| {
                        parse_systematic(full)
                            .is_some_and(|m| isomorphic(self.mol, &m, StereoMode::Ignore))
                    })
            }
            Class::AcylHalide | Class::SulfonylHalide => {
                let word = match groups[0].halogen {
                    F => "fluoride",
                    CL => "chloride",
                    BR => "bromide",
                    _ => "iodide",
                };
                let count = if name.contains("dioyl")
                    || name.contains("dicarbonyl")
                    || name.contains("disulfonyl")
                {
                    "di"
                } else {
                    ""
                };
                Some(format!("{name} {count}{word}"))
            }
            _ => Some(name),
        }
    }

    /// Parents that are not hydrocarbon or ring skeletons.
    fn special_parent(&self) -> Option<String> {
        let acids = !self.occurrences(Class::Acid).is_empty()
            || !self.occurrences(Class::Sulfonic).is_empty();
        if acids {
            return None;
        }
        let find = |z: u8| -> Vec<usize> {
            (0..self.mol.atoms.len())
                .filter(|&x| self.z(x) == z && !self.in_ring[x] && self.mol.atoms[x].charge == 0)
                .collect()
        };
        // (4-Methoxyphenyl)boronic acid
        if let [b] = find(B)[..] {
            let around = self.others(b, &[]);
            let carbon: Vec<usize> = around.iter().copied().filter(|&y| self.z(y) == C).collect();
            if let [c] = carbon[..]
                && around.len() == 3
                && around.iter().filter(|&&y| self.is_hydroxy(y)).count() == 2
            {
                return Some(format!("{}boronic acid", self.prefix(c, b)?.cited()));
            }
        }
        // Carbamates, carbonates and ureas (only when no senior carboxylic/ester/amide class
        // owns the molecule).
        let has_senior_carbonyl = !self.occurrences(Class::Ester).is_empty()
            || !self.occurrences(Class::SulfonicEster).is_empty()
            || !self.occurrences(Class::AcylHalide).is_empty()
            || !self.occurrences(Class::SulfonylHalide).is_empty()
            || !self.occurrences(Class::Amide).is_empty()
            || !self.occurrences(Class::Sulfonamide).is_empty();
        for x in 0..self.mol.atoms.len() {
            if has_senior_carbonyl {
                break;
            }
            let Some(o) = self.acyl_oxygen(x) else {
                continue;
            };
            let rest = self.others(x, &[o]);
            let [a, b] = rest[..] else {
                continue;
            };
            let plain_n = |y: usize| {
                self.z(y) == N
                    && !self.in_ring[y]
                    && self.mol.atoms[y].charge == 0
                    && self.mol.neighbors(y).all(|(_, o)| o == 1)
            };
            let ether = |y: usize| self.z(y) == O && self.mol.degree(y) == 2;
            for (n, e) in [(a, b), (b, a)] {
                if plain_n(n)
                    && ether(e)
                    && let Some(&first_r) = self.others(e, &[x]).first()
                    && let Some(alkyl) = self.prefix(first_r, e)
                    && let Some(subs) = self.nitrogen_run(n, x, "N")
                {
                    return Some(format!("{} {subs}carbamate", alkyl.text));
                }
            }
            if plain_n(a)
                && plain_n(b)
                && self.occurrences(Class::Ester).is_empty()
                && self.occurrences(Class::Amide).is_empty()
            {
                let mut names: Vec<(Vec<String>, String)> = Vec::new();
                for (first, second) in [(a, b), (b, a)] {
                    let mut cited: BTreeMap<(String, String), (Prefix, Vec<String>)> =
                        BTreeMap::new();
                    for (label, n) in [("1", first), ("3", second)] {
                        for y in self.others(n, &[x]) {
                            let p = self.prefix(y, n)?;
                            cited
                                .entry((p.order_key(), p.text.clone()))
                                .or_insert((p, Vec::new()))
                                .1
                                .push(label.to_owned());
                        }
                    }
                    let mut locants: Vec<String> =
                        cited.values().flat_map(|v| v.1.clone()).collect();
                    locants.sort();
                    names.push((locants, format!("{}urea", located_run(&cited)?)));
                }
                return names.into_iter().min().map(|n| n.1);
            }
        }
        // Silanes, stannanes and phosphanes without characteristic groups.
        if CLASSES.iter().all(|&c| self.occurrences(c).is_empty()) {
            for (z, valence, word) in [(P, 3, "phosphane"), (SI, 4, "silane"), (50, 4, "stannane")]
            {
                if let [x] = find(z)[..]
                    && self.mol.degree(x) + usize::from(self.mol.atoms[x].h) == valence
                {
                    let around = self.others(x, &[]);
                    return Some(format!("{}{word}", self.run(&around, x)?));
                }
            }
        }
        None
    }

    /// `N-methyl-N-phenyl` in front of a parent with a single nitrogen.
    fn nitrogen_run(&self, n: usize, skip: usize, label: &str) -> Option<String> {
        let mut cited: BTreeMap<(String, String), (Prefix, Vec<String>)> = BTreeMap::new();
        for y in self.others(n, &[skip]) {
            let p = self.prefix(y, n)?;
            cited
                .entry((p.order_key(), p.text.clone()))
                .or_insert((p, Vec::new()))
                .1
                .push(label.to_owned());
        }
        located_run(&cited)
    }
}

fn located_run(cited: &BTreeMap<(String, String), (Prefix, Vec<String>)>) -> Option<String> {
    let parts: Option<Vec<String>> = cited
        .values()
        .map(|(p, labels)| {
            Some(format!(
                "{}-{}",
                labels.join(","),
                multiplied(p, labels.len())?
            ))
        })
        .collect();
    Some(parts?.join("-"))
}

/// A skeleton with the suffix it would carry.
#[derive(Clone, Debug)]
struct Choice {
    parent: Parent,
    sites: Vec<usize>,
    ending: String,
    in_chain: bool,
    consumed: Vec<usize>,
    /// `(locant, atom, nitrogen)`.
    extra: Vec<(String, usize, usize)>,
}

/// Lowest-locant rules in order of application.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct ChoiceKey {
    indicated: Vec<Loc>,
    sites: Vec<Loc>,
    added: Vec<Loc>,
    unsaturated: Vec<Loc>,
    fewer: std::cmp::Reverse<usize>,
    prefixes: Vec<Loc>,
    ordered: Vec<Loc>,
}

/// `methoxy`, `phenoxy`, `benzyloxy`, `(propan-2-yl)oxy`.
fn alkoxy(radical: &Prefix) -> Prefix {
    let text = &radical.text;
    if !radical.compound {
        if matches!(
            text.as_str(),
            "methyl" | "ethyl" | "propyl" | "butyl" | "phenyl" | "tert-butyl"
        ) {
            return Prefix::simple(&format!("{}oxy", text.trim_end_matches("yl")));
        }
        return Prefix::compound(format!("{text}oxy"));
    }
    if let Some(head) = text.strip_suffix("phenyl")
        && head.ends_with(|c: char| c.is_ascii_lowercase() || matches!(c, ')' | ']' | '}'))
        && !head.ends_with("bi")
    {
        return Prefix::compound(format!("{head}phenoxy"));
    }
    // `2-hydroxyethoxy`, `(4-methylphenyl)(phenyl)methoxy`
    for chain in ["methyl", "ethyl", "propyl", "butyl"] {
        if let Some(head) = text.strip_suffix(chain)
            && head.ends_with(|c: char| c.is_ascii_lowercase() || matches!(c, ')' | ']' | '}'))
        {
            return Prefix::compound(format!("{head}{}oxy", chain.trim_end_matches("yl")));
        }
    }
    Prefix::compound(format!("{}oxy", radical.cited()))
}

/// Unsubstituted radicals written without enclosing marks (`propyl`, `cyclohexyl`, `ethenyl`).
fn is_plain_radical(text: &str) -> bool {
    if matches!(
        text,
        "phenyl" | "benzyl" | "benzylidene" | "acetyl" | "benzoyl" | "formyl"
    ) {
        return true;
    }
    let chain = text.strip_prefix("cyclo").unwrap_or(text);
    STEMS.iter().any(|(stem, _)| {
        chain
            .strip_prefix(stem)
            .is_some_and(|end| matches!(end, "yl" | "ylidene" | "enyl" | "ynyl" | "anoyl"))
    })
}

/// `hexan`, `hex-1-en`, `hexa-1,3-dien`, `hex-1-en-3-yn` (without the final `e`).
fn hydride_stem(stem: &str, enes: &[Loc], ynes: &[Loc], size: usize) -> Option<String> {
    if enes.is_empty() && ynes.is_empty() {
        return Some(format!("{stem}an"));
    }
    let mut out = stem.to_owned();
    if enes.len() > 1 || (enes.is_empty() && ynes.len() > 1) {
        out.push('a');
    }
    for (locs, word) in [(enes, "en"), (ynes, "yn")] {
        if locs.is_empty() {
            continue;
        }
        if size == 2 {
            out.push_str(word);
        } else {
            let _ = write!(
                out,
                "-{}-{}{word}",
                loc_list(locs),
                multiplier(locs.len(), false)?
            );
        }
    }
    Some(out)
}

/// Parent stem plus suffix, with elision, omitted locants and retained names.
fn finish_parent(
    p: &Parent,
    ending: &str,
    sites: &[Loc],
    in_chain: bool,
    bare: bool,
) -> Option<String> {
    let e = if p.final_e { "e" } else { "" };
    if ending.is_empty() {
        return Some(format!("{}{e}", p.stem));
    }
    let count = sites.len().max(1);
    if in_chain {
        let n = p.atoms.len();
        let retained = match (n, count, ending) {
            (1, 1, "oic acid") => Some("formic acid"),
            (1, 1, "oate") => Some("formate"),
            (1, 1, "amide") => Some("formamide"),
            (1, 1, "al") => Some("formaldehyde"),
            (2, 1, "oic acid") => Some("acetic acid"),
            (2, 1, "oate") => Some("acetate"),
            (2, 1, "amide") => Some("acetamide"),
            (2, 1, "nitrile") => Some("acetonitrile"),
            (2, 1, "al") => Some("acetaldehyde"),
            (2, 1, "oyl") => Some("acetyl"),
            _ => None,
        };
        if let Some(r) = retained {
            return Some(r.to_owned());
        }
        let m = multiplier(count, false)?;
        let vowel = m.is_empty() && ending.starts_with(['o', 'a']);
        return Some(format!(
            "{}{}{m}{ending}",
            p.stem,
            if vowel { "" } else { e }
        ));
    }
    if p.is_benzene() && count == 1 {
        let retained = match ending {
            "carboxylic acid" => Some("benzoic acid"),
            "carboxylate" => Some("benzoate"),
            "carboxamide" => Some("benzamide"),
            "carbonitrile" => Some("benzonitrile"),
            "carbaldehyde" => Some("benzaldehyde"),
            "ol" => Some("phenol"),
            "amine" => Some("aniline"),
            "yl" => Some("phenyl"),
            _ => None,
        };
        if let Some(r) = retained {
            return Some(r.to_owned());
        }
        if ending == "carbonyl" {
            return Some("benzenecarbonyl".to_owned());
        }
    }
    let m = multiplier(count, false)?;
    let vowel = m.is_empty() && ending.starts_with(['o', 'a', 'y', 'i']);
    let e = if vowel { "" } else { e };
    let alkyl_at_one = matches!(ending, "yl" | "ylidene")
        && sites.first().is_some_and(|l| l.0 == 1)
        && p.unsaturated.is_empty()
        && (!p.ring || p.stem.starts_with("cyclo"));
    if alkyl_at_one {
        return Some(format!("{}{ending}", p.stem.strip_suffix("an")?));
    }
    if bare {
        return Some(format!("{}{e}{m}{ending}", p.stem));
    }
    // `ethenyl`
    if p.atoms.len() == 2 && !p.ring && matches!(ending, "yl" | "ylidene") {
        return Some(format!("{}{ending}", p.stem));
    }
    Some(format!("{}{e}-{}-{m}{ending}", p.stem, loc_list(sites)))
}

/// Ring vocabulary in graph form: `(name, locants, skeleton)`.
struct Templates {
    saturated: Vec<(&'static str, &'static str, Mol)>,
    /// The last field tells whether the ring needs an indicated hydrogen.
    mancude: Vec<(&'static str, &'static str, Mol, bool)>,
}

fn templates() -> &'static Templates {
    static TEMPLATES: OnceLock<Templates> = OnceLock::new();
    TEMPLATES.get_or_init(|| {
        let first = |names: &'static str| names.split('|').next().unwrap_or(names);
        Templates {
            saturated: FIXED_RINGS
                .iter()
                .filter(|e| !e.1.contains('c'))
                .filter_map(|&(names, smiles, labels)| {
                    Some((first(names), labels, parse_smiles_raw(smiles)?))
                })
                .collect(),
            mancude: MANCUDE
                .iter()
                .filter_map(|&(names, smiles, labels)| {
                    let frag = Frag::mancude(smiles, labels)?;
                    Some((first(names), labels, frag.mol, !frag.defaults.is_empty()))
                })
                .collect(),
        }
    })
}

/// Element- and connectivity-preserving mappings of a ring template onto a ring system.
fn skeleton_matches(template: &Mol, target: &Mol) -> Vec<Vec<usize>> {
    if template.atoms.len() != target.atoms.len() || template.bonds.len() != target.bonds.len() {
        return Vec::new();
    }
    let census = |m: &Mol| {
        let mut v: Vec<(u8, usize)> = (0..m.atoms.len())
            .map(|x| (m.atoms[x].z, m.degree(x)))
            .collect();
        v.sort_unstable();
        v
    };
    if census(template) != census(target) {
        return Vec::new();
    }
    let mut out = Vec::new();
    let compatible = |x: usize, y: usize, map: &[usize]| {
        template.atoms[x].z == target.atoms[y].z
            && template.degree(x) == target.degree(y)
            && template
                .neighbors(x)
                .all(|(n, _)| map[n] == usize::MAX || target.bond_between(y, map[n]).is_some())
    };
    extend_mapping(
        template,
        target,
        &connected_order(template),
        0,
        &mut vec![usize::MAX; template.atoms.len()],
        &mut vec![false; target.atoms.len()],
        &mut 100_000,
        &compatible,
        &mut |map| {
            out.push(map.to_vec());
            out.len() >= 128
        },
    );
    out
}

// =================================================================================================
// Curated dictionary data
// =================================================================================================

const fn row(
    canonical_name: &'static str,
    aliases: &'static [&'static str],
    cas: &'static str,
    smiles: &'static str,
    category: &'static str,
) -> NamedChemical {
    NamedChemical {
        canonical_name,
        aliases,
        cas: Some(cas),
        smiles,
        category,
    }
}

/// Curated names, abbreviations, CAS Registry Numbers and canonical isomeric SMILES.
///
/// Structures and CAS numbers were cross-checked against PubChem and Wikidata; organometallics that
/// databases record as dissociated fragments are written with their conventional bonds.
#[rustfmt::skip]
pub static CURATED_NAMES: &[NamedChemical] = &[
    row("aspirin", &["acetylsalicylic acid", "2-acetoxybenzoic acid", "ASA"], "50-78-2", "CC(=O)Oc1ccccc1C(=O)O", "drug"),
    row("ibuprofen", &["Advil", "Motrin", "2-(4-isobutylphenyl)propanoic acid"], "15687-27-1", "CC(C)Cc1ccc(C(C)C(=O)O)cc1", "drug"),
    row("(S)-ibuprofen", &["dexibuprofen", "(+)-ibuprofen", "(s)-(+)-ibuprofen"], "51146-56-6", "CC(C)Cc1ccc([C@H](C)C(=O)O)cc1", "drug"),
    row("(R)-ibuprofen", &["(-)-ibuprofen", "(r)-(-)-ibuprofen"], "51146-57-7", "CC(C)Cc1ccc([C@@H](C)C(=O)O)cc1", "drug"),
    row("acetaminophen", &["paracetamol", "Tylenol", "APAP", "N-(4-hydroxyphenyl)acetamide", "4-acetamidophenol"], "103-90-2", "CC(=O)Nc1ccc(O)cc1", "drug"),
    row("caffeine", &["1,3,7-trimethylxanthine"], "58-08-2", "Cn1c(=O)c2c(ncn2C)n(C)c1=O", "drug"),
    row("theophylline", &["1,3-dimethylxanthine"], "58-55-9", "Cn1c(=O)c2[nH]cnc2n(C)c1=O", "drug"),
    row("theobromine", &["3,7-dimethylxanthine"], "83-67-0", "Cn1cnc2c1c(=O)[nH]c(=O)n2C", "drug"),
    row("paclitaxel", &["Taxol"], "33069-62-4", "CC(=O)O[C@H]1C(=O)[C@@]2(C)[C@H]([C@H](OC(=O)c3ccccc3)[C@]3(O)C[C@H](OC(=O)[C@H](O)[C@@H](NC(=O)c4ccccc4)c4ccccc4)C(C)=C1C3(C)C)[C@]1(OC(C)=O)CO[C@@H]1C[C@@H]2O", "drug"),
    row("docetaxel", &["Taxotere"], "114977-28-5", "CC(=O)O[C@@]12CO[C@@H]1C[C@H](O)[C@@]1(C)C(=O)[C@H](O)C3=C(C)[C@@H](OC(=O)[C@H](O)[C@@H](NC(=O)OC(C)(C)C)c4ccccc4)C[C@@](O)([C@@H](OC(=O)c4ccccc4)[C@H]21)C3(C)C", "drug"),
    row("atorvastatin", &["Lipitor"], "134523-00-5", "CC(C)c1c(C(=O)Nc2ccccc2)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC(=O)O", "drug"),
    row("simvastatin", &["Zocor"], "79902-63-9", "CCC(C)(C)C(=O)O[C@H]1C[C@@H](C)C=C2C=C[C@H](C)[C@H](CC[C@@H]3C[C@@H](O)CC(=O)O3)[C@H]21", "drug"),
    row("lovastatin", &["Mevacor"], "75330-75-5", "CC[C@H](C)C(=O)O[C@H]1C[C@@H](C)C=C2C=C[C@H](C)[C@H](CC[C@@H]3C[C@@H](O)CC(=O)O3)[C@H]21", "drug"),
    row("rosuvastatin", &["Crestor"], "287714-41-4", "CC(C)c1nc(N(C)S(C)(=O)=O)nc(-c2ccc(F)cc2)c1/C=C/[C@@H](O)C[C@@H](O)CC(=O)O", "drug"),
    row("pravastatin", &["Pravachol"], "81093-37-0", "CC[C@H](C)C(=O)O[C@H]1C[C@H](O)C=C2C=C[C@H](C)[C@H](CC[C@@H](O)C[C@@H](O)CC(=O)O)[C@H]21", "drug"),
    row("metformin", &["Glucophage", "1,1-dimethylbiguanide"], "657-24-9", "CN(C)C(=N)N=C(N)N", "drug"),
    row("omeprazole", &["Prilosec"], "73590-58-6", "COc1ccc2nc(S(=O)Cc3ncc(C)c(OC)c3C)[nH]c2c1", "drug"),
    row("lansoprazole", &["Prevacid"], "103577-45-3", "Cc1c(OCC(F)(F)F)ccnc1CS(=O)c1nc2ccccc2[nH]1", "drug"),
    row("pantoprazole", &["Protonix"], "102625-70-7", "COc1ccnc(CS(=O)c2nc3ccc(OC(F)F)cc3[nH]2)c1OC", "drug"),
    row("sildenafil", &["Viagra"], "139755-83-2", "CCCc1nn(C)c2c(=O)[nH]c(-c3cc(S(=O)(=O)N4CCN(C)CC4)ccc3OCC)nc12", "drug"),
    row("tadalafil", &["Cialis"], "171596-29-5", "CN1CC(=O)N2[C@H](c3ccc4c(c3)OCO4)c3[nH]c4ccccc4c3C[C@@H]2C1=O", "drug"),
    row("vardenafil", &["Levitra"], "224785-90-4", "CCCc1nc(C)c2c(=O)[nH]c(-c3cc(S(=O)(=O)N4CCN(CC)CC4)ccc3OCC)nn12", "drug"),
    row("penicillin G", &["benzylpenicillin"], "61-33-6", "CC1(C)S[C@@H]2[C@H](NC(=O)Cc3ccccc3)C(=O)N2[C@H]1C(=O)O", "drug"),
    row("penicillin V", &["phenoxymethylpenicillin"], "87-08-1", "CC1(C)S[C@@H]2[C@H](NC(=O)COc3ccccc3)C(=O)N2[C@H]1C(=O)O", "drug"),
    row("amoxicillin", &["Amoxil"], "26787-78-0", "CC1(C)S[C@@H]2[C@H](NC(=O)[C@H](N)c3ccc(O)cc3)C(=O)N2[C@H]1C(=O)O", "drug"),
    row("ampicillin", &[], "69-53-4", "CC1(C)S[C@@H]2[C@H](NC(=O)[C@H](N)c3ccccc3)C(=O)N2[C@H]1C(=O)O", "drug"),
    row("cephalexin", &["cefalexin", "Keflex"], "15686-71-2", "CC1=C(C(=O)O)N2C(=O)[C@@H](NC(=O)[C@H](N)c3ccccc3)[C@H]2SC1", "drug"),
    row("ceftriaxone", &["Rocephin"], "73384-59-5", "CO/N=C(\\C(=O)N[C@@H]1C(=O)N2C(C(=O)O)=C(CSc3nc(=O)c(=O)[nH]n3C)CS[C@H]12)c1csc(N)n1", "drug"),
    row("vancomycin", &[], "1404-90-6", "CN[C@H](CC(C)C)C(=O)N[C@H]1C(=O)N[C@@H](CC(N)=O)C(=O)N[C@H]2C(=O)N[C@H]3C(=O)N[C@H](C(=O)N[C@H](C(=O)O)c4cc(O)cc(O)c4-c4cc3ccc4O)[C@H](O)c3ccc(c(Cl)c3)Oc3cc2cc(c3O[C@@H]2O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O[C@H]2C[C@](C)(N)[C@H](O)[C@H](C)O2)Oc2ccc(cc2Cl)[C@H]1O", "drug"),
    row("ciprofloxacin", &["Cipro"], "85721-33-1", "O=C(O)c1cn(C2CC2)c2cc(N3CCNCC3)c(F)cc2c1=O", "drug"),
    row("levofloxacin", &["Levaquin"], "100986-85-4", "C[C@H]1COc2c(N3CCN(C)CC3)c(F)cc3c(=O)c(C(=O)O)cn1c23", "drug"),
    row("moxifloxacin", &["Avelox"], "151096-09-2", "COc1c(N2C[C@@H]3CCCN[C@@H]3C2)c(F)cc2c(=O)c(C(=O)O)cn(C3CC3)c12", "drug"),
    row("norfloxacin", &[], "70458-96-7", "CCn1cc(C(=O)O)c(=O)c2cc(F)c(N3CCNCC3)cc21", "drug"),
    row("azithromycin", &["Zithromax"], "83905-01-5", "CC[C@H]1OC(=O)[C@H](C)[C@@H](O[C@H]2C[C@@](C)(OC)[C@@H](O)[C@H](C)O2)[C@H](C)[C@@H](O[C@@H]2O[C@H](C)C[C@H](N(C)C)[C@H]2O)[C@](C)(O)C[C@@H](C)CN(C)[C@H](C)[C@@H](O)[C@]1(C)O", "drug"),
    row("erythromycin", &["erythromycin A"], "114-07-8", "CC[C@H]1OC(=O)[C@H](C)[C@@H](O[C@H]2C[C@@](C)(OC)[C@@H](O)[C@H](C)O2)[C@H](C)[C@@H](O[C@@H]2O[C@H](C)C[C@H](N(C)C)[C@H]2O)[C@](C)(O)C[C@@H](C)C(=O)[C@H](C)[C@@H](O)[C@]1(C)O", "drug"),
    row("clarithromycin", &["Biaxin"], "81103-11-9", "CC[C@H]1OC(=O)[C@H](C)[C@@H](O[C@H]2C[C@@](C)(OC)[C@@H](O)[C@H](C)O2)[C@H](C)[C@@H](O[C@@H]2O[C@H](C)C[C@H](N(C)C)[C@H]2O)[C@](C)(OC)C[C@@H](C)C(=O)[C@H](C)[C@@H](O)[C@]1(C)O", "drug"),
    row("doxycycline", &[], "564-25-0", "C[C@H]1c2cccc(O)c2C(O)=C2C(=O)[C@]3(O)C(O)=C(C(N)=O)C(=O)[C@@H](N(C)C)[C@@H]3[C@@H](O)[C@@H]21", "drug"),
    row("tetracycline", &[], "60-54-8", "CN(C)[C@@H]1C(=O)C(C(N)=O)=C(O)[C@@]2(O)C(=O)C3=C(O)c4c(O)cccc4[C@@](C)(O)[C@H]3C[C@@H]12", "drug"),
    row("chloramphenicol", &[], "56-75-7", "O=C(N[C@H](CO)[C@H](O)c1ccc([N+](=O)[O-])cc1)C(Cl)Cl", "drug"),
    row("sulfamethoxazole", &[], "723-46-6", "Cc1cc(NS(=O)(=O)c2ccc(N)cc2)no1", "drug"),
    row("trimethoprim", &[], "738-70-5", "COc1cc(Cc2cnc(N)nc2N)cc(OC)c1OC", "drug"),
    row("sulfanilamide", &["4-aminobenzenesulfonamide"], "63-74-1", "Nc1ccc(S(N)(=O)=O)cc1", "drug"),
    row("linezolid", &["Zyvox"], "165800-03-3", "CC(=O)NC[C@H]1CN(c2ccc(N3CCOCC3)c(F)c2)C(=O)O1", "drug"),
    row("metronidazole", &["Flagyl"], "443-48-1", "Cc1ncc([N+](=O)[O-])n1CCO", "drug"),
    row("isoniazid", &["isonicotinic acid hydrazide"], "54-85-3", "NNC(=O)c1ccncc1", "drug"),
    row("rifampicin", &["rifampin"], "13292-46-1", "CO[C@H]1/C=C/O[C@@]2(C)Oc3c(C)c(O)c4c(O)c(c(/C=N/N5CCN(C)CC5)c(O)c4c3C2=O)NC(=O)/C(C)=C\\C=C\\[C@H](C)[C@H](O)[C@@H](C)[C@@H](O)[C@@H](C)[C@H](OC(C)=O)[C@@H]1C", "drug"),
    row("ethambutol", &[], "74-55-5", "CC[C@@H](CO)NCCN[C@@H](CC)CO", "drug"),
    row("pyrazinamide", &["pyrazine-2-carboxamide"], "98-96-4", "NC(=O)c1cnccn1", "drug"),
    row("fluconazole", &["Diflucan"], "86386-73-4", "OC(Cn1cncn1)(Cn1cncn1)c1ccc(F)cc1F", "drug"),
    row("ketoconazole", &[], "65277-42-1", "CC(=O)N1CCN(c2ccc(OC[C@@H]3CO[C@@](Cn4ccnc4)(c4ccc(Cl)cc4Cl)O3)cc2)CC1", "drug"),
    row("voriconazole", &["Vfend"], "137234-62-9", "C[C@@H](c1ncncc1F)[C@](O)(Cn1cncn1)c1ccc(F)cc1F", "drug"),
    row("fluoxetine", &["Prozac"], "54910-89-3", "CNCCC(Oc1ccc(C(F)(F)F)cc1)c1ccccc1", "drug"),
    row("sertraline", &["Zoloft"], "79617-96-2", "CN[C@H]1CC[C@@H](c2ccc(Cl)c(Cl)c2)c2ccccc21", "drug"),
    row("paroxetine", &["Paxil"], "61869-08-7", "Fc1ccc([C@@H]2CCNC[C@H]2COc2ccc3c(c2)OCO3)cc1", "drug"),
    row("citalopram", &["Celexa"], "59729-33-8", "CN(C)CCCC1(c2ccc(F)cc2)OCc2cc(C#N)ccc21", "drug"),
    row("escitalopram", &["Lexapro"], "128196-01-0", "CN(C)CCC[C@@]1(c2ccc(F)cc2)OCc2cc(C#N)ccc21", "drug"),
    row("venlafaxine", &["Effexor"], "93413-69-5", "COc1ccc(C(CN(C)C)C2(O)CCCCC2)cc1", "drug"),
    row("duloxetine", &["Cymbalta"], "116539-59-4", "CNCC[C@H](Oc1cccc2ccccc12)c1cccs1", "drug"),
    row("bupropion", &["Wellbutrin"], "34911-55-2", "CC(NC(C)(C)C)C(=O)c1cccc(Cl)c1", "drug"),
    row("trazodone", &[], "19794-93-5", "O=c1n(CCCN2CCN(c3cccc(Cl)c3)CC2)nc2ccccn12", "drug"),
    row("mirtazapine", &["Remeron"], "85650-52-8", "CN1CCN2c3ncccc3Cc3ccccc3C2C1", "drug"),
    row("amitriptyline", &[], "50-48-6", "CN(C)CCC=C1c2ccccc2CCc2ccccc21", "drug"),
    row("imipramine", &[], "50-49-7", "CN(C)CCCN1c2ccccc2CCc2ccccc21", "drug"),
    row("diazepam", &["Valium"], "439-14-5", "CN1C(=O)CN=C(c2ccccc2)c2cc(Cl)ccc21", "drug"),
    row("alprazolam", &["Xanax"], "28981-97-7", "Cc1nnc2n1-c1ccc(Cl)cc1C(c1ccccc1)=NC2", "drug"),
    row("lorazepam", &["Ativan"], "846-49-1", "O=C1Nc2ccc(Cl)cc2C(c2ccccc2Cl)=NC1O", "drug"),
    row("clonazepam", &["Klonopin"], "1622-61-3", "O=C1CN=C(c2ccccc2Cl)c2cc([N+](=O)[O-])ccc2N1", "drug"),
    row("midazolam", &["Versed"], "59467-70-8", "Cc1ncc2n1-c1ccc(Cl)cc1C(c1ccccc1F)=NC2", "drug"),
    row("zolpidem", &["Ambien"], "82626-48-0", "Cc1ccc(-c2nc3ccc(C)cn3c2CC(=O)N(C)C)cc1", "drug"),
    row("phenobarbital", &[], "50-06-6", "CCC1(c2ccccc2)C(=O)NC(=O)NC1=O", "drug"),
    row("phenytoin", &["Dilantin", "5,5-diphenylhydantoin"], "57-41-0", "O=C1NC(=O)C(c2ccccc2)(c2ccccc2)N1", "drug"),
    row("carbamazepine", &["Tegretol"], "298-46-4", "NC(=O)N1c2ccccc2C=Cc2ccccc21", "drug"),
    row("lamotrigine", &["Lamictal"], "84057-84-1", "Nc1nnc(-c2cccc(Cl)c2Cl)c(N)n1", "drug"),
    row("gabapentin", &["Neurontin"], "60142-96-3", "NCC1(CC(=O)O)CCCCC1", "drug"),
    row("pregabalin", &["Lyrica"], "148553-50-8", "CC(C)C[C@H](CN)CC(=O)O", "drug"),
    row("levetiracetam", &["Keppra"], "102767-28-2", "CC[C@@H](C(N)=O)N1CCCC1=O", "drug"),
    row("topiramate", &["Topamax"], "97240-79-4", "CC1(C)O[C@@H]2[C@@H](CO[C@@]3(COS(N)(=O)=O)OC(C)(C)O[C@@H]23)O1", "drug"),
    row("valproic acid", &["2-propylpentanoic acid"], "99-66-1", "CCCC(CCC)C(=O)O", "drug"),
    row("haloperidol", &["Haldol"], "52-86-8", "O=C(CCCN1CCC(O)(c2ccc(Cl)cc2)CC1)c1ccc(F)cc1", "drug"),
    row("chlorpromazine", &["Thorazine"], "50-53-3", "CN(C)CCCN1c2ccccc2Sc2ccc(Cl)cc21", "drug"),
    row("clozapine", &["Clozaril"], "5786-21-0", "CN1CCN(C2=Nc3cc(Cl)ccc3Nc3ccccc32)CC1", "drug"),
    row("olanzapine", &["Zyprexa"], "132539-06-1", "Cc1cc2c(s1)Nc1ccccc1N=C2N1CCN(C)CC1", "drug"),
    row("quetiapine", &["Seroquel"], "111974-69-7", "OCCOCCN1CCN(C2=Nc3ccccc3Sc3ccccc32)CC1", "drug"),
    row("risperidone", &["Risperdal"], "106266-06-2", "Cc1nc2n(c(=O)c1CCN1CCC(c3noc4cc(F)ccc34)CC1)CCCC2", "drug"),
    row("aripiprazole", &["Abilify"], "129722-12-9", "O=C1CCc2ccc(OCCCCN3CCN(c4cccc(Cl)c4Cl)CC3)cc2N1", "drug"),
    row("methylphenidate", &["Ritalin"], "113-45-1", "COC(=O)C(c1ccccc1)C1CCCCN1", "drug"),
    row("modafinil", &["Provigil"], "68693-11-8", "NC(=O)CS(=O)C(c1ccccc1)c1ccccc1", "drug"),
    row("donepezil", &["Aricept"], "120014-06-4", "COc1cc2c(cc1OC)C(=O)C(CC1CCN(Cc3ccccc3)CC1)C2", "drug"),
    row("memantine", &["Namenda"], "19982-08-2", "CC12CC3CC(C)(C1)CC(N)(C3)C2", "drug"),
    row("galantamine", &[], "357-70-0", "COc1ccc2c3c1O[C@H]1C[C@@H](O)C=C[C@@]31CCN(C)C2", "drug"),
    row("rivastigmine", &["Exelon"], "123441-03-2", "CCN(C)C(=O)Oc1cccc([C@H](C)N(C)C)c1", "drug"),
    row("morphine", &[], "57-27-2", "CN1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](O)C=C[C@H]3[C@H]1C5", "drug"),
    row("codeine", &[], "76-57-3", "COc1ccc2c3c1O[C@H]1[C@@H](O)C=C[C@H]4[C@@H](C2)N(C)CC[C@@]341", "drug"),
    row("oxycodone", &[], "76-42-6", "COc1ccc2c3c1O[C@H]1C(=O)CC[C@@]4(O)[C@@H](C2)N(C)CC[C@]314", "drug"),
    row("hydrocodone", &[], "125-29-1", "COc1ccc2c3c1O[C@H]1C(=O)CC[C@H]4[C@@H](C2)N(C)CC[C@]314", "drug"),
    row("naloxone", &["Narcan"], "465-65-6", "C=CCN1CC[C@]23c4c5ccc(O)c4O[C@H]2C(=O)CC[C@@]3(O)[C@H]1C5", "drug"),
    row("naltrexone", &[], "16590-41-3", "O=C1CC[C@@]2(O)[C@H]3Cc4ccc(O)c5c4[C@@]2(CCN3CC2CC2)[C@H]1O5", "drug"),
    row("buprenorphine", &[], "52485-79-7", "CO[C@]12CC[C@@]3(C[C@@H]1[C@](C)(O)C(C)(C)C)[C@H]1Cc4ccc(O)c5c4[C@@]3(CCN1CC1CC1)[C@H]2O5", "drug"),
    row("fentanyl", &[], "437-38-7", "CCC(=O)N(c1ccccc1)C1CCN(CCc2ccccc2)CC1", "drug"),
    row("methadone", &[], "76-99-3", "CCC(=O)C(CC(C)N(C)C)(c1ccccc1)c1ccccc1", "drug"),
    row("tramadol", &["Ultram"], "27203-92-5", "COc1cccc([C@@]2(O)CCCC[C@@H]2CN(C)C)c1", "drug"),
    row("quinine", &[], "130-95-0", "C=C[C@H]1CN2CC[C@H]1C[C@H]2[C@H](O)c1ccnc2ccc(OC)cc12", "drug"),
    row("quinidine", &[], "56-54-2", "C=C[C@H]1CN2CC[C@H]1C[C@@H]2[C@@H](O)c1ccnc2ccc(OC)cc12", "drug"),
    row("chloroquine", &[], "54-05-7", "CCN(CC)CCCC(C)Nc1ccnc2cc(Cl)ccc12", "drug"),
    row("hydroxychloroquine", &["Plaquenil"], "118-42-3", "CCN(CCO)CCCC(C)Nc1ccnc2cc(Cl)ccc12", "drug"),
    row("mefloquine", &[], "53230-10-7", "OC(c1cc(C(F)(F)F)nc2c(C(F)(F)F)cccc12)C1CCCCN1", "drug"),
    row("artemisinin", &["qinghaosu"], "63968-64-9", "C[C@@H]1CC[C@H]2[C@@H](C)C(=O)O[C@@H]3O[C@@]4(C)CC[C@@H]1[C@]32OO4", "drug"),
    row("artesunate", &[], "88495-63-0", "C[C@H]1[C@H](OC(=O)CCC(=O)O)O[C@@H]2O[C@@]3(C)CC[C@H]4[C@H](C)CC[C@@H]1[C@@]24OO3", "drug"),
    row("atovaquone", &[], "95233-18-4", "O=C1C(=O)c2ccccc2C(O)=C1C1CCC(c2ccc(Cl)cc2)CC1", "drug"),
    row("primaquine", &[], "90-34-6", "COc1cc(NC(C)CCCN)c2ncccc2c1", "drug"),
    row("ivermectin B1a", &[], "71827-03-7", "CC[C@H](C)[C@H]1O[C@]2(CC[C@@H]1C)C[C@@H]1C[C@@H](C/C=C(\\C)[C@@H](O[C@H]3C[C@H](OC)[C@@H](O[C@H]4C[C@H](OC)[C@@H](O)[C@H](C)O4)[C@H](C)O3)[C@@H](C)/C=C/C=C3\\CO[C@@H]4[C@H](O)C(C)=C[C@@H](C(=O)O1)[C@]34O)O2", "drug"),
    row("praziquantel", &[], "55268-74-1", "O=C(C1CCCCC1)N1CC(=O)N2CCc3ccccc3C2C1", "drug"),
    row("albendazole", &[], "54965-21-8", "CCCSc1ccc2nc(NC(=O)OC)[nH]c2c1", "drug"),
    row("sirolimus", &["rapamycin"], "53123-88-9", "CO[C@H]1C[C@@H]2CC[C@@H](C)[C@@](O)(O2)C(=O)C(=O)N2CCCC[C@H]2C(=O)O[C@H]([C@H](C)C[C@@H]2CC[C@@H](O)[C@H](OC)C2)CC(=O)[C@H](C)/C=C(\\C)[C@@H](O)[C@@H](OC)C(=O)[C@H](C)C[C@H](C)/C=C/C=C/C=C/1C", "drug"),
    row("everolimus", &["RAD001"], "159351-69-6", "CO[C@H]1C[C@@H]2CC[C@@H](C)[C@@](O)(O2)C(=O)C(=O)N2CCCC[C@H]2C(=O)O[C@H]([C@H](C)C[C@@H]2CC[C@@H](OCCO)[C@H](OC)C2)CC(=O)[C@H](C)/C=C(\\C)[C@@H](O)[C@@H](OC)C(=O)[C@H](C)C[C@H](C)/C=C/C=C/C=C/1C", "drug"),
    row("tacrolimus", &["FK506", "FK-506"], "104987-11-3", "C=CC[C@@H]1/C=C(\\C)C[C@H](C)C[C@H](OC)[C@H]2O[C@@](O)(C(=O)C(=O)N3CCCC[C@H]3C(=O)O[C@H](/C(C)=C/[C@@H]3CC[C@@H](O)[C@H](OC)C3)[C@H](C)[C@@H](O)CC1=O)[C@H](C)C[C@@H]2OC", "drug"),
    row("mycophenolic acid", &[], "24280-93-1", "COc1c(C)c2c(c(O)c1C/C=C(\\C)CCC(=O)O)C(=O)OC2", "drug"),
    row("azathioprine", &[], "446-86-6", "Cn1cnc([N+](=O)[O-])c1Sc1ncnc2nc[nH]c12", "drug"),
    row("imatinib", &["Gleevec", "STI571"], "152459-95-5", "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1", "drug"),
    row("dasatinib", &["Sprycel"], "302962-49-8", "Cc1nc(Nc2ncc(C(=O)Nc3c(C)cccc3Cl)s2)cc(N2CCN(CCO)CC2)n1", "drug"),
    row("nilotinib", &["Tasigna"], "641571-10-0", "Cc1cn(-c2cc(NC(=O)c3ccc(C)c(Nc4nccc(-c5cccnc5)n4)c3)cc(C(F)(F)F)c2)cn1", "drug"),
    row("bosutinib", &["Bosulif"], "380843-75-4", "COc1cc(Nc2c(C#N)cnc3cc(OCCCN4CCN(C)CC4)c(OC)cc23)c(Cl)cc1Cl", "drug"),
    row("ponatinib", &["Iclusig"], "943319-70-8", "Cc1ccc(C(=O)Nc2ccc(CN3CCN(C)CC3)c(C(F)(F)F)c2)cc1C#Cc1cnc2cccnn12", "drug"),
    row("gefitinib", &["Iressa"], "184475-35-2", "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1", "drug"),
    row("erlotinib", &["Tarceva"], "183321-74-6", "C#Cc1cccc(Nc2ncnc3cc(OCCOC)c(OCCOC)cc23)c1", "drug"),
    row("lapatinib", &["Tykerb"], "231277-92-2", "CS(=O)(=O)CCNCc1ccc(-c2ccc3ncnc(Nc4ccc(OCc5cccc(F)c5)c(Cl)c4)c3c2)o1", "drug"),
    row("afatinib", &["Gilotrif"], "850140-72-6", "CN(C)C/C=C/C(=O)Nc1cc2c(Nc3ccc(F)c(Cl)c3)ncnc2cc1O[C@H]1CCOC1", "drug"),
    row("osimertinib", &["Tagrisso", "AZD9291"], "1421373-65-0", "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CCN(C)C", "drug"),
    row("sorafenib", &["Nexavar"], "284461-73-0", "CNC(=O)c1cc(Oc2ccc(NC(=O)Nc3ccc(Cl)c(C(F)(F)F)c3)cc2)ccn1", "drug"),
    row("sunitinib", &["Sutent"], "557795-19-4", "CCN(CC)CCNC(=O)c1c(C)[nH]c(/C=C2\\C(=O)Nc3ccc(F)cc32)c1C", "drug"),
    row("pazopanib", &["Votrient"], "444731-52-6", "Cc1ccc(Nc2nccc(N(C)c3ccc4c(C)n(C)nc4c3)n2)cc1S(N)(=O)=O", "drug"),
    row("crizotinib", &["Xalkori"], "877399-52-5", "C[C@@H](Oc1cc(-c2cnn(C3CCNCC3)c2)cnc1N)c1c(Cl)ccc(F)c1Cl", "drug"),
    row("vemurafenib", &["Zelboraf", "PLX4032"], "918504-65-1", "CCCS(=O)(=O)Nc1ccc(F)c(C(=O)c2c[nH]c3ncc(-c4ccc(Cl)cc4)cc23)c1F", "drug"),
    row("dabrafenib", &["Tafinlar"], "1195765-45-7", "CC(C)(C)c1nc(-c2cccc(NS(=O)(=O)c3c(F)cccc3F)c2F)c(-c2ccnc(N)n2)s1", "drug"),
    row("trametinib", &["Mekinist"], "871700-17-3", "CC(=O)Nc1cccc(-n2c(=O)n(C3CC3)c(=O)c3c(Nc4ccc(I)cc4F)n(C)c(=O)c(C)c32)c1", "drug"),
    row("ibrutinib", &["Imbruvica"], "936563-96-1", "C=CC(=O)N1CCC[C@@H](n2nc(-c3ccc(Oc4ccccc4)cc3)c3c(N)ncnc32)C1", "drug"),
    row("acalabrutinib", &["Calquence"], "1420477-60-6", "CC#CC(=O)N1CCC[C@H]1c1nc(-c2ccc(C(=O)Nc3ccccn3)cc2)c2c(N)nccn12", "drug"),
    row("ruxolitinib", &["Jakafi"], "941678-49-5", "N#CC[C@H](C1CCCC1)n1cc(-c2ncnc3[nH]ccc23)cn1", "drug"),
    row("tofacitinib", &["Xeljanz"], "477600-75-2", "C[C@@H]1CCN(C(=O)CC#N)C[C@@H]1N(C)c1ncnc2[nH]ccc12", "drug"),
    row("baricitinib", &["Olumiant"], "1187594-09-7", "CCS(=O)(=O)N1CC(CC#N)(n2cc(-c3ncnc4[nH]ccc34)cn2)C1", "drug"),
    row("palbociclib", &["Ibrance", "PD-0332991"], "571190-30-2", "CC(=O)c1c(C)c2cnc(Nc3ccc(N4CCNCC4)cn3)nc2n(C2CCCC2)c1=O", "drug"),
    row("ribociclib", &["Kisqali"], "1211441-98-3", "CN(C)C(=O)c1cc2cnc(Nc3ccc(N4CCNCC4)cn3)nc2n1C1CCCC1", "drug"),
    row("abemaciclib", &["Verzenio"], "1231929-97-7", "CCN1CCN(Cc2ccc(Nc3ncc(F)c(-c4cc(F)c5nc(C)n(C(C)C)c5c4)n3)nc2)CC1", "drug"),
    row("olaparib", &["Lynparza"], "763113-22-0", "O=C(c1cc(Cc2n[nH]c(=O)c3ccccc23)ccc1F)N1CCN(C(=O)C2CC2)CC1", "drug"),
    row("venetoclax", &["Venclexta", "ABT-199"], "1257044-40-8", "CC1(C)CCC(CN2CCN(c3ccc(C(=O)NS(=O)(=O)c4ccc(NCC5CCOCC5)c([N+](=O)[O-])c4)c(Oc4cnc5[nH]ccc5c4)c3)CC2)=C(c2ccc(Cl)cc2)C1", "drug"),
    row("sotorasib", &["Lumakras", "AMG 510"], "2296729-00-3", "C=CC(=O)N1CCN(c2nc(=O)n(-c3c(C)ccnc3C(C)C)c3nc(-c4c(O)cccc4F)c(F)cc23)[C@@H](C)C1", "drug"),
    row("bortezomib", &["Velcade"], "179324-69-7", "CC(C)C[C@H](NC(=O)[C@H](Cc1ccccc1)NC(=O)c1cnccn1)B(O)O", "drug"),
    row("carfilzomib", &["Kyprolis"], "868540-17-4", "CC(C)C[C@H](NC(=O)[C@H](CCc1ccccc1)NC(=O)CN1CCOCC1)C(=O)N[C@@H](Cc1ccccc1)C(=O)N[C@@H](CC(C)C)C(=O)[C@@]1(C)CO1", "drug"),
    row("vorinostat", &["SAHA", "Zolinza"], "149647-78-9", "O=C(CCCCCCC(=O)Nc1ccccc1)NO", "drug"),
    row("thalidomide", &[], "50-35-1", "O=C1CCC(N2C(=O)c3ccccc3C2=O)C(=O)N1", "drug"),
    row("lenalidomide", &["Revlimid"], "191732-72-6", "Nc1cccc2c1CN(C1CCC(=O)NC1=O)C2=O", "drug"),
    row("pomalidomide", &["Pomalyst"], "19171-19-8", "Nc1cccc2c1C(=O)N(C1CCC(=O)NC1=O)C2=O", "drug"),
    row("methotrexate", &[], "59-05-2", "CN(Cc1cnc2nc(N)nc(N)c2n1)c1ccc(C(=O)N[C@@H](CCC(=O)O)C(=O)O)cc1", "drug"),
    row("pemetrexed", &["Alimta"], "137281-23-3", "Nc1nc2[nH]cc(CCc3ccc(C(=O)N[C@@H](CCC(=O)O)C(=O)O)cc3)c2c(=O)[nH]1", "drug"),
    row("5-fluorouracil", &["5-FU", "fluorouracil"], "51-21-8", "O=c1[nH]cc(F)c(=O)[nH]1", "drug"),
    row("capecitabine", &["Xeloda"], "154361-50-9", "CCCCCOC(=O)Nc1nc(=O)n([C@@H]2O[C@H](C)[C@@H](O)[C@H]2O)cc1F", "drug"),
    row("gemcitabine", &["Gemzar"], "95058-81-4", "Nc1ccn([C@@H]2O[C@H](CO)[C@@H](O)C2(F)F)c(=O)n1", "drug"),
    row("cytarabine", &["Ara-C"], "147-94-4", "Nc1ccn([C@@H]2O[C@H](CO)[C@@H](O)[C@@H]2O)c(=O)n1", "drug"),
    row("decitabine", &["5-aza-2'-deoxycytidine"], "2353-33-5", "Nc1ncn([C@H]2C[C@H](O)[C@@H](CO)O2)c(=O)n1", "drug"),
    row("azacitidine", &["5-azacytidine"], "320-67-2", "Nc1ncn([C@@H]2O[C@H](CO)[C@@H](O)[C@H]2O)c(=O)n1", "drug"),
    row("hydroxyurea", &["hydroxycarbamide"], "127-07-1", "NC(=O)NO", "drug"),
    row("temozolomide", &["Temodar"], "85622-93-1", "Cn1nnc2c(C(N)=O)ncn2c1=O", "drug"),
    row("cyclophosphamide", &[], "50-18-0", "O=P1(N(CCCl)CCCl)NCCCO1", "drug"),
    row("chlorambucil", &[], "305-03-3", "O=C(O)CCCc1ccc(N(CCCl)CCCl)cc1", "drug"),
    row("melphalan", &[], "148-82-3", "N[C@@H](Cc1ccc(N(CCCl)CCCl)cc1)C(=O)O", "drug"),
    row("doxorubicin", &["Adriamycin"], "23214-92-8", "COc1cccc2c1C(=O)c1c(O)c3c(c(O)c1C2=O)C[C@@](O)(C(=O)CO)C[C@@H]3O[C@H]1C[C@H](N)[C@H](O)[C@H](C)O1", "drug"),
    row("daunorubicin", &[], "20830-81-3", "COc1cccc2c1C(=O)c1c(O)c3c(c(O)c1C2=O)C[C@@](O)(C(C)=O)C[C@@H]3O[C@H]1C[C@H](N)[C@H](O)[C@H](C)O1", "drug"),
    row("etoposide", &["VP-16"], "33419-42-0", "COc1cc([C@@H]2c3cc4c(cc3[C@@H](O[C@@H]3O[C@@H]5CO[C@@H](C)O[C@H]5[C@H](O)[C@H]3O)[C@H]3COC(=O)[C@H]23)OCO4)cc(OC)c1O", "drug"),
    row("camptothecin", &[], "7689-03-4", "CC[C@@]1(O)C(=O)OCc2c1cc1n(c2=O)Cc2cc3ccccc3nc2-1", "drug"),
    row("irinotecan", &["CPT-11"], "97682-44-5", "CCc1c2c(nc3ccc(OC(=O)N4CCC(N5CCCCC5)CC4)cc13)-c1cc3c(c(=O)n1C2)COC(=O)[C@]3(O)CC", "drug"),
    row("topotecan", &[], "123948-87-8", "CC[C@@]1(O)C(=O)OCc2c1cc1n(c2=O)Cc2cc3c(CN(C)C)c(O)ccc3nc2-1", "drug"),
    row("vinblastine", &[], "865-21-4", "CC[C@]1(O)C[C@@H]2CN(CCc3c([nH]c4ccccc34)[C@@](C(=O)OC)(c3cc4c(cc3OC)N(C)[C@H]3[C@@](O)(C(=O)OC)[C@H](OC(C)=O)[C@]5(CC)C=CCN6CC[C@]43[C@@H]65)C2)C1", "drug"),
    row("vincristine", &[], "57-22-7", "CC[C@]1(O)C[C@H]2CN(CCc3c([nH]c4ccccc34)[C@@](C(=O)OC)(c3cc4c(cc3OC)N(C=O)[C@H]3[C@@](O)(C(=O)OC)[C@H](OC(C)=O)[C@]5(CC)C=CCN6CC[C@]43[C@@H]65)C2)C1", "drug"),
    row("colchicine", &[], "64-86-8", "COc1cc2c(c(OC)c1OC)-c1ccc(OC)c(=O)cc1[C@@H](NC(C)=O)CC2", "drug"),
    row("podophyllotoxin", &[], "518-28-5", "COc1cc([C@@H]2c3cc4c(cc3[C@H](O)[C@H]3COC(=O)[C@H]23)OCO4)cc(OC)c1OC", "drug"),
    row("tamoxifen", &["Nolvadex"], "10540-29-1", "CC/C(=C(\\c1ccccc1)c1ccc(OCCN(C)C)cc1)c1ccccc1", "drug"),
    row("raloxifene", &["Evista"], "84449-90-1", "O=C(c1ccc(OCCN2CCCCC2)cc1)c1c(-c2ccc(O)cc2)sc2cc(O)ccc12", "drug"),
    row("fulvestrant", &["Faslodex"], "129453-61-8", "C[C@]12CC[C@@H]3c4ccc(O)cc4C[C@@H](CCCCCCCCCS(=O)CCCC(F)(F)C(F)(F)F)[C@H]3[C@@H]1CC[C@@H]2O", "drug"),
    row("letrozole", &["Femara"], "112809-51-5", "N#Cc1ccc(C(c2ccc(C#N)cc2)n2cncn2)cc1", "drug"),
    row("anastrozole", &["Arimidex"], "120511-73-1", "CC(C)(C#N)c1cc(Cn2cncn2)cc(C(C)(C)C#N)c1", "drug"),
    row("exemestane", &["Aromasin"], "107868-30-4", "C=C1C[C@@H]2[C@H](CC[C@]3(C)C(=O)CC[C@@H]23)[C@@]2(C)C=CC(=O)C=C12", "drug"),
    row("bicalutamide", &["Casodex"], "90357-06-5", "CC(O)(CS(=O)(=O)c1ccc(F)cc1)C(=O)Nc1ccc(C#N)c(C(F)(F)F)c1", "drug"),
    row("enzalutamide", &["Xtandi", "MDV3100"], "915087-33-1", "CNC(=O)c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)c3)C(=O)C2(C)C)cc1F", "drug"),
    row("abiraterone", &[], "154229-19-3", "C[C@]12CC[C@H](O)CC1=CC[C@@H]1[C@@H]2CC[C@]2(C)C(c3cccnc3)=CC[C@@H]12", "drug"),
    row("finasteride", &["Propecia", "Proscar"], "98319-26-7", "CC(C)(C)NC(=O)[C@H]1CC[C@H]2[C@@H]3CC[C@H]4NC(=O)C=C[C@]4(C)[C@H]3CC[C@]12C", "drug"),
    row("remdesivir", &["GS-5734", "Veklury"], "1809249-37-3", "CCC(CC)COC(=O)[C@H](C)N[P@](=O)(OC[C@H]1O[C@@](C#N)(c2ccc3c(N)ncnn23)[C@H](O)[C@@H]1O)Oc1ccccc1", "drug"),
    row("nirmatrelvir", &["PF-07321332"], "2628280-40-8", "CC(C)(C)[C@H](NC(=O)C(F)(F)F)C(=O)N1C[C@H]2[C@@H]([C@H]1C(=O)N[C@H](C#N)C[C@@H]1CCNC1=O)C2(C)C", "drug"),
    row("molnupiravir", &["EIDD-2801"], "2349386-89-4", "CC(C)C(=O)OC[C@H]1O[C@@H](n2ccc(NO)nc2=O)[C@H](O)[C@@H]1O", "drug"),
    row("ritonavir", &["Norvir"], "155213-67-5", "CC(C)c1nc(CN(C)C(=O)N[C@H](C(=O)N[C@@H](Cc2ccccc2)C[C@H](O)[C@H](Cc2ccccc2)NC(=O)OCc2cncs2)C(C)C)cs1", "drug"),
    row("lopinavir", &[], "192725-17-0", "Cc1cccc(C)c1OCC(=O)N[C@@H](Cc1ccccc1)[C@@H](O)C[C@H](Cc1ccccc1)NC(=O)[C@H](C(C)C)N1CCCNC1=O", "drug"),
    row("darunavir", &["Prezista"], "206361-99-1", "CC(C)CN(C[C@@H](O)[C@H](Cc1ccccc1)NC(=O)O[C@H]1CO[C@H]2OCC[C@H]21)S(=O)(=O)c1ccc(N)cc1", "drug"),
    row("atazanavir", &["Reyataz"], "198904-31-3", "COC(=O)N[C@H](C(=O)N[C@@H](Cc1ccccc1)[C@@H](O)CN(Cc1ccc(-c2ccccn2)cc1)NC(=O)[C@@H](NC(=O)OC)C(C)(C)C)C(C)(C)C", "drug"),
    row("dolutegravir", &["Tivicay"], "1051375-16-6", "C[C@@H]1CCO[C@H]2Cn3cc(C(=O)NCc4ccc(F)cc4F)c(=O)c(O)c3C(=O)N12", "drug"),
    row("raltegravir", &["Isentress"], "518048-05-0", "Cc1nnc(C(=O)NC(C)(C)c2nc(C(=O)NCc3ccc(F)cc3)c(O)c(=O)n2C)o1", "drug"),
    row("efavirenz", &["Sustiva"], "154598-52-4", "O=C1Nc2ccc(Cl)cc2[C@@](C#CC2CC2)(C(F)(F)F)O1", "drug"),
    row("nevirapine", &["Viramune"], "129618-40-2", "Cc1ccnc2c1NC(=O)c1cccnc1N2C1CC1", "drug"),
    row("tenofovir", &[], "147127-20-6", "C[C@H](Cn1cnc2c(N)ncnc21)OCP(=O)(O)O", "drug"),
    row("emtricitabine", &["FTC"], "143491-57-0", "Nc1nc(=O)n([C@@H]2CS[C@H](CO)O2)cc1F", "drug"),
    row("lamivudine", &["3TC"], "134678-17-4", "Nc1ccn([C@@H]2CS[C@H](CO)O2)c(=O)n1", "drug"),
    row("zidovudine", &["AZT", "azidothymidine"], "30516-87-1", "Cc1cn([C@H]2C[C@H](N=[N+]=[N-])[C@@H](CO)O2)c(=O)[nH]c1=O", "drug"),
    row("abacavir", &[], "136470-78-5", "Nc1nc(NC2CC2)c2ncn([C@H]3C=C[C@@H](CO)C3)c2n1", "drug"),
    row("sofosbuvir", &["Sovaldi"], "1190307-88-0", "CC(C)OC(=O)[C@H](C)N[P@](=O)(OC[C@H]1O[C@@H](n2ccc(=O)[nH]c2=O)[C@](C)(F)[C@@H]1O)Oc1ccccc1", "drug"),
    row("acyclovir", &["aciclovir", "Zovirax"], "59277-89-3", "Nc1nc2c(ncn2COCCO)c(=O)[nH]1", "drug"),
    row("ganciclovir", &[], "82410-32-0", "Nc1nc2c(ncn2COC(CO)CO)c(=O)[nH]1", "drug"),
    row("oseltamivir", &["Tamiflu"], "196618-13-0", "CCOC(=O)C1=C[C@@H](OC(CC)CC)[C@H](NC(C)=O)[C@@H](N)C1", "drug"),
    row("zanamivir", &["Relenza"], "139110-80-8", "CC(=O)N[C@H]1[C@H]([C@H](O)[C@H](O)CO)OC(C(=O)O)=C[C@@H]1N=C(N)N", "drug"),
    row("favipiravir", &["T-705"], "259793-96-9", "NC(=O)c1nc(F)c[nH]c1=O", "drug"),
    row("ribavirin", &[], "36791-04-5", "NC(=O)c1ncn([C@@H]2O[C@H](CO)[C@@H](O)[C@H]2O)n1", "drug"),
    row("lidocaine", &["lignocaine", "Xylocaine"], "137-58-6", "CCN(CC)CC(=O)Nc1c(C)cccc1C", "drug"),
    row("procaine", &["Novocaine"], "59-46-1", "CCN(CC)CCOC(=O)c1ccc(N)cc1", "drug"),
    row("benzocaine", &[], "94-09-7", "CCOC(=O)c1ccc(N)cc1", "drug"),
    row("bupivacaine", &["Marcaine"], "38396-39-3", "CCCCN1CCCCC1C(=O)Nc1c(C)cccc1C", "drug"),
    row("ketamine", &[], "6740-88-1", "CNC1(c2ccccc2Cl)CCCCC1=O", "drug"),
    row("propofol", &["Diprivan", "2,6-diisopropylphenol"], "2078-54-8", "CC(C)c1cccc(C(C)C)c1O", "drug"),
    row("isoflurane", &[], "26675-46-7", "FC(F)OC(Cl)C(F)(F)F", "drug"),
    row("sevoflurane", &[], "28523-86-6", "FCOC(C(F)(F)F)C(F)(F)F", "drug"),
    row("naproxen", &["Aleve"], "22204-53-1", "COc1ccc2cc([C@H](C)C(=O)O)ccc2c1", "drug"),
    row("diclofenac", &["Voltaren"], "15307-86-5", "O=C(O)Cc1ccccc1Nc1c(Cl)cccc1Cl", "drug"),
    row("indomethacin", &["indometacin"], "53-86-1", "COc1ccc2c(c1)c(CC(=O)O)c(C)n2C(=O)c1ccc(Cl)cc1", "drug"),
    row("ketoprofen", &[], "22071-15-4", "CC(C(=O)O)c1cccc(C(=O)c2ccccc2)c1", "drug"),
    row("flurbiprofen", &[], "5104-49-4", "CC(C(=O)O)c1ccc(-c2ccccc2)c(F)c1", "drug"),
    row("meloxicam", &["Mobic"], "71125-38-7", "Cc1cnc(NC(=O)C2=C(O)c3ccccc3S(=O)(=O)N2C)s1", "drug"),
    row("celecoxib", &["Celebrex"], "169590-42-5", "Cc1ccc(-c2cc(C(F)(F)F)nn2-c2ccc(S(N)(=O)=O)cc2)cc1", "drug"),
    row("rofecoxib", &["Vioxx"], "162011-90-7", "CS(=O)(=O)c1ccc(C2=C(c3ccccc3)C(=O)OC2)cc1", "drug"),
    row("prednisone", &[], "53-03-2", "C[C@]12C=CC(=O)C=C1CC[C@@H]1[C@@H]2C(=O)C[C@@]2(C)[C@H]1CC[C@]2(O)C(=O)CO", "drug"),
    row("prednisolone", &[], "50-24-8", "C[C@]12C=CC(=O)C=C1CC[C@@H]1[C@@H]2[C@@H](O)C[C@@]2(C)[C@H]1CC[C@]2(O)C(=O)CO", "drug"),
    row("dexamethasone", &[], "50-02-2", "C[C@@H]1C[C@H]2[C@@H]3CCC4=CC(=O)C=C[C@]4(C)[C@@]3(F)[C@@H](O)C[C@]2(C)[C@@]1(O)C(=O)CO", "drug"),
    row("warfarin", &["Coumadin"], "81-81-2", "CC(=O)CC(c1ccccc1)c1c(O)c2ccccc2oc1=O", "drug"),
    row("apixaban", &["Eliquis"], "503612-47-3", "COc1ccc(-n2nc(C(N)=O)c3c2C(=O)N(c2ccc(N4CCCCC4=O)cc2)CC3)cc1", "drug"),
    row("rivaroxaban", &["Xarelto"], "366789-02-8", "O=C(NC[C@H]1CN(c2ccc(N3CCOCC3=O)cc2)C(=O)O1)c1ccc(Cl)s1", "drug"),
    row("clopidogrel", &["Plavix"], "113665-84-2", "COC(=O)[C@H](c1ccccc1Cl)N1CCc2sccc2C1", "drug"),
    row("ticagrelor", &["Brilinta"], "274693-27-5", "CCCSc1nc(N[C@@H]2C[C@H]2c2ccc(F)c(F)c2)c2nnn([C@@H]3C[C@H](OCCO)[C@@H](O)[C@H]3O)c2n1", "drug"),
    row("propranolol", &["Inderal"], "525-66-6", "CC(C)NCC(O)COc1cccc2ccccc12", "drug"),
    row("atenolol", &["Tenormin"], "29122-68-7", "CC(C)NCC(O)COc1ccc(CC(N)=O)cc1", "drug"),
    row("metoprolol", &["Lopressor"], "51384-51-1", "COCCc1ccc(OCC(O)CNC(C)C)cc1", "drug"),
    row("carvedilol", &["Coreg"], "72956-09-3", "COc1ccccc1OCCNCC(O)COc1cccc2[nH]c3ccccc3c12", "drug"),
    row("amlodipine", &["Norvasc"], "88150-42-9", "CCOC(=O)C1=C(COCCN)NC(C)=C(C(=O)OC)C1c1ccccc1Cl", "drug"),
    row("nifedipine", &["Adalat"], "21829-25-4", "COC(=O)C1=C(C)NC(C)=C(C(=O)OC)C1c1ccccc1[N+](=O)[O-]", "drug"),
    row("verapamil", &[], "52-53-9", "COc1ccc(CCN(C)CCCC(C#N)(c2ccc(OC)c(OC)c2)C(C)C)cc1OC", "drug"),
    row("diltiazem", &[], "42399-41-7", "COc1ccc([C@@H]2Sc3ccccc3N(CCN(C)C)C(=O)[C@@H]2OC(C)=O)cc1", "drug"),
    row("captopril", &[], "62571-86-2", "C[C@H](CS)C(=O)N1CCC[C@H]1C(=O)O", "drug"),
    row("enalapril", &[], "75847-73-3", "CCOC(=O)[C@H](CCc1ccccc1)N[C@@H](C)C(=O)N1CCC[C@H]1C(=O)O", "drug"),
    row("lisinopril", &["Zestril"], "76547-98-3", "NCCCC[C@H](N[C@@H](CCc1ccccc1)C(=O)O)C(=O)N1CCC[C@H]1C(=O)O", "drug"),
    row("ramipril", &[], "87333-19-5", "CCOC(=O)[C@H](CCc1ccccc1)N[C@@H](C)C(=O)N1[C@H](C(=O)O)C[C@@H]2CCC[C@@H]21", "drug"),
    row("losartan", &["Cozaar"], "114798-26-4", "CCCCc1nc(Cl)c(CO)n1Cc1ccc(-c2ccccc2-c2nn[nH]n2)cc1", "drug"),
    row("valsartan", &["Diovan"], "137862-53-4", "CCCCC(=O)N(Cc1ccc(-c2ccccc2-c2nn[nH]n2)cc1)[C@H](C(=O)O)C(C)C", "drug"),
    row("candesartan", &[], "139481-59-7", "CCOc1nc2cccc(C(=O)O)c2n1Cc1ccc(-c2ccccc2-c2nn[nH]n2)cc1", "drug"),
    row("furosemide", &["Lasix", "frusemide"], "54-31-9", "NS(=O)(=O)c1cc(C(=O)O)c(NCc2ccco2)cc1Cl", "drug"),
    row("hydrochlorothiazide", &["HCTZ"], "58-93-5", "NS(=O)(=O)c1cc2c(cc1Cl)NCNS2(=O)=O", "drug"),
    row("spironolactone", &["Aldactone"], "52-01-7", "CC(=O)S[C@@H]1CC2=CC(=O)CC[C@]2(C)[C@H]2CC[C@@]3(C)[C@@H](CC[C@@]34CCC(=O)O4)[C@H]12", "drug"),
    row("digoxin", &[], "20830-75-5", "C[C@H]1O[C@@H](O[C@H]2[C@@H](O)C[C@H](O[C@H]3[C@@H](O)C[C@H](O[C@H]4CC[C@@]5(C)[C@H](CC[C@@H]6[C@@H]5C[C@@H](O)[C@]5(C)[C@@H](C7=CC(=O)OC7)CC[C@]65O)C4)O[C@@H]3C)O[C@@H]2C)C[C@H](O)[C@@H]1O", "drug"),
    row("nitroglycerin", &["glyceryl trinitrate"], "55-63-0", "O=[N+]([O-])OCC(CO[N+](=O)[O-])O[N+](=O)[O-]", "drug"),
    row("minoxidil", &["Rogaine"], "38304-91-5", "N=c1nc(N2CCCCC2)cc(N)n1O", "drug"),
    row("ezetimibe", &["Zetia"], "163222-33-1", "O=C1[C@H](CC[C@H](O)c2ccc(F)cc2)[C@@H](c2ccc(O)cc2)N1c1ccc(F)cc1", "drug"),
    row("fenofibrate", &[], "49562-28-9", "CC(C)OC(=O)C(C)(C)Oc1ccc(C(=O)c2ccc(Cl)cc2)cc1", "drug"),
    row("gemfibrozil", &["Lopid"], "25812-30-0", "Cc1ccc(C)c(OCCCC(C)(C)C(=O)O)c1", "drug"),
    row("glipizide", &[], "29094-61-9", "Cc1cnc(C(=O)NCCc2ccc(S(=O)(=O)NC(=O)NC3CCCCC3)cc2)cn1", "drug"),
    row("glibenclamide", &["glyburide"], "10238-21-8", "COc1ccc(Cl)cc1C(=O)NCCc1ccc(S(=O)(=O)NC(=O)NC2CCCCC2)cc1", "drug"),
    row("pioglitazone", &["Actos"], "111025-46-8", "CCc1ccc(CCOc2ccc(CC3SC(=O)NC3=O)cc2)nc1", "drug"),
    row("rosiglitazone", &["Avandia"], "122320-73-4", "CN(CCOc1ccc(CC2SC(=O)NC2=O)cc1)c1ccccn1", "drug"),
    row("sitagliptin", &["Januvia"], "486460-32-6", "N[C@@H](CC(=O)N1CCn2c(nnc2C(F)(F)F)C1)Cc1cc(F)c(F)cc1F", "drug"),
    row("empagliflozin", &["Jardiance"], "864070-44-0", "OC[C@H]1O[C@@H](c2ccc(Cl)c(Cc3ccc(O[C@H]4CCOC4)cc3)c2)[C@H](O)[C@@H](O)[C@@H]1O", "drug"),
    row("dapagliflozin", &["Farxiga"], "461432-26-8", "CCOc1ccc(Cc2cc([C@@H]3O[C@H](CO)[C@@H](O)[C@H](O)[C@H]3O)ccc2Cl)cc1", "drug"),
    row("canagliflozin", &["Invokana"], "842133-18-0", "Cc1ccc([C@@H]2O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O)cc1Cc1ccc(-c2ccc(F)cc2)s1", "drug"),
    row("salbutamol", &["albuterol", "Ventolin"], "18559-94-9", "CC(C)(C)NCC(O)c1ccc(O)c(CO)c1", "drug"),
    row("montelukast", &["Singulair"], "158966-92-8", "CC(C)(O)c1ccccc1CC[C@@H](SCC1(CC(=O)O)CC1)c1cccc(/C=C/c2ccc3ccc(Cl)cc3n2)c1", "drug"),
    row("fluticasone propionate", &["Flonase"], "80474-14-2", "CCC(=O)O[C@]1(C(=O)SCF)[C@H](C)C[C@H]2[C@@H]3C[C@H](F)C4=CC(=O)C=C[C@]4(C)[C@@]3(F)[C@@H](O)C[C@@]21C", "drug"),
    row("cetirizine", &["Zyrtec"], "83881-51-0", "O=C(O)COCCN1CCN(C(c2ccccc2)c2ccc(Cl)cc2)CC1", "drug"),
    row("loratadine", &["Claritin"], "79794-75-5", "CCOC(=O)N1CCC(=C2c3ccc(Cl)cc3CCc3cccnc32)CC1", "drug"),
    row("fexofenadine", &["Allegra"], "83799-24-0", "CC(C)(C(=O)O)c1ccc(C(O)CCCN2CCC(C(O)(c3ccccc3)c3ccccc3)CC2)cc1", "drug"),
    row("diphenhydramine", &["Benadryl"], "58-73-1", "CN(C)CCOC(c1ccccc1)c1ccccc1", "drug"),
    row("chlorpheniramine", &["chlorphenamine"], "132-22-9", "CN(C)CCC(c1ccc(Cl)cc1)c1ccccn1", "drug"),
    row("promethazine", &[], "60-87-7", "CC(CN1c2ccccc2Sc2ccccc21)N(C)C", "drug"),
    row("cimetidine", &["Tagamet"], "51481-61-9", "CN=C(NC#N)NCCSCc1nc[nH]c1C", "drug"),
    row("famotidine", &["Pepcid"], "76824-35-6", "NC(N)=Nc1nc(CSCC/C(N)=N/S(N)(=O)=O)cs1", "drug"),
    row("ranitidine", &["Zantac"], "66357-35-5", "CN/C(=C\\[N+](=O)[O-])NCCSCc1ccc(CN(C)C)o1", "drug"),
    row("ondansetron", &["Zofran"], "99614-02-5", "Cc1nccn1CC1CCc2c(c3ccccc3n2C)C1=O", "drug"),
    row("loperamide", &["Imodium"], "53179-11-6", "CN(C)C(=O)C(CCN1CCC(O)(c2ccc(Cl)cc2)CC1)(c1ccccc1)c1ccccc1", "drug"),
    row("allopurinol", &["Zyloprim"], "315-30-0", "O=c1[nH]cnc2[nH]ncc12", "drug"),
    row("levodopa", &["L-DOPA", "L-3,4-dihydroxyphenylalanine"], "59-92-7", "N[C@@H](Cc1ccc(O)c(O)c1)C(=O)O", "drug"),
    row("carbidopa", &[], "28860-95-9", "C[C@@](Cc1ccc(O)c(O)c1)(NN)C(=O)O", "drug"),
    row("pseudoephedrine", &[], "90-82-4", "CN[C@@H](C)[C@@H](O)c1ccccc1", "drug"),
    row("ephedrine", &["(-)-ephedrine"], "299-42-3", "CN[C@@H](C)[C@H](O)c1ccccc1", "drug"),
    row("baclofen", &[], "1134-47-0", "NCC(CC(=O)O)c1ccc(Cl)cc1", "drug"),
    row("varenicline", &["Chantix"], "249296-44-4", "c1cnc2cc3c(cc2n1)[C@@H]1CNC[C@H]3C1", "drug"),
    row("disulfiram", &["Antabuse"], "97-77-8", "CCN(CC)C(=S)SSC(=S)N(CC)CC", "drug"),
    row("penicillamine", &["D-penicillamine"], "52-67-5", "CC(C)(S)[C@@H](N)C(=O)O", "drug"),
    row("N-acetylcysteine", &["NAC", "acetylcysteine"], "616-91-1", "CC(=O)N[C@@H](CS)C(=O)O", "drug"),
    row("levothyroxine", &["thyroxine", "L-thyroxine", "T4"], "51-48-9", "N[C@@H](Cc1cc(I)c(Oc2cc(I)c(O)c(I)c2)c(I)c1)C(=O)O", "drug"),
    row("liothyronine", &["triiodothyronine", "T3"], "6893-02-3", "N[C@@H](Cc1cc(I)c(Oc2ccc(O)c(I)c2)c(I)c1)C(=O)O", "drug"),
    row("lithium carbonate", &["Li2CO3"], "554-13-2", "O=C([O-])[O-].[Li+].[Li+]", "drug"),
    row("staurosporine", &[], "62996-74-1", "CN[C@@H]1C[C@H]2O[C@@](C)([C@@H]1OC)n1c3ccccc3c3c4c(c5c6ccccc6n2c5c31)C(=O)NC4", "drug"),
    row("JQ1", &["(+)-JQ1"], "1268524-70-4", "Cc1sc2c(c1C)C(c1ccc(Cl)cc1)=N[C@@H](CC(=O)OC(C)(C)C)c1nnc(C)n1-2", "drug"),
    row("epinephrine", &["adrenaline", "L-adrenaline"], "51-43-4", "CNC[C@H](O)c1ccc(O)c(O)c1", "hormone / neurotransmitter"),
    row("norepinephrine", &["noradrenaline"], "51-41-2", "NC[C@H](O)c1ccc(O)c(O)c1", "hormone / neurotransmitter"),
    row("dopamine", &["3-hydroxytyramine"], "51-61-6", "NCCc1ccc(O)c(O)c1", "hormone / neurotransmitter"),
    row("serotonin", &["5-hydroxytryptamine", "5-HT"], "50-67-9", "NCCc1c[nH]c2ccc(O)cc12", "hormone / neurotransmitter"),
    row("histamine", &[], "51-45-6", "NCCc1cnc[nH]1", "hormone / neurotransmitter"),
    row("melatonin", &[], "73-31-4", "COc1ccc2[nH]cc(CCNC(C)=O)c2c1", "hormone / neurotransmitter"),
    row("tryptamine", &[], "61-54-1", "NCCc1c[nH]c2ccccc12", "hormone / neurotransmitter"),
    row("tyramine", &[], "51-67-2", "NCCc1ccc(O)cc1", "hormone / neurotransmitter"),
    row("phenethylamine", &["2-phenylethylamine", "PEA"], "64-04-0", "NCCc1ccccc1", "hormone / neurotransmitter"),
    row("gamma-aminobutyric acid", &["GABA", "4-aminobutanoic acid"], "56-12-2", "NCCCC(=O)O", "hormone / neurotransmitter"),
    row("acetylcholine", &[], "51-84-3", "CC(=O)OCC[N+](C)(C)C", "hormone / neurotransmitter"),
    row("choline", &[], "62-49-7", "C[N+](C)(C)CCO", "hormone / neurotransmitter"),
    row("cortisol", &["hydrocortisone"], "50-23-7", "C[C@]12CCC(=O)C=C1CC[C@@H]1[C@@H]2[C@@H](O)C[C@@]2(C)[C@H]1CC[C@]2(O)C(=O)CO", "hormone / neurotransmitter"),
    row("cortisone", &[], "53-06-5", "C[C@]12CCC(=O)C=C1CC[C@@H]1[C@@H]2C(=O)C[C@@]2(C)[C@H]1CC[C@]2(O)C(=O)CO", "hormone / neurotransmitter"),
    row("corticosterone", &[], "50-22-6", "C[C@]12C[C@H](O)[C@H]3[C@@H](CCC4=CC(=O)CC[C@@]43C)[C@@H]1CC[C@@H]2C(=O)CO", "hormone / neurotransmitter"),
    row("aldosterone", &[], "52-39-1", "C[C@]12CCC(=O)C=C1CC[C@@H]1[C@@H]2[C@@H](O)C[C@]2(C=O)[C@@H](C(=O)CO)CC[C@@H]12", "hormone / neurotransmitter"),
    row("testosterone", &[], "58-22-0", "C[C@]12CC[C@H]3[C@@H](CCC4=CC(=O)CC[C@@]43C)[C@@H]1CC[C@@H]2O", "hormone / neurotransmitter"),
    row("dihydrotestosterone", &["DHT", "stanolone", "androstanolone"], "521-18-6", "C[C@]12CCC(=O)C[C@@H]1CC[C@@H]1[C@@H]2CC[C@]2(C)[C@@H](O)CC[C@@H]12", "hormone / neurotransmitter"),
    row("androstenedione", &[], "63-05-8", "C[C@]12CCC(=O)C=C1CC[C@@H]1[C@@H]2CC[C@]2(C)C(=O)CC[C@@H]12", "hormone / neurotransmitter"),
    row("dehydroepiandrosterone", &["DHEA", "prasterone"], "53-43-0", "C[C@]12CC[C@H](O)CC1=CC[C@@H]1[C@@H]2CC[C@]2(C)C(=O)CC[C@@H]12", "hormone / neurotransmitter"),
    row("estradiol", &["17beta-estradiol", "E2"], "50-28-2", "C[C@]12CC[C@@H]3c4ccc(O)cc4CC[C@H]3[C@@H]1CC[C@@H]2O", "hormone / neurotransmitter"),
    row("estrone", &[], "53-16-7", "C[C@]12CC[C@@H]3c4ccc(O)cc4CC[C@H]3[C@@H]1CCC2=O", "hormone / neurotransmitter"),
    row("estriol", &[], "50-27-1", "C[C@]12CC[C@@H]3c4ccc(O)cc4CC[C@H]3[C@@H]1C[C@@H](O)[C@@H]2O", "hormone / neurotransmitter"),
    row("ethinylestradiol", &["ethynylestradiol"], "57-63-6", "C#C[C@]1(O)CC[C@H]2[C@@H]3CCc4cc(O)ccc4[C@H]3CC[C@@]21C", "hormone / neurotransmitter"),
    row("progesterone", &[], "57-83-0", "CC(=O)[C@H]1CC[C@H]2[C@@H]3CCC4=CC(=O)CC[C@]4(C)[C@H]3CC[C@]12C", "hormone / neurotransmitter"),
    row("levonorgestrel", &["Plan B"], "797-63-7", "C#C[C@]1(O)CC[C@H]2[C@@H]3CCC4=CC(=O)CC[C@@H]4[C@H]3CC[C@@]21CC", "hormone / neurotransmitter"),
    row("norethisterone", &["norethindrone"], "68-22-4", "C#C[C@]1(O)CC[C@H]2[C@@H]3CCC4=CC(=O)CC[C@@H]4[C@H]3CC[C@@]21C", "hormone / neurotransmitter"),
    row("cholesterol", &[], "57-88-5", "CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C", "hormone / neurotransmitter"),
    row("prostaglandin E2", &["dinoprostone", "PGE2"], "363-24-6", "CCCCC[C@H](O)/C=C/[C@H]1[C@H](O)CC(=O)[C@@H]1C/C=C\\CCCC(=O)O", "hormone / neurotransmitter"),
    row("nicotine", &["(S)-nicotine"], "54-11-5", "CN1CCC[C@H]1c1cccnc1", "natural product"),
    row("cocaine", &[], "50-36-2", "COC(=O)[C@H]1[C@@H](OC(=O)c2ccccc2)C[C@@H]2CC[C@H]1N2C", "natural product"),
    row("atropine", &[], "51-55-8", "CN1[C@@H]2CC[C@H]1CC(OC(=O)C(CO)c1ccccc1)C2", "natural product"),
    row("scopolamine", &["hyoscine"], "51-34-3", "CN1[C@@H]2CC(OC(=O)[C@H](CO)c3ccccc3)C[C@H]1[C@@H]1O[C@@H]12", "natural product"),
    row("strychnine", &[], "57-24-9", "O=C1C[C@@H]2OCC=C3CN4CC[C@]56c7ccccc7N1[C@H]5[C@H]2[C@H]3C[C@H]46", "natural product"),
    row("reserpine", &[], "50-55-5", "COC(=O)[C@H]1[C@H]2C[C@@H]3c4[nH]c5cc(OC)ccc5c4CCN3C[C@H]2C[C@@H](OC(=O)c2cc(OC)c(OC)c(OC)c2)[C@@H]1OC", "natural product"),
    row("yohimbine", &[], "146-48-5", "COC(=O)[C@@H]1[C@H]2C[C@H]3c4[nH]c5ccccc5c4CCN3C[C@@H]2CC[C@@H]1O", "natural product"),
    row("berberine", &[], "2086-83-1", "COc1ccc2cc3[n+](cc2c1OC)CCc1cc2c(cc1-3)OCO2", "natural product"),
    row("papaverine", &[], "58-74-2", "COc1ccc(Cc2nccc3cc(OC)c(OC)cc23)cc1OC", "natural product"),
    row("curcumin", &[], "458-37-7", "COc1cc(/C=C/C(=O)CC(=O)/C=C/c2ccc(O)c(OC)c2)ccc1O", "natural product"),
    row("resveratrol", &["trans-resveratrol"], "501-36-0", "Oc1ccc(/C=C/c2cc(O)cc(O)c2)cc1", "natural product"),
    row("quercetin", &[], "117-39-5", "O=c1c(O)c(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12", "natural product"),
    row("kaempferol", &[], "520-18-3", "O=c1c(O)c(-c2ccc(O)cc2)oc2cc(O)cc(O)c12", "natural product"),
    row("genistein", &[], "446-72-0", "O=c1c(-c2ccc(O)cc2)coc2cc(O)cc(O)c12", "natural product"),
    row("catechin", &["(+)-catechin"], "154-23-4", "Oc1cc(O)c2c(c1)O[C@H](c1ccc(O)c(O)c1)[C@@H](O)C2", "natural product"),
    row("epigallocatechin gallate", &["EGCG"], "989-51-5", "O=C(O[C@@H]1Cc2c(O)cc(O)cc2O[C@@H]1c1cc(O)c(O)c(O)c1)c1cc(O)c(O)c(O)c1", "natural product"),
    row("capsaicin", &[], "404-86-4", "COc1cc(CNC(=O)CCCC/C=C/C(C)C)ccc1O", "natural product"),
    row("vanillin", &["4-hydroxy-3-methoxybenzaldehyde"], "121-33-5", "COc1cc(C=O)ccc1O", "natural product"),
    row("eugenol", &["4-allyl-2-methoxyphenol"], "97-53-0", "C=CCc1ccc(O)c(OC)c1", "natural product"),
    row("thymol", &["2-isopropyl-5-methylphenol"], "89-83-8", "Cc1ccc(C(C)C)c(O)c1", "natural product"),
    row("carvacrol", &["5-isopropyl-2-methylphenol"], "499-75-2", "Cc1ccc(C(C)C)cc1O", "natural product"),
    row("menthol", &["(-)-menthol", "L-menthol"], "2216-51-5", "CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O", "natural product"),
    row("camphor", &["(+)-camphor", "D-camphor"], "464-49-3", "CC1(C)[C@@H]2CC[C@@]1(C)C(=O)C2", "natural product"),
    row("limonene", &["(+)-limonene", "(R)-limonene", "D-limonene"], "5989-27-5", "C=C(C)[C@H]1CC=C(C)CC1", "natural product"),
    row("alpha-pinene", &["α-pinene", "(+)-alpha-pinene"], "7785-70-8", "CC1=CC[C@@H]2C[C@H]1C2(C)C", "natural product"),
    row("geraniol", &[], "106-24-1", "CC(C)=CCC/C(C)=C/CO", "natural product"),
    row("linalool", &[], "78-70-6", "C=CC(C)(O)CCC=C(C)C", "natural product"),
    row("citral", &["geranial"], "141-27-5", "CC(C)=CCC/C(C)=C/C=O", "natural product"),
    row("farnesol", &["(E,E)-farnesol"], "106-28-5", "CC(C)=CCC/C(C)=C/CC/C(C)=C/CO", "natural product"),
    row("squalene", &[], "111-02-4", "CC(C)=CCC/C(C)=C/CC/C(C)=C/CC/C=C(\\C)CC/C=C(\\C)CCC=C(C)C", "natural product"),
    row("beta-carotene", &["β-carotene"], "7235-40-7", "CC1=C(/C=C/C(C)=C/C=C/C(C)=C/C=C/C=C(C)/C=C/C=C(C)/C=C/C2=C(C)CCCC2(C)C)C(C)(C)CCC1", "natural product"),
    row("retinol", &["vitamin A", "all-trans-retinol"], "68-26-8", "CC1=C(/C=C/C(C)=C/C=C/C(C)=C/CO)C(C)(C)CCC1", "natural product"),
    row("retinal", &["all-trans-retinal", "retinaldehyde"], "116-31-4", "CC1=C(/C=C/C(C)=C/C=C/C(C)=C/C=O)C(C)(C)CCC1", "natural product"),
    row("tretinoin", &["all-trans-retinoic acid", "ATRA", "retinoic acid"], "302-79-4", "CC1=C(/C=C/C(C)=C/C=C/C(C)=C/C(=O)O)C(C)(C)CCC1", "natural product"),
    row("ascorbic acid", &["vitamin C", "L-ascorbic acid"], "50-81-7", "O=C1O[C@H]([C@@H](O)CO)C(O)=C1O", "natural product"),
    row("thiamine", &["vitamin B1"], "70-16-6", "Cc1ncc(C[n+]2csc(CCO)c2C)c(N)n1", "natural product"),
    row("riboflavin", &["vitamin B2"], "83-88-5", "Cc1cc2nc3c(=O)[nH]c(=O)nc-3n(C[C@H](O)[C@H](O)[C@H](O)CO)c2cc1C", "natural product"),
    row("niacin", &["nicotinic acid", "vitamin B3", "pyridine-3-carboxylic acid"], "59-67-6", "O=C(O)c1cccnc1", "natural product"),
    row("nicotinamide", &["niacinamide", "pyridine-3-carboxamide"], "98-92-0", "NC(=O)c1cccnc1", "natural product"),
    row("pantothenic acid", &["vitamin B5"], "79-83-4", "CC(C)(CO)[C@@H](O)C(=O)NCCC(=O)O", "natural product"),
    row("pyridoxine", &["vitamin B6"], "65-23-6", "Cc1ncc(CO)c(CO)c1O", "natural product"),
    row("biotin", &["vitamin B7", "vitamin H"], "58-85-5", "O=C(O)CCCC[C@@H]1SC[C@@H]2NC(=O)N[C@@H]21", "natural product"),
    row("folic acid", &["vitamin B9"], "59-30-3", "Nc1nc2ncc(CNc3ccc(C(=O)N[C@@H](CCC(=O)O)C(=O)O)cc3)nc2c(=O)[nH]1", "natural product"),
    row("cholecalciferol", &["vitamin D3"], "67-97-0", "C=C1CC[C@H](O)C/C1=C/C=C1\\CCC[C@]2(C)[C@@H]([C@H](C)CCCC(C)C)CC[C@@H]12", "natural product"),
    row("alpha-tocopherol", &["vitamin E", "α-tocopherol"], "59-02-9", "Cc1c(C)c2c(c(C)c1O)CC[C@@](C)(CCC[C@H](C)CCC[C@H](C)CCCC(C)C)O2", "natural product"),
    row("phylloquinone", &["vitamin K1", "phytonadione"], "84-80-0", "CC1=C(C/C=C(\\C)CCC[C@H](C)CCC[C@H](C)CCCC(C)C)C(=O)c2ccccc2C1=O", "natural product"),
    row("menadione", &["vitamin K3"], "58-27-5", "CC1=CC(=O)c2ccccc2C1=O", "natural product"),
    row("salicylic acid", &["2-hydroxybenzoic acid"], "69-72-7", "O=C(O)c1ccccc1O", "natural product"),
    row("salicin", &[], "138-52-3", "OCc1ccccc1O[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O", "natural product"),
    row("gallic acid", &["3,4,5-trihydroxybenzoic acid"], "149-91-7", "O=C(O)c1cc(O)c(O)c(O)c1", "natural product"),
    row("caffeic acid", &[], "331-39-5", "O=C(O)/C=C/c1ccc(O)c(O)c1", "natural product"),
    row("ferulic acid", &[], "1135-24-6", "COc1cc(/C=C/C(=O)O)ccc1O", "natural product"),
    row("cinnamic acid", &["trans-cinnamic acid", "(E)-cinnamic acid"], "140-10-3", "O=C(O)/C=C/c1ccccc1", "natural product"),
    row("cinnamaldehyde", &["trans-cinnamaldehyde", "(E)-cinnamaldehyde"], "14371-10-9", "O=C/C=C/c1ccccc1", "natural product"),
    row("coumarin", &[], "91-64-5", "O=c1ccc2ccccc2o1", "natural product"),
    row("umbelliferone", &["7-hydroxycoumarin"], "93-35-6", "O=c1ccc2ccc(O)cc2o1", "natural product"),
    row("psoralen", &[], "66-97-7", "O=c1ccc2cc3ccoc3cc2o1", "natural product"),
    row("flavone", &[], "525-82-6", "O=c1cc(-c2ccccc2)oc2ccccc12", "natural product"),
    row("forskolin", &["coleonol"], "66575-29-9", "C=C[C@@]1(C)CC(=O)[C@]2(O)[C@@]3(C)[C@@H](O)CCC(C)(C)[C@@H]3[C@H](O)[C@H](OC(C)=O)[C@@]2(C)O1", "natural product"),
    row("brefeldin A", &[], "20350-15-6", "C[C@H]1CCC/C=C/[C@@H]2C[C@H](O)C[C@H]2[C@H](O)/C=C/C(=O)O1", "natural product"),
    row("lactic acid", &["2-hydroxypropanoic acid"], "50-21-5", "CC(O)C(=O)O", "natural product"),
    row("citric acid", &[], "77-92-9", "O=C(O)CC(O)(CC(=O)O)C(=O)O", "natural product"),
    row("malic acid", &[], "6915-15-7", "O=C(O)CC(O)C(=O)O", "natural product"),
    row("tartaric acid", &["L-(+)-tartaric acid", "L-tartaric acid"], "87-69-4", "O=C(O)[C@H](O)[C@@H](O)C(=O)O", "natural product"),
    row("mandelic acid", &[], "90-64-2", "O=C(O)C(O)c1ccccc1", "natural product"),
    row("urea", &["carbamide"], "57-13-6", "NC(N)=O", "natural product"),
    row("uric acid", &[], "69-93-2", "O=c1[nH]c(=O)c2[nH]c(=O)[nH]c2[nH]1", "natural product"),
    row("xanthine", &[], "69-89-6", "O=c1[nH]c(=O)c2[nH]cnc2[nH]1", "natural product"),
    row("hypoxanthine", &[], "68-94-0", "O=c1[nH]cnc2nc[nH]c12", "natural product"),
    row("creatine", &[], "57-00-1", "CN(CC(=O)O)C(=N)N", "natural product"),
    row("taurine", &["2-aminoethanesulfonic acid"], "107-35-7", "NCCS(=O)(=O)O", "natural product"),
    row("glutathione", &["GSH"], "70-18-8", "N[C@@H](CCC(=O)N[C@@H](CS)C(=O)NCC(=O)O)C(=O)O", "natural product"),
    row("aflatoxin B1", &[], "1162-65-8", "COc1cc2c(c3oc(=O)c4c(c13)CCC4=O)[C@@H]1C=CO[C@@H]1O2", "natural product"),
    row("oleic acid", &["(9Z)-octadec-9-enoic acid"], "112-80-1", "CCCCCCCC/C=C\\CCCCCCCC(=O)O", "natural product"),
    row("linoleic acid", &[], "60-33-3", "CCCCC/C=C\\C/C=C\\CCCCCCCC(=O)O", "natural product"),
    row("arachidonic acid", &[], "506-32-1", "CCCCC/C=C\\C/C=C\\C/C=C\\C/C=C\\CCCC(=O)O", "natural product"),
    row("palmitic acid", &["hexadecanoic acid"], "57-10-3", "CCCCCCCCCCCCCCCC(=O)O", "natural product"),
    row("stearic acid", &["octadecanoic acid"], "57-11-4", "CCCCCCCCCCCCCCCCCC(=O)O", "natural product"),
    row("lauric acid", &["dodecanoic acid"], "143-07-7", "CCCCCCCCCCCC(=O)O", "natural product"),
    row("L-alanine", &["alanine", "Ala"], "56-41-7", "C[C@H](N)C(=O)O", "amino acid"),
    row("L-arginine", &["arginine", "Arg"], "74-79-3", "NC(N)=NCCC[C@H](N)C(=O)O", "amino acid"),
    row("L-asparagine", &["asparagine", "Asn"], "70-47-3", "NC(=O)C[C@H](N)C(=O)O", "amino acid"),
    row("L-aspartic acid", &["aspartic acid", "aspartate", "Asp"], "56-84-8", "N[C@@H](CC(=O)O)C(=O)O", "amino acid"),
    row("L-cysteine", &["cysteine", "Cys"], "52-90-4", "N[C@@H](CS)C(=O)O", "amino acid"),
    row("L-glutamine", &["glutamine", "Gln"], "56-85-9", "NC(=O)CC[C@H](N)C(=O)O", "amino acid"),
    row("L-glutamic acid", &["glutamic acid", "glutamate", "Glu"], "56-86-0", "N[C@@H](CCC(=O)O)C(=O)O", "amino acid"),
    row("glycine", &["Gly", "aminoacetic acid"], "56-40-6", "NCC(=O)O", "amino acid"),
    row("L-histidine", &["histidine", "His"], "71-00-1", "N[C@@H](Cc1cnc[nH]1)C(=O)O", "amino acid"),
    row("L-isoleucine", &["isoleucine", "Ile"], "73-32-5", "CC[C@H](C)[C@H](N)C(=O)O", "amino acid"),
    row("L-leucine", &["leucine", "Leu"], "61-90-5", "CC(C)C[C@H](N)C(=O)O", "amino acid"),
    row("L-lysine", &["lysine", "Lys"], "56-87-1", "NCCCC[C@H](N)C(=O)O", "amino acid"),
    row("L-methionine", &["methionine", "Met"], "63-68-3", "CSCC[C@H](N)C(=O)O", "amino acid"),
    row("L-phenylalanine", &["phenylalanine", "Phe"], "63-91-2", "N[C@@H](Cc1ccccc1)C(=O)O", "amino acid"),
    row("L-proline", &["proline", "Pro"], "147-85-3", "O=C(O)[C@@H]1CCCN1", "amino acid"),
    row("L-serine", &["serine", "Ser"], "56-45-1", "N[C@@H](CO)C(=O)O", "amino acid"),
    row("L-threonine", &["threonine", "Thr"], "72-19-5", "C[C@@H](O)[C@H](N)C(=O)O", "amino acid"),
    row("L-tryptophan", &["tryptophan", "Trp"], "73-22-3", "N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O", "amino acid"),
    row("L-tyrosine", &["tyrosine", "Tyr"], "60-18-4", "N[C@@H](Cc1ccc(O)cc1)C(=O)O", "amino acid"),
    row("L-valine", &["valine", "Val"], "72-18-4", "CC(C)[C@H](N)C(=O)O", "amino acid"),
    row("L-ornithine", &["ornithine", "Orn"], "70-26-8", "NCCC[C@H](N)C(=O)O", "amino acid"),
    row("L-citrulline", &["citrulline", "Cit"], "372-75-8", "NC(=O)NCCC[C@H](N)C(=O)O", "amino acid"),
    row("L-homocysteine", &["homocysteine", "Hcy"], "6027-13-0", "N[C@@H](CCS)C(=O)O", "amino acid"),
    row("L-homoserine", &["homoserine"], "672-15-1", "N[C@@H](CCO)C(=O)O", "amino acid"),
    row("trans-4-hydroxy-L-proline", &["hydroxyproline", "Hyp"], "51-35-4", "O=C(O)[C@@H]1C[C@@H](O)CN1", "amino acid"),
    row("beta-alanine", &["β-alanine", "3-aminopropanoic acid"], "107-95-9", "NCCC(=O)O", "amino acid"),
    row("sarcosine", &["N-methylglycine"], "107-97-1", "CNCC(=O)O", "amino acid"),
    row("D-alanine", &[], "338-69-2", "C[C@@H](N)C(=O)O", "amino acid"),
    row("D-phenylalanine", &[], "673-06-3", "N[C@H](Cc1ccccc1)C(=O)O", "amino acid"),
    row("D-serine", &[], "312-84-5", "N[C@H](CO)C(=O)O", "amino acid"),
    row("2-aminoisobutyric acid", &["Aib"], "62-57-7", "CC(C)(N)C(=O)O", "amino acid"),
    row("Boc-L-alanine", &["Boc-Ala-OH"], "15761-38-3", "C[C@H](NC(=O)OC(C)(C)C)C(=O)O", "amino acid"),
    row("Boc-glycine", &["Boc-Gly-OH"], "4530-20-5", "CC(C)(C)OC(=O)NCC(=O)O", "amino acid"),
    row("Fmoc-L-alanine", &["Fmoc-Ala-OH"], "35661-39-3", "C[C@H](NC(=O)OCC1c2ccccc2-c2ccccc21)C(=O)O", "amino acid"),
    row("Fmoc-glycine", &["Fmoc-Gly-OH"], "29022-11-5", "O=C(O)CNC(=O)OCC1c2ccccc2-c2ccccc21", "amino acid"),
    row("adenine", &["6-aminopurine"], "73-24-5", "Nc1ncnc2nc[nH]c12", "nucleobase / nucleoside"),
    row("guanine", &["2-amino-6-oxopurine"], "73-40-5", "Nc1nc2nc[nH]c2c(=O)[nH]1", "nucleobase / nucleoside"),
    row("cytosine", &[], "71-30-7", "Nc1ccnc(=O)[nH]1", "nucleobase / nucleoside"),
    row("thymine", &["5-methyluracil"], "65-71-4", "Cc1c[nH]c(=O)[nH]c1=O", "nucleobase / nucleoside"),
    row("uracil", &[], "66-22-8", "O=c1cc[nH]c(=O)[nH]1", "nucleobase / nucleoside"),
    row("5-methylcytosine", &[], "554-01-8", "Cc1cnc(=O)[nH]c1N", "nucleobase / nucleoside"),
    row("adenosine", &[], "58-61-7", "Nc1ncnc2c1ncn2[C@@H]1O[C@H](CO)[C@@H](O)[C@H]1O", "nucleobase / nucleoside"),
    row("guanosine", &[], "118-00-3", "Nc1nc2c(ncn2[C@@H]2O[C@H](CO)[C@@H](O)[C@H]2O)c(=O)[nH]1", "nucleobase / nucleoside"),
    row("cytidine", &[], "65-46-3", "Nc1ccn([C@@H]2O[C@H](CO)[C@@H](O)[C@H]2O)c(=O)n1", "nucleobase / nucleoside"),
    row("uridine", &[], "58-96-8", "O=c1ccn([C@@H]2O[C@H](CO)[C@@H](O)[C@H]2O)c(=O)[nH]1", "nucleobase / nucleoside"),
    row("thymidine", &["deoxythymidine"], "50-89-5", "Cc1cn([C@H]2C[C@H](O)[C@@H](CO)O2)c(=O)[nH]c1=O", "nucleobase / nucleoside"),
    row("2'-deoxyadenosine", &["deoxyadenosine"], "958-09-8", "Nc1ncnc2c1ncn2[C@H]1C[C@H](O)[C@@H](CO)O1", "nucleobase / nucleoside"),
    row("2'-deoxyguanosine", &["deoxyguanosine"], "961-07-9", "Nc1nc2c(ncn2[C@H]2C[C@H](O)[C@@H](CO)O2)c(=O)[nH]1", "nucleobase / nucleoside"),
    row("2'-deoxycytidine", &["deoxycytidine"], "951-77-9", "Nc1ccn([C@H]2C[C@H](O)[C@@H](CO)O2)c(=O)n1", "nucleobase / nucleoside"),
    row("2'-deoxyuridine", &["deoxyuridine"], "951-78-0", "O=c1ccn([C@H]2C[C@H](O)[C@@H](CO)O2)c(=O)[nH]1", "nucleobase / nucleoside"),
    row("inosine", &[], "58-63-9", "O=c1[nH]cnc2c1ncn2[C@@H]1O[C@H](CO)[C@@H](O)[C@H]1O", "nucleobase / nucleoside"),
    row("5-bromo-2'-deoxyuridine", &["BrdU"], "59-14-3", "O=c1[nH]c(=O)n([C@H]2C[C@H](O)[C@@H](CO)O2)cc1Br", "nucleobase / nucleoside"),
    row("adenosine triphosphate", &["ATP", "adenosine 5'-triphosphate"], "56-65-5", "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)OP(=O)(O)OP(=O)(O)O)[C@@H](O)[C@H]1O", "nucleobase / nucleoside"),
    row("adenosine diphosphate", &["ADP", "adenosine 5'-diphosphate"], "58-64-0", "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)OP(=O)(O)O)[C@@H](O)[C@H]1O", "nucleobase / nucleoside"),
    row("adenosine monophosphate", &["AMP", "adenosine 5'-monophosphate"], "61-19-8", "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)O)[C@@H](O)[C@H]1O", "nucleobase / nucleoside"),
    row("guanosine triphosphate", &["GTP", "guanosine 5'-triphosphate"], "86-01-1", "Nc1nc2c(ncn2[C@@H]2O[C@H](COP(=O)(O)OP(=O)(O)OP(=O)(O)O)[C@@H](O)[C@H]2O)c(=O)[nH]1", "nucleobase / nucleoside"),
    row("cyclic AMP", &["cAMP", "adenosine 3',5'-cyclic monophosphate"], "60-92-4", "Nc1ncnc2c1ncn2[C@@H]1O[C@@H]2COP(=O)(O)O[C@H]2[C@H]1O", "nucleobase / nucleoside"),
    row("S-adenosyl-L-homocysteine", &["SAH"], "979-92-0", "Nc1ncnc2c1ncn2[C@@H]1O[C@H](CSCC[C@H](N)C(=O)O)[C@@H](O)[C@H]1O", "nucleobase / nucleoside"),
    row("D-glucose", &["glucose", "dextrose", "D-glucopyranose"], "50-99-7", "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O", "sugar"),
    row("D-galactose", &["galactose"], "59-23-4", "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@H]1O", "sugar"),
    row("D-mannose", &["mannose"], "3458-28-4", "OC[C@H]1OC(O)[C@@H](O)[C@@H](O)[C@@H]1O", "sugar"),
    row("D-fructose", &["fructose"], "57-48-7", "OCC1(O)OC[C@@H](O)[C@@H](O)[C@@H]1O", "sugar"),
    row("D-ribose", &["ribose"], "50-69-1", "OC1OC[C@@H](O)[C@@H](O)[C@H]1O", "sugar"),
    row("2-deoxy-D-ribose", &["deoxyribose"], "533-67-5", "OC[C@H]1OC(O)C[C@@H]1O", "sugar"),
    row("D-xylose", &["xylose"], "58-86-6", "OC1OC[C@@H](O)[C@H](O)[C@H]1O", "sugar"),
    row("L-arabinose", &["arabinose"], "5328-37-0", "OC1OC[C@H](O)[C@H](O)[C@H]1O", "sugar"),
    row("L-rhamnose", &["rhamnose"], "3615-41-6", "C[C@@H]1OC(O)[C@H](O)[C@H](O)[C@H]1O", "sugar"),
    row("L-fucose", &["fucose"], "2438-80-4", "C[C@@H]1OC(O)[C@@H](O)[C@H](O)[C@@H]1O", "sugar"),
    row("sucrose", &["table sugar", "saccharose"], "57-50-1", "OC[C@H]1O[C@@](CO)(O[C@H]2O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O)[C@@H](O)[C@@H]1O", "sugar"),
    row("lactose", &[], "63-42-3", "OC[C@H]1O[C@@H](O[C@H]2[C@H](O)[C@@H](O)C(O)O[C@@H]2CO)[C@H](O)[C@@H](O)[C@H]1O", "sugar"),
    row("maltose", &[], "69-79-4", "OC[C@H]1O[C@H](O[C@H]2[C@H](O)[C@@H](O)C(O)O[C@@H]2CO)[C@H](O)[C@@H](O)[C@@H]1O", "sugar"),
    row("trehalose", &[], "99-20-7", "OC[C@H]1O[C@H](O[C@H]2O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O)[C@H](O)[C@@H](O)[C@@H]1O", "sugar"),
    row("D-glucosamine", &["glucosamine"], "3416-24-8", "N[C@H]1C(O)O[C@H](CO)[C@@H](O)[C@@H]1O", "sugar"),
    row("N-acetyl-D-glucosamine", &["GlcNAc", "N-acetylglucosamine"], "7512-17-6", "CC(=O)N[C@H]1C(O)O[C@H](CO)[C@@H](O)[C@@H]1O", "sugar"),
    row("D-glucuronic acid", &["glucuronic acid"], "6556-12-3", "O=C(O)[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O", "sugar"),
    row("D-sorbitol", &["sorbitol", "D-glucitol"], "50-70-4", "OC[C@@H](O)[C@@H](O)[C@H](O)[C@@H](O)CO", "sugar"),
    row("D-mannitol", &["mannitol"], "69-65-8", "OC[C@@H](O)[C@@H](O)[C@H](O)[C@H](O)CO", "sugar"),
    row("xylitol", &[], "87-99-0", "OC[C@@H](O)C(O)[C@@H](O)CO", "sugar"),
    row("glycerol", &["glycerin", "propane-1,2,3-triol"], "56-81-5", "OCC(O)CO", "sugar"),
    row("water", &["H2O"], "7732-18-5", "O", "solvent"),
    row("methanol", &["MeOH", "methyl alcohol"], "67-56-1", "CO", "solvent"),
    row("ethanol", &["EtOH", "ethyl alcohol"], "64-17-5", "CCO", "solvent"),
    row("propan-2-ol", &["isopropanol", "iPrOH", "i-PrOH", "IPA", "isopropyl alcohol", "2-propanol"], "67-63-0", "CC(C)O", "solvent"),
    row("propan-1-ol", &["n-propanol", "1-propanol", "nPrOH"], "71-23-8", "CCCO", "solvent"),
    row("butan-1-ol", &["n-butanol", "1-butanol", "n-BuOH", "nBuOH"], "71-36-3", "CCCCO", "solvent"),
    row("butan-2-ol", &["sec-butanol", "2-butanol"], "78-92-2", "CCC(C)O", "solvent"),
    row("tert-butanol", &["t-BuOH", "tBuOH", "tert-butyl alcohol", "2-methylpropan-2-ol"], "75-65-0", "CC(C)(C)O", "solvent"),
    row("acetone", &["propan-2-one", "2-propanone", "dimethyl ketone", "Me2CO"], "67-64-1", "CC(C)=O", "solvent"),
    row("butanone", &["MEK", "methyl ethyl ketone", "butan-2-one", "2-butanone"], "78-93-3", "CCC(C)=O", "solvent"),
    row("acetonitrile", &["MeCN", "ACN", "CH3CN", "ethanenitrile", "methyl cyanide"], "75-05-8", "CC#N", "solvent"),
    row("dichloromethane", &["DCM", "methylene chloride", "CH2Cl2"], "75-09-2", "ClCCl", "solvent"),
    row("chloroform", &["CHCl3", "trichloromethane"], "67-66-3", "ClC(Cl)Cl", "solvent"),
    row("chloroform-d", &["CDCl3", "deuterochloroform", "deuterated chloroform"], "865-49-6", "[2H]C(Cl)(Cl)Cl", "solvent"),
    row("carbon tetrachloride", &["CCl4", "tetrachloromethane"], "56-23-5", "ClC(Cl)(Cl)Cl", "solvent"),
    row("1,2-dichloroethane", &["DCE", "ethylene dichloride"], "107-06-2", "ClCCCl", "solvent"),
    row("tetrahydrofuran", &["THF", "oxolane"], "109-99-9", "C1CCOC1", "solvent"),
    row("2-methyltetrahydrofuran", &["2-MeTHF"], "96-47-9", "CC1CCCO1", "solvent"),
    row("1,4-dioxane", &["dioxane"], "123-91-1", "C1COCCO1", "solvent"),
    row("1,3-dioxolane", &["dioxolane"], "646-06-0", "C1COCO1", "solvent"),
    row("diethyl ether", &["Et2O", "ether", "ethoxyethane"], "60-29-7", "CCOCC", "solvent"),
    row("methyl tert-butyl ether", &["MTBE", "tert-butyl methyl ether", "2-methoxy-2-methylpropane"], "1634-04-4", "COC(C)(C)C", "solvent"),
    row("cyclopentyl methyl ether", &["CPME"], "5614-37-9", "COC1CCCC1", "solvent"),
    row("1,2-dimethoxyethane", &["DME", "glyme", "monoglyme"], "110-71-4", "COCCOC", "solvent"),
    row("diglyme", &["diethylene glycol dimethyl ether"], "111-96-6", "COCCOCCOC", "solvent"),
    row("N,N-dimethylformamide", &["DMF", "dimethylformamide"], "68-12-2", "CN(C)C=O", "solvent"),
    row("N,N-dimethylacetamide", &["DMA", "DMAc", "dimethylacetamide"], "127-19-5", "CC(=O)N(C)C", "solvent"),
    row("N-methylpyrrolidone", &["NMP", "N-methyl-2-pyrrolidone", "1-methylpyrrolidin-2-one"], "872-50-4", "CN1CCCC1=O", "solvent"),
    row("dimethyl sulfoxide", &["DMSO", "methyl sulfoxide"], "67-68-5", "CS(C)=O", "solvent"),
    row("dimethyl sulfoxide-d6", &["DMSO-d6", "hexadeuterodimethyl sulfoxide"], "2206-27-1", "[2H]C([2H])([2H])S(=O)C([2H])([2H])[2H]", "solvent"),
    row("benzene-d6", &["C6D6", "hexadeuterobenzene"], "1076-43-3", "[2H]c1c([2H])c([2H])c([2H])c([2H])c1[2H]", "solvent"),
    row("methanol-d4", &["CD3OD", "tetradeuteromethanol"], "811-98-3", "[2H]OC([2H])([2H])[2H]", "solvent"),
    row("deuterium oxide", &["D2O", "heavy water"], "7789-20-0", "[2H]O[2H]", "solvent"),
    row("acetone-d6", &["hexadeuteroacetone", "(CD3)2CO"], "666-52-4", "[2H]C([2H])([2H])C(=O)C([2H])([2H])[2H]", "solvent"),
    row("acetonitrile-d3", &["CD3CN", "trideuteroacetonitrile"], "2206-26-0", "[2H]C([2H])([2H])C#N", "solvent"),
    row("hexamethylphosphoramide", &["HMPA"], "680-31-9", "CN(C)P(=O)(N(C)C)N(C)C", "solvent"),
    row("DMPU", &["N,N'-dimethylpropyleneurea", "1,3-dimethyltetrahydropyrimidin-2(1H)-one"], "7226-23-5", "CN1CCCN(C)C1=O", "solvent"),
    row("sulfolane", &["tetramethylene sulfone"], "126-33-0", "O=S1(=O)CCCC1", "solvent"),
    row("nitromethane", &["MeNO2"], "75-52-5", "C[N+](=O)[O-]", "solvent"),
    row("ethyl acetate", &["EtOAc", "AcOEt", "ethyl ethanoate"], "141-78-6", "CCOC(C)=O", "solvent"),
    row("isopropyl acetate", &["iPrOAc"], "108-21-4", "CC(=O)OC(C)C", "solvent"),
    row("propylene carbonate", &[], "108-32-7", "CC1COC(=O)O1", "solvent"),
    row("hexane", &["hexanes", "n-hexane"], "110-54-3", "CCCCCC", "solvent"),
    row("pentane", &["n-pentane"], "109-66-0", "CCCCC", "solvent"),
    row("heptane", &["n-heptane"], "142-82-5", "CCCCCCC", "solvent"),
    row("octane", &["n-octane"], "111-65-9", "CCCCCCCC", "solvent"),
    row("isooctane", &["2,2,4-trimethylpentane"], "540-84-1", "CC(C)CC(C)(C)C", "solvent"),
    row("cyclohexane", &[], "110-82-7", "C1CCCCC1", "solvent"),
    row("cyclopentane", &[], "287-92-3", "C1CCCC1", "solvent"),
    row("acetic acid", &["AcOH", "HOAc", "ethanoic acid", "glacial acetic acid"], "64-19-7", "CC(=O)O", "solvent"),
    row("formic acid", &["methanoic acid", "HCOOH"], "64-18-6", "O=CO", "solvent"),
    row("trifluoroacetic acid", &["TFA", "2,2,2-trifluoroacetic acid"], "76-05-1", "O=C(O)C(F)(F)F", "solvent"),
    row("hexafluoroisopropanol", &["HFIP", "1,1,1,3,3,3-hexafluoropropan-2-ol"], "920-66-1", "OC(C(F)(F)F)C(F)(F)F", "solvent"),
    row("2,2,2-trifluoroethanol", &["TFE", "trifluoroethanol"], "75-89-8", "OCC(F)(F)F", "solvent"),
    row("ethylene glycol", &["ethane-1,2-diol", "monoethylene glycol"], "107-21-1", "OCCO", "solvent"),
    row("propylene glycol", &["propane-1,2-diol", "1,2-propanediol"], "57-55-6", "CC(O)CO", "solvent"),
    row("2-methoxyethanol", &["methyl cellosolve"], "109-86-4", "COCCO", "solvent"),
    row("carbon disulfide", &["CS2"], "75-15-0", "S=C=S", "solvent"),
    row("formamide", &["methanamide"], "75-12-7", "NC=O", "solvent"),
    row("benzene", &["PhH"], "71-43-2", "c1ccccc1", "aromatic building block"),
    row("toluene", &["methylbenzene", "PhMe"], "108-88-3", "Cc1ccccc1", "aromatic building block"),
    row("o-xylene", &["1,2-dimethylbenzene", "ortho-xylene"], "95-47-6", "Cc1ccccc1C", "aromatic building block"),
    row("m-xylene", &["1,3-dimethylbenzene", "meta-xylene"], "108-38-3", "Cc1cccc(C)c1", "aromatic building block"),
    row("p-xylene", &["1,4-dimethylbenzene", "para-xylene"], "106-42-3", "Cc1ccc(C)cc1", "aromatic building block"),
    row("mesitylene", &["1,3,5-trimethylbenzene"], "108-67-8", "Cc1cc(C)cc(C)c1", "aromatic building block"),
    row("ethylbenzene", &[], "100-41-4", "CCc1ccccc1", "aromatic building block"),
    row("cumene", &["isopropylbenzene"], "98-82-8", "CC(C)c1ccccc1", "aromatic building block"),
    row("styrene", &["vinylbenzene", "ethenylbenzene"], "100-42-5", "C=Cc1ccccc1", "aromatic building block"),
    row("phenylacetylene", &["ethynylbenzene"], "536-74-3", "C#Cc1ccccc1", "aromatic building block"),
    row("trans-stilbene", &["(E)-1,2-diphenylethene"], "103-30-0", "C(=C\\c1ccccc1)/c1ccccc1", "aromatic building block"),
    row("cis-stilbene", &["(Z)-1,2-diphenylethene"], "645-49-8", "C(=C/c1ccccc1)/c1ccccc1", "aromatic building block"),
    row("diphenylacetylene", &["tolane", "1,2-diphenylethyne"], "501-65-5", "C(#Cc1ccccc1)c1ccccc1", "aromatic building block"),
    row("biphenyl", &["1,1'-biphenyl", "diphenyl"], "92-52-4", "c1ccc(-c2ccccc2)cc1", "aromatic building block"),
    row("diphenylmethane", &[], "101-81-5", "c1ccc(Cc2ccccc2)cc1", "aromatic building block"),
    row("triphenylmethane", &[], "519-73-3", "c1ccc(C(c2ccccc2)c2ccccc2)cc1", "aromatic building block"),
    row("phenol", &["hydroxybenzene", "PhOH", "carbolic acid"], "108-95-2", "Oc1ccccc1", "aromatic building block"),
    row("aniline", &["aminobenzene", "PhNH2"], "62-53-3", "Nc1ccccc1", "aromatic building block"),
    row("anisole", &["methoxybenzene", "PhOMe"], "100-66-3", "COc1ccccc1", "aromatic building block"),
    row("benzoic acid", &["PhCO2H", "benzenecarboxylic acid"], "65-85-0", "O=C(O)c1ccccc1", "aromatic building block"),
    row("benzaldehyde", &["PhCHO"], "100-52-7", "O=Cc1ccccc1", "aromatic building block"),
    row("benzyl alcohol", &["phenylmethanol", "BnOH"], "100-51-6", "OCc1ccccc1", "aromatic building block"),
    row("benzonitrile", &["cyanobenzene", "PhCN"], "100-47-0", "N#Cc1ccccc1", "aromatic building block"),
    row("benzamide", &[], "55-21-0", "NC(=O)c1ccccc1", "aromatic building block"),
    row("acetophenone", &["1-phenylethanone", "methyl phenyl ketone"], "98-86-2", "CC(=O)c1ccccc1", "aromatic building block"),
    row("benzophenone", &["diphenyl ketone", "diphenylmethanone"], "119-61-9", "O=C(c1ccccc1)c1ccccc1", "aromatic building block"),
    row("nitrobenzene", &["PhNO2"], "98-95-3", "O=[N+]([O-])c1ccccc1", "aromatic building block"),
    row("fluorobenzene", &["PhF"], "462-06-6", "Fc1ccccc1", "aromatic building block"),
    row("chlorobenzene", &["PhCl"], "108-90-7", "Clc1ccccc1", "aromatic building block"),
    row("bromobenzene", &["PhBr"], "108-86-1", "Brc1ccccc1", "aromatic building block"),
    row("iodobenzene", &["PhI"], "591-50-4", "Ic1ccccc1", "aromatic building block"),
    row("1,2-dichlorobenzene", &["ODCB", "o-dichlorobenzene"], "95-50-1", "Clc1ccccc1Cl", "aromatic building block"),
    row("1,4-dichlorobenzene", &["p-dichlorobenzene"], "106-46-7", "Clc1ccc(Cl)cc1", "aromatic building block"),
    row("4-bromoanisole", &["p-bromoanisole", "1-bromo-4-methoxybenzene"], "104-92-7", "COc1ccc(Br)cc1", "aromatic building block"),
    row("4-iodoanisole", &["p-iodoanisole", "1-iodo-4-methoxybenzene"], "696-62-8", "COc1ccc(I)cc1", "aromatic building block"),
    row("4-bromotoluene", &["p-bromotoluene"], "106-38-7", "Cc1ccc(Br)cc1", "aromatic building block"),
    row("4-iodotoluene", &["p-iodotoluene"], "624-31-7", "Cc1ccc(I)cc1", "aromatic building block"),
    row("4-bromobenzaldehyde", &["p-bromobenzaldehyde"], "1122-91-4", "O=Cc1ccc(Br)cc1", "aromatic building block"),
    row("4-nitrophenol", &["p-nitrophenol", "PNP"], "100-02-7", "O=[N+]([O-])c1ccc(O)cc1", "aromatic building block"),
    row("4-nitroaniline", &["p-nitroaniline"], "100-01-6", "Nc1ccc([N+](=O)[O-])cc1", "aromatic building block"),
    row("4-aminobenzoic acid", &["PABA", "p-aminobenzoic acid"], "150-13-0", "Nc1ccc(C(=O)O)cc1", "aromatic building block"),
    row("4-methoxybenzaldehyde", &["p-anisaldehyde", "anisaldehyde"], "123-11-5", "COc1ccc(C=O)cc1", "aromatic building block"),
    row("phenylboronic acid", &["PhB(OH)2", "benzeneboronic acid"], "98-80-6", "OB(O)c1ccccc1", "aromatic building block"),
    row("4-methoxyphenylboronic acid", &["p-methoxyphenylboronic acid"], "5720-07-0", "COc1ccc(B(O)O)cc1", "aromatic building block"),
    row("4-methoxybiphenyl", &["4-phenylanisole", "4-methoxy-1,1'-biphenyl"], "613-37-6", "COc1ccc(-c2ccccc2)cc1", "aromatic building block"),
    row("benzotrifluoride", &["(trifluoromethyl)benzene", "trifluorotoluene", "PhCF3"], "98-08-8", "FC(F)(F)c1ccccc1", "aromatic building block"),
    row("o-cresol", &["2-methylphenol"], "95-48-7", "Cc1ccccc1O", "aromatic building block"),
    row("m-cresol", &["3-methylphenol"], "108-39-4", "Cc1cccc(O)c1", "aromatic building block"),
    row("p-cresol", &["4-methylphenol"], "106-44-5", "Cc1ccc(O)cc1", "aromatic building block"),
    row("catechol", &["pyrocatechol", "benzene-1,2-diol"], "120-80-9", "Oc1ccccc1O", "aromatic building block"),
    row("resorcinol", &["benzene-1,3-diol"], "108-46-3", "Oc1cccc(O)c1", "aromatic building block"),
    row("hydroquinone", &["benzene-1,4-diol", "quinol"], "123-31-9", "Oc1ccc(O)cc1", "aromatic building block"),
    row("pyrogallol", &["benzene-1,2,3-triol"], "87-66-1", "Oc1cccc(O)c1O", "aromatic building block"),
    row("phloroglucinol", &["benzene-1,3,5-triol"], "108-73-6", "Oc1cc(O)cc(O)c1", "aromatic building block"),
    row("1,4-benzoquinone", &["p-benzoquinone", "benzoquinone", "BQ"], "106-51-4", "O=C1C=CC(=O)C=C1", "aromatic building block"),
    row("butylated hydroxytoluene", &["BHT", "2,6-di-tert-butyl-4-methylphenol"], "128-37-0", "Cc1cc(C(C)(C)C)c(O)c(C(C)(C)C)c1", "aromatic building block"),
    row("bisphenol A", &["BPA"], "80-05-7", "CC(C)(c1ccc(O)cc1)c1ccc(O)cc1", "aromatic building block"),
    row("phthalic acid", &["benzene-1,2-dicarboxylic acid"], "88-99-3", "O=C(O)c1ccccc1C(=O)O", "aromatic building block"),
    row("terephthalic acid", &["benzene-1,4-dicarboxylic acid"], "100-21-0", "O=C(O)c1ccc(C(=O)O)cc1", "aromatic building block"),
    row("isophthalic acid", &["benzene-1,3-dicarboxylic acid"], "121-91-5", "O=C(O)c1cccc(C(=O)O)c1", "aromatic building block"),
    row("phthalic anhydride", &[], "85-44-9", "O=C1OC(=O)c2ccccc21", "aromatic building block"),
    row("phthalimide", &[], "85-41-6", "O=C1NC(=O)c2ccccc21", "aromatic building block"),
    row("o-phenylenediamine", &["1,2-diaminobenzene", "OPD"], "95-54-5", "Nc1ccccc1N", "aromatic building block"),
    row("p-phenylenediamine", &["1,4-diaminobenzene", "PPD"], "106-50-3", "Nc1ccc(N)cc1", "aromatic building block"),
    row("diphenylamine", &[], "122-39-4", "c1ccc(Nc2ccccc2)cc1", "aromatic building block"),
    row("triphenylamine", &[], "603-34-9", "c1ccc(N(c2ccccc2)c2ccccc2)cc1", "aromatic building block"),
    row("N,N-dimethylaniline", &[], "121-69-7", "CN(C)c1ccccc1", "aromatic building block"),
    row("benzylamine", &["phenylmethanamine", "BnNH2"], "100-46-9", "NCc1ccccc1", "aromatic building block"),
    row("thiophenol", &["benzenethiol", "PhSH"], "108-98-5", "Sc1ccccc1", "aromatic building block"),
    row("diphenyl ether", &["phenoxybenzene", "diphenyl oxide"], "101-84-8", "c1ccc(Oc2ccccc2)cc1", "aromatic building block"),
    row("thioanisole", &["methyl phenyl sulfide"], "100-68-5", "CSc1ccccc1", "aromatic building block"),
    row("benzenesulfonic acid", &[], "98-11-3", "O=S(=O)(O)c1ccccc1", "aromatic building block"),
    row("picric acid", &["2,4,6-trinitrophenol"], "88-89-1", "O=[N+]([O-])c1cc([N+](=O)[O-])c(O)c([N+](=O)[O-])c1", "aromatic building block"),
    row("trinitrotoluene", &["TNT", "2,4,6-trinitrotoluene"], "118-96-7", "Cc1c([N+](=O)[O-])cc([N+](=O)[O-])cc1[N+](=O)[O-]", "aromatic building block"),
    row("methyl benzoate", &[], "93-58-3", "COC(=O)c1ccccc1", "aromatic building block"),
    row("phenylacetic acid", &["2-phenylacetic acid"], "103-82-2", "O=C(O)Cc1ccccc1", "aromatic building block"),
    row("durene", &["1,2,4,5-tetramethylbenzene"], "95-93-2", "Cc1cc(C)c(C)cc1C", "aromatic building block"),
    row("hexafluorobenzene", &["perfluorobenzene"], "392-56-3", "Fc1c(F)c(F)c(F)c(F)c1F", "aromatic building block"),
    row("hexamethylbenzene", &[], "87-85-4", "Cc1c(C)c(C)c(C)c(C)c1C", "aromatic building block"),
    row("naphthalene", &[], "91-20-3", "c1ccc2ccccc2c1", "polycycle"),
    row("anthracene", &[], "120-12-7", "c1ccc2cc3ccccc3cc2c1", "polycycle"),
    row("phenanthrene", &[], "85-01-8", "c1ccc2c(c1)ccc1ccccc12", "polycycle"),
    row("pyrene", &[], "129-00-0", "c1cc2ccc3cccc4ccc(c1)c2c34", "polycycle"),
    row("chrysene", &[], "218-01-9", "c1ccc2c(c1)ccc1c3ccccc3ccc21", "polycycle"),
    row("triphenylene", &[], "217-59-4", "c1ccc2c(c1)c1ccccc1c1ccccc21", "polycycle"),
    row("perylene", &[], "198-55-0", "c1cc2cccc3c4cccc5cccc(c(c1)c23)c54", "polycycle"),
    row("coronene", &[], "191-07-1", "c1cc2ccc3ccc4ccc5ccc6ccc1c1c2c3c4c5c61", "polycycle"),
    row("tetracene", &["naphthacene"], "92-24-0", "c1ccc2cc3cc4ccccc4cc3cc2c1", "polycycle"),
    row("pentacene", &[], "135-48-8", "c1ccc2cc3cc4cc5ccccc5cc4cc3cc2c1", "polycycle"),
    row("fluoranthene", &[], "206-44-0", "c1ccc2c(c1)-c1cccc3cccc-2c13", "polycycle"),
    row("acenaphthylene", &[], "208-96-8", "C1=Cc2cccc3cccc1c23", "polycycle"),
    row("acenaphthene", &[], "83-32-9", "c1cc2c3c(cccc3c1)CC2", "polycycle"),
    row("fluorene", &["9H-fluorene"], "86-73-7", "c1ccc2c(c1)Cc1ccccc1-2", "polycycle"),
    row("9-fluorenone", &["fluoren-9-one", "fluorenone"], "486-25-9", "O=C1c2ccccc2-c2ccccc21", "polycycle"),
    row("anthraquinone", &["9,10-anthraquinone"], "84-65-1", "O=C1c2ccccc2C(=O)c2ccccc21", "polycycle"),
    row("benzo[a]pyrene", &["BaP"], "50-32-8", "c1ccc2c(c1)cc1ccc3cccc4ccc2c1c34", "polycycle"),
    row("indane", &["indan", "2,3-dihydro-1H-indene"], "496-11-7", "c1ccc2c(c1)CCC2", "polycycle"),
    row("indene", &["1H-indene"], "95-13-6", "C1=Cc2ccccc2C1", "polycycle"),
    row("tetralin", &["1,2,3,4-tetrahydronaphthalene"], "119-64-2", "c1ccc2c(c1)CCCC2", "polycycle"),
    row("decalin", &["decahydronaphthalene"], "91-17-8", "C1CCC2CCCCC2C1", "polycycle"),
    row("azulene", &[], "275-51-4", "c1ccc2cccc-2cc1", "polycycle"),
    row("1-naphthol", &["naphthalen-1-ol", "alpha-naphthol"], "90-15-3", "Oc1cccc2ccccc12", "polycycle"),
    row("2-naphthol", &["naphthalen-2-ol", "beta-naphthol"], "135-19-3", "Oc1ccc2ccccc2c1", "polycycle"),
    row("BINOL", &["1,1'-bi-2-naphthol", "1,1'-binaphthalene-2,2'-diol"], "602-09-5", "Oc1ccc2ccccc2c1-c1c(O)ccc2ccccc12", "polycycle"),
    row("adamantane", &["tricyclo[3.3.1.1(3,7)]decane"], "281-23-2", "C1C2CC3CC1CC(C2)C3", "polycycle"),
    row("norbornane", &["bicyclo[2.2.1]heptane"], "279-23-2", "C1CC2CCC1C2", "polycycle"),
    row("norbornene", &["bicyclo[2.2.1]hept-2-ene"], "498-66-8", "C1=C[C@H]2CC[C@@H]1C2", "polycycle"),
    row("cubane", &[], "277-10-1", "C12C3C4C1C1C2C3C41", "polycycle"),
    row("bicyclo[2.2.2]octane", &[], "280-33-1", "C1CC2CCC1CC2", "polycycle"),
    row("bicyclo[1.1.1]pentane", &["BCP"], "311-75-1", "C1C2CC1C2", "polycycle"),
    row("pyridine", &["py"], "110-86-1", "c1ccncc1", "heterocycle"),
    row("pyrimidine", &["1,3-diazine"], "289-95-2", "c1cncnc1", "heterocycle"),
    row("pyrazine", &["1,4-diazine"], "290-37-9", "c1cnccn1", "heterocycle"),
    row("pyridazine", &["1,2-diazine"], "289-80-5", "c1ccnnc1", "heterocycle"),
    row("1,3,5-triazine", &["s-triazine"], "290-87-9", "c1ncncn1", "heterocycle"),
    row("1,2,4,5-tetrazine", &["s-tetrazine"], "290-96-0", "c1nncnn1", "heterocycle"),
    row("pyrrole", &["1H-pyrrole"], "109-97-7", "c1cc[nH]c1", "heterocycle"),
    row("furan", &[], "110-00-9", "c1ccoc1", "heterocycle"),
    row("thiophene", &[], "110-02-1", "c1ccsc1", "heterocycle"),
    row("selenophene", &[], "288-05-1", "c1cc[se]c1", "heterocycle"),
    row("imidazole", &["1H-imidazole"], "288-32-4", "c1c[nH]cn1", "heterocycle"),
    row("pyrazole", &["1H-pyrazole"], "288-13-1", "c1cn[nH]c1", "heterocycle"),
    row("oxazole", &["1,3-oxazole"], "288-42-6", "c1cocn1", "heterocycle"),
    row("isoxazole", &["1,2-oxazole"], "288-14-2", "c1cnoc1", "heterocycle"),
    row("thiazole", &["1,3-thiazole"], "288-47-1", "c1cscn1", "heterocycle"),
    row("isothiazole", &["1,2-thiazole"], "288-16-4", "c1cnsc1", "heterocycle"),
    row("1,2,4-triazole", &["1H-1,2,4-triazole"], "288-88-0", "c1nc[nH]n1", "heterocycle"),
    row("1,2,3-triazole", &["1H-1,2,3-triazole", "2H-1,2,3-triazole"], "288-36-8", "c1cn[nH]n1", "heterocycle"),
    row("tetrazole", &["1H-tetrazole"], "288-94-8", "c1nn[nH]n1", "heterocycle"),
    row("indole", &["1H-indole"], "120-72-9", "c1ccc2[nH]ccc2c1", "heterocycle"),
    row("isoindoline", &["2,3-dihydro-1H-isoindole"], "496-12-8", "c1ccc2c(c1)CNC2", "heterocycle"),
    row("indoline", &["2,3-dihydro-1H-indole"], "496-15-1", "c1ccc2c(c1)CCN2", "heterocycle"),
    row("indazole", &["1H-indazole"], "271-44-3", "c1ccc2[nH]ncc2c1", "heterocycle"),
    row("benzimidazole", &["1H-benzimidazole", "1H-benzo[d]imidazole"], "51-17-2", "c1ccc2[nH]cnc2c1", "heterocycle"),
    row("benzotriazole", &["1H-benzotriazole", "BtH"], "95-14-7", "c1ccc2n[nH]nc2c1", "heterocycle"),
    row("benzofuran", &["1-benzofuran", "coumarone"], "271-89-6", "c1ccc2occc2c1", "heterocycle"),
    row("benzothiophene", &["benzo[b]thiophene", "1-benzothiophene", "thianaphthene"], "95-15-8", "c1ccc2sccc2c1", "heterocycle"),
    row("benzoxazole", &["1,3-benzoxazole"], "273-53-0", "c1ccc2ocnc2c1", "heterocycle"),
    row("benzothiazole", &["1,3-benzothiazole"], "95-16-9", "c1ccc2scnc2c1", "heterocycle"),
    row("quinoline", &[], "91-22-5", "c1ccc2ncccc2c1", "heterocycle"),
    row("isoquinoline", &[], "119-65-3", "c1ccc2cnccc2c1", "heterocycle"),
    row("quinoxaline", &[], "91-19-0", "c1ccc2nccnc2c1", "heterocycle"),
    row("quinazoline", &[], "253-82-7", "c1ccc2ncncc2c1", "heterocycle"),
    row("cinnoline", &[], "253-66-7", "c1ccc2nnccc2c1", "heterocycle"),
    row("phthalazine", &[], "253-52-1", "c1ccc2cnncc2c1", "heterocycle"),
    row("1,8-naphthyridine", &[], "254-60-4", "c1cnc2ncccc2c1", "heterocycle"),
    row("purine", &["7H-purine", "9H-purine"], "120-73-0", "c1ncc2[nH]cnc2n1", "heterocycle"),
    row("pteridine", &[], "91-18-9", "c1cnc2ncncc2n1", "heterocycle"),
    row("carbazole", &["9H-carbazole"], "86-74-8", "c1ccc2c(c1)[nH]c1ccccc12", "heterocycle"),
    row("acridine", &[], "260-94-6", "c1ccc2nc3ccccc3cc2c1", "heterocycle"),
    row("phenazine", &[], "92-82-0", "c1ccc2nc3ccccc3nc2c1", "heterocycle"),
    row("phenothiazine", &["10H-phenothiazine"], "92-84-2", "c1ccc2c(c1)Nc1ccccc1S2", "heterocycle"),
    row("phenoxazine", &["10H-phenoxazine"], "135-67-1", "c1ccc2c(c1)Nc1ccccc1O2", "heterocycle"),
    row("dibenzofuran", &[], "132-64-9", "c1ccc2c(c1)oc1ccccc12", "heterocycle"),
    row("dibenzothiophene", &[], "132-65-0", "c1ccc2c(c1)sc1ccccc12", "heterocycle"),
    row("xanthene", &["9H-xanthene"], "92-83-1", "c1ccc2c(c1)Cc1ccccc1O2", "heterocycle"),
    row("xanthone", &[], "90-47-1", "O=c1c2ccccc2oc2ccccc12", "heterocycle"),
    row("chromone", &["4H-chromen-4-one"], "491-38-3", "O=c1ccoc2ccccc12", "heterocycle"),
    row("chroman", &["3,4-dihydro-2H-chromene"], "493-08-3", "c1ccc2c(c1)CCCO2", "heterocycle"),
    row("1,10-phenanthroline", &["phen", "o-phenanthroline"], "66-71-7", "c1cnc2c(c1)ccc1cccnc12", "heterocycle"),
    row("2,2'-bipyridine", &["bpy", "bipy", "2,2'-bipyridyl"], "366-18-7", "c1ccc(-c2ccccn2)nc1", "heterocycle"),
    row("4,4'-bipyridine", &["4,4'-bipyridyl"], "553-26-4", "c1cc(-c2ccncc2)ccn1", "heterocycle"),
    row("terpyridine", &["2,2':6',2''-terpyridine", "tpy"], "1148-79-4", "c1ccc(-c2cccc(-c3ccccn3)n2)nc1", "heterocycle"),
    row("4,4'-di-tert-butyl-2,2'-bipyridine", &["dtbbpy", "dtbpy"], "72914-19-3", "CC(C)(C)c1ccnc(-c2cc(C(C)(C)C)ccn2)c1", "heterocycle"),
    row("2,6-lutidine", &["2,6-dimethylpyridine"], "108-48-5", "Cc1cccc(C)n1", "heterocycle"),
    row("2,4,6-collidine", &["2,4,6-trimethylpyridine", "sym-collidine"], "108-75-8", "Cc1cc(C)nc(C)c1", "heterocycle"),
    row("2-picoline", &["2-methylpyridine"], "109-06-8", "Cc1ccccn1", "heterocycle"),
    row("4-picoline", &["4-methylpyridine"], "108-89-4", "Cc1ccncc1", "heterocycle"),
    row("pyridine N-oxide", &[], "694-59-7", "[O-][n+]1ccccc1", "heterocycle"),
    row("2-pyridone", &["pyridin-2(1H)-one"], "142-08-5", "O=c1cccc[nH]1", "heterocycle"),
    row("piperidine", &[], "110-89-4", "C1CCNCC1", "heterocycle"),
    row("piperazine", &[], "110-85-0", "C1CNCCN1", "heterocycle"),
    row("morpholine", &[], "110-91-8", "C1COCCN1", "heterocycle"),
    row("thiomorpholine", &[], "123-90-0", "C1CSCCN1", "heterocycle"),
    row("pyrrolidine", &[], "123-75-1", "C1CCNC1", "heterocycle"),
    row("azetidine", &[], "503-29-7", "C1CNC1", "heterocycle"),
    row("aziridine", &["ethyleneimine"], "151-56-4", "C1CN1", "heterocycle"),
    row("oxetane", &["1,3-propylene oxide"], "503-30-0", "C1COC1", "heterocycle"),
    row("ethylene oxide", &["oxirane"], "75-21-8", "C1CO1", "heterocycle"),
    row("propylene oxide", &["methyloxirane"], "75-56-9", "CC1CO1", "heterocycle"),
    row("epichlorohydrin", &["2-(chloromethyl)oxirane"], "106-89-8", "ClCC1CO1", "heterocycle"),
    row("styrene oxide", &["2-phenyloxirane"], "96-09-3", "c1ccc(C2CO2)cc1", "heterocycle"),
    row("tetrahydropyran", &["THP", "oxane"], "142-68-7", "C1CCOCC1", "heterocycle"),
    row("3,4-dihydro-2H-pyran", &["DHP", "dihydropyran"], "110-87-2", "C1=COCCC1", "heterocycle"),
    row("tetrahydrothiophene", &["THT", "thiolane"], "110-01-0", "C1CCSC1", "heterocycle"),
    row("azepane", &["hexamethyleneimine"], "111-49-9", "C1CCCNCC1", "heterocycle"),
    row("quinuclidine", &["1-azabicyclo[2.2.2]octane"], "100-76-5", "C1CN2CCC1CC2", "heterocycle"),
    row("tropane", &[], "529-17-9", "CN1[C@@H]2CCC[C@H]1CC2", "heterocycle"),
    row("porphine", &["21H,23H-porphine", "porphin"], "101-60-0", "C1=Cc2cc3ccc(cc4ccc(cc5nc(cc1n2)C=C5)[nH]4)[nH]3", "heterocycle"),
    row("melamine", &["1,3,5-triazine-2,4,6-triamine"], "108-78-1", "Nc1nc(N)nc(N)n1", "heterocycle"),
    row("hydantoin", &["imidazolidine-2,4-dione"], "461-72-3", "O=C1CNC(=O)N1", "heterocycle"),
    row("barbituric acid", &[], "67-52-7", "O=C1CC(=O)NC(=O)N1", "heterocycle"),
    row("succinimide", &["pyrrolidine-2,5-dione"], "123-56-8", "O=C1CCC(=O)N1", "heterocycle"),
    row("maleimide", &["1H-pyrrole-2,5-dione"], "541-59-3", "O=C1C=CC(=O)N1", "heterocycle"),
    row("N-hydroxysuccinimide", &["NHS", "HOSu"], "6066-82-6", "O=C1CCC(=O)N1O", "heterocycle"),
    row("gamma-butyrolactone", &["GBL", "oxolan-2-one", "γ-butyrolactone"], "96-48-0", "O=C1CCCO1", "heterocycle"),
    row("epsilon-caprolactam", &["caprolactam", "azepan-2-one"], "105-60-2", "O=C1CCCCCN1", "heterocycle"),
    row("2-pyrrolidone", &["pyrrolidin-2-one"], "616-45-5", "O=C1CCCN1", "heterocycle"),
    row("formaldehyde", &["methanal"], "50-00-0", "C=O", "building block"),
    row("acetaldehyde", &["ethanal"], "75-07-0", "CC=O", "building block"),
    row("propionaldehyde", &["propanal"], "123-38-6", "CCC=O", "building block"),
    row("isobutyraldehyde", &["2-methylpropanal"], "78-84-2", "CC(C)C=O", "building block"),
    row("pivaldehyde", &["trimethylacetaldehyde", "2,2-dimethylpropanal"], "630-19-3", "CC(C)(C)C=O", "building block"),
    row("acrolein", &["prop-2-enal", "propenal"], "107-02-8", "C=CC=O", "building block"),
    row("glyoxal", &["oxaldehyde", "ethanedial"], "107-22-2", "O=CC=O", "building block"),
    row("glutaraldehyde", &["pentanedial"], "111-30-8", "O=CCCCC=O", "building block"),
    row("furfural", &["furan-2-carbaldehyde", "2-furaldehyde"], "98-01-1", "O=Cc1ccco1", "building block"),
    row("methane", &["CH4"], "74-82-8", "C", "building block"),
    row("ethane", &[], "74-84-0", "CC", "building block"),
    row("propane", &[], "74-98-6", "CCC", "building block"),
    row("butane", &["n-butane"], "106-97-8", "CCCC", "building block"),
    row("isobutane", &["2-methylpropane"], "75-28-5", "CC(C)C", "building block"),
    row("neopentane", &["2,2-dimethylpropane"], "463-82-1", "CC(C)(C)C", "building block"),
    row("ethylene", &["ethene", "C2H4"], "74-85-1", "C=C", "building block"),
    row("propylene", &["propene"], "115-07-1", "C=CC", "building block"),
    row("isobutylene", &["2-methylpropene", "isobutene"], "115-11-7", "C=C(C)C", "building block"),
    row("isoprene", &["2-methylbuta-1,3-diene"], "78-79-5", "C=CC(=C)C", "building block"),
    row("1,3-butadiene", &["buta-1,3-diene", "butadiene"], "106-99-0", "C=CC=C", "building block"),
    row("acetylene", &["ethyne", "C2H2"], "74-86-2", "C#C", "building block"),
    row("cyclopropane", &[], "75-19-4", "C1CC1", "building block"),
    row("cyclobutane", &[], "287-23-0", "C1CCC1", "building block"),
    row("cyclohexene", &[], "110-83-8", "C1=CCCCC1", "building block"),
    row("cyclopentadiene", &["CpH", "cyclopenta-1,3-diene"], "542-92-7", "C1=CCC=C1", "building block"),
    row("1,5-cyclooctadiene", &["COD", "cycloocta-1,5-diene"], "111-78-4", "C1=C\\CC/C=C\\CC/1", "building block"),
    row("cyclooctatetraene", &["COT", "cycloocta-1,3,5,7-tetraene"], "629-20-9", "C1=C\\C=C/C=C\\C=C/1", "building block"),
    row("cyclohexanone", &[], "108-94-1", "O=C1CCCCC1", "building block"),
    row("cyclopentanone", &[], "120-92-3", "O=C1CCCC1", "building block"),
    row("cyclohex-2-en-1-one", &["2-cyclohexenone", "cyclohexenone"], "930-68-7", "O=C1C=CCCC1", "building block"),
    row("cyclohexane-1,3-dione", &["1,3-cyclohexanedione"], "504-02-9", "O=C1CCCC(=O)C1", "building block"),
    row("methyl vinyl ketone", &["MVK", "but-3-en-2-one"], "78-94-4", "C=CC(C)=O", "building block"),
    row("acetylacetone", &["acac-H", "pentane-2,4-dione", "2,4-pentanedione"], "123-54-6", "CC(=O)CC(C)=O", "building block"),
    row("diacetyl", &["butane-2,3-dione", "biacetyl"], "431-03-8", "CC(=O)C(C)=O", "building block"),
    row("benzil", &["1,2-diphenylethane-1,2-dione"], "134-81-6", "O=C(C(=O)c1ccccc1)c1ccccc1", "building block"),
    row("benzoin", &["2-hydroxy-1,2-diphenylethanone"], "119-53-9", "O=C(c1ccccc1)C(O)c1ccccc1", "building block"),
    row("chalcone", &["trans-chalcone", "benzylideneacetophenone"], "614-47-1", "O=C(/C=C/c1ccccc1)c1ccccc1", "building block"),
    row("dibenzylideneacetone", &["dba", "trans,trans-dibenzylideneacetone"], "35225-79-7", "O=C(/C=C/c1ccccc1)/C=C/c1ccccc1", "building block"),
    row("propionic acid", &["propanoic acid"], "79-09-4", "CCC(=O)O", "building block"),
    row("butyric acid", &["butanoic acid"], "107-92-6", "CCCC(=O)O", "building block"),
    row("pivalic acid", &["PivOH", "trimethylacetic acid", "2,2-dimethylpropanoic acid"], "75-98-9", "CC(C)(C)C(=O)O", "building block"),
    row("acrylic acid", &["prop-2-enoic acid", "propenoic acid"], "79-10-7", "C=CC(=O)O", "building block"),
    row("methacrylic acid", &["2-methylprop-2-enoic acid"], "79-41-4", "C=C(C)C(=O)O", "building block"),
    row("propiolic acid", &["prop-2-ynoic acid"], "471-25-0", "C#CC(=O)O", "building block"),
    row("oxalic acid", &["ethanedioic acid"], "144-62-7", "O=C(O)C(=O)O", "building block"),
    row("malonic acid", &["propanedioic acid"], "141-82-2", "O=C(O)CC(=O)O", "building block"),
    row("succinic acid", &["butanedioic acid"], "110-15-6", "O=C(O)CCC(=O)O", "building block"),
    row("glutaric acid", &["pentanedioic acid"], "110-94-1", "O=C(O)CCCC(=O)O", "building block"),
    row("adipic acid", &["hexanedioic acid"], "124-04-9", "O=C(O)CCCCC(=O)O", "building block"),
    row("maleic acid", &["(Z)-butenedioic acid", "(2Z)-but-2-enedioic acid"], "110-16-7", "O=C(O)/C=C\\C(=O)O", "building block"),
    row("fumaric acid", &["(E)-butenedioic acid", "(2E)-but-2-enedioic acid"], "110-17-8", "O=C(O)/C=C/C(=O)O", "building block"),
    row("pyruvic acid", &["2-oxopropanoic acid"], "127-17-3", "CC(=O)C(=O)O", "building block"),
    row("glycolic acid", &["hydroxyacetic acid", "2-hydroxyacetic acid"], "79-14-1", "O=C(O)CO", "building block"),
    row("glyoxylic acid", &["oxoacetic acid"], "298-12-4", "O=CC(=O)O", "building block"),
    row("levulinic acid", &["4-oxopentanoic acid"], "123-76-2", "CC(=O)CCC(=O)O", "building block"),
    row("Meldrum's acid", &["2,2-dimethyl-1,3-dioxane-4,6-dione"], "2033-24-1", "CC1(C)OC(=O)CC(=O)O1", "building block"),
    row("chloroacetic acid", &["2-chloroacetic acid"], "79-11-8", "O=C(O)CCl", "building block"),
    row("maleic anhydride", &["furan-2,5-dione"], "108-31-6", "O=C1C=CC(=O)O1", "building block"),
    row("succinic anhydride", &["oxolane-2,5-dione"], "108-30-5", "O=C1CCC(=O)O1", "building block"),
    row("ethyl acetoacetate", &["ethyl 3-oxobutanoate", "EAA"], "141-97-9", "CCOC(=O)CC(C)=O", "building block"),
    row("diethyl malonate", &["diethyl propanedioate"], "105-53-3", "CCOC(=O)CC(=O)OCC", "building block"),
    row("methyl acrylate", &["methyl prop-2-enoate"], "96-33-3", "C=CC(=O)OC", "building block"),
    row("methyl methacrylate", &["MMA", "methyl 2-methylprop-2-enoate"], "80-62-6", "C=C(C)C(=O)OC", "building block"),
    row("dimethyl acetylenedicarboxylate", &["DMAD", "dimethyl but-2-ynedioate"], "762-42-5", "COC(=O)C#CC(=O)OC", "building block"),
    row("ethyl diazoacetate", &["EDA"], "623-73-4", "CCOC(=O)C=[N+]=[N-]", "building block"),
    row("ethyl chloroformate", &[], "541-41-3", "CCOC(=O)Cl", "building block"),
    row("acrylonitrile", &["prop-2-enenitrile"], "107-13-1", "C=CC#N", "building block"),
    row("malononitrile", &["propanedinitrile"], "109-77-3", "N#CCC#N", "building block"),
    row("allyl alcohol", &["prop-2-en-1-ol"], "107-18-6", "C=CCO", "building block"),
    row("propargyl alcohol", &["prop-2-yn-1-ol"], "107-19-7", "C#CCO", "building block"),
    row("allyl bromide", &["3-bromoprop-1-ene"], "106-95-6", "C=CCBr", "building block"),
    row("propargyl bromide", &["3-bromoprop-1-yne"], "106-96-7", "C#CCBr", "building block"),
    row("benzyl bromide", &["BnBr", "(bromomethyl)benzene"], "100-39-0", "BrCc1ccccc1", "building block"),
    row("benzyl chloride", &["BnCl", "(chloromethyl)benzene"], "100-44-7", "ClCc1ccccc1", "building block"),
    row("iodomethane", &["methyl iodide", "MeI"], "74-88-4", "CI", "building block"),
    row("iodoethane", &["ethyl iodide", "EtI"], "75-03-6", "CCI", "building block"),
    row("bromoethane", &["ethyl bromide", "EtBr"], "74-96-4", "CCBr", "building block"),
    row("diiodomethane", &["methylene iodide", "CH2I2"], "75-11-6", "ICI", "building block"),
    row("iodoform", &["triiodomethane", "CHI3"], "75-47-8", "IC(I)I", "building block"),
    row("bromoform", &["tribromomethane", "CHBr3"], "75-25-2", "BrC(Br)Br", "building block"),
    row("methylamine", &["methanamine", "MeNH2"], "74-89-5", "CN", "building block"),
    row("dimethylamine", &["Me2NH", "N-methylmethanamine"], "124-40-3", "CNC", "building block"),
    row("diethylamine", &["Et2NH", "N-ethylethanamine"], "109-89-7", "CCNCC", "building block"),
    row("diisopropylamine", &["iPr2NH"], "108-18-9", "CC(C)NC(C)C", "building block"),
    row("tert-butylamine", &["tBuNH2", "2-methylpropan-2-amine"], "75-64-9", "CC(C)(C)N", "building block"),
    row("cyclohexylamine", &["cyclohexanamine"], "108-91-8", "NC1CCCCC1", "building block"),
    row("ethylenediamine", &["ethane-1,2-diamine", "en"], "107-15-3", "NCCN", "building block"),
    row("ethanolamine", &["2-aminoethanol", "MEA"], "141-43-5", "NCCO", "building block"),
    row("putrescine", &["butane-1,4-diamine", "1,4-diaminobutane"], "110-60-1", "NCCCCN", "building block"),
    row("cadaverine", &["pentane-1,5-diamine", "1,5-diaminopentane"], "462-94-2", "NCCCCCN", "building block"),
    row("spermine", &[], "71-44-3", "NCCCNCCCCNCCCN", "building block"),
    row("spermidine", &[], "124-20-9", "NCCCCNCCCN", "building block"),
    row("hydroxylamine", &["NH2OH"], "7803-49-8", "NO", "building block"),
    row("hydrazine", &["N2H4"], "302-01-2", "NN", "building block"),
    row("phenylhydrazine", &["PhNHNH2"], "100-63-0", "NNc1ccccc1", "building block"),
    row("2,4-dinitrophenylhydrazine", &["2,4-DNP", "DNPH", "Brady's reagent"], "119-26-6", "NNc1ccc([N+](=O)[O-])cc1[N+](=O)[O-]", "building block"),
    row("acetamide", &["ethanamide"], "60-35-5", "CC(N)=O", "building block"),
    row("thiourea", &["thiocarbamide"], "62-56-6", "NC(N)=S", "building block"),
    row("guanidine", &[], "113-00-8", "N=C(N)N", "building block"),
    row("acetanilide", &["N-phenylacetamide"], "103-84-4", "CC(=O)Nc1ccccc1", "building block"),
    row("2-mercaptoethanol", &["beta-mercaptoethanol", "BME", "2-sulfanylethanol"], "60-24-2", "OCCS", "building block"),
    row("dithiothreitol", &["DTT", "Cleland's reagent"], "3483-12-3", "O[C@@H](CS)[C@@H](O)CS", "building block"),
    row("1,2-ethanedithiol", &["EDT", "ethane-1,2-dithiol"], "540-63-6", "SCCS", "building block"),
    row("1,3-propanedithiol", &["propane-1,3-dithiol"], "109-80-8", "SCCCS", "building block"),
    row("dimethyl sulfide", &["DMS", "Me2S", "methylsulfanylmethane"], "75-18-3", "CSC", "building block"),
    row("EDTA", &["ethylenediaminetetraacetic acid", "edetic acid"], "60-00-4", "O=C(O)CN(CCN(CC(=O)O)CC(=O)O)CC(=O)O", "building block"),
    row("pentaerythritol", &[], "115-77-5", "OCC(CO)(CO)CO", "building block"),
    row("18-crown-6", &["1,4,7,10,13,16-hexaoxacyclooctadecane"], "17455-13-9", "C1COCCOCCOCCOCCOCCO1", "building block"),
    row("15-crown-5", &["1,4,7,10,13-pentaoxacyclopentadecane"], "33100-27-5", "C1COCCOCCOCCOCCO1", "building block"),
    row("fluorescein", &[], "2321-07-5", "O=C1OC2(c3ccc(O)cc3Oc3cc(O)ccc32)c2ccccc21", "building block"),
    row("rhodamine B", &[], "81-88-9", "CCN(CC)c1ccc2c(-c3ccccc3C(=O)O)c3ccc(=[N+](CC)CC)cc-3oc2c1.[Cl-]", "building block"),
    row("Nile red", &[], "7385-67-3", "CCN(CC)c1ccc2nc3c4ccccc4c(=O)cc-3oc2c1", "building block"),
    row("methylene blue", &["methylthioninium chloride"], "61-73-4", "CN(C)c1ccc2nc3ccc(=[N+](C)C)cc-3sc2c1.[Cl-]", "building block"),
    row("phenolphthalein", &[], "77-09-8", "O=C1OC(c2ccc(O)cc2)(c2ccc(O)cc2)c2ccccc21", "building block"),
    row("azobenzene", &["trans-azobenzene", "(E)-azobenzene"], "103-33-3", "c1ccc(N=Nc2ccccc2)cc1", "building block"),
    row("buckminsterfullerene", &["C60", "fullerene C60"], "99685-96-8", "c12c3c4c5c1c1c6c7c2c2c8c3c3c9c4c4c%10c5c5c1c1c6c6c%11c7c2c2c7c8c3c3c8c9c4c4c9c%10c5c5c1c1c6c6c%11c2c2c7c3c3c8c4c4c9c5c1c1c6c2c3c41", "building block"),
    row("di-tert-butyl dicarbonate", &["Boc2O", "Boc anhydride", "(Boc)2O"], "24424-99-5", "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C", "reagent"),
    row("9-fluorenylmethyl chloroformate", &["Fmoc-Cl", "Fmoc chloride"], "28920-43-6", "O=C(Cl)OCC1c2ccccc2-c2ccccc21", "reagent"),
    row("Fmoc-OSu", &["Fmoc N-hydroxysuccinimide ester"], "82911-69-1", "O=C(OCC1c2ccccc2-c2ccccc21)ON1C(=O)CCC1=O", "reagent"),
    row("benzyl chloroformate", &["Cbz-Cl", "CbzCl", "Z-Cl"], "501-53-1", "O=C(Cl)OCc1ccccc1", "reagent"),
    row("2,2,2-trichloroethyl chloroformate", &["Troc-Cl", "TrocCl"], "17341-93-4", "O=C(Cl)OCC(Cl)(Cl)Cl", "reagent"),
    row("HATU", &[], "148893-10-1", "CN(C)C(n1n[n+]([O-])c2ncccc21)=[N+](C)C.F[P-](F)(F)(F)(F)F", "reagent"),
    row("HBTU", &[], "94790-37-1", "CN(C)C(n1n[n+]([O-])c2ccccc21)=[N+](C)C.F[P-](F)(F)(F)(F)F", "reagent"),
    row("TBTU", &[], "125700-67-6", "CN(C)C(On1nnc2ccccc21)=[N+](C)C.F[B-](F)(F)F", "reagent"),
    row("PyBOP", &[], "128625-52-5", "F[P-](F)(F)(F)(F)F.c1ccc2c(c1)nnn2O[P+](N1CCCC1)(N1CCCC1)N1CCCC1", "reagent"),
    row("EDC", &["EDCI", "1-ethyl-3-(3-dimethylaminopropyl)carbodiimide"], "1892-57-5", "CCN=C=NCCCN(C)C", "reagent"),
    row("EDC hydrochloride", &["EDC·HCl", "EDC HCl", "EDCI·HCl"], "25952-53-8", "CCN=C=NCCCN(C)C.Cl", "reagent"),
    row("N,N'-dicyclohexylcarbodiimide", &["DCC", "dicyclohexylcarbodiimide"], "538-75-0", "C(=NC1CCCCC1)=NC1CCCCC1", "reagent"),
    row("N,N'-diisopropylcarbodiimide", &["DIC", "diisopropylcarbodiimide"], "693-13-0", "CC(C)N=C=NC(C)C", "reagent"),
    row("1-hydroxybenzotriazole", &["HOBt", "hydroxybenzotriazole"], "2592-95-2", "On1nnc2ccccc21", "reagent"),
    row("1-hydroxy-7-azabenzotriazole", &["HOAt"], "39968-33-7", "On1nnc2cccnc21", "reagent"),
    row("1,1'-carbonyldiimidazole", &["CDI", "carbonyldiimidazole"], "530-62-1", "O=C(n1ccnc1)n1ccnc1", "reagent"),
    row("4-dimethylaminopyridine", &["DMAP", "4-(dimethylamino)pyridine", "N,N-dimethylpyridin-4-amine"], "1122-58-3", "CN(C)c1ccncc1", "reagent"),
    row("N,N-diisopropylethylamine", &["DIPEA", "DIEA", "iPr2NEt", "Hunig's base", "Hünig's base", "N-ethyl-N,N-diisopropylamine"], "7087-68-5", "CCN(C(C)C)C(C)C", "reagent"),
    row("triethylamine", &["Et3N", "TEA", "NEt3"], "121-44-8", "CCN(CC)CC", "reagent"),
    row("trimethylamine", &["Me3N", "NMe3"], "75-50-3", "CN(C)C", "reagent"),
    row("DBU", &["1,8-diazabicyclo[5.4.0]undec-7-ene"], "6674-22-2", "C1CCC2=NCCCN2CC1", "reagent"),
    row("DBN", &["1,5-diazabicyclo[4.3.0]non-5-ene"], "3001-72-7", "C1CN=C2CCCN2C1", "reagent"),
    row("DABCO", &["1,4-diazabicyclo[2.2.2]octane", "triethylenediamine"], "280-57-9", "C1CN2CCN1CC2", "reagent"),
    row("1,1,3,3-tetramethylguanidine", &["TMG"], "80-70-6", "CN(C)C(=N)N(C)C", "reagent"),
    row("triazabicyclodecene", &["TBD", "1,5,7-triazabicyclo[4.4.0]dec-5-ene"], "5807-14-7", "C1CN=C2NCCCN2C1", "reagent"),
    row("N-methylmorpholine", &["NMM", "4-methylmorpholine"], "109-02-4", "CN1CCOCC1", "reagent"),
    row("N-methylmorpholine N-oxide", &["NMO", "NMMO"], "7529-22-8", "C[N+]1([O-])CCOCC1", "reagent"),
    row("TMEDA", &["N,N,N',N'-tetramethylethylenediamine"], "110-18-9", "CN(C)CCN(C)C", "reagent"),
    row("proton sponge", &["1,8-bis(dimethylamino)naphthalene"], "20734-58-1", "CN(C)c1cccc2cccc(N(C)C)c12", "reagent"),
    row("lithium diisopropylamide", &["LDA"], "4111-54-0", "CC(C)[N-]C(C)C.[Li+]", "reagent"),
    row("n-butyllithium", &["n-BuLi", "nBuLi", "butyllithium", "BuLi"], "109-72-8", "[Li][CH2]CCC", "reagent"),
    row("tert-butyllithium", &["t-BuLi", "tBuLi"], "594-19-4", "[Li][C](C)(C)C", "reagent"),
    row("methyllithium", &["MeLi"], "917-54-4", "[Li][CH3]", "reagent"),
    row("phenyllithium", &["PhLi"], "591-51-5", "[Li][c]1ccccc1", "reagent"),
    row("lithium bis(trimethylsilyl)amide", &["LiHMDS", "LHMDS"], "4039-32-1", "C[Si](C)(C)[N-][Si](C)(C)C.[Li+]", "reagent"),
    row("sodium bis(trimethylsilyl)amide", &["NaHMDS"], "1070-89-9", "C[Si](C)(C)[N-][Si](C)(C)C.[Na+]", "reagent"),
    row("potassium bis(trimethylsilyl)amide", &["KHMDS"], "40949-94-8", "C[Si](C)(C)[N-][Si](C)(C)C.[K+]", "reagent"),
    row("hexamethyldisilazane", &["HMDS", "bis(trimethylsilyl)amine"], "999-97-3", "C[Si](C)(C)N[Si](C)(C)C", "reagent"),
    row("sodium borohydride", &["NaBH4"], "16940-66-2", "[BH4-].[Na+]", "reagent"),
    row("lithium borohydride", &["LiBH4"], "16949-15-8", "[BH4-].[Li+]", "reagent"),
    row("sodium cyanoborohydride", &["NaBH3CN", "NaCNBH3"], "25895-60-7", "[BH3-]C#N.[Na+]", "reagent"),
    row("sodium triacetoxyborohydride", &["STAB", "NaBH(OAc)3"], "56553-60-7", "CC(=O)O[BH-](OC(C)=O)OC(C)=O.[Na+]", "reagent"),
    row("lithium aluminium hydride", &["LiAlH4", "LAH", "lithium aluminum hydride"], "16853-85-3", "[AlH4-].[Li+]", "reagent"),
    row("diisobutylaluminium hydride", &["DIBAL-H", "DIBAL", "diisobutylaluminum hydride"], "1191-15-7", "CC(C)[CH2][AlH][CH2]C(C)C", "reagent"),
    row("sodium hydride", &["NaH"], "7646-69-7", "[H-].[Na+]", "reagent"),
    row("sodium hydroxide", &["NaOH", "caustic soda"], "1310-73-2", "[Na+].[OH-]", "reagent"),
    row("potassium hydroxide", &["KOH"], "1310-58-3", "[K+].[OH-]", "reagent"),
    row("lithium hydroxide", &["LiOH"], "1310-65-2", "[Li+].[OH-]", "reagent"),
    row("sodium methoxide", &["NaOMe", "sodium methylate"], "124-41-4", "C[O-].[Na+]", "reagent"),
    row("sodium ethoxide", &["NaOEt"], "141-52-6", "CC[O-].[Na+]", "reagent"),
    row("potassium tert-butoxide", &["KOtBu", "t-BuOK", "KOt-Bu"], "865-47-4", "CC(C)(C)[O-].[K+]", "reagent"),
    row("sodium tert-butoxide", &["NaOtBu", "t-BuONa"], "865-48-5", "CC(C)(C)[O-].[Na+]", "reagent"),
    row("sodium carbonate", &["Na2CO3"], "497-19-8", "O=C([O-])[O-].[Na+].[Na+]", "reagent"),
    row("potassium carbonate", &["K2CO3"], "584-08-7", "O=C([O-])[O-].[K+].[K+]", "reagent"),
    row("cesium carbonate", &["Cs2CO3", "caesium carbonate"], "534-17-8", "O=C([O-])[O-].[Cs+].[Cs+]", "reagent"),
    row("sodium bicarbonate", &["NaHCO3", "baking soda"], "144-55-8", "O=C([O-])O.[Na+]", "reagent"),
    row("sodium acetate", &["NaOAc"], "127-09-3", "CC(=O)[O-].[Na+]", "reagent"),
    row("potassium acetate", &["KOAc"], "127-08-2", "CC(=O)[O-].[K+]", "reagent"),
    row("ammonium acetate", &["NH4OAc"], "631-61-8", "CC(=O)[O-].[NH4+]", "reagent"),
    row("ammonium chloride", &["NH4Cl"], "12125-02-9", "[Cl-].[NH4+]", "reagent"),
    row("sodium chloride", &["NaCl", "table salt"], "7647-14-5", "[Cl-].[Na+]", "reagent"),
    row("sodium azide", &["NaN3"], "26628-22-8", "[N-]=[N+]=[N-].[Na+]", "reagent"),
    row("sodium cyanide", &["NaCN"], "143-33-9", "[C-]#N.[Na+]", "reagent"),
    row("potassium cyanide", &["KCN"], "151-50-8", "[C-]#N.[K+]", "reagent"),
    row("sodium iodide", &["NaI"], "7681-82-5", "[I-].[Na+]", "reagent"),
    row("potassium iodide", &["KI"], "7681-11-0", "[I-].[K+]", "reagent"),
    row("sodium nitrite", &["NaNO2"], "7632-00-0", "O=N[O-].[Na+]", "reagent"),
    row("sodium sulfate", &["Na2SO4"], "7757-82-6", "O=S(=O)([O-])[O-].[Na+].[Na+]", "reagent"),
    row("magnesium sulfate", &["MgSO4"], "7487-88-9", "O=S(=O)([O-])[O-].[Mg+2]", "reagent"),
    row("tripotassium phosphate", &["K3PO4", "potassium phosphate tribasic"], "7778-53-2", "O=P([O-])([O-])[O-].[K+].[K+].[K+]", "reagent"),
    row("cesium fluoride", &["CsF"], "13400-13-0", "[Cs+].[F-]", "reagent"),
    row("potassium fluoride", &["KF"], "7789-23-3", "[F-].[K+]", "reagent"),
    row("potassium permanganate", &["KMnO4"], "7722-64-7", "[K+].[O]=[Mn](=[O])(=[O])[O-]", "reagent"),
    row("hydrogen peroxide", &["H2O2"], "7722-84-1", "OO", "reagent"),
    row("hydrogen chloride", &["HCl", "hydrochloric acid"], "7647-01-0", "Cl", "reagent"),
    row("hydrogen bromide", &["HBr", "hydrobromic acid"], "10035-10-6", "Br", "reagent"),
    row("sulfuric acid", &["H2SO4"], "7664-93-9", "O=S(=O)(O)O", "reagent"),
    row("nitric acid", &["HNO3"], "7697-37-2", "O=[N+]([O-])O", "reagent"),
    row("phosphoric acid", &["H3PO4"], "7664-38-2", "O=P(O)(O)O", "reagent"),
    row("ammonia", &["NH3"], "7664-41-7", "N", "reagent"),
    row("carbon monoxide", &["CO"], "630-08-0", "[C-]#[O+]", "reagent"),
    row("carbon dioxide", &["CO2"], "124-38-9", "O=C=O", "reagent"),
    row("bromine", &["Br2"], "7726-95-6", "BrBr", "reagent"),
    row("iodine", &["I2"], "7553-56-2", "II", "reagent"),
    row("chlorine", &["Cl2"], "7782-50-5", "ClCl", "reagent"),
    row("hydrogen", &["H2", "dihydrogen"], "1333-74-0", "[HH]", "reagent"),
    row("nitrogen", &["N2", "dinitrogen"], "7727-37-9", "N#N", "reagent"),
    row("oxygen", &["O2", "dioxygen"], "7782-44-7", "O=O", "reagent"),
    row("ozone", &["O3"], "10028-15-6", "O=[O+][O-]", "reagent"),
    row("Dess-Martin periodinane", &["DMP", "Dess-Martin reagent"], "87413-09-0", "CC(=O)OI1(OC(C)=O)(OC(C)=O)OC(=O)c2ccccc21", "reagent"),
    row("2-iodoxybenzoic acid", &["IBX"], "61717-82-6", "O=C1OI(=O)(O)c2ccccc21", "reagent"),
    row("(diacetoxyiodo)benzene", &["PIDA", "DIB", "PhI(OAc)2", "phenyliodine diacetate"], "3240-34-4", "CC(=O)OI(OC(C)=O)c1ccccc1", "reagent"),
    row("[bis(trifluoroacetoxy)iodo]benzene", &["PIFA", "phenyliodine bis(trifluoroacetate)"], "2712-78-9", "O=C(OI(OC(=O)C(F)(F)F)c1ccccc1)C(F)(F)F", "reagent"),
    row("iodosobenzene", &["iodosylbenzene", "PhIO"], "536-80-1", "O=Ic1ccccc1", "reagent"),
    row("meta-chloroperoxybenzoic acid", &["mCPBA", "m-CPBA", "3-chloroperbenzoic acid", "3-chloroperoxybenzoic acid"], "937-14-4", "O=C(OO)c1cccc(Cl)c1", "reagent"),
    row("tert-butyl hydroperoxide", &["TBHP", "tBuOOH"], "75-91-2", "CC(C)(C)OO", "reagent"),
    row("benzoyl peroxide", &["BPO", "dibenzoyl peroxide"], "94-36-0", "O=C(OOC(=O)c1ccccc1)c1ccccc1", "reagent"),
    row("DDQ", &["2,3-dichloro-5,6-dicyano-1,4-benzoquinone"], "84-58-2", "N#CC1=C(C#N)C(=O)C(Cl)=C(Cl)C1=O", "reagent"),
    row("chloranil", &["tetrachloro-1,4-benzoquinone", "p-chloranil"], "118-75-2", "O=C1C(Cl)=C(Cl)C(=O)C(Cl)=C1Cl", "reagent"),
    row("pyridinium chlorochromate", &["PCC"], "26299-14-9", "[O]=[Cr](=[O])([O-])[Cl].c1cc[nH+]cc1", "reagent"),
    row("osmium tetroxide", &["OsO4"], "20816-12-0", "[O]=[Os](=[O])(=[O])=[O]", "reagent"),
    row("N-bromosuccinimide", &["NBS"], "128-08-5", "O=C1CCC(=O)N1Br", "reagent"),
    row("N-chlorosuccinimide", &["NCS"], "128-09-6", "O=C1CCC(=O)N1Cl", "reagent"),
    row("N-iodosuccinimide", &["NIS"], "516-12-1", "O=C1CCC(=O)N1I", "reagent"),
    row("N-fluorobenzenesulfonimide", &["NFSI"], "133745-75-2", "O=S(=O)(c1ccccc1)N(F)S(=O)(=O)c1ccccc1", "reagent"),
    row("Selectfluor", &["F-TEDA-BF4"], "140681-55-6", "F[B-](F)(F)F.F[B-](F)(F)F.F[N+]12CC[N+](CCl)(CC1)CC2", "reagent"),
    row("diethylaminosulfur trifluoride", &["DAST"], "38078-09-0", "CCN(CC)S(F)(F)F", "reagent"),
    row("p-toluenesulfonyl chloride", &["TsCl", "tosyl chloride", "4-toluenesulfonyl chloride"], "98-59-9", "Cc1ccc(S(=O)(=O)Cl)cc1", "reagent"),
    row("p-toluenesulfonic acid", &["TsOH", "PTSA", "p-TsOH", "tosic acid"], "104-15-4", "Cc1ccc(S(=O)(=O)O)cc1", "reagent"),
    row("methanesulfonyl chloride", &["MsCl", "mesyl chloride"], "124-63-0", "CS(=O)(=O)Cl", "reagent"),
    row("methanesulfonic acid", &["MsOH", "MSA"], "75-75-2", "CS(=O)(=O)O", "reagent"),
    row("triflic anhydride", &["Tf2O", "trifluoromethanesulfonic anhydride"], "358-23-6", "O=S(=O)(OS(=O)(=O)C(F)(F)F)C(F)(F)F", "reagent"),
    row("triflic acid", &["TfOH", "trifluoromethanesulfonic acid"], "1493-13-6", "O=S(=O)(O)C(F)(F)F", "reagent"),
    row("4-nitrobenzenesulfonyl chloride", &["NsCl", "p-nosyl chloride", "nosyl chloride"], "98-74-8", "O=[N+]([O-])c1ccc(S(=O)(=O)Cl)cc1", "reagent"),
    row("N-phenyl-bis(trifluoromethanesulfonimide)", &["PhNTf2", "N-phenyltriflimide"], "37595-74-7", "O=S(=O)(N(c1ccccc1)S(=O)(=O)C(F)(F)F)C(F)(F)F", "reagent"),
    row("trimethylsilyl trifluoromethanesulfonate", &["TMSOTf", "TMS triflate"], "27607-77-8", "C[Si](C)(C)OS(=O)(=O)C(F)(F)F", "reagent"),
    row("camphorsulfonic acid", &["CSA", "(+)-10-camphorsulfonic acid"], "3144-16-9", "CC1(C)[C@@H]2CC[C@@]1(CS(=O)(=O)O)C(=O)C2", "reagent"),
    row("pyridinium p-toluenesulfonate", &["PPTS"], "24057-28-1", "Cc1ccc(S(=O)(=O)[O-])cc1.c1cc[nH+]cc1", "reagent"),
    row("trimethylsilyl chloride", &["TMSCl", "chlorotrimethylsilane"], "75-77-4", "C[Si](C)(C)Cl", "reagent"),
    row("tert-butyldimethylsilyl chloride", &["TBSCl", "TBDMSCl", "TBDMS chloride"], "18162-48-6", "CC(C)(C)[Si](C)(C)Cl", "reagent"),
    row("triethylsilyl chloride", &["TESCl", "chlorotriethylsilane"], "994-30-9", "CC[Si](Cl)(CC)CC", "reagent"),
    row("triisopropylsilyl chloride", &["TIPSCl", "chlorotriisopropylsilane"], "13154-24-0", "CC(C)[Si](Cl)(C(C)C)C(C)C", "reagent"),
    row("tert-butyldiphenylsilyl chloride", &["TBDPSCl", "tert-butylchlorodiphenylsilane"], "58479-61-1", "CC(C)(C)[Si](Cl)(c1ccccc1)c1ccccc1", "reagent"),
    row("trimethylsilylacetylene", &["TMS-acetylene", "ethynyltrimethylsilane"], "1066-54-2", "C#C[Si](C)(C)C", "reagent"),
    row("trimethylsilyldiazomethane", &["TMSCHN2", "TMS-diazomethane"], "18107-18-1", "C[Si](C)(C)C=[N+]=[N-]", "reagent"),
    row("trimethylsilyl cyanide", &["TMSCN"], "7677-24-9", "C[Si](C)(C)C#N", "reagent"),
    row("(trifluoromethyl)trimethylsilane", &["TMSCF3", "Ruppert-Prakash reagent"], "81290-20-2", "C[Si](C)(C)C(F)(F)F", "reagent"),
    row("tetramethylsilane", &["TMS"], "75-76-3", "C[Si](C)(C)C", "reagent"),
    row("triethylsilane", &["Et3SiH", "TES-H"], "617-86-7", "CC[SiH](CC)CC", "reagent"),
    row("triisopropylsilane", &["TIPS-H", "TIS"], "6485-79-6", "CC(C)[SiH](C(C)C)C(C)C", "reagent"),
    row("tetrabutylammonium fluoride", &["TBAF"], "429-41-4", "CCCC[N+](CCCC)(CCCC)CCCC.[F-]", "reagent"),
    row("tetrabutylammonium bromide", &["TBAB"], "1643-19-2", "CCCC[N+](CCCC)(CCCC)CCCC.[Br-]", "reagent"),
    row("tetrabutylammonium iodide", &["TBAI"], "311-28-4", "CCCC[N+](CCCC)(CCCC)CCCC.[I-]", "reagent"),
    row("chloromethyl methyl ether", &["MOMCl", "MOM chloride"], "107-30-2", "COCCl", "reagent"),
    row("2-methoxyethoxymethyl chloride", &["MEMCl", "MEM chloride"], "3970-21-6", "COCCOCCl", "reagent"),
    row("2-(trimethylsilyl)ethoxymethyl chloride", &["SEMCl", "SEM-Cl"], "76513-69-4", "C[Si](C)(C)CCOCCl", "reagent"),
    row("trityl chloride", &["TrCl", "triphenylmethyl chloride"], "76-83-5", "ClC(c1ccccc1)(c1ccccc1)c1ccccc1", "reagent"),
    row("4-methoxybenzyl chloride", &["PMBCl", "PMB-Cl", "p-methoxybenzyl chloride"], "824-94-2", "COc1ccc(CCl)cc1", "reagent"),
    row("acetic anhydride", &["Ac2O"], "108-24-7", "CC(=O)OC(C)=O", "reagent"),
    row("acetyl chloride", &["AcCl", "ethanoyl chloride"], "75-36-5", "CC(=O)Cl", "reagent"),
    row("benzoyl chloride", &["BzCl"], "98-88-4", "O=C(Cl)c1ccccc1", "reagent"),
    row("pivaloyl chloride", &["PivCl", "trimethylacetyl chloride"], "3282-30-2", "CC(C)(C)C(=O)Cl", "reagent"),
    row("trifluoroacetic anhydride", &["TFAA"], "407-25-0", "O=C(OC(=O)C(F)(F)F)C(F)(F)F", "reagent"),
    row("oxalyl chloride", &["(COCl)2"], "79-37-8", "O=C(Cl)C(=O)Cl", "reagent"),
    row("thionyl chloride", &["SOCl2"], "7719-09-7", "O=S(Cl)Cl", "reagent"),
    row("phosphorus oxychloride", &["POCl3", "phosphoryl chloride"], "10025-87-3", "O=P(Cl)(Cl)Cl", "reagent"),
    row("phosphorus trichloride", &["PCl3"], "7719-12-2", "ClP(Cl)Cl", "reagent"),
    row("phosphorus tribromide", &["PBr3"], "7789-60-8", "BrP(Br)Br", "reagent"),
    row("triphosgene", &["BTC", "bis(trichloromethyl) carbonate"], "32315-10-9", "O=C(OC(Cl)(Cl)Cl)OC(Cl)(Cl)Cl", "reagent"),
    row("phosgene", &["COCl2", "carbonyl dichloride"], "75-44-5", "O=C(Cl)Cl", "reagent"),
    row("boron tribromide", &["BBr3"], "10294-33-4", "BrB(Br)Br", "reagent"),
    row("boron trifluoride etherate", &["BF3·OEt2", "BF3·Et2O", "boron trifluoride diethyl etherate"], "109-63-7", "CCOCC.FB(F)F", "reagent"),
    row("borane tetrahydrofuran complex", &["BH3·THF"], "14044-65-6", "B.C1CCOC1", "reagent"),
    row("borane dimethyl sulfide complex", &["BH3·SMe2", "BMS"], "13292-87-0", "B.CSC", "reagent"),
    row("9-borabicyclo[3.3.1]nonane", &["9-BBN"], "280-64-8", "B1C2CCCC1CCC2", "reagent"),
    row("pinacolborane", &["HBpin", "4,4,5,5-tetramethyl-1,3,2-dioxaborolane"], "25015-63-8", "CC1(C)OBOC1(C)C", "reagent"),
    row("bis(pinacolato)diboron", &["B2pin2", "(Bpin)2"], "73183-34-3", "CC1(C)OB(B2OC(C)(C)C(C)(C)O2)OC1(C)C", "reagent"),
    row("pinacol", &["2,3-dimethylbutane-2,3-diol"], "76-09-5", "CC(C)(O)C(C)(C)O", "reagent"),
    row("aluminium chloride", &["AlCl3", "aluminum chloride"], "7446-70-0", "[Cl][Al]([Cl])[Cl]", "reagent"),
    row("titanium tetrachloride", &["TiCl4", "titanium(IV) chloride"], "7550-45-0", "[Cl][Ti]([Cl])([Cl])[Cl]", "reagent"),
    row("titanium isopropoxide", &["Ti(OiPr)4", "titanium(IV) isopropoxide"], "546-68-9", "CC(C)[O-].CC(C)[O-].CC(C)[O-].CC(C)[O-].[Ti+4]", "reagent"),
    row("zinc chloride", &["ZnCl2"], "7646-85-7", "[Cl][Zn][Cl]", "reagent"),
    row("diethylzinc", &["Et2Zn"], "557-20-0", "C[CH2][Zn][CH2]C", "reagent"),
    row("tributyltin hydride", &["Bu3SnH", "tributylstannane"], "688-73-3", "CCC[CH2][SnH]([CH2]CCC)[CH2]CCC", "reagent"),
    row("tributyltin chloride", &["Bu3SnCl", "chlorotributylstannane"], "1461-22-9", "CCC[CH2][Sn]([Cl])([CH2]CCC)[CH2]CCC", "reagent"),
    row("methylmagnesium bromide", &["MeMgBr"], "75-16-1", "[CH3][Mg][Br]", "reagent"),
    row("phenylmagnesium bromide", &["PhMgBr"], "100-58-3", "[Br][Mg][c]1ccccc1", "reagent"),
    row("diazomethane", &["CH2N2"], "334-88-3", "C=[N+]=[N-]", "reagent"),
    row("diethyl azodicarboxylate", &["DEAD"], "1972-28-7", "CCOC(=O)/N=N/C(=O)OCC", "reagent"),
    row("diisopropyl azodicarboxylate", &["DIAD"], "2446-83-5", "CC(C)OC(=O)/N=N/C(=O)OC(C)C", "reagent"),
    row("diphenylphosphoryl azide", &["DPPA"], "26386-88-9", "[N-]=[N+]=NP(=O)(Oc1ccccc1)Oc1ccccc1", "reagent"),
    row("Lawesson's reagent", &[], "19172-47-5", "COc1ccc(P2(=S)SP(=S)(c3ccc(OC)cc3)S2)cc1", "reagent"),
    row("Burgess reagent", &[], "29684-56-8", "CC[N+](CC)(CC)S(=O)(=O)/N=C(\\[O-])OC", "reagent"),
    row("Woollins' reagent", &[], "122039-27-4", "[Se]=P1(c2ccccc2)[Se]P(=[Se])(c2ccccc2)[Se]1", "reagent"),
    row("methyl triflate", &["MeOTf", "methyl trifluoromethanesulfonate"], "333-27-7", "COS(=O)(=O)C(F)(F)F", "reagent"),
    row("dimethyl sulfate", &["Me2SO4"], "77-78-1", "COS(=O)(=O)OC", "reagent"),
    row("trimethyl orthoformate", &["trimethoxymethane"], "149-73-5", "COC(OC)OC", "reagent"),
    row("triethyl orthoformate", &["triethoxymethane"], "122-51-0", "CCOC(OCC)OCC", "reagent"),
    row("N,O-dimethylhydroxylamine", &["Weinreb amine"], "1117-97-1", "CNOC", "reagent"),
    row("p-toluenesulfonyl hydrazide", &["TsNHNH2", "tosylhydrazide"], "1576-35-8", "Cc1ccc(S(=O)(=O)NN)cc1", "reagent"),
    row("paraformaldehyde trimer", &["1,3,5-trioxane", "trioxane", "s-trioxane"], "110-88-3", "C1OCOCO1", "reagent"),
    row("hexamethylenetetramine", &["HMTA", "urotropine", "methenamine"], "100-97-0", "C1N2CN3CN1CN(C2)C3", "reagent"),
    row("azobisisobutyronitrile", &["AIBN", "2,2'-azobis(2-methylpropionitrile)"], "78-67-1", "CC(C)(C#N)N=NC(C)(C)C#N", "reagent"),
    row("TEMPO", &["2,2,6,6-tetramethylpiperidin-1-oxyl"], "2564-83-2", "CC1(C)CCCC(C)(C)N1[O]", "reagent"),
    row("2,2,6,6-tetramethylpiperidine", &["TMP", "HTMP"], "768-66-1", "CC1(C)CCCC(C)(C)N1", "reagent"),
    row("diphenyl diselenide", &["PhSeSePh"], "1666-13-3", "c1ccc([Se][Se]c2ccccc2)cc1", "reagent"),
    row("diphenyl disulfide", &["PhSSPh"], "882-33-7", "c1ccc(SSc2ccccc2)cc1", "reagent"),
    row("Hantzsch ester", &["HEH", "diethyl 2,6-dimethyl-1,4-dihydropyridine-3,5-dicarboxylate"], "1149-23-1", "CCOC(=O)C1=C(C)NC(C)=C(C(=O)OCC)C1", "reagent"),
    row("triphenylphosphine", &["PPh3", "triphenylphosphane", "Ph3P"], "603-35-0", "c1ccc(P(c2ccccc2)c2ccccc2)cc1", "ligand"),
    row("triphenylphosphine oxide", &["TPPO", "Ph3PO"], "791-28-6", "O=P(c1ccccc1)(c1ccccc1)c1ccccc1", "ligand"),
    row("tri-tert-butylphosphine", &["P(t-Bu)3", "PtBu3"], "13716-12-6", "CC(C)(C)P(C(C)(C)C)C(C)(C)C", "ligand"),
    row("tricyclohexylphosphine", &["PCy3"], "2622-14-2", "C1CCC(P(C2CCCCC2)C2CCCCC2)CC1", "ligand"),
    row("tributylphosphine", &["PBu3", "tri-n-butylphosphine"], "998-40-3", "CCCCP(CCCC)CCCC", "ligand"),
    row("trimethylphosphine", &["PMe3"], "594-09-2", "CP(C)C", "ligand"),
    row("tri(o-tolyl)phosphine", &["P(o-tol)3", "tris(2-methylphenyl)phosphane"], "6163-58-2", "Cc1ccccc1P(c1ccccc1C)c1ccccc1C", "ligand"),
    row("tri(2-furyl)phosphine", &["TFP"], "5518-52-5", "c1coc(P(c2ccco2)c2ccco2)c1", "ligand"),
    row("BINAP", &["2,2'-bis(diphenylphosphino)-1,1'-binaphthyl", "rac-BINAP"], "98327-87-8", "c1ccc(P(c2ccccc2)c2ccc3ccccc3c2-c2c(P(c3ccccc3)c3ccccc3)ccc3ccccc23)cc1", "ligand"),
    row("XPhos", &["2-dicyclohexylphosphino-2',4',6'-triisopropylbiphenyl"], "564483-18-7", "CC(C)c1cc(C(C)C)c(-c2ccccc2P(C2CCCCC2)C2CCCCC2)c(C(C)C)c1", "ligand"),
    row("SPhos", &["2-dicyclohexylphosphino-2',6'-dimethoxybiphenyl"], "657408-07-6", "COc1cccc(OC)c1-c1ccccc1P(C1CCCCC1)C1CCCCC1", "ligand"),
    row("RuPhos", &["2-dicyclohexylphosphino-2',6'-diisopropoxybiphenyl"], "787618-22-8", "CC(C)Oc1cccc(OC(C)C)c1-c1ccccc1P(C1CCCCC1)C1CCCCC1", "ligand"),
    row("BrettPhos", &[], "1070663-78-3", "COc1ccc(OC)c(P(C2CCCCC2)C2CCCCC2)c1-c1c(C(C)C)cc(C(C)C)cc1C(C)C", "ligand"),
    row("tBuXPhos", &["t-BuXPhos", "2-di-tert-butylphosphino-2',4',6'-triisopropylbiphenyl"], "564483-19-8", "CC(C)c1cc(C(C)C)c(-c2ccccc2P(C(C)(C)C)C(C)(C)C)c(C(C)C)c1", "ligand"),
    row("DavePhos", &[], "213697-53-1", "CN(C)c1ccccc1-c1ccccc1P(C1CCCCC1)C1CCCCC1", "ligand"),
    row("JohnPhos", &[], "224311-51-7", "CC(C)(C)P(c1ccccc1-c1ccccc1)C(C)(C)C", "ligand"),
    row("CyJohnPhos", &["2-(dicyclohexylphosphino)biphenyl"], "247940-06-3", "c1ccc(-c2ccccc2P(C2CCCCC2)C2CCCCC2)cc1", "ligand"),
    row("Xantphos", &["4,5-bis(diphenylphosphino)-9,9-dimethylxanthene"], "161265-03-8", "CC1(C)c2cccc(P(c3ccccc3)c3ccccc3)c2Oc2c(P(c3ccccc3)c3ccccc3)cccc21", "ligand"),
    row("DPEphos", &["bis[2-(diphenylphosphino)phenyl] ether"], "166330-10-5", "c1ccc(P(c2ccccc2)c2ccccc2Oc2ccccc2P(c2ccccc2)c2ccccc2)cc1", "ligand"),
    row("dppm", &["bis(diphenylphosphino)methane"], "2071-20-7", "c1ccc(P(CP(c2ccccc2)c2ccccc2)c2ccccc2)cc1", "ligand"),
    row("dppe", &["1,2-bis(diphenylphosphino)ethane"], "1663-45-2", "c1ccc(P(CCP(c2ccccc2)c2ccccc2)c2ccccc2)cc1", "ligand"),
    row("dppp", &["1,3-bis(diphenylphosphino)propane"], "6737-42-4", "c1ccc(P(CCCP(c2ccccc2)c2ccccc2)c2ccccc2)cc1", "ligand"),
    row("dppb", &["1,4-bis(diphenylphosphino)butane"], "7688-25-7", "c1ccc(P(CCCCP(c2ccccc2)c2ccccc2)c2ccccc2)cc1", "ligand"),
    row("dppf", &["1,1'-bis(diphenylphosphino)ferrocene"], "12150-46-8", "[Fe+2].c1ccc(P(c2ccccc2)c2cc[cH-]c2)cc1.c1ccc(P(c2ccccc2)c2cc[cH-]c2)cc1", "ligand"),
    row("IMes hydrochloride", &["IMes·HCl", "1,3-dimesitylimidazolium chloride"], "141556-45-8", "Cc1cc(C)c(-n2cc[n+](-c3c(C)cc(C)cc3C)c2)c(C)c1.[Cl-]", "ligand"),
    row("IPr hydrochloride", &["IPr·HCl", "1,3-bis(2,6-diisopropylphenyl)imidazolium chloride"], "250285-32-6", "CC(C)c1cccc(C(C)C)c1-n1cc[n+](-c2c(C(C)C)cccc2C(C)C)c1.[Cl-]", "ligand"),
    row("L-prolinol", &["(S)-prolinol", "prolinol"], "23356-96-9", "OC[C@@H]1CCCN1", "ligand"),
    row("ferrocene", &["Cp2Fe", "bis(cyclopentadienyl)iron"], "102-54-5", "[Fe+2].c1cc[cH-]c1.c1cc[cH-]c1", "organometallic"),
    row("tetrakis(triphenylphosphine)palladium(0)", &["Pd(PPh3)4", "tetrakis"], "14221-01-3", "[Pd].c1ccc(P(c2ccccc2)c2ccccc2)cc1.c1ccc(P(c2ccccc2)c2ccccc2)cc1.c1ccc(P(c2ccccc2)c2ccccc2)cc1.c1ccc(P(c2ccccc2)c2ccccc2)cc1", "organometallic"),
    row("palladium(II) acetate", &["Pd(OAc)2", "palladium acetate"], "3375-31-3", "CC(=O)[O-].CC(=O)[O-].[Pd+2]", "organometallic"),
    row("palladium(II) chloride", &["PdCl2"], "7647-10-1", "[Cl][Pd][Cl]", "organometallic"),
    row("bis(triphenylphosphine)palladium(II) dichloride", &["Pd(PPh3)2Cl2", "PdCl2(PPh3)2"], "13965-03-2", "[Cl][Pd][Cl].c1ccc(P(c2ccccc2)c2ccccc2)cc1.c1ccc(P(c2ccccc2)c2ccccc2)cc1", "organometallic"),
    row("tris(dibenzylideneacetone)dipalladium(0)", &["Pd2(dba)3"], "51364-51-3", "O=C(/C=C/c1ccccc1)/C=C/c1ccccc1.O=C(/C=C/c1ccccc1)/C=C/c1ccccc1.O=C(/C=C/c1ccccc1)/C=C/c1ccccc1.[Pd].[Pd]", "organometallic"),
    row("copper(I) iodide", &["CuI"], "7681-65-4", "[Cu+].[I-]", "organometallic"),
    row("copper(I) bromide", &["CuBr"], "7787-70-4", "[Cu][Br]", "organometallic"),
    row("copper(II) sulfate", &["CuSO4"], "7758-98-7", "O=S(=O)([O-])[O-].[Cu+2]", "organometallic"),
    row("copper(II) acetate", &["Cu(OAc)2"], "142-71-2", "CC(=O)[O-].CC(=O)[O-].[Cu+2]", "organometallic"),
    row("iron(III) chloride", &["FeCl3", "ferric chloride"], "7705-08-0", "[Cl][Fe]([Cl])[Cl]", "organometallic"),
    row("nickel(II) chloride", &["NiCl2"], "7718-54-9", "[Cl][Ni][Cl]", "organometallic"),
    row("tin(II) chloride", &["SnCl2", "stannous chloride"], "7772-99-8", "[Cl][Sn][Cl]", "organometallic"),
    row("samarium(II) iodide", &["SmI2", "Kagan's reagent"], "32248-43-4", "[I][Sm][I]", "organometallic"),
    row("silver nitrate", &["AgNO3"], "7761-88-8", "O=[N+]([O-])[O-].[Ag+]", "organometallic"),
    row("silver oxide", &["Ag2O", "silver(I) oxide"], "20667-12-3", "[Ag+].[Ag+].[O-2]", "organometallic"),
    row("silver carbonate", &["Ag2CO3"], "534-16-7", "O=C([O-])[O-].[Ag+].[Ag+]", "organometallic"),
    row("manganese dioxide", &["MnO2", "manganese(IV) oxide"], "1313-13-9", "[O]=[Mn]=[O]", "organometallic"),
    row("cisplatin", &["cis-diamminedichloroplatinum(II)"], "15663-27-1", "N.N.[Cl][Pt][Cl]", "organometallic"),
];

/// Standard InChIKeys parallel to [`CURATED_NAMES`] (empty when unavailable).
#[rustfmt::skip]
static CURATED_INCHIKEYS: &[&str] = &[
    "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
    "HEFNNWSXXWATRW-UHFFFAOYSA-N",
    "RZVAJINKPMORJF-UHFFFAOYSA-N",
    "RYYVLZVUVIJVGH-UHFFFAOYSA-N",
    "ZFXYFBGIUFBOJW-UHFFFAOYSA-N",
    "YAPQBXQYLJRXSA-UHFFFAOYSA-N",
    "RCINICONZNJXQF-MZXODVADSA-N",
    "ZDZOTLJHXYCWBA-VCVYQWHSSA-N",
    "XUKUURHRXDUEBC-KAYWLYCHSA-N",
    "RYMZZMVNJRMUDD-HGQWONQESA-N",
    "PCZOHLXUXFIOCF-BXMDZJJMSA-N",
    "BPRHUIZQVSMCRT-VEUZHWNKSA-N",
    "TUZYXOIXSAXUGO-PZAWKZKUSA-N",
    "XZWYZXLIPXDOLR-UHFFFAOYSA-N",
    "SUBDBMMJDZJVOS-UHFFFAOYSA-N",
    "MJIHNNLFOKEZEW-UHFFFAOYSA-N",
    "IQPSEEYGBUAQFF-UHFFFAOYSA-N",
    "BNRNXUUZRGQAQC-UHFFFAOYSA-N",
    "WOXKDUGGOYFFRN-IIBYNOLFSA-N",
    "SECKRCOLJRRGGV-UHFFFAOYSA-N",
    "JGSARLDLIJGVTE-MBNYWOFBSA-N",
    "BPLBGHOLXOTWMN-MBNYWOFBSA-N",
    "LSQZJLSUYDQPKJ-NJBDSQKTSA-N",
    "AVKUERGKIZMTKX-NJBDSQKTSA-N",
    "ZAIPMKNFIOOWCQ-UEKVPHQBSA-N",
    "VAAUVRVFOQPIGI-SPQHTLEESA-N",
    "MYPYJXKWCTUITO-LYRMYLQWSA-N",
    "MYSWGUAQZAJSOK-UHFFFAOYSA-N",
    "",
    "FABPRXSRWADJSP-MEDUHNTESA-N",
    "OGJPXUAPXNRGGI-UHFFFAOYSA-N",
    "MQTOSJVFKKJCRP-BICOPXKESA-N",
    "ULGZDMOVFRHVEP-RWJQBGPGSA-N",
    "AGOYDEPGAOXOCK-KCBOHYOISA-N",
    "SGKRLCUYIXIAHR-AKNGSSGZSA-N",
    "NWXMGUDVXFXRIG-WESIUVDSSA-N",
    "WIIZWVCIJKGZOK-RKDXNWHRSA-N",
    "JLKIGFTWXXRPMT-UHFFFAOYSA-N",
    "IEDVJHCEMCRBQM-UHFFFAOYSA-N",
    "FDDDEECHVMSUSB-UHFFFAOYSA-N",
    "TYZROVQLWOKYKF-ZDUSSCGKSA-N",
    "VAOCPAMSLUNLGC-UHFFFAOYSA-N",
    "QRXWMOHMRWLFEY-UHFFFAOYSA-N",
    "JQXXHWHPUNPDRT-WLSIYKJHSA-N",
    "AEUTYOVWOVBAKS-UWVGGRQHSA-N",
    "IPEHBUMCGVEMRF-UHFFFAOYSA-N",
    "RFHAOTPXVQNOHP-UHFFFAOYSA-N",
    "XMAYWYJOQHXEEK-ZEQKJWHPSA-N",
    "BCEHBSKCWLPMDN-MGPLVRAMSA-N",
    "RTHCYVBBDHJXIQ-UHFFFAOYSA-N",
    "VGKDLMBJGBXTGI-SJCJKPOMSA-N",
    "AHOUBRCZNHFOSL-YOEHRIQHSA-N",
    "WSEQXVZVJXJVFP-UHFFFAOYSA-N",
    "WSEQXVZVJXJVFP-FQEVSTJZSA-N",
    "PNVNVHUZROJLTJ-UHFFFAOYSA-N",
    "ZEUITGRIYCTCEM-KRWDZBQOSA-N",
    "SNPPWIUOZRMYNY-UHFFFAOYSA-N",
    "PHLBKPHSAVXXEF-UHFFFAOYSA-N",
    "RONZAEMNMFQXRA-UHFFFAOYSA-N",
    "KRMDCWKBEZIMAB-UHFFFAOYSA-N",
    "BCGWQEUPMDMJNV-UHFFFAOYSA-N",
    "AAOVKJBEBIDNHE-UHFFFAOYSA-N",
    "VREFGVBLTWBCJP-UHFFFAOYSA-N",
    "DIWRORZWFLOCLC-UHFFFAOYSA-N",
    "DGBIGWXXNGSACT-UHFFFAOYSA-N",
    "DDLIGBOFAVUZHB-UHFFFAOYSA-N",
    "ZAFYATHCZYHLPB-UHFFFAOYSA-N",
    "DDBREPKUVSBGFI-UHFFFAOYSA-N",
    "CXOFVDLJLONNDW-UHFFFAOYSA-N",
    "FFGPTBGBLSHEPO-UHFFFAOYSA-N",
    "PYZRQGJRPPTADH-UHFFFAOYSA-N",
    "UGJMXCAKCUNAIE-UHFFFAOYSA-N",
    "AYXYPKUFHZROOJ-ZETCQYMHSA-N",
    "HPHUVLMMVZITSG-LURJTMIESA-N",
    "KJADKKWYZYXHBB-XBWDGYHZSA-N",
    "NIJJYAXOARWZEE-UHFFFAOYSA-N",
    "LNEPOXFFQSENCJ-UHFFFAOYSA-N",
    "ZPEIMTDSQAKGNT-UHFFFAOYSA-N",
    "QZUDBNBUXVUHMW-UHFFFAOYSA-N",
    "KVWDHTXUZHCGIO-UHFFFAOYSA-N",
    "URKOMYMAXPYINW-UHFFFAOYSA-N",
    "RAPZEAPATHNIPO-UHFFFAOYSA-N",
    "CEUORZQYGODEFX-UHFFFAOYSA-N",
    "DUGOZIWVEXMGBE-UHFFFAOYSA-N",
    "YFGHCGITMMYXAQ-UHFFFAOYSA-N",
    "ADEBPBSSDYVVLD-UHFFFAOYSA-N",
    "BUGYDGFZZOZRHP-UHFFFAOYSA-N",
    "ASUTZQLVASHGKV-JDFRZJQESA-N",
    "XSVMFMHYUFZWBK-NSHDSACASA-N",
    "BQJCRHHNABKAKU-KBQPJGBKSA-N",
    "OROGSEYTTFOCAN-DNJOTXNNSA-N",
    "BRUQQQPBMZOVGD-XFKAJCMBSA-N",
    "LLPOLZWFYMWNKH-CMKMFDCUSA-N",
    "UZHSEJADLWPNLE-GRGSLBFTSA-N",
    "DQCKKXVULJGBQN-XFWGSAIBSA-N",
    "RMRJXGBAOAMLHD-IHFGGWKQSA-N",
    "PJMPHNIQZUBGLI-UHFFFAOYSA-N",
    "USSIQXCVUWKGNF-UHFFFAOYSA-N",
    "TVYLLZQTGLZFBW-ZBFHGGJFSA-N",
    "LOUPRKONTZGTKE-WZBLMQSHSA-N",
    "LOUPRKONTZGTKE-LHHVKLHASA-N",
    "WHTVZRBIWZFKQO-UHFFFAOYSA-N",
    "XXSMGPRMXLTPCZ-UHFFFAOYSA-N",
    "XEEQGYMUWCZPDN-UHFFFAOYSA-N",
    "BLUAFEHZUWYNDE-NNWCWBAJSA-N",
    "FIHJKUPKCHIPAT-AHIGJZGOSA-N",
    "BSJMWHQBCZFXBR-UHFFFAOYSA-N",
    "INDBQLZJXZLFIT-UHFFFAOYSA-N",
    "AZSNMRSAGSSBNP-XPNPUAGNSA-N",
    "FSVJFNAIGNNGKK-UHFFFAOYSA-N",
    "HXHWSAZORRCQMX-UHFFFAOYSA-N",
    "QFJCIRLUMZQUOT-HPLJOQBZSA-N",
    "HKVAMNSJSFKALM-GKUWKFKPSA-N",
    "QJJXYPPXXYFBGM-LFZNUXCKSA-N",
    "HPNSFSBZBAHARI-RUDMXATFSA-N",
    "LMEKQMALGUDUQG-UHFFFAOYSA-N",
    "KTUFNOKKBVMGRW-UHFFFAOYSA-N",
    "ZBNZXTGUTAYRHI-UHFFFAOYSA-N",
    "HHZIURLSWUIHRB-UHFFFAOYSA-N",
    "UBPYILGKFZZVDX-UHFFFAOYSA-N",
    "PHXJVRSECIGDHY-UHFFFAOYSA-N",
    "XGALLCVXEZPNRQ-UHFFFAOYSA-N",
    "AAKJLRGGTJKAMG-UHFFFAOYSA-N",
    "BCFGMOOMADDAQU-UHFFFAOYSA-N",
    "ULXXDDBFHOBEHA-CWDCEQMOSA-N",
    "DUYJMQONPNNFPI-UHFFFAOYSA-N",
    "MLDQJTXFUGDVEO-UHFFFAOYSA-N",
    "WINHZLLDWRZWRT-ATVHPVEESA-N",
    "CUIHSIWYWATEQL-UHFFFAOYSA-N",
    "KTEIFNKAUNYNJU-GFCCVEGCSA-N",
    "GPXBXXGIAQBQNI-UHFFFAOYSA-N",
    "BFSMGDJOXZAERB-UHFFFAOYSA-N",
    "LIRYPHYGHXZJBZ-UHFFFAOYSA-N",
    "XYFPWWZEPKGCCK-GOSISDBHSA-N",
    "WDENQIQQYWYTPO-IBGZPJMESA-N",
    "HFNKQEVNSGCOJV-OAHLLOKOSA-N",
    "UJLAWZDWDVHWOW-YPMHNXCESA-N",
    "XUZMWHLSFXCVMG-UHFFFAOYSA-N",
    "AHJRHEGDXFFMBM-UHFFFAOYSA-N",
    "RHXHGRAEPCAFML-UHFFFAOYSA-N",
    "UZWDCWONPYILKI-UHFFFAOYSA-N",
    "FDLYAMZZIXQODN-UHFFFAOYSA-N",
    "LQBVNQSMGBZMKD-UHFFFAOYSA-N",
    "NXQKSXLFSAEQCZ-SFHVURJKSA-N",
    "GXJABQQUPOEUTA-RDJZCZTQSA-N",
    "BLMPQMFVWMYDKT-NZTKNTHTSA-N",
    "WAEXFXRVDQXREF-UHFFFAOYSA-N",
    "UEJJHQNACJXSKW-UHFFFAOYSA-N",
    "GOTYRUGSSMKFNF-UHFFFAOYSA-N",
    "UVSMNLNDYGZFPF-UHFFFAOYSA-N",
    "FBOZXECLQNJBKD-ZDUSSCGKSA-N",
    "WBXPDJSOTKVWSJ-ZDUSSCGKSA-N",
    "GHASVSINZRGABV-UHFFFAOYSA-N",
    "GAGWJHPBXLXJQN-UORFTKCHSA-N",
    "SDUQYLNIPVEERB-QPPQHZFASA-N",
    "UHDGCWIWMRVCDJ-CCXZUQQUSA-N",
    "XAUDJQYHKZQPEU-KVQBGUIXSA-N",
    "NMUSYJAQQFHJEW-KVTDHHQDSA-N",
    "VSNHCAURESNICA-UHFFFAOYSA-N",
    "BPEGJWRSRHCHSN-UHFFFAOYSA-N",
    "CMSMOCZEIVJLDB-UHFFFAOYSA-N",
    "JCKYGMPEJWAADB-UHFFFAOYSA-N",
    "SGDBTWWWUNNDEQ-LBPRGKRZSA-N",
    "AOJJSUZBOXZQNB-TZSSRYMLSA-N",
    "STQGQHZAVUOBTE-VGBVRHCVSA-N",
    "VJJPUSNTGOMMGY-MRVIYFEKSA-N",
    "VSJKWCGYPAHWDS-FQEVSTJZSA-N",
    "UWKQSNNFCGGAFS-XIFFEERXSA-N",
    "UCFGDBYHRUNTLO-QHCPKHFHSA-N",
    "JXLYSJRDGCGARV-CFWMRBGOSA-N",
    "OGWKCGZFUXNPDA-XQKSVPLYSA-N",
    "IAKHMKGGTNLKSZ-INIZCTEOSA-N",
    "YJGVMLPVUAXIQN-XVVDYKMHSA-N",
    "NKANXQFJJICGDU-QPLCGJKRSA-N",
    "GZUITABIAKMVPG-UHFFFAOYSA-N",
    "VWUXBMIQPBEWFH-WCCTWKNTSA-N",
    "HPJKCIUCZWXJDR-UHFFFAOYSA-N",
    "YBBLVLTVTVSKRW-UHFFFAOYSA-N",
    "BFYIZQONLCFLEV-DAELLWKTSA-N",
    "LKJPYSCBVHEWIU-UHFFFAOYSA-N",
    "WXCXUHSOUPDCQV-UHFFFAOYSA-N",
    "GZOSMCIZMLWJML-VJLLXTKPSA-N",
    "DBEPLOCGEIEOCV-WSBQPABSSA-N",
    "RWWYLEGWBNMMLJ-YSOARWBDSA-N",
    "LIENCHBZNNMNKG-OJFNHCPVSA-N",
    "HTNPEHXGEKVIHG-QCNRFFRDSA-N",
    "NCDNCNXCDXHOMX-XGKFQTDJSA-N",
    "KJHKTHWMRKYKJE-SUGCFTRWSA-N",
    "CJBJHOAVZSMMDJ-HEXNFIEUSA-N",
    "AXRYRYVKAWYZBR-GASGPIRDSA-N",
    "RHWKPHLQXYSBKR-BMIGLBTASA-N",
    "CZFFBEXEKNGXKS-UHFFFAOYSA-N",
    "XPOQHMRABVBWPR-ZDUSSCGKSA-N",
    "NQDJXKOVJZTUJA-UHFFFAOYSA-N",
    "SGOIRFVFHAKUTI-ZCFIWIBFSA-N",
    "XQSPYNMVSIKCOC-NTSWFWBYSA-N",
    "JTEGQNOMFQHVDC-NKWVEPMBSA-N",
    "HBOMLICNUCNMMY-XLPZGREQSA-N",
    "MCGSCOLBFJQGHM-SCZZXKLOSA-N",
    "TTZHDVOVKQGIBA-IQWMDFIBSA-N",
    "MKUXAQIIEYXACX-UHFFFAOYSA-N",
    "IRSCQMHQWWYFCW-UHFFFAOYSA-N",
    "VSZGPKBBMSAYNT-RRFJBIMHSA-N",
    "ARAIBEBZBOPLMB-UFGQHTETSA-N",
    "ZCGNOVWYSGBHAU-UHFFFAOYSA-N",
    "IWUCXVSUMQZMFG-AFCXAGJDSA-N",
    "NNJVILVZKWQKPM-UHFFFAOYSA-N",
    "MFDFERRIHVXMIY-UHFFFAOYSA-N",
    "BLFLLBZGZJTVJG-UHFFFAOYSA-N",
    "LEBVLXFERQHONN-UHFFFAOYSA-N",
    "YQEZLKZALYSWHR-UHFFFAOYSA-N",
    "OLBCVFGFOZPWHH-UHFFFAOYSA-N",
    "PIWKPBJCKXDKJR-UHFFFAOYSA-N",
    "DFEYYRMXOJXZRJ-UHFFFAOYSA-N",
    "CMWTZPSULFXXJA-VIFPVBQESA-N",
    "DCOPUUMXTXDBNB-UHFFFAOYSA-N",
    "CGIGDMFJXJATDK-UHFFFAOYSA-N",
    "DKYWVDODHFEZIM-UHFFFAOYSA-N",
    "SYTBZMRGLBWNTM-UHFFFAOYSA-N",
    "ZRVUJXDFFKFLMG-UHFFFAOYSA-N",
    "RZEKVGVHFLEQIL-UHFFFAOYSA-N",
    "RZJQGNCSTQAWON-UHFFFAOYSA-N",
    "XOFYZVNMUHMLCC-ZPOLXVRWSA-N",
    "OIGNJSKKLXVSLS-VWUMJDOOSA-N",
    "UREBDLICKHMUKA-CXSFZGCWSA-N",
    "PJVWKTKQMONHTI-UHFFFAOYSA-N",
    "QNZCBYKSOIHPEH-UHFFFAOYSA-N",
    "KGFYHTZWPPHNLQ-AWEZNQCLSA-N",
    "GKTWGGQPFAXNFI-HNNXBMFYSA-N",
    "OEKWJQXRCDYSHL-FNOIDJSQSA-N",
    "AQHHHDLHHXJYJD-UHFFFAOYSA-N",
    "METKIMKYRPQLGS-UHFFFAOYSA-N",
    "IUBSYMUCCVWXPE-UHFFFAOYSA-N",
    "OGHNVEJMJSYVRP-UHFFFAOYSA-N",
    "HTIQEAQVCYTUBX-UHFFFAOYSA-N",
    "HYIMSNHJOBLJNT-UHFFFAOYSA-N",
    "SGTNSNPWRIOYBX-UHFFFAOYSA-N",
    "HSUGRBWQSSZJOP-RTWAWAEBSA-N",
    "FAKRSMQSSFJEIM-RQJHMYQMSA-N",
    "GBXSMTUPTTWBMN-XIRDDKMYSA-N",
    "RLAWWYSOJDYHDC-BZSNNMDCSA-N",
    "HDACQVRGBOVJII-JBDAPHQKSA-N",
    "PSIFNNKUMBGKDQ-UHFFFAOYSA-N",
    "ACWBQPMHZXGDFX-QFIPXVFZSA-N",
    "HTQMVQVXFRQIKW-UHFFFAOYSA-N",
    "ZZUFCTLCJUWOSV-UHFFFAOYSA-N",
    "JZUFKLXOESDKRF-UHFFFAOYSA-N",
    "LXMSZDCAJNLERA-ZHYRCANASA-N",
    "LTMHDMANZUZIPE-PUGKRICDSA-N",
    "SNIOPGDIGTZGOP-UHFFFAOYSA-N",
    "ZIMGGGWCDYVHOY-UHFFFAOYSA-N",
    "OLNTVTPDXPETLC-XPWALMASSA-N",
    "YMTINGFKWWXKFG-UHFFFAOYSA-N",
    "HEMJJKBWTPKOJG-UHFFFAOYSA-N",
    "ZJJXGWJIGJFDTL-UHFFFAOYSA-N",
    "ZNNLBTZKUZBEKO-UHFFFAOYSA-N",
    "HYAFETHFCAUJAY-UHFFFAOYSA-N",
    "YASAKCUCGLMORW-UHFFFAOYSA-N",
    "MFFMDFFZMYYVKS-SECBINFHSA-N",
    "OBWASQILIWPZMG-QZMOQZSNSA-N",
    "JVHXJTBJCFBINQ-ADAARDCZSA-N",
    "XTNGUQKDFGDXSJ-ZXGKGEBGSA-N",
    "NDAUXUAQIAJITI-UHFFFAOYSA-N",
    "UCHDWCPVSPXUMX-TZIWLTJVSA-N",
    "WMWTYOKRWGGJOA-CENSZEJFSA-N",
    "ZKLPARSLTMPFCP-UHFFFAOYSA-N",
    "JCCNYMKQOSZNPW-UHFFFAOYSA-N",
    "RWTNPBWLLIMQHL-UHFFFAOYSA-N",
    "ZZVUWRFHKOJYTH-UHFFFAOYSA-N",
    "SOYKEARSMXGVTM-UHFFFAOYSA-N",
    "PWWVAXIEGOYWEE-UHFFFAOYSA-N",
    "AQIXAKUUQRKLND-UHFFFAOYSA-N",
    "XUFQPHANEAPEMJ-UHFFFAOYSA-N",
    "VMXUWOKSQNHOCA-UKTHLTGXSA-N",
    "FELGMEQIXOGIFQ-UHFFFAOYSA-N",
    "RDOIQAHITMMDAJ-UHFFFAOYSA-N",
    "OFCNXPDARWKPPY-UHFFFAOYSA-N",
    "WTDRDQBEARUVNC-LURJTMIESA-N",
    "TZFNLOMSOLWIDK-JTQLQIEISA-N",
    "KWGRBVOPPLSCSI-WCBMZHEXSA-N",
    "KWGRBVOPPLSCSI-WPRPVWTQSA-N",
    "KPYSYYIEGFHWSV-UHFFFAOYSA-N",
    "JQSHBVHOMNKWFT-DTORHVGOSA-N",
    "AUZONCFQVSMFAP-UHFFFAOYSA-N",
    "VVNCNSJFMMFHPL-VKHMYHEASA-N",
    "PWKSKIMOESPYIA-BYPYZUCNSA-N",
    "XUIIKFGFIJCVMT-LBPRGKRZSA-N",
    "AUYYCJSJGJYCDS-LBPRGKRZSA-N",
    "XGZVUEUWXADBQD-UHFFFAOYSA-L",
    "HKSZLNNOFSGOKW-FYTWVXJKSA-N",
    "DNVXATUJJDPFDM-KRWDZBQOSA-N",
    "UCTWMZQNUQWSLP-VIFPVBQESA-N",
    "SFLSHLFXELFNJZ-QMMMGPOBSA-N",
    "VYFYYTLLBUKUHU-UHFFFAOYSA-N",
    "QZAYGJVTTNCVMB-UHFFFAOYSA-N",
    "NTYJJOPFIAHURM-UHFFFAOYSA-N",
    "DRLFMBDRBRZALE-UHFFFAOYSA-N",
    "APJYDQYYACXCRM-UHFFFAOYSA-N",
    "DZGWFCGJZKJUFP-UHFFFAOYSA-N",
    "BHHGXPLMPWCGHP-UHFFFAOYSA-N",
    "BTCSSZJGUNDROE-UHFFFAOYSA-N",
    "OIPILFWXSMYKGL-UHFFFAOYSA-N",
    "OEYIOHPDSNJKLS-UHFFFAOYSA-N",
    "JYGXADMDTFJGBT-VWUMJDOOSA-N",
    "MFYSYFVPBJMHGN-ZPOLXVRWSA-N",
    "OMFXVFTZEKFJBZ-HJTSIMOOSA-N",
    "PQSUYGKTWSAVDQ-ZVIOFETBSA-N",
    "MUMGGOZAMZWBJJ-DYKIIFRCSA-N",
    "NVKAWKQGWWIWPM-ABEVXSGRSA-N",
    "AEMFNILZOJDQLW-QAGGRKNESA-N",
    "FMGSKLZLMKYGDP-USOAJAOKSA-N",
    "VOXZDWNPVJITMN-ZBRFXRBCSA-N",
    "DNXHEGUUPJUMQT-CBZIJGRNSA-N",
    "PROQIPRRNZUXQM-ZXXIGWHRSA-N",
    "BFPYWIDHMRZLRN-SLHNCBLASA-N",
    "RJKFOVLPORLFTN-LEKSSAKUSA-N",
    "WWYNJERNGUHSAO-XUDSTZEESA-N",
    "VIKNJXKGJWUCNN-XGXHKTLJSA-N",
    "HVYWMOMLDIMFJA-DPAQBDIFSA-N",
    "XEYBRNLFEZDVAW-ARSRFYASSA-N",
    "SNICXCGAKADSCV-JTQLQIEISA-N",
    "ZPUCINDJVBIVPJ-LJISPDSOSA-N",
    "RKUNBYITZUJHSG-PJPHBNEVSA-N",
    "STECJAGHUSJQJN-USLFZFAMSA-N",
    "QMGVPVSNSZLJIA-FVWCLLPLSA-N",
    "QEVHRUUCFGRFIF-MDEJGZGSSA-N",
    "BLGXFZZNTVWLAY-SCYLSFHTSA-N",
    "YBHILYKTIRIUTE-UHFFFAOYSA-N",
    "XQYZDYMELSJDRZ-UHFFFAOYSA-N",
    "VFLDPWHFBUODDF-FCXRPNKRSA-N",
    "LUKBXSAWLPMMSZ-OWOJBTEDSA-N",
    "REFJWTPEDVJJIY-UHFFFAOYSA-N",
    "IYRMWMYZSQPJKC-UHFFFAOYSA-N",
    "TZBJGXHYKVUXJN-UHFFFAOYSA-N",
    "PFTAWBLQPZVEMU-DZGCQCFKSA-N",
    "WMBWREPUVVBILR-WIYYLYMNSA-N",
    "YKPUWZUDDOIDPM-SOFGYWHQSA-N",
    "MWOOGOJBHIARFG-UHFFFAOYSA-N",
    "RRAFCDWBNXTKKO-UHFFFAOYSA-N",
    "MGSRCZKZVOBKFT-UHFFFAOYSA-N",
    "RECUKUPTGUEGMW-UHFFFAOYSA-N",
    "NOOLISFMXDJSKH-KXUCPTDWSA-N",
    "DSSYKIVIOFKYAU-XCBNKYQSSA-N",
    "XMGQYMWWDOXHJM-JTQLQIEISA-N",
    "GRWFGVWFFZKLTI-RKDXNWHRSA-N",
    "GLZPCOQZEFWAFX-JXMROGBWSA-N",
    "CDOSHBSSFJOMGT-UHFFFAOYSA-N",
    "WTEVQBCEXWBHNA-JXMROGBWSA-N",
    "CRDAMVZIKSXKFV-YFVJMOTDSA-N",
    "YYGNTYWPHWGJRM-AAJYLUCBSA-N",
    "OENHQHLEOONYIE-JLTXGRSLSA-N",
    "FPIPGXGPPPQFEQ-OVSJKPMPSA-N",
    "NCYCYZXNIZJOKI-OVSJKPMPSA-N",
    "SHGAZHPCJJPHSC-YCNIQYBTSA-N",
    "CIWBSHSKHKDKBQ-JLAZNSOCSA-N",
    "JZRWCGZRTZMZEH-UHFFFAOYSA-N",
    "AUNGANRZJHBGPY-SCRDCRAPSA-N",
    "PVNIIMVLHYAWGP-UHFFFAOYSA-N",
    "DFPAKSUCGFBDDF-UHFFFAOYSA-N",
    "GHOKWGTUZJEAQD-ZETCQYMHSA-N",
    "LXNHXLLTXMVWPM-UHFFFAOYSA-N",
    "YBJHBAHKTGYVGT-ZKWXMUAHSA-N",
    "OVBPIULPVIDEAO-LBPRGKRZSA-N",
    "QYSXJUFSXHHAJI-YRZJJWOYSA-N",
    "GVJHHUAWPYXKBD-IEOSBIPESA-N",
    "MBWXNTAXLNYFJB-NKFFZRIASA-N",
    "MJVAVZPDRWSRRC-UHFFFAOYSA-N",
    "",
    "NGFMICBWJRZIBI-UJPOAAIJSA-N",
    "LNTHITQWFMADLM-UHFFFAOYSA-N",
    "QAIPRVGONGVQAS-DUXPYHPUSA-N",
    "KSEBMYQBYZTDHS-HWKANZROSA-N",
    "WBYWAXJHAXSJNI-VOTSOKGWSA-N",
    "KJPRLNWUNMBNBZ-QPJJXVBHSA-N",
    "ZYGHJZDHTFUPRJ-UHFFFAOYSA-N",
    "ORHBXUUXSCNDEV-UHFFFAOYSA-N",
    "ZCCUUQDIBDJBTK-UHFFFAOYSA-N",
    "VHBFFQKBGNRLFZ-UHFFFAOYSA-N",
    "OHCQJHSOBUTRHG-KGGHGJDLSA-N",
    "KQNZDYYTLMIZCT-KQPMLPITSA-N",
    "JVTAAEKCZFNVCJ-UHFFFAOYSA-N",
    "KRKNYBCHXYNGOX-UHFFFAOYSA-N",
    "BJEPYKJPYRNKOW-UHFFFAOYSA-N",
    "FEWJPZIEWOKRBE-JCYAYHJZSA-N",
    "IWYDHOAUDWTVEP-UHFFFAOYSA-N",
    "XSQUKJJJFZCRTK-UHFFFAOYSA-N",
    "LEHOTFFKMJEONL-UHFFFAOYSA-N",
    "LRFVTYWOQMYALW-UHFFFAOYSA-N",
    "FDGQSTZJBFJUBT-UHFFFAOYSA-N",
    "CVSVTCORWBXHQV-UHFFFAOYSA-N",
    "XOAAWQZATWQOTB-UHFFFAOYSA-N",
    "RWSXRVCMGQZWBV-WDSKDSINSA-N",
    "OQIQSTLJSLGHID-WNWIJWBNSA-N",
    "ZQPPMHVWECSIRJ-KTKRTIGZSA-N",
    "OYHQOLUKZRVURQ-HZJYTTRNSA-N",
    "YZXBAPSDXZZRGB-DOFZRALJSA-N",
    "IPCSVZSSVZVIGE-UHFFFAOYSA-N",
    "QIQXTHQIDYTFRH-UHFFFAOYSA-N",
    "POULHZVOKOAJMA-UHFFFAOYSA-N",
    "QNAYBMKLOCPYGJ-REOHCLBHSA-N",
    "ODKSFYDXXFIFQN-BYPYZUCNSA-N",
    "DCXYFEDJOCDNAF-REOHCLBHSA-N",
    "CKLJMWTZIZZHCS-REOHCLBHSA-N",
    "XUJNEKJLAYXESH-REOHCLBHSA-N",
    "ZDXPYRJPNDTMRX-VKHMYHEASA-N",
    "WHUUTDBJXJRKMK-VKHMYHEASA-N",
    "DHMQDGOQFOQNFH-UHFFFAOYSA-N",
    "HNDVDQJCIGZPNO-YFKPBYRVSA-N",
    "AGPKZVBTJJNPAG-WHFBIAKZSA-N",
    "ROHFNLRQFUQHCH-YFKPBYRVSA-N",
    "KDXKERNSBIXSRK-YFKPBYRVSA-N",
    "FFEARJCKVFRZRR-BYPYZUCNSA-N",
    "COLNVLDHVKWLRT-QMMMGPOBSA-N",
    "ONIBWKKTOPOVIA-BYPYZUCNSA-N",
    "MTCFGRXMJLQNBG-REOHCLBHSA-N",
    "AYFVYJQAPQTCCC-GBXIJSLDSA-N",
    "QIVBCDIJIAJPQS-VIFPVBQESA-N",
    "OUYCCCASQSFEME-QMMMGPOBSA-N",
    "KZSNJWFQEVHDMF-BYPYZUCNSA-N",
    "AHLPHDHHMVZTML-BYPYZUCNSA-N",
    "RHGKLRLOHDJJDR-BYPYZUCNSA-N",
    "FFFHZYDWPBMWHY-VKHMYHEASA-N",
    "UKAUYVFTDYCKQA-VKHMYHEASA-N",
    "PMMYEEVYMWASQN-DMTCNVIQSA-N",
    "UCMIRNVEIXFBKS-UHFFFAOYSA-N",
    "FSYKKLYZXJSNPZ-UHFFFAOYSA-N",
    "QNAYBMKLOCPYGJ-UWTATZPHSA-N",
    "COLNVLDHVKWLRT-MRVPVSSYSA-N",
    "MTCFGRXMJLQNBG-UWTATZPHSA-N",
    "FUOOLUPWFVMBKG-UHFFFAOYSA-N",
    "QVHJQCGUWFKTSE-YFKPBYRVSA-N",
    "VRPJIFMKZZEXLR-UHFFFAOYSA-N",
    "QWXZOFZKSQXPDC-NSHDSACASA-N",
    "NDKDFTQNXLHCGO-UHFFFAOYSA-N",
    "GFFGJBXGBJISGV-UHFFFAOYSA-N",
    "UYTPUPDQBNUYGX-UHFFFAOYSA-N",
    "OPTASPLRGRRNAP-UHFFFAOYSA-N",
    "RWQNBRDOKXIBIV-UHFFFAOYSA-N",
    "ISAKRJDGNUQOIC-UHFFFAOYSA-N",
    "LRSASMSXMSNRBT-UHFFFAOYSA-N",
    "OIRDTQYFTABQOQ-KQYNXXCUSA-N",
    "NYHBQMYGNKIUIF-UUOKFMHZSA-N",
    "UHDGCWIWMRVCDJ-XVFCMESISA-N",
    "DRTQHJPVMGBUCF-XVFCMESISA-N",
    "IQFYYKKMVGJFEH-XLPZGREQSA-N",
    "OLXZPDWKRNYJJZ-RRKCRQDMSA-N",
    "YKBGVTZYEHREMT-KVQBGUIXSA-N",
    "CKTSBUTUHBMZGZ-SHYZEUOFSA-N",
    "MXHRCPNRJAMMIM-SHYZEUOFSA-N",
    "UGQMRVRMYYASKQ-KQYNXXCUSA-N",
    "WOVKYSAHUYNSMH-RRKCRQDMSA-N",
    "ZKHQWZAMYRWXGA-KQYNXXCUSA-N",
    "XTWYTFMLZFPYCI-KQYNXXCUSA-N",
    "UDMBCSSLTHHNCD-KQYNXXCUSA-N",
    "XKMLYUALXHKNFT-UUOKFMHZSA-N",
    "IVOMOUWHDPKRLL-KQYNXXCUSA-N",
    "ZJUKTBDSGOFHSH-WFMPWKQPSA-N",
    "WQZGKKKJIJFFOK-GASJEMHNSA-N",
    "WQZGKKKJIJFFOK-SVZMEOIVSA-N",
    "WQZGKKKJIJFFOK-QTVWNMPRSA-N",
    "LKDRXBCSQODPBY-VRPWFDPXSA-N",
    "SRBFZHDQGSBBOR-SOOFDHNKSA-N",
    "PDWIQYODPROSQH-PYHARJCCSA-N",
    "SRBFZHDQGSBBOR-IOVATXLUSA-N",
    "SRBFZHDQGSBBOR-HWQSCIPKSA-N",
    "SHZGCJCMOBCMKK-JFNONXLTSA-N",
    "SHZGCJCMOBCMKK-DHVFOXMCSA-N",
    "CZMRCDWAGMRECN-UGDNZRGBSA-N",
    "GUBGYTABKSRVRQ-QKKXKWKRSA-N",
    "GUBGYTABKSRVRQ-PICCSMPSSA-N",
    "HDTRYLNUVZCQOY-LIZSDCNHSA-N",
    "MSWZFWKMSRAUBD-IVMDWMLBSA-N",
    "OVRNDRQMDRJTHS-RTRLPJTCSA-N",
    "AEMOLEFTQBMNLQ-AQKNRBDQSA-N",
    "FBPFZTCFMRRESA-JGWLITMVSA-N",
    "FBPFZTCFMRRESA-KVTDHHQDSA-N",
    "HEBKCHPVOIAQTA-NGQZWQHPSA-N",
    "PEDCQBHIVMGVHV-UHFFFAOYSA-N",
    "XLYOFNOQVPJJNP-UHFFFAOYSA-N",
    "OKKJLVBELUTLKV-UHFFFAOYSA-N",
    "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
    "KFZMGEQAYNKOFK-UHFFFAOYSA-N",
    "BDERNNFJNOPAEC-UHFFFAOYSA-N",
    "LRHPLDYGYMQRHN-UHFFFAOYSA-N",
    "BTANRVKWQNVYAZ-UHFFFAOYSA-N",
    "DKGAVHZHDRPRBM-UHFFFAOYSA-N",
    "CSCPPACGZOOCGX-UHFFFAOYSA-N",
    "ZWEHNKRNPOVVGH-UHFFFAOYSA-N",
    "WEVYAHXRMPXWCK-UHFFFAOYSA-N",
    "YMWUJEATGCHHMB-UHFFFAOYSA-N",
    "HEDRZPFGACZZDS-UHFFFAOYSA-N",
    "HEDRZPFGACZZDS-MICDWDOJSA-N",
    "VZGDMQKNWNREIO-UHFFFAOYSA-N",
    "WSLDOOZREJYCGB-UHFFFAOYSA-N",
    "WYURNTSHIVDZCO-UHFFFAOYSA-N",
    "JWUJQDFVADABEY-UHFFFAOYSA-N",
    "RYHBNJHYFVUHQT-UHFFFAOYSA-N",
    "WNXJIVFYUVYPPR-UHFFFAOYSA-N",
    "RTZKZFJDLAIYFH-UHFFFAOYSA-N",
    "BZLVMXJERCGZMT-UHFFFAOYSA-N",
    "SKTCDJAMAYNROS-UHFFFAOYSA-N",
    "XTHFKEDIFFGKHM-UHFFFAOYSA-N",
    "SBZXBUIDTXKZTM-UHFFFAOYSA-N",
    "ZMXDDKWLCZADIW-UHFFFAOYSA-N",
    "FXHOOIRPVKKKFG-UHFFFAOYSA-N",
    "SECXISVLQFMRJM-UHFFFAOYSA-N",
    "IAZDPXIOMUYVGZ-UHFFFAOYSA-N",
    "IAZDPXIOMUYVGZ-WFGJKAKNSA-N",
    "UHOVQNZJYSORNB-MZWXYZOWSA-N",
    "OKKJLVBELUTLKV-MZCSYVLQSA-N",
    "XLYOFNOQVPJJNP-ZSJDYOACSA-N",
    "CSCPPACGZOOCGX-WFGJKAKNSA-N",
    "WEVYAHXRMPXWCK-FIBGUPNXSA-N",
    "GNOIPBMMFNIUFM-UHFFFAOYSA-N",
    "GUVUOGQBMYCBQP-UHFFFAOYSA-N",
    "HXJUTPCZVOIRIF-UHFFFAOYSA-N",
    "LYGJENNIWJXYER-UHFFFAOYSA-N",
    "XEKOWRVHYACXOJ-UHFFFAOYSA-N",
    "JMMWKPVZQRWMSS-UHFFFAOYSA-N",
    "RUOJZAUFBMNUDX-UHFFFAOYSA-N",
    "VLKZOEOYAKHREP-UHFFFAOYSA-N",
    "OFBQJSOFQDEBGM-UHFFFAOYSA-N",
    "IMNFDUFMRHMDMM-UHFFFAOYSA-N",
    "TVMXDCGIABBOFY-UHFFFAOYSA-N",
    "NHTMVDHEPJAVLT-UHFFFAOYSA-N",
    "XDTMQSROBMDMFD-UHFFFAOYSA-N",
    "RGSFGYAAUTVSQA-UHFFFAOYSA-N",
    "QTBSBXVTEAMEQO-UHFFFAOYSA-N",
    "BDAGIHXWWSANSR-UHFFFAOYSA-N",
    "DTQVDTLACAAQTR-UHFFFAOYSA-N",
    "BYEAHWXPCBROCE-UHFFFAOYSA-N",
    "RHQDFWAXVIIEBN-UHFFFAOYSA-N",
    "LYCAIKOWRPUZTN-UHFFFAOYSA-N",
    "DNIAPMSPPWPWGF-UHFFFAOYSA-N",
    "XNWFRZJHXBZDAG-UHFFFAOYSA-N",
    "QGJOPFRUJISHPQ-UHFFFAOYSA-N",
    "ZHNUHDYFZUAESO-UHFFFAOYSA-N",
    "UHOVQNZJYSORNB-UHFFFAOYSA-N",
    "YXFVVABEGXRONW-UHFFFAOYSA-N",
    "CTQNGGLPUBDAKN-UHFFFAOYSA-N",
    "IVSZLXZYQVIEFR-UHFFFAOYSA-N",
    "URLKBWYHVLBVBO-UHFFFAOYSA-N",
    "AUHZEENZYGFFBQ-UHFFFAOYSA-N",
    "YNQLUTRBYVCPMQ-UHFFFAOYSA-N",
    "RWGFKTVRMDUZSP-UHFFFAOYSA-N",
    "PPBRXRYQALVLMV-UHFFFAOYSA-N",
    "UEXCJVNBTNXOEH-UHFFFAOYSA-N",
    "PJANXHGTPQOBST-VAWYXSNFSA-N",
    "PJANXHGTPQOBST-QXMHVHEDSA-N",
    "JRXXLCKWQFKACW-UHFFFAOYSA-N",
    "ZUOUZKKEUPVFJK-UHFFFAOYSA-N",
    "CZZYITDELCSZES-UHFFFAOYSA-N",
    "AAAQKTZKLRYKHR-UHFFFAOYSA-N",
    "ISWSIDIOOBJBQZ-UHFFFAOYSA-N",
    "PAYRUJLWNCNPSJ-UHFFFAOYSA-N",
    "RDOXTESZEPMUJZ-UHFFFAOYSA-N",
    "WPYMKLBDIGXBTP-UHFFFAOYSA-N",
    "HUMNYLRZRPPJDN-UHFFFAOYSA-N",
    "WVDDGKGOMKODPV-UHFFFAOYSA-N",
    "JFDZBHWFFUWGJE-UHFFFAOYSA-N",
    "KXDAEFPNCMNJSK-UHFFFAOYSA-N",
    "KWOLFJPFCHCOCG-UHFFFAOYSA-N",
    "RWCCWEUUXYIKHB-UHFFFAOYSA-N",
    "LQNUZADURLCDLV-UHFFFAOYSA-N",
    "PYLWMHQQBFSUBP-UHFFFAOYSA-N",
    "MVPPADPHJFYWMZ-UHFFFAOYSA-N",
    "QARVLSVVCXYDNA-UHFFFAOYSA-N",
    "SNHMUERNLJLMHN-UHFFFAOYSA-N",
    "RFFLAFLAYFXFSW-UHFFFAOYSA-N",
    "OCJBOOLMMGQPQU-UHFFFAOYSA-N",
    "QJPJQTDYNZXKQF-UHFFFAOYSA-N",
    "SYSZENVIJHPFNL-UHFFFAOYSA-N",
    "ZBTMRBYMKUEVEU-UHFFFAOYSA-N",
    "UDHAWRUAECEBHC-UHFFFAOYSA-N",
    "ZRYZBQLXDKPBDU-UHFFFAOYSA-N",
    "BTJIUGUIPKRLHP-UHFFFAOYSA-N",
    "TYMLOMAKGOJONV-UHFFFAOYSA-N",
    "ALYNCZNDIQEVRV-UHFFFAOYSA-N",
    "ZRSNZINYAWTAHE-UHFFFAOYSA-N",
    "HXITXNWTGFUOAU-UHFFFAOYSA-N",
    "VOAAEKKFGLPLLU-UHFFFAOYSA-N",
    "RHDYQUZYHZWTCI-UHFFFAOYSA-N",
    "GETTZEONDQJALK-UHFFFAOYSA-N",
    "QWVGKYWNOKOFNN-UHFFFAOYSA-N",
    "RLSSMJSEOOYNOY-UHFFFAOYSA-N",
    "IWDCLRJOBJJRNH-UHFFFAOYSA-N",
    "YCIMNLLNPGFGHC-UHFFFAOYSA-N",
    "GHMLBKRAJCXXBS-UHFFFAOYSA-N",
    "QIGBRXMKCJKVMJ-UHFFFAOYSA-N",
    "WQGWDDDVZFFDIG-UHFFFAOYSA-N",
    "QCDYQQDYXPDABM-UHFFFAOYSA-N",
    "AZQWKYJCGOJGHM-UHFFFAOYSA-N",
    "NLZUEZXRPGMBCV-UHFFFAOYSA-N",
    "IISBACLAFKSPIT-UHFFFAOYSA-N",
    "XNGIFLGASWRNHJ-UHFFFAOYSA-N",
    "KKEYFWRCBNTPAC-UHFFFAOYSA-N",
    "QQVIHTHCMHWDBS-UHFFFAOYSA-N",
    "LGRFSURHDFAFJT-UHFFFAOYSA-N",
    "XKJCHHZQLQNZHY-UHFFFAOYSA-N",
    "GEYOCULIXLDCMW-UHFFFAOYSA-N",
    "CBCKQZAAMUWICA-UHFFFAOYSA-N",
    "DMBHHRLKUKUOEG-UHFFFAOYSA-N",
    "ODHXBMXNKOYIBV-UHFFFAOYSA-N",
    "JLTDJTHDQAWBAV-UHFFFAOYSA-N",
    "WGQKYBSKWIADBV-UHFFFAOYSA-N",
    "RMVRSNDYEFQCLF-UHFFFAOYSA-N",
    "USIUVYZYUHIAEV-UHFFFAOYSA-N",
    "HNKJADCVZUBCPG-UHFFFAOYSA-N",
    "SRSXLGNVWSONIS-UHFFFAOYSA-N",
    "OXNIZHLAWKMVMX-UHFFFAOYSA-N",
    "SPSSULHKWOKEEL-UHFFFAOYSA-N",
    "QPJVMBTYPHYUOC-UHFFFAOYSA-N",
    "WLJVXDMOQOGPHL-UHFFFAOYSA-N",
    "SQNZJJAZBFDUTD-UHFFFAOYSA-N",
    "ZQBFAOFFOQMSGJ-UHFFFAOYSA-N",
    "YUWFEBAXEOLKSG-UHFFFAOYSA-N",
    "UFWIBTONFRDIAS-UHFFFAOYSA-N",
    "MWPLVEDNUUSJAV-UHFFFAOYSA-N",
    "YNPNZTXNASCQKK-UHFFFAOYSA-N",
    "BBEAQIROQSPTKN-UHFFFAOYSA-N",
    "WDECIBYCCFPHNR-UHFFFAOYSA-N",
    "SLGBZMMZGDRARJ-UHFFFAOYSA-N",
    "CSHWQDPOILHKBI-UHFFFAOYSA-N",
    "VPUGDVKSAQVFFS-UHFFFAOYSA-N",
    "IFLREYGFSNHWGE-UHFFFAOYSA-N",
    "SLIUAWYAILUBJU-UHFFFAOYSA-N",
    "GVEPBJHOBDJJJI-UHFFFAOYSA-N",
    "HXGDTGSAIMULJN-UHFFFAOYSA-N",
    "CWRYPZZKDGJXCA-UHFFFAOYSA-N",
    "NIHNNTQXNPWCJQ-UHFFFAOYSA-N",
    "YLQWCDOCJODRMT-UHFFFAOYSA-N",
    "RZVHIXYEVGDQDX-UHFFFAOYSA-N",
    "FMMWHPNWAFZXNH-UHFFFAOYSA-N",
    "PQNFLJBBNBOBRQ-UHFFFAOYSA-N",
    "YBYIRNPNPLQARY-UHFFFAOYSA-N",
    "CXWXQJXEFPUFDZ-UHFFFAOYSA-N",
    "NNBZCPXTIHJBJL-UHFFFAOYSA-N",
    "CUFNKYGDVFVPHO-UHFFFAOYSA-N",
    "KJCVRFUGPWSIIH-UHFFFAOYSA-N",
    "JWAZRIHNYRIHIV-UHFFFAOYSA-N",
    "PPTXVXKCQZKFBN-UHFFFAOYSA-N",
    "ORILYTVJVMAKLC-UHFFFAOYSA-N",
    "UMRZSTCPUPJPOJ-UHFFFAOYSA-N",
    "JFNLZVQOOSMTJK-KNVOCYPGSA-N",
    "TXWRERCHRDBNLG-UHFFFAOYSA-N",
    "GPRLTFBKWDERLU-UHFFFAOYSA-N",
    "MKCBRYIXFFGIKN-UHFFFAOYSA-N",
    "JUJWROOIHBZHMG-UHFFFAOYSA-N",
    "CZPWVGJYEJSRLH-UHFFFAOYSA-N",
    "KYQCOXFCLRTKLS-UHFFFAOYSA-N",
    "PBMFSQRYOILNGV-UHFFFAOYSA-N",
    "JIHQDMXYYFUGFV-UHFFFAOYSA-N",
    "HTJMXYRLEDBSLT-UHFFFAOYSA-N",
    "KAESVJOAVNADME-UHFFFAOYSA-N",
    "YLQBMQCUIZJEEH-UHFFFAOYSA-N",
    "YTPLMLYBLZKORZ-UHFFFAOYSA-N",
    "MABNMNVCOAICNO-UHFFFAOYSA-N",
    "RAXXELZNTBOGNW-UHFFFAOYSA-N",
    "WTKZEGDFNFYCGP-UHFFFAOYSA-N",
    "ZCQWOFVYLHDMMC-UHFFFAOYSA-N",
    "CTAPFRYPJLPFDF-UHFFFAOYSA-N",
    "FZWLAAWBMGSTSO-UHFFFAOYSA-N",
    "ZLTPDFXIESTBQG-UHFFFAOYSA-N",
    "NSPMIYGKQJPBQR-UHFFFAOYSA-N",
    "QWENRTYMTSOGBR-UHFFFAOYSA-N",
    "KJUGUADJHNHALS-UHFFFAOYSA-N",
    "SIKJAQJRHWYJAI-UHFFFAOYSA-N",
    "GWVMLCQWXVFZCN-UHFFFAOYSA-N",
    "LPAGFVYQRIESJQ-UHFFFAOYSA-N",
    "BAXOFTOLAUCFNW-UHFFFAOYSA-N",
    "HYZJCKYKOHLVJF-UHFFFAOYSA-N",
    "QRUDEWIWKLJBPS-UHFFFAOYSA-N",
    "IANQTJSKSUMEQM-UHFFFAOYSA-N",
    "FCEHBMOGCRZNNI-UHFFFAOYSA-N",
    "BCMCBBGGLRIHSE-UHFFFAOYSA-N",
    "IOJUPLGTWVMSFF-UHFFFAOYSA-N",
    "SMWDFEZZVXVKRB-UHFFFAOYSA-N",
    "AWJUIBRHMBBTKR-UHFFFAOYSA-N",
    "XSCHRSMBECNVNS-UHFFFAOYSA-N",
    "JWVCLYRUEFBMGU-UHFFFAOYSA-N",
    "WCZVZNOTHYJIEI-UHFFFAOYSA-N",
    "LFSXCDWNBUNEEM-UHFFFAOYSA-N",
    "FLBAYUMRQUHISI-UHFFFAOYSA-N",
    "KDCGOANMDULRCW-UHFFFAOYSA-N",
    "CPNGPNLZQNNVQM-UHFFFAOYSA-N",
    "UJOBWOGCFQCDNV-UHFFFAOYSA-N",
    "DZBUGLKDJFMEHC-UHFFFAOYSA-N",
    "PCNDJXKNXGMECE-UHFFFAOYSA-N",
    "WJFKNYWRSNBZNX-UHFFFAOYSA-N",
    "TZMSYXZUNZXBOL-UHFFFAOYSA-N",
    "TXCDCPKCNAJMEE-UHFFFAOYSA-N",
    "IYYZUPMFVPLQIF-UHFFFAOYSA-N",
    "GJCOSYZMQJWQCA-UHFFFAOYSA-N",
    "JNELGWHKGNBSMD-UHFFFAOYSA-N",
    "OTAFHZMPRISVEM-UHFFFAOYSA-N",
    "VZWXIQHBIQLMPN-UHFFFAOYSA-N",
    "DGEZNRSVGBDHLK-UHFFFAOYSA-N",
    "ROFVEXUMMXZLPA-UHFFFAOYSA-N",
    "MWVTWFVJZLCBMC-UHFFFAOYSA-N",
    "DRGAZIDRYFYHIJ-UHFFFAOYSA-N",
    "TXNLQUKVUJITMX-UHFFFAOYSA-N",
    "OISVCGZHLKNMSJ-UHFFFAOYSA-N",
    "BWZVCCNYKMEVEX-UHFFFAOYSA-N",
    "BSKHPKMHTQYZBB-UHFFFAOYSA-N",
    "FKNQCJSGGFJEIZ-UHFFFAOYSA-N",
    "ILVXOBCQQYKLDS-UHFFFAOYSA-N",
    "UBQKCCHYAOITMY-UHFFFAOYSA-N",
    "NQRYJNQNLNOLGT-UHFFFAOYSA-N",
    "GLUUGHFHXGJENI-UHFFFAOYSA-N",
    "YNAVUWVOSKDBBP-UHFFFAOYSA-N",
    "BRNULMACUQOKMR-UHFFFAOYSA-N",
    "RWRDLPDLKQPQOW-UHFFFAOYSA-N",
    "HONIICLYMWZJFZ-UHFFFAOYSA-N",
    "NOWKCMXCCJGMRR-UHFFFAOYSA-N",
    "AHHWIHXENZJRFG-UHFFFAOYSA-N",
    "IAYPIBMASNFSPL-UHFFFAOYSA-N",
    "GOOHAUXETOMSMM-UHFFFAOYSA-N",
    "BRLQWZUYTZBJKN-UHFFFAOYSA-N",
    "AWMVMTVKBNGEAK-UHFFFAOYSA-N",
    "DHXVGJBLRPWPCS-UHFFFAOYSA-N",
    "BUDQDWGNQVEFAC-UHFFFAOYSA-N",
    "RAOIDOHSFRTOEL-UHFFFAOYSA-N",
    "ZSIQJIWKELUFRJ-UHFFFAOYSA-N",
    "SBYHFKPVCBCYGV-UHFFFAOYSA-N",
    "XLRPYZSEQKXZAA-OCAPTIKFSA-N",
    "JZRYQZJSTWVBBD-UHFFFAOYSA-N",
    "JDSHMPZPIAZGSV-UHFFFAOYSA-N",
    "WJRBRSLFGCUECM-UHFFFAOYSA-N",
    "HNYOPLTXPVRDBG-UHFFFAOYSA-N",
    "KZNICNPSHKQLFF-UHFFFAOYSA-N",
    "PEEHTFAAVSWFBL-UHFFFAOYSA-N",
    "NQTADLQHYWFPDB-UHFFFAOYSA-N",
    "YEJRWHAVMIAJKC-UHFFFAOYSA-N",
    "JBKVHLHDHHXQEQ-UHFFFAOYSA-N",
    "HNJBEVLQSNELDL-UHFFFAOYSA-N",
    "WSFSSNUMVMOOMR-UHFFFAOYSA-N",
    "IKHGUXGNUITLKF-UHFFFAOYSA-N",
    "NBBJYMSMWIIQGU-UHFFFAOYSA-N",
    "AMIMRNSIRUDHCM-UHFFFAOYSA-N",
    "FJJYHTVHBVXEEQ-UHFFFAOYSA-N",
    "HGINCPLSRVDWNT-UHFFFAOYSA-N",
    "LEQAOMBKQFMDFZ-UHFFFAOYSA-N",
    "SXRSQZLOMIGNAQ-UHFFFAOYSA-N",
    "HYBBIBNJHNGZAN-UHFFFAOYSA-N",
    "VNWKTOKETHGBQD-UHFFFAOYSA-N",
    "OTMSDBZUPAUEDD-UHFFFAOYSA-N",
    "ATUOYWHBWRKTHZ-UHFFFAOYSA-N",
    "IJDNQMDRQITEOD-UHFFFAOYSA-N",
    "NNPPMTNAJDCUHE-UHFFFAOYSA-N",
    "CRSOQBOWXPBRES-UHFFFAOYSA-N",
    "VGGSQFUCUMXWEO-UHFFFAOYSA-N",
    "QQONPFPTGQHPMA-UHFFFAOYSA-N",
    "VQTUBCCKSQIDNK-UHFFFAOYSA-N",
    "RRHGJUQNOFWUDK-UHFFFAOYSA-N",
    "KAKZBPTYRLMSJV-UHFFFAOYSA-N",
    "HSFWRNGVRCDJHI-UHFFFAOYSA-N",
    "LVZWSLJZHVFIQJ-UHFFFAOYSA-N",
    "PMPVIKIVABFJJI-UHFFFAOYSA-N",
    "HGCIXCUEYOPUTN-UHFFFAOYSA-N",
    "ZSWFCLXCOIISFI-UHFFFAOYSA-N",
    "VYXHVRARDIDEHS-QGTKBVGQSA-N",
    "KDUIUFJBNGTBMD-DLMDZQPMSA-N",
    "JHIVVAPYMSGYDF-UHFFFAOYSA-N",
    "BGTOWKSIORTVQH-UHFFFAOYSA-N",
    "FWFSEYBSWVRWGL-UHFFFAOYSA-N",
    "HJSLFCCWAKVHIW-UHFFFAOYSA-N",
    "FUSUHKVFWTUUBE-UHFFFAOYSA-N",
    "YRKCREAYFQTBPV-UHFFFAOYSA-N",
    "QSJXEFYPDANLFS-UHFFFAOYSA-N",
    "WURBFLDFSFBTLW-UHFFFAOYSA-N",
    "ISAOCJYIOMOJEB-UHFFFAOYSA-N",
    "DQFBYFPFKXHELB-VAWYXSNFSA-N",
    "WMKGGPCROCCUDY-PHEQNACWSA-N",
    "XBDQKXXYIPTUBI-UHFFFAOYSA-N",
    "FERIUCNNQQJTOY-UHFFFAOYSA-N",
    "IUGYQRQAERSCNH-UHFFFAOYSA-N",
    "NIXOWILDQLNWCW-UHFFFAOYSA-N",
    "CERQOIWHTDAKMF-UHFFFAOYSA-N",
    "UORVCLMRJXCDCP-UHFFFAOYSA-N",
    "MUBZPKHOEPUJKR-UHFFFAOYSA-N",
    "OFOBLEOULBTSOW-UHFFFAOYSA-N",
    "KDYFGRWQOYBRFD-UHFFFAOYSA-N",
    "JFCQEDHGNNZCLN-UHFFFAOYSA-N",
    "WNLRTRBMVRJNCN-UHFFFAOYSA-N",
    "VZCYOOQTPOCHFL-UPHRSURJSA-N",
    "VZCYOOQTPOCHFL-OWOJBTEDSA-N",
    "LCTONWCANYUPML-UHFFFAOYSA-N",
    "AEMRFAOFKBGASW-UHFFFAOYSA-N",
    "HHLFWLYXYJOTON-UHFFFAOYSA-N",
    "JOOXCMJARBKPKM-UHFFFAOYSA-N",
    "GXHFUVWIGNLZSC-UHFFFAOYSA-N",
    "FOCAUTSVDIKZOP-UHFFFAOYSA-N",
    "FPYJFEHAWHCUMM-UHFFFAOYSA-N",
    "RINCXYDBBGOEEQ-UHFFFAOYSA-N",
    "XYIBRDXRRQCHLP-UHFFFAOYSA-N",
    "IYXGSMUGOJNHAZ-UHFFFAOYSA-N",
    "BAPJBEWLBFYGME-UHFFFAOYSA-N",
    "VVQNEPGJFQJSBK-UHFFFAOYSA-N",
    "VHILMKFSCRWWIJ-UHFFFAOYSA-N",
    "YVPJCJLMRRTDMQ-UHFFFAOYSA-N",
    "RIFGWPKJUGCATF-UHFFFAOYSA-N",
    "NLHHRLWOUZZQLW-UHFFFAOYSA-N",
    "CUONGYYJJVDODC-UHFFFAOYSA-N",
    "XXROGKLTLUQVRX-UHFFFAOYSA-N",
    "TVDSBUOJIPERQY-UHFFFAOYSA-N",
    "BHELZAPQIKSEDF-UHFFFAOYSA-N",
    "YORCIIVHUBAYBQ-UHFFFAOYSA-N",
    "AGEZXYOZHKGVCM-UHFFFAOYSA-N",
    "KCXMKQUNVWSEMD-UHFFFAOYSA-N",
    "INQOMBQAUSQDDS-UHFFFAOYSA-N",
    "HVTICUPFWKNHNG-UHFFFAOYSA-N",
    "RDHPKYGYEGBMSE-UHFFFAOYSA-N",
    "NZZFYRREKKOMAT-UHFFFAOYSA-N",
    "OKJPEAGHQZHRQV-UHFFFAOYSA-N",
    "DIKBFYAXUHHXCS-UHFFFAOYSA-N",
    "BAVYZALUXZFZLV-UHFFFAOYSA-N",
    "ROSDSFDQCJNGOL-UHFFFAOYSA-N",
    "HPNMFZURTQLUMO-UHFFFAOYSA-N",
    "UAOMVDZJSHZZME-UHFFFAOYSA-N",
    "YBRBMKDOPFTVDT-UHFFFAOYSA-N",
    "PAFZNILMFXTMIY-UHFFFAOYSA-N",
    "PIICEJLVQHRZGT-UHFFFAOYSA-N",
    "HZAXFHJVJLSVMW-UHFFFAOYSA-N",
    "KIDHWZJUCRJVML-UHFFFAOYSA-N",
    "VHRGRCVQAFMJIZ-UHFFFAOYSA-N",
    "PFNFFQXMRSDOHW-UHFFFAOYSA-N",
    "ATHGHQPFGPMSJY-UHFFFAOYSA-N",
    "AVXURJPOCDRRFD-UHFFFAOYSA-N",
    "OAKJQQAXSVQMHS-UHFFFAOYSA-N",
    "HKOOXMFOFWEVGF-UHFFFAOYSA-N",
    "HORQAOAYAYGIBM-UHFFFAOYSA-N",
    "DLFVBJFMPXGRIB-UHFFFAOYSA-N",
    "UMGDCJDMYOKAJW-UHFFFAOYSA-N",
    "ZRALSGWEFCBTJO-UHFFFAOYSA-N",
    "FZERHIULMFGESH-UHFFFAOYSA-N",
    "DGVVWUTYPXICAM-UHFFFAOYSA-N",
    "VHJLVAABSRFDPM-IMJSIDKUSA-N",
    "VYMPLPIFKRHAAC-UHFFFAOYSA-N",
    "ZJLMKPKYJBQJNH-UHFFFAOYSA-N",
    "QMMFVYPAHWMCMS-UHFFFAOYSA-N",
    "KCXVZYZYPLLWCC-UHFFFAOYSA-N",
    "WXZMFSXDPGVJKK-UHFFFAOYSA-N",
    "XEZNGIUYQVAUSS-UHFFFAOYSA-N",
    "VFTFKUDGYRBSAL-UHFFFAOYSA-N",
    "GNBHRKFJIUUOQI-UHFFFAOYSA-N",
    "PYWVYCXTNDRMGF-UHFFFAOYSA-N",
    "VOFUROIFQGPCGE-UHFFFAOYSA-N",
    "CXKWCBBOMKCUKX-UHFFFAOYSA-M",
    "KJFMBFZCATUALV-UHFFFAOYSA-N",
    "DMLAVOWQYNRWNQ-UHFFFAOYSA-N",
    "XMWRBQBLMFGWIX-UHFFFAOYSA-N",
    "DYHSDKLCOJIUFX-UHFFFAOYSA-N",
    "IRXSLJNXXZKURP-UHFFFAOYSA-N",
    "WMSUFWLPZLCIHP-UHFFFAOYSA-N",
    "HSDAJNMJOMSNEV-UHFFFAOYSA-N",
    "LJCZNYWLQZZIOS-UHFFFAOYSA-N",
    "FKBFHOSFPRWJNV-UHFFFAOYSA-N",
    "BSKUEERROYGAFF-UHFFFAOYSA-N",
    "JKEKMBGUVUKMQB-UHFFFAOYSA-N",
    "VIAFLMPQBHAMLI-UHFFFAOYSA-N",
    "LMDZBCPBFSXMTL-UHFFFAOYSA-N",
    "FPQQSJJWHUJYPU-UHFFFAOYSA-N",
    "QOSSAOTZNIDXMA-UHFFFAOYSA-N",
    "BDNKZNFMNDZQMI-UHFFFAOYSA-N",
    "ASOKPJOREAFHNY-UHFFFAOYSA-N",
    "FPIRBHDGWMWJEP-UHFFFAOYSA-N",
    "PFKFTWBEEFSNDU-UHFFFAOYSA-N",
    "VHYFNPMBLIVWCW-UHFFFAOYSA-N",
    "JGFZNNIVVJXRND-UHFFFAOYSA-N",
    "ZMANZCXQSJIPKH-UHFFFAOYSA-N",
    "GETQZCLCWQTVFV-UHFFFAOYSA-N",
    "GQHTUMJGOHRCHB-UHFFFAOYSA-N",
    "SGUVLZREKBPKCE-UHFFFAOYSA-N",
    "IMNIMPAHZVJRPE-UHFFFAOYSA-N",
    "KYVBNYUBXIEUFW-UHFFFAOYSA-N",
    "FVKFHMNJTHKMRX-UHFFFAOYSA-N",
    "SJRJJKPEHAURKC-UHFFFAOYSA-N",
    "LFTLOKWAGJYHHR-UHFFFAOYSA-N",
    "KWYHDKDOAIKMQN-UHFFFAOYSA-N",
    "GJFNRSDCSTVPCJ-UHFFFAOYSA-N",
    "ZCSHNCUQKCANBX-UHFFFAOYSA-N",
    "MZRVEZGGRBJDDB-UHFFFAOYSA-N",
    "BKDLGMUIXWPYGD-UHFFFAOYSA-N",
    "DVSDBMFJEQPWNO-UHFFFAOYSA-N",
    "NHKJPPKXDNZFBJ-UHFFFAOYSA-N",
    "YNESATAKKCNGOF-UHFFFAOYSA-N",
    "WRIKHQLVHPKCJU-UHFFFAOYSA-N",
    "IUBQJLUDMLPAGT-UHFFFAOYSA-N",
    "FFUAGWLWBBFQJT-UHFFFAOYSA-N",
    "YOQDYZUWIQVZSF-UHFFFAOYSA-N",
    "UUKMSDRCXNLYOO-UHFFFAOYSA-N",
    "CVDUGUOQTVTBJH-UHFFFAOYSA-N",
    "HHYFEYBWNZJVFQ-UHFFFAOYSA-N",
    "OCZDCIYGECBNKL-UHFFFAOYSA-N",
    "AZWXAPCAJCYGIA-UHFFFAOYSA-N",
    "BZKBCQXYZZXSCO-UHFFFAOYSA-N",
    "HEMHJVSKTPXQMS-UHFFFAOYSA-M",
    "KWYUFKZDYYNOTN-UHFFFAOYSA-M",
    "WMFOQBRAJBCJND-UHFFFAOYSA-M",
    "WQDUMFSSJAZKTM-UHFFFAOYSA-N",
    "QDRKDTQENPPHOJ-UHFFFAOYSA-N",
    "LPNYRYFBWFDTMA-UHFFFAOYSA-N",
    "MFRIHAYPQRLWNB-UHFFFAOYSA-N",
    "CDBYLPFSWZWCQE-UHFFFAOYSA-L",
    "BWHMMNNQKKPAPP-UHFFFAOYSA-L",
    "FJDQFPXHSGXQBY-UHFFFAOYSA-L",
    "UIIMBOGNXHQVGW-UHFFFAOYSA-M",
    "VMHLLURERBWHNL-UHFFFAOYSA-M",
    "SCVFZCLFOSHCOH-UHFFFAOYSA-M",
    "USFZMSVCRYTOJT-UHFFFAOYSA-N",
    "NLXLAEXVIDQMFP-UHFFFAOYSA-N",
    "FAPWRFPIFSIZLT-UHFFFAOYSA-M",
    "PXIPVTKHYLBLMZ-UHFFFAOYSA-N",
    "MNWBNISUBARLIT-UHFFFAOYSA-N",
    "NNFCIKHAZHQZJG-UHFFFAOYSA-N",
    "FVAUCKIRQBBSSJ-UHFFFAOYSA-M",
    "NLKNQRATVPKPDG-UHFFFAOYSA-M",
    "LPXPTNMVRIOKMN-UHFFFAOYSA-M",
    "PMZURENOXWZQFD-UHFFFAOYSA-L",
    "CSNNHWWHGAXBCP-UHFFFAOYSA-L",
    "LWIHDJKSTIGBAC-UHFFFAOYSA-K",
    "XJHCXCQVJFPJIK-UHFFFAOYSA-M",
    "NROKBHXJSPEDAR-UHFFFAOYSA-M",
    "VZJVWSHVAAUDKD-UHFFFAOYSA-N",
    "MHAJPDPJQMAIIY-UHFFFAOYSA-N",
    "VEXZGXHMUGYJMC-UHFFFAOYSA-N",
    "CPELXLSAUQHCOX-UHFFFAOYSA-N",
    "QAOWNCQODCNURD-UHFFFAOYSA-N",
    "GRYLNZFGIOXLOG-UHFFFAOYSA-N",
    "NBIIXXVUZAFLBC-UHFFFAOYSA-N",
    "QGZKDVFQNNGYKY-UHFFFAOYSA-N",
    "UGFAIRIUMAVXCW-UHFFFAOYSA-N",
    "CURLTUGMZLYLDI-UHFFFAOYSA-N",
    "GDTBXPJZTBHREO-UHFFFAOYSA-N",
    "PNDPGZBMCMUPRI-UHFFFAOYSA-N",
    "KZBUYRJDOAKODT-UHFFFAOYSA-N",
    "UFHFLCQGNIYNRP-UHFFFAOYSA-N",
    "IJGRMHOSHXDMSA-UHFFFAOYSA-N",
    "MYMOFIZGZYHOMD-UHFFFAOYSA-N",
    "CBENFWSGALASAD-UHFFFAOYSA-N",
    "NKLCNNUWBJBICK-UHFFFAOYSA-N",
    "CQMJEZQEVXQEJB-UHFFFAOYSA-N",
    "ZBIKORITPGTTGI-UHFFFAOYSA-N",
    "PEZNEXFPRSOYPL-UHFFFAOYSA-N",
    "JYJVVHFRSFVEJM-UHFFFAOYSA-N",
    "NHQDETIJWKXCTC-UHFFFAOYSA-N",
    "CIHOLLKRGTVIJN-UHFFFAOYSA-N",
    "OMPJBNCRMGITSC-UHFFFAOYSA-N",
    "HZNVUJQVZSTENZ-UHFFFAOYSA-N",
    "UGNWTBMOAKPKBL-UHFFFAOYSA-N",
    "LEHBURLTIWGHEM-UHFFFAOYSA-N",
    "VUVGYHUDAICLFK-UHFFFAOYSA-N",
    "PCLIMKBDDGJMGD-UHFFFAOYSA-N",
    "JRNVZBWKYDBUCA-UHFFFAOYSA-N",
    "LQZMLBORDGWNPD-UHFFFAOYSA-N",
    "RLKHFSNWQCZBDC-UHFFFAOYSA-N",
    "TXRPHPUGYLSHCX-UHFFFAOYSA-N",
    "CSJLBAMHHLJAAS-UHFFFAOYSA-N",
    "YYROPELSRYBVMQ-UHFFFAOYSA-N",
    "JOXIMZWYDAKGHI-UHFFFAOYSA-N",
    "QARBMVPHQWIHKH-UHFFFAOYSA-N",
    "AFVFQIVMOAPDHO-UHFFFAOYSA-N",
    "WJKHJLXJJJATHN-UHFFFAOYSA-N",
    "ITMCEJHCFYSIIV-UHFFFAOYSA-N",
    "JXRGUPLJCCDGKG-UHFFFAOYSA-N",
    "DIOHEXPTUTVCNX-UHFFFAOYSA-N",
    "FTVLMFQEYACZNP-UHFFFAOYSA-N",
    "MIOPJNTWMNEORI-GMSGAONNSA-N",
    "ZDYVRSLAEXCVBX-UHFFFAOYSA-N",
    "IJOOHPMOJXWVHK-UHFFFAOYSA-N",
    "BCNZYOJHNLTNEZ-UHFFFAOYSA-N",
    "DCFKHNIGBAHNSS-UHFFFAOYSA-N",
    "KQIADDMXRMTWHZ-UHFFFAOYSA-N",
    "MHYGQXWCZAYSLJ-UHFFFAOYSA-N",
    "CWMFRHBXRUITQE-UHFFFAOYSA-N",
    "ONDSBJMLAHVLMI-UHFFFAOYSA-N",
    "LEIMLDGFXIOXMT-UHFFFAOYSA-N",
    "MWKJTNBSKNUMFN-UHFFFAOYSA-N",
    "CZDYPVPMEAXLPK-UHFFFAOYSA-N",
    "AQRLNPVMDITEJU-UHFFFAOYSA-N",
    "YDJXDYKQMRNUSA-UHFFFAOYSA-N",
    "FPGGTKZVZWFYPV-UHFFFAOYSA-M",
    "JRMUNVKIHCOMHV-UHFFFAOYSA-M",
    "DPKBAXPHAYBPRL-UHFFFAOYSA-M",
    "XJUZRXYOEPSWMB-UHFFFAOYSA-N",
    "BIAAQBNMRITRDV-UHFFFAOYSA-N",
    "BPXKZEMBEZGUAH-UHFFFAOYSA-N",
    "JBWKIWSBJXDJDT-UHFFFAOYSA-N",
    "MOHYOXXOKFQHDC-UHFFFAOYSA-N",
    "WFDIJRYMOXRFFG-UHFFFAOYSA-N",
    "WETWJCDKMRHUPV-UHFFFAOYSA-N",
    "PASDCCFISLVPSO-UHFFFAOYSA-N",
    "JVSFQJZRHXAUGT-UHFFFAOYSA-N",
    "QAEDZJGFFMLHHQ-UHFFFAOYSA-N",
    "CTSLXHKWHWQRSH-UHFFFAOYSA-N",
    "FYSNRJHAOHDILO-UHFFFAOYSA-N",
    "XHXFXVLFKHQFAL-UHFFFAOYSA-N",
    "FAIAAWCVCHQXDN-UHFFFAOYSA-N",
    "IPNPIHIZVLFAFP-UHFFFAOYSA-N",
    "UCPYLLCMEDAXFR-UHFFFAOYSA-N",
    "YGYAWVDWMABLBF-UHFFFAOYSA-N",
    "ILAHWRKJUDSMFH-UHFFFAOYSA-N",
    "KZMGYPLQYOPHEL-UHFFFAOYSA-N",
    "RMCYTHFAWCWRFA-UHFFFAOYSA-N",
    "RMHDLBZYPISZOI-UHFFFAOYSA-N",
    "FEJUGLKDZJDVFY-UHFFFAOYSA-N",
    "UCFSYHMCKWNKAH-UHFFFAOYSA-N",
    "IPWKHHSGDUIRAH-UHFFFAOYSA-N",
    "IVDFJHOHABJVEH-UHFFFAOYSA-N",
    "VSCWAEJMTAWNJL-UHFFFAOYSA-K",
    "XJDNKRIXUMDJCW-UHFFFAOYSA-J",
    "VXUYXOFXAQZZMF-UHFFFAOYSA-N",
    "JIAARYAFYJHUJI-UHFFFAOYSA-L",
    "HQWPLXHWEZZGKY-UHFFFAOYSA-N",
    "DBGVGMSCBYYSLD-UHFFFAOYSA-N",
    "GCTFWCDSFPMHHS-UHFFFAOYSA-M",
    "AVFUHBJCUUTGCD-UHFFFAOYSA-M",
    "ANRQGKOBLBYXFM-UHFFFAOYSA-M",
    "YXHKONLOYHBTNS-UHFFFAOYSA-N",
    "FAMRKDQNMBBFBR-BQYQJAHWSA-N",
    "VVWRJUBEIPHGQF-MDZDMXLPSA-N",
    "SORGEQQSQGNZFI-UHFFFAOYSA-N",
    "CFHGBZLNZZVTAY-UHFFFAOYSA-N",
    "YSHOWEKUVWPFNR-UHFFFAOYSA-N",
    "GKYFQRQKPYPLGJ-UHFFFAOYSA-N",
    "OIRDBPQYVWXNSJ-UHFFFAOYSA-N",
    "VAYGXNSJCAHWJZ-UHFFFAOYSA-N",
    "PYOKUURKVVELLB-UHFFFAOYSA-N",
    "GKASDNZWUGIAMG-UHFFFAOYSA-N",
    "KRKPYFLIYNGWTE-UHFFFAOYSA-N",
    "ICGLPKIVTVWCFT-UHFFFAOYSA-N",
    "BGJSXRVXTHVRSN-UHFFFAOYSA-N",
    "VKYKSIONXSXAKP-UHFFFAOYSA-N",
    "OZAIFHULBGXAKX-UHFFFAOYSA-N",
    "QYTDEUPAUMOIOP-UHFFFAOYSA-N",
    "RKMGAJGJIURJSJ-UHFFFAOYSA-N",
    "YWWZCHLUQSHMCL-UHFFFAOYSA-N",
    "GUUVPOWQJOLRAS-UHFFFAOYSA-N",
    "LJXTYJXBORAIHX-UHFFFAOYSA-N",
    "RIOQSEWOXXDEQQ-UHFFFAOYSA-N",
    "FIQMHBFVRAXMOP-UHFFFAOYSA-N",
    "BWHDROKFUHTORW-UHFFFAOYSA-N",
    "WLPUWLXVBWGYMZ-UHFFFAOYSA-N",
    "TUQOTMZNTHZOKS-UHFFFAOYSA-N",
    "YWWDBCBWQNCYNR-UHFFFAOYSA-N",
    "COIOYMYWGDAQPM-UHFFFAOYSA-N",
    "DLQYXUGCCKQSRJ-UHFFFAOYSA-N",
    "MUALRAIOVNYAIW-UHFFFAOYSA-N",
    "UGOMMVLRQDMAQQ-UHFFFAOYSA-N",
    "VNFWTIYUKDMAOP-UHFFFAOYSA-N",
    "MXFYYFVVIIWKFE-UHFFFAOYSA-N",
    "WDVGNXKCFBOKDF-UHFFFAOYSA-N",
    "SACNIGZYDTUHKB-UHFFFAOYSA-N",
    "ZEMZPXWZVTUONV-UHFFFAOYSA-N",
    "CNXMDTWQWLGCPE-UHFFFAOYSA-N",
    "LCSNDSFWVKMJCT-UHFFFAOYSA-N",
    "CXNIUSPIQKWYAI-UHFFFAOYSA-N",
    "RYXZOQOZERSHHQ-UHFFFAOYSA-N",
    "XGCDBGRZEKYHNV-UHFFFAOYSA-N",
    "QFMZQPDHXULLKC-UHFFFAOYSA-N",
    "LVEYOSJUKRVCCF-UHFFFAOYSA-N",
    "BCJVBDBJSMFBRW-UHFFFAOYSA-N",
    "KZPYGQFFRCFCPP-UHFFFAOYSA-N",
    "OTOSIXGMLYKKOW-UHFFFAOYSA-M",
    "AVJBQMXODCVJCJ-UHFFFAOYSA-M",
    "HVVNJUAVDAZWCB-YFKPBYRVSA-N",
    "KTWOOEGAPBSYNW-UHFFFAOYSA-N",
    "NFHFRUOZVGFOOS-UHFFFAOYSA-N",
    "YJVFFLUZDVXJQI-UHFFFAOYSA-L",
    "PIBWKRNGBLPSSY-UHFFFAOYSA-L",
    "YNHIGQDRGKUECZ-UHFFFAOYSA-L",
    "CYPYTURSJDMMMP-WVCUSYJESA-N",
    "LSXDOTMGLUJQCM-UHFFFAOYSA-M",
    "NKNDPYCGAZPOFS-UHFFFAOYSA-M",
    "ARUVKPQLZAKDPS-UHFFFAOYSA-L",
    "OPQARKPSCNTWTJ-UHFFFAOYSA-L",
    "RBTARNINKXHZNM-UHFFFAOYSA-K",
    "QMMRZOWCJAIUJA-UHFFFAOYSA-L",
    "AXZWODMDQAVCJE-UHFFFAOYSA-L",
    "UAWABSHMGXMCRK-UHFFFAOYSA-L",
    "SQGYOTSLMSWVJD-UHFFFAOYSA-N",
    "NDVLTYZPCACLMA-UHFFFAOYSA-N",
    "KQTXIZHBFFWWFW-UHFFFAOYSA-L",
    "NUJOXMJBOLGQSY-UHFFFAOYSA-N",
    "LXZZYRPGZAFOLE-UHFFFAOYSA-L",
];
