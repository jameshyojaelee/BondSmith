//! Contract tests for the offline name engine (`chem_model::naming`).

use std::collections::{HashMap, HashSet};
use std::f64::consts::{FRAC_PI_3, TAU};

use chem_model::ids::SuperatomId;
use chem_model::naming::{
    CURATED_NAMES, is_valid_cas_number, parse_iupac_to_smiles, resolve_name_or_cas,
    search_chemicals, structure_to_name,
};
use chem_model::{
    AtomId, BondId, BondOrder, BondStereo, SceneAtom, SceneBond, SceneGraph, SuperatomGroup,
    SuperatomSubgraph,
};

// --- curated dictionary --------------------------------------------------------------------------

#[test]
fn dictionary_is_large_unique_and_has_valid_cas_numbers() {
    assert!(CURATED_NAMES.len() >= 1_000, "{} rows", CURATED_NAMES.len());
    let mut names = HashSet::new();
    let mut numbers = HashSet::new();
    for entry in CURATED_NAMES {
        let name = entry.canonical_name;
        assert!(!name.trim().is_empty() && name.trim() == name, "{name:?}");
        assert!(names.insert(name.to_lowercase()), "duplicate name {name}");
        assert!(!entry.category.is_empty(), "{name} has no category");
        if let Some(cas) = entry.cas {
            assert!(is_valid_cas_number(cas), "{name}: bad CAS {cas}");
            assert!(numbers.insert(cas), "{name}: CAS {cas} is used twice");
        }
    }
    // An alias must point to one entry only.
    let mut owner: HashMap<String, &str> = HashMap::new();
    for entry in CURATED_NAMES {
        for alias in entry.aliases {
            let key = alias.to_lowercase();
            assert!(
                !names.contains(&key),
                "alias {alias} is also a canonical name"
            );
            if let Some(other) = owner.insert(key, entry.canonical_name) {
                panic!(
                    "alias {alias} belongs to {other} and {}",
                    entry.canonical_name
                );
            }
        }
    }
}

#[test]
fn cas_check_digit_validator_rejects_bad_input() {
    for good in ["50-78-2", "7732-18-5", "64-17-5", "58-08-2"] {
        assert!(is_valid_cas_number(good), "{good}");
    }
    for bad in [
        "50-78-3",
        "7732-18-4",
        "5-78-2",
        "50-7-2",
        "50-78",
        "",
        "50-78-2-1",
        "ab-cd-e",
        "050-78-2",
    ] {
        assert!(!is_valid_cas_number(bad), "{bad}");
    }
}

/// Independent syntax check: brackets, branches and ring-closure digits all pair up.
fn assert_balanced_smiles(name: &str, smiles: &str) {
    let b = smiles.as_bytes();
    let mut branches = 0i32;
    let mut open_rings: HashSet<u32> = HashSet::new();
    let mut i = 0;
    while i < b.len() {
        match b[i] {
            b'[' => {
                let end = smiles[i..]
                    .find(']')
                    .unwrap_or_else(|| panic!("{name}: open bracket in {smiles}"));
                assert!(
                    end > 1 && !smiles[i + 1..i + end].contains('['),
                    "{name}: {smiles}"
                );
                i += end;
            }
            b']' => panic!("{name}: stray bracket in {smiles}"),
            b'(' => branches += 1,
            b')' => {
                branches -= 1;
                assert!(branches >= 0, "{name}: {smiles}");
            }
            c @ (b'0'..=b'9' | b'%') => {
                let id = if c == b'%' {
                    i += 2;
                    smiles[i - 1..=i].parse().unwrap()
                } else {
                    u32::from(c - b'0')
                };
                if !open_rings.remove(&id) {
                    open_rings.insert(id);
                }
            }
            _ => {}
        }
        i += 1;
    }
    assert!(
        branches == 0 && open_rings.is_empty(),
        "{name}: unbalanced {smiles}"
    );
}

#[test]
fn every_dictionary_structure_reads_back_as_its_own_name() {
    let empty = SceneGraph::default();
    for entry in CURATED_NAMES {
        assert_balanced_smiles(entry.canonical_name, entry.smiles);
        assert_eq!(
            structure_to_name(&empty, Some(entry.smiles), None).as_deref(),
            Some(entry.canonical_name),
            "{}",
            entry.smiles
        );
    }
}

#[test]
fn dictionary_covers_the_required_groups() {
    let required = [
        // drugs
        "aspirin",
        "ibuprofen",
        "acetaminophen",
        "caffeine",
        "metformin",
        "atorvastatin",
        "sildenafil",
        "penicillin G",
        "morphine",
        "imatinib",
        "warfarin",
        "omeprazole",
        // amino acids
        "L-alanine",
        "L-arginine",
        "L-asparagine",
        "L-aspartic acid",
        "L-cysteine",
        "L-glutamine",
        "L-glutamic acid",
        "glycine",
        "L-histidine",
        "L-isoleucine",
        "L-leucine",
        "L-lysine",
        "L-methionine",
        "L-phenylalanine",
        "L-proline",
        "L-serine",
        "L-threonine",
        "L-tryptophan",
        "L-tyrosine",
        "L-valine",
        // nucleobases, nucleosides, sugars
        "adenine",
        "guanine",
        "cytosine",
        "thymine",
        "uracil",
        "adenosine",
        "guanosine",
        "cytidine",
        "uridine",
        "thymidine",
        "D-glucose",
        "D-fructose",
        "D-galactose",
        "sucrose",
        // rings
        "pyridine",
        "pyrimidine",
        "imidazole",
        "pyrazole",
        "indole",
        "quinoline",
        "thiophene",
        "furan",
        "morpholine",
        "piperazine",
        "naphthalene",
        "anthracene",
        "biphenyl",
        // solvents
        "CDCl3",
        "DMSO-d6",
        "THF",
        "DCM",
        "DMF",
        "MeCN",
        "DMSO",
        "toluene",
        "water",
        // reagents, ligands, protecting groups
        "Boc2O",
        "HATU",
        "DMAP",
        "BINAP",
        "XPhos",
        "TBSCl",
        "EDC",
        "DIPEA",
        "NBS",
        "mCPBA",
        "Fmoc-Cl",
    ];
    for name in required {
        let hit = resolve_name_or_cas(name).unwrap_or_else(|| panic!("{name} is missing"));
        assert!(
            hit.source == "curated_name" || hit.source == "curated_alias",
            "{name}: {}",
            hit.source
        );
    }
}

// --- lookup --------------------------------------------------------------------------------------

#[test]
fn resolves_cas_name_alias_systematic_name_and_prefix_in_that_order() {
    let source = |q: &str| resolve_name_or_cas(q).map(|r| (r.canonical_name, r.source));
    let found = |name: &str, source: &str| Some((name.to_owned(), source.to_owned()));
    assert_eq!(source("50-78-2"), found("aspirin", "curated_cas"));
    assert_eq!(source("CAS 50-78-2"), found("aspirin", "curated_cas"));
    assert_eq!(source("  AsPiRiN "), found("aspirin", "curated_name"));
    assert_eq!(
        source("acetylsalicylic acid"),
        found("aspirin", "curated_alias")
    );
    assert_eq!(
        source("4-Fluoro-2-iodotoluene"),
        found("4-Fluoro-2-iodotoluene", "systematic_iupac")
    );
    assert_eq!(source("ibupro"), found("ibuprofen", "curated_prefix"));

    let aspirin = resolve_name_or_cas("aspirin").unwrap();
    assert_eq!(aspirin.cas.as_deref(), Some("50-78-2"));
    assert_eq!(aspirin.smiles, "CC(=O)Oc1ccccc1C(=O)O");
    assert_eq!(aspirin.category.as_deref(), Some("drug"));

    // A systematic name of a known compound still picks up its registry number.
    let same = resolve_name_or_cas("2-(acetyloxy)benzoic acid").unwrap();
    assert_eq!(
        (same.source.as_str(), same.cas.as_deref()),
        ("systematic_iupac", Some("50-78-2"))
    );
}

#[test]
fn unresolvable_queries_return_none() {
    let long = "methyl".repeat(5_000);
    for q in [
        "",
        "   ",
        "50-78-3",
        "999999-99-4",
        "zzzz",
        "me",
        "((((",
        "]-[",
        "2-",
        "日本語",
        "🧪🧪🧪🧪",
        "1-(2-(3-(",
        long.as_str(),
    ] {
        assert!(
            resolve_name_or_cas(q).is_none(),
            "{:?}",
            &q[..q.len().min(12)]
        );
        assert!(
            parse_iupac_to_smiles(q).is_none(),
            "{:?}",
            &q[..q.len().min(12)]
        );
    }
}

#[test]
fn autocomplete_ranks_exact_matches_first() {
    let top = |q: &str| {
        let hits = search_chemicals(q, 10);
        assert!(!hits.is_empty() && hits.len() <= 10, "{q}");
        assert!(
            hits.windows(2).all(|w| w[0].score >= w[1].score),
            "{q} is not sorted"
        );
        (
            hits[0].canonical_name.clone(),
            hits[0].match_kind.clone(),
            hits[0].score,
        )
    };
    let (name, kind, by_name) = top("aspirin");
    assert_eq!((name.as_str(), kind.as_str()), ("aspirin", "exact_name"));
    let (name, kind, by_cas) = top("50-78-2");
    assert_eq!((name.as_str(), kind.as_str()), ("aspirin", "exact_cas"));
    let (name, kind, by_alias) = top("paracetamol");
    assert_eq!(
        (name.as_str(), kind.as_str()),
        ("acetaminophen", "exact_alias")
    );
    let (name, kind, by_prefix) = top("ibu");
    assert_eq!((name.as_str(), kind.as_str()), ("ibuprofen", "prefix"));
    let (_, kind, by_substring) = top("profen");
    assert_eq!(kind, "substring");
    assert!(
        by_cas > by_name && by_name > by_alias && by_alias > by_prefix && by_prefix > by_substring
    );

    let ibu = search_chemicals("ibu", 10);
    let first_substring = ibu
        .iter()
        .position(|h| h.match_kind == "substring")
        .unwrap_or(ibu.len());
    assert!(
        ibu[first_substring..]
            .iter()
            .all(|h| h.match_kind == "substring")
    );

    assert_eq!(search_chemicals("acid", 3).len(), 3);
    assert!(search_chemicals("acid", 0).is_empty());
    assert!(search_chemicals("", 10).is_empty());
    assert!(search_chemicals("no such compound", 10).is_empty());
}

// --- systematic names -> SMILES ------------------------------------------------------------------

/// None of these are dictionary entries. Every SMILES was compared (as a graph, with stereo) with
/// an independently written structure in RDKit before it was pinned here.
#[rustfmt::skip]
const SYSTEMATIC: &[(&str, &str)] = &[
    ("2-chlorobenzoic acid", "O=C(O)c1c(Cl)cccc1"),
    ("3,5-dibromoanisole", "COc1cc(Br)cc(c1)Br"),
    ("4-fluorobenzaldehyde", "O=Cc1ccc(F)cc1"),
    ("3-methylpentan-2-one", "CC(=O)C(C)CC"),
    ("4-tert-butylphenol", "Oc1ccc(cc1)C(C)(C)C"),
    ("2,4-dinitrotoluene", "Cc1c([N+](=O)[O-])cc(cc1)[N+](=O)[O-]"),
    ("ethyl 4-aminobenzoate", "O=C(OCC)c1ccc(N)cc1"),
    ("3-bromopyridine", "Brc1cnccc1"),
    ("hexan-1-ol", "CCCCCCO"),
    ("cyclohexanol", "OC1CCCCC1"),
    ("N,N-dimethylbenzamide", "O=C(N(C)C)c1ccccc1"),
    ("2-bromo-4-chlorophenol", "Oc1c(Br)cc(Cl)cc1"),
    ("3-nitrobenzonitrile", "N#Cc1cc(ccc1)[N+](=O)[O-]"),
    ("4-methylhept-3-ene", "CCC=C(C)CCC"),
    ("hept-1-yne", "C#CCCCCC"),
    ("(E)-hex-3-ene", "CC/C=C/CC"),
    ("(2Z)-pent-2-en-1-ol", r"CC/C=C\CO"),
    ("(R)-1-phenylpropan-1-ol", "CC[C@@H](O)c1ccccc1"),
    ("(2S)-2-bromobutanoic acid", "CC[C@H](Br)C(=O)O"),
    ("(1R,2S)-2-methylcyclohexan-1-ol", "O[C@H]1[C@@H](C)CCCC1"),
    ("(2R,3S)-3-amino-2-hydroxybutanoic acid", "C[C@H](N)[C@@H](O)C(=O)O"),
    ("trans-1,4-dimethylcyclohexane", "C[C@H]1CC[C@H](C)CC1"),
    ("5-fluoro-2-methyl-1H-indole", "Fc1cc2cc(C)[nH]c2cc1"),
    ("6-chloroquinolin-4-amine", "Nc1ccnc2ccc(Cl)cc12"),
    ("2-(4-chlorophenyl)thiazole", "Clc1ccc(cc1)-c1sccn1"),
    ("4-(piperidin-1-yl)benzaldehyde", "O=Cc1ccc(cc1)N1CCCCC1"),
    ("tert-butyl 4-oxoazepane-1-carboxylate", "O=C(OC(C)(C)C)N1CCC(=O)CCC1"),
    ("methyl 3-(4-fluorophenyl)propanoate", "O=C(OC)CCc1ccc(F)cc1"),
    ("isopropyl 2-chloropyridine-3-carboxylate", "O=C(OC(C)C)c1c(Cl)nccc1"),
    ("N-(3-chlorophenyl)-2-phenylacetamide", "O=C(Cc1ccccc1)Nc1cc(Cl)ccc1"),
    ("4-(trifluoromethyl)benzenesulfonamide", "O=S(=O)(N)c1ccc(cc1)C(F)(F)F"),
    ("3-methylbenzenesulfonyl chloride", "O=S(=O)(Cl)c1cc(C)ccc1"),
    ("4-bromobutanoyl chloride", "O=C(Cl)CCCBr"),
    ("butyl phenyl ether", "CCCCOc1ccccc1"),
    ("ethyl propyl sulfide", "CCSCCC"),
    ("cyclopropyl phenyl ketone", "O=C(C1CC1)c1ccccc1"),
    ("2-(benzyloxy)ethan-1-ol", "OCCOCc1ccccc1"),
    ("1-(2-hydroxyphenyl)butan-1-one", "CCCC(=O)c1c(O)cccc1"),
    ("bicyclo[2.2.2]octan-2-one", "O=C1C2CCC(C1)CC2"),
    ("1,3-dimethylimidazolidin-2-one", "O=C1N(C)CCN1C"),
    ("1-(3-methoxyphenyl)-3-methylurea", "O=C(NC)Nc1cc(OC)ccc1"),
    ("hexane-1,6-diamine", "NCCCCCCN"),
    ("5-bromo-1,3-difluoro-2-nitrobenzene", "Brc1cc(F)c(c(c1)F)[N+](=O)[O-]"),
    ("N-ethyl-N-methylpentan-3-amine", "CCC(CC)N(C)CC"),
    ("sodium 4-chlorobenzoate", "O=C([O-])c1ccc(Cl)cc1.[Na+]"),
    ("2-cyano-N-cyclohexylacetamide", "O=C(CC#N)NC1CCCCC1"),
    ("[1,1'-biphenyl]-4-carbonitrile", "N#Cc1ccc(cc1)-c1ccccc1"),
    ("4-ethynylpyridine", "C#Cc1ccncc1"),
    ("3-(4-methoxybenzoyl)benzoic acid", "O=C(O)c1cc(ccc1)C(=O)c1ccc(cc1)OC"),
    ("8-methyl-7H-purine", "Cc1[nH]c2c(n1)ncnc2"),
];

#[test]
fn parses_systematic_names_outside_the_dictionary() {
    let known: HashSet<String> = CURATED_NAMES
        .iter()
        .flat_map(|e| std::iter::once(e.canonical_name).chain(e.aliases.iter().copied()))
        .map(str::to_lowercase)
        .collect();
    assert!(SYSTEMATIC.len() >= 30);
    for &(name, smiles) in SYSTEMATIC {
        assert!(
            !known.contains(&name.to_lowercase()),
            "{name} is in the dictionary"
        );
        assert_eq!(
            parse_iupac_to_smiles(name).as_deref(),
            Some(smiles),
            "{name}"
        );
    }
}

#[test]
fn equivalent_names_give_the_same_smiles() {
    for (a, b) in [
        (
            "4-methoxyphenylboronic acid",
            "(4-methoxyphenyl)boronic acid",
        ),
        ("2,2-dimethylpropanoic acid", "pivalic acid"),
        ("isopropyl acetate", "propan-2-yl acetate"),
        ("p-chlorotoluene", "1-chloro-4-methylbenzene"),
        ("2-butanone", "ethyl methyl ketone"),
        ("Hexan-1-ol", "1-hexanol"),
        ("benzoic acid, 2-chloro-", "2-chlorobenzoic acid"),
    ] {
        let (left, right) = (parse_iupac_to_smiles(a), parse_iupac_to_smiles(b));
        assert!(left.is_some(), "{a}");
        // Compare as structures: atom order may differ.
        let empty = SceneGraph::default();
        assert_eq!(
            structure_to_name(&empty, left.as_deref(), None),
            structure_to_name(&empty, right.as_deref(), None),
            "{a} / {b}"
        );
        assert!(
            structure_to_name(&empty, left.as_deref(), None).is_some(),
            "{a}"
        );
    }
}

#[test]
fn ambiguous_or_impossible_names_are_refused() {
    for name in [
        "dibromobenzene",
        "chloropyridine",
        "7-methylhexane",
        "2-methylbenzen-9-ol",
        "2,2,2-trimethylpropane",
        "1,1-dimethylbenzene",
        "(3R)-hexan-2-ol",
        "(E)-butane",
        "2,3-dimethylbenzoic",
        "ethylacetate",
    ] {
        assert_eq!(parse_iupac_to_smiles(name), None, "{name}");
    }
}

// --- drawings -> names ---------------------------------------------------------------------------

use BondOrder::{Aromatic, Double, Single, Triple};

/// Small drawing helper; y points up and bonds are 14.4 pt long.
#[derive(Default)]
struct Sketch {
    scene: SceneGraph,
}

const BOND: f64 = 14.4;

impl Sketch {
    fn atom(&mut self, element: &str, x: f64, y: f64) -> usize {
        let i = self.scene.atoms.len();
        let id = AtomId(i as u64 + 1);
        self.scene
            .atoms
            .push(SceneAtom::new(id, element, x * BOND, y * BOND));
        i
    }

    fn bond(&mut self, a: usize, b: usize, order: BondOrder) -> &mut SceneBond {
        let id = BondId(self.scene.bonds.len() as u64 + 1);
        let (a, b) = (self.scene.atoms[a].id, self.scene.atoms[b].id);
        self.scene.bonds.push(SceneBond::new(id, a, b, order));
        self.scene.bonds.last_mut().unwrap()
    }

    /// Zigzag chain of single bonds.
    fn chain(elements: &[&str]) -> Self {
        let mut s = Self::default();
        for (i, e) in elements.iter().enumerate() {
            s.atom(e, i as f64 * 0.866, if i % 2 == 0 { 0.0 } else { 0.5 });
            if i > 0 {
                s.bond(i - 1, i, Single);
            }
        }
        s
    }

    /// Six-membered ring; `orders` are repeated around it.
    fn ring(elements: [&str; 6], orders: [BondOrder; 2]) -> Self {
        let mut s = Self::default();
        for (i, e) in elements.iter().enumerate() {
            let angle = i as f64 * FRAC_PI_3;
            s.atom(e, angle.cos(), angle.sin());
        }
        for i in 0..6 {
            s.bond(i, (i + 1) % 6, orders[i % 2]);
        }
        s
    }

    fn benzene() -> Self {
        Self::ring(["C"; 6], [Double, Single])
    }

    /// Atom on ring position `at`, pointing outwards.
    fn substituent(&mut self, at: usize, element: &str) -> usize {
        let angle = at as f64 * FRAC_PI_3;
        let x = self.atom(element, 2.0 * angle.cos(), 2.0 * angle.sin());
        self.bond(at, x, Single);
        x
    }

    /// Next atom along `(dx, dy)` from atom `from`.
    fn grow(&mut self, from: usize, element: &str, dx: f64, dy: f64, order: BondOrder) -> usize {
        let p = self.scene.atoms[from].position;
        let x = self.atom(element, p.x / BOND + dx, p.y / BOND + dy);
        self.bond(from, x, order);
        x
    }

    fn name(&self) -> Option<String> {
        structure_to_name(&self.scene, None, None)
    }
}

#[track_caller]
fn assert_named(s: &Sketch, expected: &str) {
    assert_eq!(s.name().as_deref(), Some(expected));
}

#[test]
fn names_common_drawings() {
    assert_named(&Sketch::chain(&["C", "C", "O"]), "ethanol");
    assert_named(&Sketch::benzene(), "benzene");
    assert_named(&Sketch::ring(["C"; 6], [Single, Single]), "cyclohexane");
    assert_named(
        &Sketch::ring(["C", "C", "C", "C", "C", "N"], [Double, Single]),
        "pyridine",
    );

    let mut acetone = Sketch::chain(&["C", "C", "C"]);
    acetone.grow(1, "O", 0.0, 1.0, Double);
    assert_named(&acetone, "acetone");

    let mut acetic_acid = Sketch::chain(&["C", "C", "O"]);
    acetic_acid.grow(1, "O", 0.0, 1.0, Double);
    assert_named(&acetic_acid, "acetic acid");

    let mut acetonitrile = Sketch::chain(&["C", "C"]);
    acetonitrile.grow(1, "N", 1.0, 0.0, Triple);
    assert_named(&acetonitrile, "acetonitrile");

    let mut toluene = Sketch::benzene();
    toluene.substituent(0, "C");
    assert_named(&toluene, "toluene");

    let mut anisole = Sketch::benzene();
    let o = anisole.substituent(0, "O");
    anisole.grow(o, "C", 0.5, 0.866, Single);
    anisole.substituent(3, "Br");
    assert_named(&anisole, "4-bromoanisole");

    let mut benzoic_acid = Sketch::benzene();
    let c = benzoic_acid.substituent(0, "C");
    benzoic_acid.grow(c, "O", 0.5, 0.866, Double);
    benzoic_acid.grow(c, "O", 0.5, -0.866, Single);
    assert_named(&benzoic_acid, "benzoic acid");
}

#[test]
fn generates_names_for_drawings_outside_the_dictionary() {
    let known: HashSet<&str> = CURATED_NAMES.iter().map(|e| e.canonical_name).collect();
    let check = |s: &Sketch, expected: &str| {
        assert!(!known.contains(expected), "{expected} is in the dictionary");
        assert_eq!(s.name().as_deref(), Some(expected));
        // The name has to lead back to the drawing.
        let smiles = parse_iupac_to_smiles(expected).unwrap();
        assert_eq!(
            structure_to_name(&s.scene, Some(&smiles), None).as_deref(),
            Some(expected)
        );
    };

    let mut s = Sketch::benzene();
    s.substituent(0, "Br");
    s.substituent(1, "F");
    s.substituent(3, "Cl");
    check(&s, "1-bromo-4-chloro-2-fluorobenzene");

    let mut s = Sketch::ring(["C", "C", "C", "C", "C", "N"], [Double, Single]);
    s.substituent(0, "Cl");
    let c = s.substituent(3, "C");
    s.grow(c, "O", -0.5, 0.866, Double);
    s.grow(c, "O", -0.5, -0.866, Single);
    check(&s, "6-chloropyridine-3-carboxylic acid");

    let mut s = Sketch::chain(&["C", "C", "C", "C", "C", "C", "C"]);
    s.grow(2, "C", 0.0, -1.0, Single);
    s.grow(3, "O", 0.0, 1.0, Double);
    check(&s, "3-methylheptan-4-one");

    let mut s = Sketch::ring(["C"; 6], [Single, Single]);
    let n = s.substituent(0, "N");
    s.grow(n, "C", 0.5, 0.866, Single);
    s.grow(n, "C", 0.5, -0.866, Single);
    s.substituent(3, "O");
    check(&s, "4-(dimethylamino)cyclohexan-1-ol");
}

#[test]
fn drawing_conventions_do_not_change_the_name() {
    let mut kekule = Sketch::benzene();
    let mut shifted = Sketch::ring(["C"; 6], [Single, Double]);
    let mut aromatic = Sketch::ring(["C"; 6], [Aromatic, Aromatic]);
    for s in [&mut kekule, &mut shifted, &mut aromatic] {
        s.substituent(0, "Cl");
        s.substituent(1, "I");
        assert_named(s, "1-chloro-2-iodobenzene");
    }

    // Hydrogen counts may be stored on the atoms, or hydrogens drawn as atoms.
    let mut counted = Sketch::chain(&["C", "C", "O"]);
    for (atom, h) in counted.scene.atoms.iter_mut().zip([3, 2, 1]) {
        atom.implicit_h = h;
    }
    assert_named(&counted, "ethanol");
    let mut drawn = Sketch::chain(&["C", "C", "O"]);
    drawn.grow(2, "H", 0.866, 0.5, Single);
    assert_named(&drawn, "ethanol");

    // Atom order must not matter.
    let mut reversed = Sketch::benzene();
    reversed.substituent(2, "Cl");
    reversed.substituent(1, "I");
    reversed.scene.atoms.reverse();
    reversed.scene.bonds.reverse();
    assert_named(&reversed, "1-chloro-2-iodobenzene");
}

/// CHBr(CH3)(C2H5) with the three bonds at the given angles (degrees) and a marked C-Br bond.
fn bromobutane(br: f64, methyl: f64, ethyl: f64, mark: BondStereo) -> Sketch {
    let mut s = Sketch::default();
    let center = s.atom("C", 0.0, 0.0);
    let at = |deg: f64| ((deg / 360.0 * TAU).cos(), (deg / 360.0 * TAU).sin());
    let (x, y) = at(br);
    s.grow(center, "Br", x, y, Single);
    s.scene.bonds[0].stereo = mark;
    let (x, y) = at(methyl);
    s.grow(center, "C", x, y, Single);
    let (x, y) = at(ethyl);
    let ch2 = s.grow(center, "C", x, y, Single);
    s.grow(ch2, "C", 1.0, 0.0, Single);
    s
}

#[test]
fn reads_wedges() {
    use BondStereo::{HashedWedge, None as Plain, SolidWedge, Wavy};
    // Expected descriptors were confirmed with RDKit on the same coordinates.
    assert_named(
        &bromobutane(90.0, 210.0, 330.0, SolidWedge),
        "(2R)-2-bromobutane",
    );
    assert_named(
        &bromobutane(90.0, 210.0, 330.0, HashedWedge),
        "(2S)-2-bromobutane",
    );
    assert_named(
        &bromobutane(90.0, 330.0, 210.0, SolidWedge),
        "(2S)-2-bromobutane",
    );
    assert_named(&bromobutane(90.0, 210.0, 330.0, Plain), "2-bromobutane");
    assert_named(&bromobutane(90.0, 210.0, 330.0, Wavy), "2-bromobutane");
    // All bonds in one half-plane: the hydrogen lies on the open side, not behind the wedge.
    assert_named(
        &bromobutane(90.0, 150.0, 30.0, SolidWedge),
        "(2S)-2-bromobutane",
    );

    // Alanine, HO2C-CH(NH2)-CH3 with the amine up. Only the drawn enantiomer may be named, and a
    // flat drawing or an outdated identifier must not turn into one.
    let l_smiles = Some("C[C@H](N)C(=O)O");
    let l_key = Some("QNAYBMKLOCPYGJ-REOHCLBHSA-N");
    for (mark, expected) in [
        (SolidWedge, "L-alanine"),
        (HashedWedge, "D-alanine"),
        (Plain, "2-aminopropanoic acid"),
    ] {
        let mut s = Sketch::default();
        let ca = s.atom("C", 0.0, 0.0);
        s.grow(ca, "N", 0.0, 1.0, Single);
        s.scene.bonds[0].stereo = mark;
        let c = s.grow(ca, "C", -0.866, -0.5, Single);
        s.grow(c, "O", 0.0, -1.0, Double);
        s.grow(c, "O", -0.866, 0.5, Single);
        s.grow(ca, "C", 0.866, -0.5, Single);
        assert_named(&s, expected);
        assert_eq!(
            structure_to_name(&s.scene, None, l_key).as_deref(),
            Some(expected)
        );
        if mark != Plain {
            assert_eq!(
                structure_to_name(&s.scene, l_smiles, l_key).as_deref(),
                Some(expected)
            );
        }
    }
}

#[test]
fn reads_double_bond_geometry() {
    let hexene = |up: f64| {
        let mut s = Sketch::default();
        let c3 = s.atom("C", 0.0, 0.0);
        let c4 = s.grow(c3, "C", 1.0, 0.0, Double);
        let c2 = s.grow(c3, "C", -0.5, 0.866, Single);
        s.grow(c2, "C", -1.0, 0.0, Single);
        let c5 = s.grow(c4, "C", 0.5, 0.866 * up, Single);
        s.grow(c5, "C", 1.0, 0.0, Single);
        s
    };
    assert_named(&hexene(1.0), "(3Z)-hex-3-ene");
    assert_named(&hexene(-1.0), "(3E)-hex-3-ene");
}

#[test]
fn reads_group_labels_isotopes_and_collapsed_groups() {
    let mut s = Sketch::benzene();
    let x = s.substituent(0, "C");
    s.scene.atoms[x].label_override = Some("CF3".to_owned());
    let y = s.substituent(3, "N");
    s.scene.atoms[y].label_override = Some("NO2".to_owned());
    assert_named(&s, "1-nitro-4-(trifluoromethyl)benzene");

    let mut s = Sketch::benzene();
    let x = s.substituent(0, "C");
    let mut inner = Sketch::chain(&["C", "O", "C"]);
    inner.grow(0, "O", 0.0, 1.0, Double);
    let internal_attachment_atom = inner.scene.atoms[0].id;
    s.scene.superatoms.push(SuperatomGroup {
        id: SuperatomId(1),
        attachment_atom: s.scene.atoms[x].id,
        display_formula: "C(O)OCH3".to_owned(),
        collapsed: true,
        auto_rtl: true,
        internal_subgraph: SuperatomSubgraph {
            atoms: inner.scene.atoms,
            bonds: inner.scene.bonds,
            internal_attachment_atom,
        },
    });
    assert_named(&s, "methyl benzoate");

    // Hypervalent iodine: PhI(OAc)2.
    let mut s = Sketch::benzene();
    let i = s.substituent(0, "I");
    for dy in [0.866, -0.866] {
        let o = s.grow(i, "O", 0.5, dy, Single);
        s.scene.atoms[o].label_override = Some("OAc".to_owned());
    }
    assert_named(&s, "(diacetoxyiodo)benzene");

    let mut s = Sketch::default();
    let c = s.atom("C", 0.0, 0.0);
    s.grow(c, "D", 0.0, 1.0, Single);
    for (dx, dy) in [(1.0, 0.0), (-1.0, 0.0), (0.0, -1.0)] {
        s.grow(c, "Cl", dx, dy, Single);
    }
    assert_named(&s, "chloroform-d");
}

#[test]
fn supplied_identifiers_support_but_never_override_the_drawing() {
    let empty = SceneGraph::default();
    assert_eq!(
        structure_to_name(&empty, Some("OC(=O)C1=CC=CC=C1OC(C)=O"), None).as_deref(),
        Some("aspirin")
    );
    assert_eq!(
        structure_to_name(&empty, None, Some("BSYNRYMUTXBXSQ-UHFFFAOYSA-N")).as_deref(),
        Some("aspirin")
    );
    // Identifiers left over from an earlier drawing are ignored.
    let ethanol = Sketch::chain(&["C", "C", "O"]);
    assert_eq!(
        structure_to_name(
            &ethanol.scene,
            Some("c1ccccc1"),
            Some("BSYNRYMUTXBXSQ-UHFFFAOYSA-N")
        )
        .as_deref(),
        Some("ethanol")
    );
}

#[test]
fn drawings_outside_coverage_return_none_without_panicking() {
    assert_eq!(structure_to_name(&SceneGraph::default(), None, None), None);
    for junk in [
        "",
        "C1CC",
        "[",
        "C(",
        "%%",
        "日本語",
        "[Xx]",
        "C(C)(C)(C)(C)C",
    ] {
        assert_eq!(
            structure_to_name(&SceneGraph::default(), Some(junk), None),
            None,
            "{junk}"
        );
    }

    let mut generic = Sketch::benzene();
    generic.substituent(0, "*");
    assert_eq!(generic.name(), None);

    let mut unknown_label = Sketch::chain(&["C", "C"]);
    unknown_label.scene.atoms[1].label_override = Some("R1".to_owned());
    assert_eq!(unknown_label.name(), None);

    let mut dangling = Sketch::chain(&["C", "C", "O"]);
    dangling.scene.atoms.pop();
    assert_eq!(dangling.name(), None);

    let mut overfull = Sketch::default();
    let c = overfull.atom("C", 0.0, 0.0);
    for i in 0..6 {
        let a = f64::from(i) * FRAC_PI_3;
        overfull.grow(c, "C", a.cos(), a.sin(), Single);
    }
    assert_eq!(overfull.name(), None);

    let mut not_finite = bromobutane(90.0, 210.0, 330.0, BondStereo::SolidWedge);
    not_finite.scene.atoms[1].position.x = f64::NAN;
    let _ = not_finite.name();

    let long: Vec<&str> = vec!["C"; 5_000];
    assert_eq!(Sketch::chain(&long).name(), None);
}

#[test]
fn ibuprofen_enantiomers_stereo_prefix_search_and_ez_naming() {
    use chem_model::naming::scene_from_smiles;

    // 1. (S)-ibuprofen and (R)-ibuprofen resolve with distinct CAS & valid stereochemistry.
    let s_ibu = resolve_name_or_cas("(S)-ibuprofen").expect("(S)-ibuprofen");
    assert_eq!(s_ibu.cas.as_deref(), Some("51146-56-6"));
    let dex = resolve_name_or_cas("dexibuprofen").expect("dexibuprofen");
    assert_eq!(dex.canonical_name, "(S)-ibuprofen");
    assert_eq!(dex.cas.as_deref(), Some("51146-56-6"));
    assert_eq!(
        resolve_name_or_cas("51146-56-6").unwrap().canonical_name,
        "(S)-ibuprofen"
    );

    let r_ibu = resolve_name_or_cas("(R)-ibuprofen").expect("(R)-ibuprofen");
    assert_eq!(r_ibu.cas.as_deref(), Some("51146-57-7"));
    assert_eq!(
        resolve_name_or_cas("(-)-ibuprofen").unwrap().canonical_name,
        "(R)-ibuprofen"
    );
    assert_ne!(s_ibu.smiles, r_ibu.smiles);

    // Cross-check (S)/(R) parity against the systematic name parser.
    let sys_s = parse_iupac_to_smiles("(S)-2-(4-isobutylphenyl)propanoic acid")
        .expect("systematic (S)-ibuprofen");
    let sys_r = parse_iupac_to_smiles("(R)-2-(4-isobutylphenyl)propanoic acid")
        .expect("systematic (R)-ibuprofen");
    let dep_s = scene_from_smiles(&s_ibu.smiles, "acs_journal_14_4pt", 14.4).expect("depict S");
    let dep_r = scene_from_smiles(&r_ibu.smiles, "acs_journal_14_4pt", 14.4).expect("depict R");
    assert_eq!(
        structure_to_name(&dep_s.scene, Some(&sys_s), None).as_deref(),
        Some("(S)-ibuprofen")
    );
    assert_eq!(
        structure_to_name(&dep_r.scene, Some(&sys_r), None).as_deref(),
        Some("(R)-ibuprofen")
    );

    // 2. Stereo-prefix fallback in search_chemicals when direct prefix search has 0 hits.
    let hits = search_chemicals("(E)-aspirin", 5);
    assert!(
        hits.iter().any(|h| h.canonical_name == "aspirin"),
        "expected stereo-prefix fallback hits for `(E)-aspirin`, got {hits:?}"
    );
    let r_hits = search_chemicals("(R)-ibuprofen", 5);
    assert_eq!(r_hits[0].canonical_name, "(R)-ibuprofen");

    // 3. E/Z double-bond stereochemistry counts in structure_to_name (brefeldin A regression).
    let brefeldin_smi = "C[C@H]1CCC/C=C/[C@@H]2C[C@H](O)C[C@H]2[C@H](O)/C=C/C(=O)O1";
    let mut dep_no_ez =
        scene_from_smiles(brefeldin_smi, "acs_journal_14_4pt", 14.4).expect("depict brefeldin A");
    // Mark C=C double bonds wavy (unspecified E/Z) while keeping all 5 chiral centers intact.
    for b in &mut dep_no_ez.scene.bonds {
        if b.order == BondOrder::Double {
            let a_el = dep_no_ez
                .scene
                .atoms
                .iter()
                .find(|a| a.id == b.begin)
                .map(|a| a.element.as_str());
            let c_el = dep_no_ez
                .scene
                .atoms
                .iter()
                .find(|a| a.id == b.end)
                .map(|a| a.element.as_str());
            if a_el == Some("C") && c_el == Some("C") {
                b.stereo = BondStereo::Wavy;
            }
        }
    }
    assert_eq!(
        structure_to_name(&dep_no_ez.scene, Some(brefeldin_smi), None).as_deref(),
        Some("brefeldin A"),
        "canonical SMILES with extra E/Z bonds must win over drawing lacking E/Z"
    );

    // 4. Parser & depiction hardening: reject malformed bracket charges and oversized SMILES.
    assert_eq!(parse_iupac_to_smiles("foo"), None);
    assert!(scene_from_smiles("[C+-5]", "acs_journal_14_4pt", 14.4).is_none());
    assert!(scene_from_smiles("[C-+2]", "acs_journal_14_4pt", 14.4).is_none());
    assert!(scene_from_smiles("[C+foo]", "acs_journal_14_4pt", 14.4).is_none());
    assert!(
        scene_from_smiles(&"C".repeat(8_193), "acs_journal_14_4pt", 14.4).is_none(),
        "SMILES > 8192 bytes must return None"
    );
    assert!(scene_from_smiles(&"C".repeat(8_192), "acs_journal_14_4pt", 14.4).is_none());
}
