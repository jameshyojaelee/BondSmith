//! Curated offline synthetic, medicinal, and photoredox chemistry reagent & catalyst library.
//!
//! Provides fast, zero-network lookup of 317 common reagents, photocatalysts, ligands,
//! bases, peptide coupling agents, oxidants, reductants, protecting-group reagents, radical
//! mediators, and reaction solvents with verified RDKit-parseable SMILES (or clear notes for
//! coordination/heterogeneous species) and publication-ready condition markup.

use serde::Serialize;

/// One curated reagent, catalyst, ligand, or solvent entry.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct ReagentEntry {
    pub canonical_name: &'static str,
    pub aliases: &'static [&'static str],
    pub formula: &'static str,
    pub mw: f64,
    pub role: &'static str,
    /// RDKit-parseable SMILES string, or `""` when the species is a heterogeneous or
    /// coordination-cluster catalyst without a standard covalent SMILES representation.
    pub smiles: &'static str,
    /// Optional note for organometallic coordination complexes or heterogeneous catalysts.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub smiles_note: Option<&'static str>,
    /// Journal-formatted rich-text condition markup (e.g. `Pd(PPh_{3})_{4}`, `K_{2}CO_{3}`).
    pub condition_markup: &'static str,
}

macro_rules! reagent {
    ($name:expr, [$($alias:expr),* $(,)?], $formula:expr, $mw:expr, $role:expr, $smiles:expr, $markup:expr) => {
        ReagentEntry {
            canonical_name: $name,
            aliases: &[$($alias),*],
            formula: $formula,
            mw: $mw,
            role: $role,
            smiles: $smiles,
            smiles_note: None,
            condition_markup: $markup,
        }
    };
    ($name:expr, [$($alias:expr),* $(,)?], $formula:expr, $mw:expr, $role:expr, $smiles:expr, $note:expr, $markup:expr) => {
        ReagentEntry {
            canonical_name: $name,
            aliases: &[$($alias),*],
            formula: $formula,
            mw: $mw,
            role: $role,
            smiles: $smiles,
            smiles_note: Some($note),
            condition_markup: $markup,
        }
    };
}

/// Complete offline catalog of curated organic, medicinal, and photoredox reagents.
pub static REAGENTS: &[ReagentEntry] = &[
    // =========================================================================
    // 1. Photocatalysts & Photoredox Mediators
    // =========================================================================
    reagent!(
        "Ir(ppy)3",
        ["fac-Ir(ppy)3", "tris(2-phenylpyridinato)iridium(III)", "irppy3"],
        "C33H24IrN3",
        654.78,
        "photocatalyst",
        "",
        "organometallic cyclometalated Ir(III) complex; three 2-phenylpyridine ligands",
        "*fac*-Ir(ppy)_{3}"
    ),
    reagent!(
        "Ir[dF(CF3)ppy]2(dtbbpy)PF6",
        ["Ir(dF(CF3)ppy)2(dtbbpy)PF6", "IrF", "MacMillan Ir photocatalyst"],
        "C42H34F16IrN4P",
        1121.91,
        "photocatalyst",
        "",
        "organometallic Ir(III) PF6 salt with dF(CF3)ppy and dtbbpy ligands",
        "[Ir{dF(CF_{3})ppy}_{2}(dtbbpy)]PF_{6}"
    ),
    reagent!(
        "Ir(ppy)2(dtbbpy)PF6",
        ["[Ir(ppy)2(dtbbpy)]PF6"],
        "C40H40F6IrN4P",
        913.96,
        "photocatalyst",
        "",
        "organometallic Ir(III) PF6 salt with ppy and dtbbpy ligands",
        "[Ir(ppy)_{2}(dtbbpy)]PF_{6}"
    ),
    reagent!(
        "Ru(bpy)3(PF6)2",
        ["[Ru(bpy)3](PF6)2", "tris(bipyridine)ruthenium(II) hexafluorophosphate", "rubpy3"],
        "C30H24F12N6P2Ru",
        859.55,
        "photocatalyst",
        "",
        "organometallic Ru(II) coordination complex with 2 PF6- counterions",
        "Ru(bpy)_{3}(PF_{6})_{2}"
    ),
    reagent!(
        "Ru(bpy)3Cl2",
        ["[Ru(bpy)3]Cl2", "tris(2,2'-bipyridine)ruthenium(II) chloride"],
        "C30H24Cl2N6Ru",
        640.53,
        "photocatalyst",
        "",
        "organometallic Ru(II) coordination complex with 2 Cl- counterions",
        "Ru(bpy)_{3}Cl_{2}"
    ),
    reagent!(
        "Ru(bpy)3Cl2·6H2O",
        [
            "[Ru(bpy)3]Cl2·6H2O",
            "Ru(bpy)3Cl2 hexahydrate",
            "tris(2,2'-bipyridine)ruthenium(II) chloride hexahydrate"
        ],
        "C30H36Cl2N6O6Ru",
        748.62,
        "photocatalyst",
        "",
        "organometallic Ru(II) coordination complex hexahydrate with 2 Cl- counterions",
        "Ru(bpy)_{3}Cl_{2}·6H_{2}O"
    ),
    reagent!(
        "Ru(bpz)3(PF6)2",
        ["[Ru(bpz)3](PF6)2", "tris(2,2'-bipyrazine)ruthenium(II) hexafluorophosphate"],
        "C24H18F12N12P2Ru",
        865.48,
        "photocatalyst",
        "",
        "organometallic Ru(II) bipyrazine coordination complex",
        "Ru(bpz)_{3}(PF_{6})_{2}"
    ),
    reagent!(
        "4CzIPN",
        ["1,2,3,5-tetrakis(carbazol-9-yl)-4,6-dicyanobenzene", "2,4,5,6-tetra(9H-carbazol-9-yl)isophthalonitrile"],
        "C56H32N6",
        788.91,
        "photocatalyst",
        "N#Cc1c(N2c3ccccc3c3ccccc32)c(C#N)c(N2c3ccccc3c3ccccc32)c(N2c3ccccc3c3ccccc32)c1N1c2ccccc2c2ccccc21",
        "4CzIPN"
    ),
    reagent!(
        "4DPAIPN",
        ["2,4,5,6-tetrakis(diphenylamino)isophthalonitrile"],
        "C56H40N6",
        796.97,
        "photocatalyst",
        "N#Cc1c(N(c2ccccc2)c2ccccc2)c(C#N)c(N(c2ccccc2)c2ccccc2)c(N(c2ccccc2)c2ccccc2)c1N(c1ccccc1)c1ccccc1",
        "4DPAIPN"
    ),
    reagent!(
        "Eosin Y",
        ["2',4',5',7'-tetrabromofluorescein", "Acid Red 87"],
        "C20H8Br4O5",
        647.89,
        "photocatalyst",
        "O=C1OC2(c3ccccc31)c1cc(Br)c(O)c(Br)c1Oc1c(Br)c(O)c(Br)cc12",
        "Eosin Y"
    ),
    reagent!(
        "Eosin Y disodium",
        [
            "Na2-Eosin Y",
            "Eosin Y disodium salt",
            "disodium 2',4',5',7'-tetrabromofluorescein"
        ],
        "C20H6Br4Na2O5",
        691.85,
        "photocatalyst",
        "[Na+].[Na+].O=C([O-])c1ccccc1-c1c2cc(Br)c(=O)c(Br)c2oc2c(Br)c([O-])c(Br)cc12",
        "Na_{2}-Eosin Y"
    ),
    reagent!(
        "Rose Bengal",
        ["4,5,6,7-tetrachloro-2',4',5',7'-tetraiodofluorescein"],
        "C20H4Cl4I4O5",
        973.67,
        "photocatalyst",
        "O=C1OC2(c3c(Cl)c(Cl)c(Cl)c(Cl)c31)c1cc(I)c(O)c(I)c1Oc1c(I)c(O)c(I)cc12",
        "Rose Bengal"
    ),
    reagent!(
        "Methylene Blue",
        ["MB", "methylthioninium chloride"],
        "C16H18ClN3S",
        319.85,
        "photocatalyst",
        "CN(C)c1ccc2nc3ccc(=[N+](C)C)cc3sc2c1.[Cl-]",
        "Methylene Blue"
    ),
    reagent!(
        "Fluorescein",
        ["resorcinolphthalein"],
        "C20H12O5",
        332.31,
        "photocatalyst",
        "O=C1OC2(c3ccccc31)c1ccc(O)cc1Oc1cc(O)ccc12",
        "Fluorescein"
    ),
    reagent!(
        "Mes-Acr+ BF4-",
        ["Fukuzumi catalyst", "9-mesityl-10-methylacridinium tetrafluoroborate", "Acr-Mes BF4"],
        "C23H22BF4N",
        399.23,
        "photocatalyst",
        "Cc1cc(C)c(-c2c3ccccc3[n+](C)c3ccccc23)c(C)c1.[B-](F)(F)(F)F",
        "[Mes-Acr^{+}]BF_{4}^{-}"
    ),
    reagent!(
        "Mes-Acr+ ClO4-",
        ["9-mesityl-10-methylacridinium perchlorate", "Acr-Mes ClO4"],
        "C23H22ClNO4",
        411.88,
        "photocatalyst",
        "Cc1cc(C)c(-c2c3ccccc3[n+](C)c3ccccc23)c(C)c1.[O-]Cl(=O)(=O)=O",
        "[Mes-Acr^{+}]ClO_{4}^{-}"
    ),
    reagent!(
        "TBADT",
        ["tetrabutylammonium decatungstate", "(n-Bu4N)4W10O32"],
        "C64H144N4O32W10",
        3320.23,
        "photocatalyst",
        "",
        "polyoxometalate decatungstate HAT photocatalyst; no simple covalent SMILES",
        "TBADT"
    ),
    reagent!(
        "PTH",
        ["10-phenylphenothiazine", "N-phenylphenothiazine"],
        "C18H13NS",
        275.37,
        "photocatalyst",
        "c1ccc(-n2c3ccccc3sc3ccccc32)cc1",
        "PTH"
    ),
    reagent!(
        "Benzophenone",
        ["Ph2CO", "diphenyl ketone"],
        "C13H10O",
        182.22,
        "photocatalyst",
        "O=C(c1ccccc1)c1ccccc1",
        "Ph_{2}CO"
    ),
    reagent!(
        "Thioxanthone",
        ["9H-thioxanthen-9-one", "TX"],
        "C13H8OS",
        212.27,
        "photocatalyst",
        "O=c1c2ccccc2sc2ccccc12",
        "Thioxanthone"
    ),
    reagent!(
        "2-ITX",
        ["2-isopropylthioxanthone", "ITX"],
        "C16H14OS",
        254.35,
        "photocatalyst",
        "CC(C)c1ccc2sc3ccccc3c(=O)c2c1",
        "2-ITX"
    ),
    reagent!(
        "9-Fluorenone",
        ["fluorenone"],
        "C13H8O",
        180.21,
        "photocatalyst",
        "O=C1c2ccccc2-c2ccccc21",
        "9-Fluorenone"
    ),

    // =========================================================================
    // 2. Fluorinating & Halogenating Reagents
    // =========================================================================
    reagent!(
        "Selectfluor",
        ["F-TEDA-BF4", "1-chloromethyl-4-fluoro-1,4-diazoniabicyclo[2.2.2]octane bis(tetrafluoroborate)"],
        "C7H14B2ClF9N2",
        354.26,
        "fluorinating reagent",
        "F[N+]12CC[N+](CCl)(CC1)CC2.[B-](F)(F)(F)F.[B-](F)(F)(F)F",
        "Selectfluor"
    ),
    reagent!(
        "NFSI",
        ["N-fluorobenzenesulfonimide"],
        "C12H10FNO4S2",
        315.34,
        "fluorinating reagent",
        "O=S(=O)(c1ccccc1)N(F)S(=O)(=O)c1ccccc1",
        "NFSI"
    ),
    reagent!(
        "DAST",
        ["diethylaminosulfur trifluoride"],
        "C4H10F3NS",
        161.19,
        "fluorinating reagent",
        "CCN(CC)S(F)(F)F",
        "DAST"
    ),
    reagent!(
        "Deoxo-Fluor",
        ["bis(2-methoxyethyl)aminosulfur trifluoride"],
        "C6H14F3NO2S",
        221.24,
        "fluorinating reagent",
        "COCCN(CCOC)S(F)(F)F",
        "Deoxo-Fluor"
    ),
    reagent!(
        "Togni II",
        ["Togni reagent II", "1-(trifluoromethyl)-1,2-benziodoxol-3(1H)-one"],
        "C8H4F3IO2",
        316.02,
        "trifluoromethylating reagent",
        "O=C1OI(C(F)(F)F)c2ccccc21",
        "Togni II"
    ),
    reagent!(
        "NBS",
        ["N-bromosuccinimide"],
        "C4H4BrNO2",
        177.98,
        "halogenating reagent",
        "O=C1CCC(=O)N1Br",
        "NBS"
    ),
    reagent!(
        "NIS",
        ["N-iodosuccinimide"],
        "C4H4INO2",
        224.98,
        "halogenating reagent",
        "O=C1CCC(=O)N1I",
        "NIS"
    ),
    reagent!(
        "NCS",
        ["N-chlorosuccinimide"],
        "C4H4ClNO2",
        133.53,
        "halogenating reagent",
        "O=C1CCC(=O)N1Cl",
        "NCS"
    ),
    reagent!(
        "Br2",
        ["bromine", "dibromine"],
        "Br2",
        159.81,
        "halogenating reagent",
        "BrBr",
        "Br_{2}"
    ),
    reagent!(
        "I2",
        ["iodine", "diiodine"],
        "I2",
        253.81,
        "halogenating reagent",
        "II",
        "I_{2}"
    ),
    reagent!(
        "CBr4",
        ["carbon tetrabromide", "tetrabromomethane"],
        "CBr4",
        331.63,
        "halogenating reagent",
        "BrC(Br)(Br)Br",
        "CBr_{4}"
    ),
    reagent!(
        "PBr3",
        ["phosphorus tribromide"],
        "Br3P",
        270.69,
        "halogenating reagent",
        "BrP(Br)Br",
        "PBr_{3}"
    ),
    reagent!(
        "PCl5",
        ["phosphorus pentachloride"],
        "Cl5P",
        208.24,
        "halogenating reagent",
        "ClP(Cl)(Cl)(Cl)Cl",
        "PCl_{5}"
    ),
    reagent!(
        "SO2Cl2",
        ["sulfuryl chloride"],
        "Cl2O2S",
        134.97,
        "halogenating reagent",
        "O=S(=O)(Cl)Cl",
        "SO_{2}Cl_{2}"
    ),

    // =========================================================================
    // 3. Peptide & Amide Coupling Reagents
    // =========================================================================
    reagent!(
        "HATU",
        ["1-[bis(dimethylamino)methylene]-1H-1,2,3-triazolo[4,5-b]pyridinium 3-oxide hexafluorophosphate"],
        "C10H15F6N6OP",
        380.23,
        "coupling reagent",
        "CN(C)C(=[N+](C)C)On1nnc2cccnc21.F[P-](F)(F)(F)(F)F",
        "HATU"
    ),
    reagent!(
        "HBTU",
        ["O-(benzotriazol-1-yl)-N,N,N',N'-tetramethyluronium hexafluorophosphate"],
        "C11H16F6N5OP",
        379.24,
        "coupling reagent",
        "CN(C)C(=[N+](C)C)On1nnc2ccccc21.F[P-](F)(F)(F)(F)F",
        "HBTU"
    ),
    reagent!(
        "TBTU",
        ["O-(benzotriazol-1-yl)-N,N,N',N'-tetramethyluronium tetrafluoroborate"],
        "C11H16BF4N5O",
        321.08,
        "coupling reagent",
        "CN(C)C(=[N+](C)C)On1nnc2ccccc21.[B-](F)(F)(F)F",
        "TBTU"
    ),
    reagent!(
        "PyBOP",
        ["benzotriazol-1-yloxytripyrrolidinophosphonium hexafluorophosphate"],
        "C18H28F6N6OP2",
        520.39,
        "coupling reagent",
        "O(n1nnc2ccccc21)[P+](N1CCCC1)(N1CCCC1)N1CCCC1.F[P-](F)(F)(F)(F)F",
        "PyBOP"
    ),
    reagent!(
        "PyBrOP",
        ["bromotripyrrolidinophosphonium hexafluorophosphate"],
        "C12H24BrF6N3P2",
        466.18,
        "coupling reagent",
        "Br[P+](N1CCCC1)(N1CCCC1)N1CCCC1.F[P-](F)(F)(F)(F)F",
        "PyBrOP"
    ),
    reagent!(
        "BOP",
        ["Castro's reagent", "benzotriazol-1-yloxytris(dimethylamino)phosphonium hexafluorophosphate"],
        "C12H22F6N6OP2",
        442.28,
        "coupling reagent",
        "CN(C)[P+](N(C)C)(N(C)C)On1nnc2ccccc21.F[P-](F)(F)(F)(F)F",
        "BOP"
    ),
    reagent!(
        "EDC",
        ["EDCI", "EDAC", "1-ethyl-3-(3-dimethylaminopropyl)carbodiimide"],
        "C8H17N3",
        155.24,
        "coupling reagent",
        "CCN=C=NCCCN(C)C",
        "EDC"
    ),
    reagent!(
        "EDC·HCl",
        [
            "EDC HCl",
            "EDC-HCl",
            "EDCI·HCl",
            "EDCI HCl",
            "1-ethyl-3-(3-dimethylaminopropyl)carbodiimide hydrochloride"
        ],
        "C8H18ClN3",
        191.70,
        "coupling reagent",
        "CCN=C=NCCCN(C)C.Cl",
        "EDC·HCl"
    ),
    reagent!(
        "DCC",
        ["N,N'-dicyclohexylcarbodiimide"],
        "C13H22N2",
        206.33,
        "coupling reagent",
        "C1CCC(N=C=NC2CCCCC2)CC1",
        "DCC"
    ),
    reagent!(
        "DIC",
        ["N,N'-diisopropylcarbodiimide", "DIPC"],
        "C7H14N2",
        126.20,
        "coupling reagent",
        "CC(C)N=C=NC(C)C",
        "DIC"
    ),
    reagent!(
        "HOBt",
        ["1-hydroxybenzotriazole"],
        "C6H5N3O",
        135.12,
        "coupling additive",
        "On1nnc2ccccc21",
        "HOBt"
    ),
    reagent!(
        "HOAt",
        ["1-hydroxy-7-azabenzotriazole"],
        "C5H4N4O",
        136.11,
        "coupling additive",
        "On1nnc2cccnc21",
        "HOAt"
    ),
    reagent!(
        "Oxyma Pure",
        ["Oxyma", "ethyl cyanohydroxyiminoacetate"],
        "C5H6N2O3",
        142.11,
        "coupling additive",
        "CCOC(=O)C(=NO)C#N",
        "Oxyma Pure"
    ),
    reagent!(
        "CDI",
        ["1,1'-carbonyldiimidazole"],
        "C7H6N4O",
        162.15,
        "coupling reagent",
        "O=C(n1ccnc1)n1ccnc1",
        "CDI"
    ),
    reagent!(
        "COMU",
        ["1-[(1-(cyano-2-ethoxy-2-oxoethylideneaminooxy)dimethylaminomorpholino)]uronium hexafluorophosphate"],
        "C12H19F6N4O4P",
        428.27,
        "coupling reagent",
        "CCOC(=O)C(C#N)=NOC(=[N+](C)C)N1CCOCC1.F[P-](F)(F)(F)(F)F",
        "COMU"
    ),
    reagent!(
        "T3P",
        ["propylphosphonic anhydride", "2,4,6-tripropyl-1,3,5,2,4,6-trioxatriphosphorinane-2,4,6-trioxide"],
        "C9H21O6P3",
        318.18,
        "coupling reagent",
        "CCCP1(=O)OP(=O)(CCC)OP(=O)(CCC)O1",
        "T3P"
    ),
    reagent!(
        "TCFH",
        ["chloro-N,N,N',N'-tetramethylformamidinium hexafluorophosphate"],
        "C5H12ClF6N2P",
        280.58,
        "coupling reagent",
        "CN(C)C(Cl)=[N+](C)C.F[P-](F)(F)(F)(F)F",
        "TCFH"
    ),
    reagent!(
        "NMI",
        ["1-methylimidazole", "N-methylimidazole"],
        "C4H6N2",
        82.10,
        "coupling additive / base",
        "Cn1ccnc1",
        "NMI"
    ),
    reagent!(
        "NHS",
        ["N-hydroxysuccinimide", "HOSu"],
        "C4H5NO3",
        115.09,
        "coupling additive",
        "O=C1CCC(=O)N1O",
        "NHS"
    ),
    reagent!(
        "Mukaiyama reagent",
        ["2-chloro-1-methylpyridinium iodide", "CMPI"],
        "C6H7ClIN",
        255.48,
        "coupling reagent",
        "C[n+]1ccccc1Cl.[I-]",
        "Mukaiyama reagent"
    ),

    // =========================================================================
    // 4. Protecting-Group Reagents & Deprotection Reagents
    // =========================================================================
    reagent!(
        "Boc2O",
        ["di-tert-butyl dicarbonate", "(Boc)2O", "Boc anhydride"],
        "C10H18O5",
        218.25,
        "protecting-group reagent",
        "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C",
        "Boc_{2}O"
    ),
    reagent!(
        "Fmoc-Cl",
        ["9-fluorenylmethyl chloroformate", "FmocCl"],
        "C15H11ClO2",
        258.70,
        "protecting-group reagent",
        "O=C(Cl)OCC1c2ccccc2-c2ccccc21",
        "Fmoc-Cl"
    ),
    reagent!(
        "Cbz-Cl",
        ["benzyl chloroformate", "CbzCl", "Z-Cl"],
        "C8H7ClO2",
        170.59,
        "protecting-group reagent",
        "O=C(Cl)OCc1ccccc1",
        "Cbz-Cl"
    ),
    reagent!(
        "Alloc-Cl",
        ["allyl chloroformate", "AllocCl"],
        "C4H5ClO2",
        120.53,
        "protecting-group reagent",
        "C=CCOC(=O)Cl",
        "Alloc-Cl"
    ),
    reagent!(
        "TBSCl",
        ["TBDMSCl", "tert-butyldimethylsilyl chloride", "TBS-Cl"],
        "C6H15ClSi",
        150.72,
        "protecting-group reagent",
        "CC(C)(C)[Si](C)(C)Cl",
        "TBSCl"
    ),
    reagent!(
        "TBSOTf",
        ["TBDMSOTf", "tert-butyldimethylsilyl trifluoromethanesulfonate"],
        "C7H15F3O3SSi",
        264.34,
        "protecting-group reagent",
        "CC(C)(C)[Si](C)(C)OS(=O)(=O)C(F)(F)F",
        "TBSOTf"
    ),
    reagent!(
        "TBDPSCl",
        ["tert-butyldiphenylsilyl chloride", "TBDPS-Cl"],
        "C16H19ClSi",
        274.86,
        "protecting-group reagent",
        "CC(C)(C)[Si](Cl)(c1ccccc1)c1ccccc1",
        "TBDPSCl"
    ),
    reagent!(
        "TMSCl",
        ["chlorotrimethylsilane", "trimethylsilyl chloride", "TMS-Cl"],
        "C3H9ClSi",
        108.64,
        "protecting-group reagent",
        "C[Si](C)(C)Cl",
        "TMSCl"
    ),
    reagent!(
        "TMSOTf",
        ["trimethylsilyl trifluoromethanesulfonate"],
        "C4H9F3O3SSi",
        222.26,
        "Lewis acid / silylating reagent",
        "C[Si](C)(C)OS(=O)(=O)C(F)(F)F",
        "TMSOTf"
    ),
    reagent!(
        "TIPSCl",
        ["triisopropylsilyl chloride", "TIPS-Cl"],
        "C9H21ClSi",
        192.80,
        "protecting-group reagent",
        "CC(C)[Si](Cl)(C(C)C)C(C)C",
        "TIPSCl"
    ),
    reagent!(
        "TESCl",
        ["triethylsilyl chloride", "chlorotriethylsilane", "TES-Cl"],
        "C6H15ClSi",
        150.72,
        "protecting-group reagent",
        "CC[Si](Cl)(CC)CC",
        "TESCl"
    ),
    reagent!(
        "TBAF",
        ["tetra-n-butylammonium fluoride", "n-Bu4NF"],
        "C16H36FN",
        261.46,
        "desilylation reagent / fluoride source",
        "CCCC[N+](CCCC)(CCCC)CCCC.[F-]",
        "TBAF"
    ),
    reagent!(
        "TFA",
        ["trifluoroacetic acid", "CF3CO2H"],
        "C2HF3O2",
        114.02,
        "acid / deprotection reagent",
        "O=C(O)C(F)(F)F",
        "TFA"
    ),
    reagent!(
        "Tf2O",
        ["trifluoromethanesulfonic anhydride", "triflic anhydride"],
        "C2F6O5S2",
        282.14,
        "activating / protecting reagent",
        "O=S(=O)(C(F)(F)F)OS(=O)(=O)C(F)(F)F",
        "Tf_{2}O"
    ),
    reagent!(
        "TsCl",
        ["p-toluenesulfonyl chloride", "tosyl chloride"],
        "C7H7ClO2S",
        190.65,
        "activating / protecting reagent",
        "Cc1ccc(S(=O)(=O)Cl)cc1",
        "TsCl"
    ),
    reagent!(
        "MsCl",
        ["methanesulfonyl chloride", "mesyl chloride"],
        "CH3ClO2S",
        114.55,
        "activating / protecting reagent",
        "CS(=O)(=O)Cl",
        "MsCl"
    ),
    reagent!(
        "NsCl",
        ["2-nitrobenzenesulfonyl chloride", "nosyl chloride", "o-NsCl"],
        "C6H4ClNO4S",
        221.62,
        "protecting-group reagent",
        "O=[N+]([O-])c1ccccc1S(=O)(=O)Cl",
        "NsCl"
    ),
    reagent!(
        "Ac2O",
        ["acetic anhydride"],
        "C4H6O3",
        102.09,
        "acylating / protecting reagent",
        "CC(=O)OC(C)=O",
        "Ac_{2}O"
    ),
    reagent!(
        "AcCl",
        ["acetyl chloride"],
        "C2H3ClO",
        78.50,
        "acylating reagent",
        "CC(=O)Cl",
        "AcCl"
    ),
    reagent!(
        "BzCl",
        ["benzoyl chloride"],
        "C7H5ClO",
        140.57,
        "acylating / protecting reagent",
        "O=C(Cl)c1ccccc1",
        "BzCl"
    ),
    reagent!(
        "PivCl",
        ["pivaloyl chloride", "trimethylacetyl chloride"],
        "C5H9ClO",
        120.58,
        "acylating / protecting reagent",
        "CC(C)(C)C(=O)Cl",
        "PivCl"
    ),
    reagent!(
        "BnBr",
        ["benzyl bromide"],
        "C7H7Br",
        171.03,
        "protecting-group reagent",
        "BrCc1ccccc1",
        "BnBr"
    ),
    reagent!(
        "PMBCl",
        ["4-methoxybenzyl chloride", "p-methoxybenzyl chloride"],
        "C8H9ClO",
        156.61,
        "protecting-group reagent",
        "COc1ccc(CCl)cc1",
        "PMBCl"
    ),
    reagent!(
        "MOMCl",
        ["chloromethyl methyl ether"],
        "C2H5ClO",
        80.51,
        "protecting-group reagent",
        "COCCl",
        "MOMCl"
    ),
    reagent!(
        "SEMCl",
        ["2-(trimethylsilyl)ethoxymethyl chloride"],
        "C6H15ClOSi",
        166.72,
        "protecting-group reagent",
        "C[Si](C)(C)CCOCCl",
        "SEMCl"
    ),
    reagent!(
        "DHP",
        ["3,4-dihydro-2H-pyran", "THP reagent"],
        "C5H8O",
        84.12,
        "protecting-group reagent",
        "C1C=COCC1",
        "DHP"
    ),
    reagent!(
        "TrCl",
        ["trityl chloride", "triphenylmethyl chloride"],
        "C19H15Cl",
        278.78,
        "protecting-group reagent",
        "ClC(c1ccccc1)(c1ccccc1)c1ccccc1",
        "TrCl"
    ),
    reagent!(
        "BBr3",
        ["boron tribromide"],
        "BBr3",
        250.52,
        "Lewis acid / demethylation reagent",
        "BrB(Br)Br",
        "BBr_{3}"
    ),
    reagent!(
        "TMSI",
        ["iodotrimethylsilane", "trimethylsilyl iodide"],
        "C3H9ISi",
        200.09,
        "deprotection reagent",
        "C[Si](C)(C)I",
        "TMSI"
    ),
    reagent!(
        "p-TsOH",
        ["TsOH", "p-toluenesulfonic acid", "PTSA"],
        "C7H8O3S",
        172.20,
        "acid catalyst",
        "Cc1ccc(S(=O)(=O)O)cc1",
        "*p*-TsOH"
    ),
    reagent!(
        "PPTS",
        ["pyridinium p-toluenesulfonate"],
        "C12H13NO3S",
        251.30,
        "mild acid catalyst",
        "Cc1ccc(S(=O)(=O)[O-])cc1.[nH+]1ccccc1",
        "PPTS"
    ),
    reagent!(
        "CSA",
        ["camphorsulfonic acid", "10-camphorsulfonic acid"],
        "C10H16O4S",
        232.30,
        "chiral acid catalyst",
        "CC1(C)C2CCC1(CS(=O)(=O)O)C(=O)C2",
        "CSA"
    ),
    reagent!(
        "TfOH",
        ["trifluoromethanesulfonic acid", "triflic acid"],
        "CHF3O3S",
        150.08,
        "superacid",
        "O=S(=O)(O)C(F)(F)F",
        "TfOH"
    ),
    reagent!(
        "MsOH",
        ["methanesulfonic acid"],
        "CH4O3S",
        96.11,
        "strong acid",
        "CS(=O)(=O)O",
        "MsOH"
    ),

    // =========================================================================
    // 5. Transition-Metal Catalysts, Precatalysts & Lewis Acids
    // =========================================================================
    reagent!(
        "Pd(PPh3)4",
        ["tetrakis(triphenylphosphine)palladium(0)", "tetrakis"],
        "C72H60P4Pd",
        1155.56,
        "transition-metal catalyst",
        "",
        "organometallic Pd(0) tetrakis(triphenylphosphine) complex",
        "Pd(PPh_{3})_{4}"
    ),
    reagent!(
        "Pd(OAc)2",
        ["palladium(II) acetate", "palladium acetate"],
        "C4H6O4Pd",
        224.51,
        "transition-metal catalyst",
        "CC(=O)[O-].CC(=O)[O-].[Pd+2]",
        "Pd(II) acetate ionic representation",
        "Pd(OAc)_{2}"
    ),
    reagent!(
        "Pd2(dba)3",
        ["tris(dibenzylideneacetone)dipalladium(0)", "Pd2dba3"],
        "C51H42O3Pd2",
        915.72,
        "transition-metal catalyst",
        "",
        "organometallic Pd(0) dibenzylideneacetone dimer",
        "Pd_{2}(dba)_{3}"
    ),
    reagent!(
        "Pd(dppf)Cl2",
        ["[1,1'-bis(diphenylphosphino)ferrocene]dichloropalladium(II)", "PdCl2(dppf)"],
        "C34H28Cl2FeP2Pd",
        731.70,
        "transition-metal catalyst",
        "",
        "organometallic Pd(II) ferrocenyl-diphosphine complex",
        "Pd(dppf)Cl_{2}"
    ),
    reagent!(
        "Pd(PPh3)2Cl2",
        ["PdCl2(PPh3)2", "bis(triphenylphosphine)palladium(II) dichloride"],
        "C36H30Cl2P2Pd",
        701.90,
        "transition-metal catalyst",
        "",
        "organometallic Pd(II) bis(triphenylphosphine) dichloride complex",
        "Pd(PPh_{3})_{2}Cl_{2}"
    ),
    reagent!(
        "Pd(dba)2",
        ["bis(dibenzylideneacetone)palladium(0)"],
        "C34H28O2Pd",
        575.01,
        "transition-metal catalyst",
        "",
        "organometallic Pd(0) bis(dba) complex",
        "Pd(dba)_{2}"
    ),
    reagent!(
        "PdCl2(MeCN)2",
        ["bis(acetonitrile)dichloropalladium(II)"],
        "C4H6Cl2N2Pd",
        259.43,
        "transition-metal catalyst",
        "",
        "organometallic Pd(II) bis(acetonitrile) complex",
        "PdCl_{2}(MeCN)_{2}"
    ),
    reagent!(
        "Pd/C",
        ["palladium on carbon", "10% Pd/C", "5% Pd/C"],
        "Pd",
        106.42,
        "hydrogenation catalyst",
        "",
        "heterogeneous palladium supported on activated carbon",
        "Pd/C"
    ),
    reagent!(
        "Pd(OH)2/C",
        ["Pearlman's catalyst", "palladium hydroxide on carbon"],
        "H2O2Pd",
        140.43,
        "hydrogenation catalyst",
        "",
        "heterogeneous palladium hydroxide on carbon",
        "Pd(OH)_{2}/C"
    ),
    reagent!(
        "Lindlar catalyst",
        ["Pd/CaCO3/Pb", "Lindlar's catalyst"],
        "Pd",
        106.42,
        "hydrogenation catalyst",
        "",
        "heterogeneous poisoned Pd on CaCO3 for cis-alkene semihydrogenation",
        "Lindlar cat."
    ),
    reagent!(
        "Grubbs II",
        ["Grubbs 2nd generation", "Grubbs second-generation catalyst", "G-II"],
        "C46H65Cl2N2PRu",
        848.97,
        "metathesis catalyst",
        "",
        "organometallic Ru(II) benzylidene NHC metathesis catalyst",
        "Grubbs II"
    ),
    reagent!(
        "Hoveyda-Grubbs II",
        ["HG-II", "Hoveyda-Grubbs 2nd generation", "Hoveyda-Grubbs second-generation catalyst"],
        "C31H38Cl2N2ORu",
        626.62,
        "metathesis catalyst",
        "",
        "organometallic Ru(II) isopropoxybenzylidene NHC metathesis catalyst",
        "Hoveyda–Grubbs II"
    ),
    reagent!(
        "Grubbs I",
        ["Grubbs 1st generation", "G-I"],
        "C43H72Cl2P2Ru",
        822.96,
        "metathesis catalyst",
        "",
        "organometallic Ru(II) benzylidene bis(PCy3) metathesis catalyst",
        "Grubbs I"
    ),
    reagent!(
        "CuI",
        ["copper(I) iodide", "cuprous iodide"],
        "CuI",
        190.45,
        "transition-metal catalyst",
        "[Cu+].[I-]",
        "CuI"
    ),
    reagent!(
        "CuBr",
        ["copper(I) bromide"],
        "BrCu",
        143.45,
        "transition-metal catalyst",
        "[Cu+].[Br-]",
        "CuBr"
    ),
    reagent!(
        "CuCl",
        ["copper(I) chloride"],
        "ClCu",
        99.00,
        "transition-metal catalyst",
        "[Cu+].[Cl-]",
        "CuCl"
    ),
    reagent!(
        "Cu(OAc)2",
        ["copper(II) acetate"],
        "C4H6CuO4",
        181.63,
        "oxidant / catalyst",
        "CC(=O)[O-].CC(=O)[O-].[Cu+2]",
        "Cu(OAc)_{2}"
    ),
    reagent!(
        "Cu(OTf)2",
        ["copper(II) triflate", "copper(II) trifluoromethanesulfonate"],
        "C2CuF6O6S2",
        361.68,
        "Lewis acid / catalyst",
        "O=S(=O)([O-])C(F)(F)F.O=S(=O)([O-])C(F)(F)F.[Cu+2]",
        "Cu(OTf)_{2}"
    ),
    reagent!(
        "CuCN",
        ["copper(I) cyanide"],
        "CCuN",
        89.56,
        "cyanating / cuprate reagent",
        "[C-]#N.[Cu+]",
        "CuCN"
    ),
    reagent!(
        "NiCl2·glyme",
        ["NiCl2(dme)", "nickel(II) chloride ethylene glycol dimethyl ether complex", "NiCl2·DME"],
        "C4H10Cl2NiO2",
        219.72,
        "transition-metal catalyst",
        "COCCOC.[Cl-].[Cl-].[Ni+2]",
        "Ni(II) chloride glyme solvate",
        "NiCl_{2}·glyme"
    ),
    reagent!(
        "NiBr2·glyme",
        ["NiBr2(dme)", "nickel(II) bromide ethylene glycol dimethyl ether complex"],
        "C4H10Br2NiO2",
        308.62,
        "transition-metal catalyst",
        "COCCOC.[Br-].[Br-].[Ni+2]",
        "Ni(II) bromide glyme solvate",
        "NiBr_{2}·glyme"
    ),
    reagent!(
        "Ni(cod)2",
        ["bis(1,5-cyclooctadiene)nickel(0)"],
        "C16H24Ni",
        275.06,
        "transition-metal catalyst",
        "",
        "organometallic Ni(0) bis(1,5-cyclooctadiene) complex",
        "Ni(cod)_{2}"
    ),
    reagent!(
        "Rh2(OAc)4",
        ["rhodium(II) acetate dimer"],
        "C8H12O8Rh2",
        441.99,
        "transition-metal catalyst",
        "",
        "dirhodium(II) paddlewheel tetrakis(acetate) complex",
        "Rh_{2}(OAc)_{4}"
    ),
    reagent!(
        "Wilkinson's catalyst",
        ["RhCl(PPh3)3", "chlorotris(triphenylphosphine)rhodium(I)"],
        "C54H45ClP3Rh",
        925.22,
        "hydrogenation catalyst",
        "",
        "organometallic Rh(I) tris(triphenylphosphine) complex",
        "RhCl(PPh_{3})_{3}"
    ),
    reagent!(
        "[Ir(OMe)(cod)]2",
        ["(1,5-cyclooctadiene)(methoxy)iridium(I) dimer"],
        "C18H30Ir2O2",
        662.86,
        "C-H borylation catalyst",
        "",
        "organometallic Ir(I) methoxo-bridged dimer",
        "[Ir(OMe)(cod)]_{2}"
    ),
    reagent!(
        "BF3·OEt2",
        ["boron trifluoride diethyl etherate", "BF3·Et2O"],
        "C4H10BF3O",
        141.93,
        "Lewis acid",
        "CCOCC.FB(F)F",
        "BF_{3}·OEt_{2}"
    ),
    reagent!(
        "AlCl3",
        ["aluminum chloride", "aluminium trichloride"],
        "AlCl3",
        133.34,
        "Lewis acid",
        "Cl[Al](Cl)Cl",
        "AlCl_{3}"
    ),
    reagent!(
        "TiCl4",
        ["titanium(IV) chloride", "titanium tetrachloride"],
        "Cl4Ti",
        189.68,
        "Lewis acid",
        "Cl[Ti](Cl)(Cl)Cl",
        "TiCl_{4}"
    ),
    reagent!(
        "Ti(OiPr)4",
        ["titanium(IV) isopropoxide"],
        "C12H28O4Ti",
        284.22,
        "Lewis acid / Sharpless catalyst",
        "CC(C)O[Ti](OC(C)C)(OC(C)C)OC(C)C",
        "Ti(O*i*-Pr)_{4}"
    ),
    reagent!(
        "SnCl4",
        ["tin(IV) chloride", "stannic chloride"],
        "Cl4Sn",
        260.52,
        "Lewis acid",
        "Cl[Sn](Cl)(Cl)Cl",
        "SnCl_{4}"
    ),
    reagent!(
        "FeCl3",
        ["iron(III) chloride", "ferric chloride"],
        "Cl3Fe",
        162.20,
        "Lewis acid / oxidant",
        "[Cl-].[Cl-].[Cl-].[Fe+3]",
        "FeCl_{3}"
    ),
    reagent!(
        "ZnCl2",
        ["zinc chloride"],
        "Cl2Zn",
        136.30,
        "Lewis acid",
        "[Cl-].[Cl-].[Zn+2]",
        "ZnCl_{2}"
    ),
    reagent!(
        "ZnBr2",
        ["zinc bromide"],
        "Br2Zn",
        225.20,
        "Lewis acid",
        "[Br-].[Br-].[Zn+2]",
        "ZnBr_{2}"
    ),
    reagent!(
        "Sc(OTf)3",
        ["scandium(III) triflate", "scandium trifluoromethanesulfonate"],
        "C3F9O9S3Sc",
        492.16,
        "water-tolerant Lewis acid",
        "O=S(=O)([O-])C(F)(F)F.O=S(=O)([O-])C(F)(F)F.O=S(=O)([O-])C(F)(F)F.[Sc+3]",
        "Sc(OTf)_{3}"
    ),
    reagent!(
        "AgOTf",
        ["silver(I) triflate", "silver trifluoromethanesulfonate"],
        "CAgF3O3S",
        256.94,
        "halide scavenger / Lewis acid",
        "O=S(=O)([O-])C(F)(F)F.[Ag+]",
        "AgOTf"
    ),
    reagent!(
        "Ag2O",
        ["silver(I) oxide"],
        "Ag2O",
        231.74,
        "halide scavenger / base",
        "[O-2].[Ag+].[Ag+]",
        "Ag_{2}O"
    ),
    reagent!(
        "Ag2CO3",
        ["silver(I) carbonate"],
        "CAg2O3",
        275.75,
        "halide scavenger / oxidant",
        "O=C([O-])[O-].[Ag+].[Ag+]",
        "Ag_{2}CO_{3}"
    ),

    // =========================================================================
    // 6. Phosphine, Bipyridine & NHC Ligands
    // =========================================================================
    reagent!(
        "XPhos",
        ["2-dicyclohexylphosphino-2',4',6'-triisopropylbiphenyl"],
        "C33H49P",
        476.72,
        "ligand",
        "CC(C)c1cc(C(C)C)c(-c2ccccc2P(C2CCCCC2)C2CCCCC2)c(C(C)C)c1",
        "XPhos"
    ),
    reagent!(
        "SPhos",
        ["2-dicyclohexylphosphino-2',6'-dimethoxybiphenyl"],
        "C26H35O2P",
        410.53,
        "ligand",
        "COc1cccc(OC)c1-c1ccccc1P(C1CCCCC1)C1CCCCC1",
        "SPhos"
    ),
    reagent!(
        "RuPhos",
        ["2-dicyclohexylphosphino-2',6'-diisopropoxybiphenyl"],
        "C30H43O2P",
        466.64,
        "ligand",
        "CC(C)Oc1cccc(OC(C)C)c1-c1ccccc1P(C1CCCCC1)C1CCCCC1",
        "RuPhos"
    ),
    reagent!(
        "BrettPhos",
        ["2-(dicyclohexylphosphino)-3,6-dimethoxy-2',4',6'-triisopropyl-1,1'-biphenyl"],
        "C35H53O2P",
        536.77,
        "ligand",
        "COc1ccc(OC)c(P(C2CCCCC2)C2CCCCC2)c1-c1c(C(C)C)cc(C(C)C)cc1C(C)C",
        "BrettPhos"
    ),
    reagent!(
        "tBuXPhos",
        ["2-di-tert-butylphosphino-2',4',6'-triisopropylbiphenyl", "t-BuXPhos"],
        "C29H45P",
        424.64,
        "ligand",
        "CC(C)c1cc(C(C)C)c(-c2ccccc2P(C(C)(C)C)C(C)(C)C)c(C(C)C)c1",
        "*t*-BuXPhos"
    ),
    reagent!(
        "tBuBrettPhos",
        ["2-(di-tert-butylphosphino)-3,6-dimethoxy-2',4',6'-triisopropyl-1,1'-biphenyl"],
        "C31H49O2P",
        484.69,
        "ligand",
        "COc1ccc(OC)c(P(C(C)(C)C)C(C)(C)C)c1-c1c(C(C)C)cc(C(C)C)cc1C(C)C",
        "*t*-BuBrettPhos"
    ),
    reagent!(
        "DavePhos",
        ["2-dicyclohexylphosphino-2'-(N,N-dimethylamino)biphenyl"],
        "C26H36NP",
        393.54,
        "ligand",
        "CN(C)c1ccccc1-c1ccccc1P(C1CCCCC1)C1CCCCC1",
        "DavePhos"
    ),
    reagent!(
        "JohnPhos",
        ["(2-biphenyl)di-tert-butylphosphine"],
        "C20H27P",
        298.40,
        "ligand",
        "CC(C)(C)P(c1ccccc1-c1ccccc1)C(C)(C)C",
        "JohnPhos"
    ),
    reagent!(
        "CPhos",
        ["2-dicyclohexylphosphino-2',6'-bis(N,N-dimethylamino)biphenyl"],
        "C28H41N2P",
        436.61,
        "ligand",
        "CN(C)c1cccc(N(C)C)c1-c1ccccc1P(C1CCCCC1)C1CCCCC1",
        "CPhos"
    ),
    reagent!(
        "BINAP",
        ["2,2'-bis(diphenylphosphino)-1,1'-binaphthyl", "(R)-BINAP", "(S)-BINAP"],
        "C44H32P2",
        622.67,
        "chiral ligand",
        "c1ccc(P(c2ccccc2)c2ccc3ccccc3c2-c2c(P(c3ccccc3)c3ccccc3)ccc3ccccc23)cc1",
        "BINAP"
    ),
    reagent!(
        "dppf",
        ["1,1'-bis(diphenylphosphino)ferrocene"],
        "C34H28FeP2",
        554.38,
        "ligand",
        "",
        "organometallic ferrocenyl diphosphine ligand",
        "dppf"
    ),
    reagent!(
        "Xantphos",
        ["4,5-bis(diphenylphosphino)-9,9-dimethylxanthene"],
        "C39H32OP2",
        578.62,
        "ligand",
        "CC1(C)c2cccc(P(c3ccccc3)c3ccccc3)c2Oc2c(P(c3ccccc3)c3ccccc3)cccc21",
        "Xantphos"
    ),
    reagent!(
        "dppe",
        ["1,2-bis(diphenylphosphino)ethane"],
        "C26H24P2",
        398.42,
        "ligand",
        "c1ccc(P(CCP(c2ccccc2)c2ccccc2)c2ccccc2)cc1",
        "dppe"
    ),
    reagent!(
        "dppp",
        ["1,3-bis(diphenylphosphino)propane"],
        "C27H26P2",
        412.44,
        "ligand",
        "c1ccc(P(CCCP(c2ccccc2)c2ccccc2)c2ccccc2)cc1",
        "dppp"
    ),
    reagent!(
        "dppb",
        ["1,4-bis(diphenylphosphino)butane"],
        "C28H28P2",
        426.47,
        "ligand",
        "c1ccc(P(CCCCP(c2ccccc2)c2ccccc2)c2ccccc2)cc1",
        "dppb"
    ),
    reagent!(
        "PPh3",
        ["triphenylphosphine", "Ph3P"],
        "C18H15P",
        262.29,
        "ligand / Mitsunobu & Wittig reagent",
        "c1ccc(P(c2ccccc2)c2ccccc2)cc1",
        "PPh_{3}"
    ),
    reagent!(
        "PCy3",
        ["tricyclohexylphosphine"],
        "C18H33P",
        280.43,
        "ligand",
        "C1CCC(P(C2CCCCC2)C2CCCCC2)CC1",
        "PCy_{3}"
    ),
    reagent!(
        "P(tBu)3",
        ["tri-tert-butylphosphine", "P(t-Bu)3"],
        "C12H27P",
        202.32,
        "ligand",
        "CC(C)(C)P(C(C)(C)C)C(C)(C)C",
        "P(*t*-Bu)_{3}"
    ),
    reagent!(
        "P(o-tol)3",
        ["tri(o-tolyl)phosphine"],
        "C21H21P",
        304.37,
        "ligand",
        "Cc1ccccc1P(c1ccccc1C)c1ccccc1C",
        "P(*o*-tol)_{3}"
    ),
    reagent!(
        "dtbbpy",
        ["4,4'-di-tert-butyl-2,2'-bipyridine", "dtbpy"],
        "C18H24N2",
        268.40,
        "ligand",
        "CC(C)(C)c1ccnc(-c2cc(C(C)(C)C)ccn2)c1",
        "dtbbpy"
    ),
    reagent!(
        "bpy",
        ["2,2'-bipyridine", "bipy"],
        "C10H8N2",
        156.18,
        "ligand",
        "c1ccc(-c2ccccn2)nc1",
        "bpy"
    ),
    reagent!(
        "phen",
        ["1,10-phenanthroline", "o-phenanthroline"],
        "C12H8N2",
        180.21,
        "ligand",
        "c1cnc2c(c1)ccc1cccnc12",
        "phen"
    ),
    reagent!(
        "4,4'-dMeObpy",
        ["4,4'-dimethoxy-2,2'-bipyridine", "dOMebpy"],
        "C12H12N2O2",
        216.24,
        "ligand",
        "COc1ccnc(-c2cc(OC)ccn2)c1",
        "4,4'-dMeObpy"
    ),
    reagent!(
        "TMEDA",
        ["N,N,N',N'-tetramethylethylenediamine"],
        "C6H16N2",
        116.20,
        "ligand / chelating additive",
        "CN(C)CCN(C)C",
        "TMEDA"
    ),
    reagent!(
        "DMEDA",
        ["N,N'-dimethylethylenediamine"],
        "C4H12N2",
        88.15,
        "ligand",
        "CNCCNC",
        "DMEDA"
    ),
    reagent!(
        "L-Proline",
        ["proline", "(S)-proline"],
        "C5H9NO2",
        115.13,
        "organocatalyst / ligand",
        "O=C(O)[C@@H]1CCCN1",
        "L-Proline"
    ),
    reagent!(
        "IPr·HCl",
        ["1,3-bis(2,6-diisopropylphenyl)imidazolium chloride"],
        "C27H37ClN2",
        425.05,
        "NHC ligand precursor",
        "CC(C)c1cccc(C(C)C)c1-n1cc[n+](-c2c(C(C)C)cccc2C(C)C)c1.[Cl-]",
        "IPr·HCl"
    ),
    reagent!(
        "IMes·HCl",
        ["1,3-dimesitylimidazolium chloride"],
        "C21H25ClN2",
        340.89,
        "NHC ligand precursor",
        "Cc1cc(C)c(-n2cc[n+](-c3c(C)cc(C)cc3C)c2)c(C)c1.[Cl-]",
        "IMes·HCl"
    ),

    // =========================================================================
    // 7. Organic & Inorganic Bases and Organometallics
    // =========================================================================
    reagent!(
        "DBU",
        ["1,8-diazabicyclo[5.4.0]undec-7-ene"],
        "C9H16N2",
        152.24,
        "organic base",
        "C1CCC2=NCCCN2CC1",
        "DBU"
    ),
    reagent!(
        "DABCO",
        ["1,4-diazabicyclo[2.2.2]octane", "triethylenediamine"],
        "C6H12N2",
        112.17,
        "organic base / nucleophilic catalyst",
        "C1CN2CCN1CC2",
        "DABCO"
    ),
    reagent!(
        "DIPEA",
        ["DIEA", "Hunig's base", "Hünig's base", "N,N-diisopropylethylamine", "i-Pr2NEt"],
        "C8H19N",
        129.24,
        "organic base",
        "CCN(C(C)C)C(C)C",
        "DIPEA"
    ),
    reagent!(
        "Et3N",
        ["TEA", "triethylamine", "NEt3"],
        "C6H15N",
        101.19,
        "organic base",
        "CCN(CC)CC",
        "Et_{3}N"
    ),
    reagent!(
        "DMAP",
        ["4-dimethylaminopyridine", "4-(dimethylamino)pyridine"],
        "C7H10N2",
        122.17,
        "nucleophilic acylation catalyst / base",
        "CN(C)c1ccncc1",
        "DMAP"
    ),
    reagent!(
        "Pyridine",
        ["py", "C5H5N"],
        "C5H5N",
        79.10,
        "organic base / solvent",
        "c1ccncc1",
        "pyridine"
    ),
    reagent!(
        "2,6-lutidine",
        ["2,6-dimethylpyridine", "lutidine"],
        "C7H9N",
        107.15,
        "hindered organic base",
        "Cc1cccc(C)n1",
        "2,6-lutidine"
    ),
    reagent!(
        "2,4,6-collidine",
        ["2,4,6-trimethylpyridine", "collidine"],
        "C8H11N",
        121.18,
        "hindered organic base",
        "Cc1cc(C)nc(C)c1",
        "2,4,6-collidine"
    ),
    reagent!(
        "NMM",
        ["N-methylmorpholine", "4-methylmorpholine"],
        "C5H11NO",
        101.15,
        "organic base",
        "CN1CCOCC1",
        "NMM"
    ),
    reagent!(
        "TMP",
        ["2,2,6,6-tetramethylpiperidine"],
        "C9H19N",
        141.25,
        "hindered base",
        "CC1(C)CCCC(C)(C)N1",
        "TMP"
    ),
    reagent!(
        "Imidazole",
        ["ImH"],
        "C3H4N2",
        68.08,
        "organic base / silylation catalyst",
        "c1c[nH]cn1",
        "imidazole"
    ),
    reagent!(
        "BTMG",
        ["Barton's base", "2-tert-butyl-1,1,3,3-tetramethylguanidine"],
        "C9H21N3",
        171.28,
        "hindered guanidine base",
        "CC(C)(C)N=C(N(C)C)N(C)C",
        "BTMG"
    ),
    reagent!(
        "Proton-Sponge",
        ["1,8-bis(dimethylamino)naphthalene", "DMAN"],
        "C14H18N2",
        214.31,
        "non-nucleophilic organic base",
        "CN(C)c1cccc2cccc(N(C)C)c12",
        "Proton-Sponge"
    ),
    reagent!(
        "Cs2CO3",
        ["cesium carbonate", "caesium carbonate"],
        "CCs2O3",
        325.82,
        "inorganic base",
        "O=C([O-])[O-].[Cs+].[Cs+]",
        "Cs_{2}CO_{3}"
    ),
    reagent!(
        "K2CO3",
        ["potassium carbonate"],
        "CK2O3",
        138.21,
        "inorganic base",
        "O=C([O-])[O-].[K+].[K+]",
        "K_{2}CO_{3}"
    ),
    reagent!(
        "Na2CO3",
        ["sodium carbonate"],
        "CNa2O3",
        105.99,
        "inorganic base",
        "O=C([O-])[O-].[Na+].[Na+]",
        "Na_{2}CO_{3}"
    ),
    reagent!(
        "NaHCO3",
        ["sodium bicarbonate", "sodium hydrogen carbonate"],
        "CHNaO3",
        84.01,
        "mild inorganic base",
        "O=C([O-])O.[Na+]",
        "NaHCO_{3}"
    ),
    reagent!(
        "K3PO4",
        ["potassium phosphate tribasic", "tripotassium phosphate"],
        "K3O4P",
        212.27,
        "inorganic base",
        "O=P([O-])([O-])[O-].[K+].[K+].[K+]",
        "K_{3}PO_{4}"
    ),
    reagent!(
        "K2HPO4",
        ["dipotassium hydrogen phosphate", "potassium phosphate dibasic"],
        "HK2O4P",
        174.18,
        "inorganic base / buffer",
        "O=P([O-])([O-])O.[K+].[K+]",
        "K_{2}HPO_{4}"
    ),
    reagent!(
        "KOtBu",
        ["potassium tert-butoxide", "t-BuOK", "KOt-Bu"],
        "C4H9KO",
        112.21,
        "strong alkoxide base",
        "CC(C)(C)[O-].[K+]",
        "KO*t*-Bu"
    ),
    reagent!(
        "NaOtBu",
        ["sodium tert-butoxide", "t-BuONa", "NaOt-Bu"],
        "C4H9NaO",
        96.10,
        "strong alkoxide base",
        "CC(C)(C)[O-].[Na+]",
        "NaO*t*-Bu"
    ),
    reagent!(
        "NaOMe",
        ["sodium methoxide", "MeONa"],
        "CH3NaO",
        54.02,
        "alkoxide base",
        "C[O-].[Na+]",
        "NaOMe"
    ),
    reagent!(
        "NaOEt",
        ["sodium ethoxide", "EtONa"],
        "C2H5NaO",
        68.05,
        "alkoxide base",
        "CC[O-].[Na+]",
        "NaOEt"
    ),
    reagent!(
        "NaOH",
        ["sodium hydroxide"],
        "HNaO",
        40.00,
        "inorganic base",
        "[OH-].[Na+]",
        "NaOH"
    ),
    reagent!(
        "KOH",
        ["potassium hydroxide"],
        "HKO",
        56.11,
        "inorganic base",
        "[OH-].[K+]",
        "KOH"
    ),
    reagent!(
        "LiOH",
        ["lithium hydroxide", "lithium hydroxide anhydrous"],
        "HLiO",
        23.95,
        "inorganic base / ester saponification",
        "[OH-].[Li+]",
        "LiOH"
    ),
    reagent!(
        "LiOH·H2O",
        ["LiOH H2O", "lithium hydroxide monohydrate"],
        "H3LiO2",
        41.96,
        "inorganic base / ester saponification",
        "[OH-].[Li+].O",
        "LiOH·H_{2}O"
    ),
    reagent!(
        "CsF",
        ["cesium fluoride"],
        "CsF",
        151.90,
        "fluoride base / desilylating agent",
        "[F-].[Cs+]",
        "CsF"
    ),
    reagent!(
        "KF",
        ["potassium fluoride"],
        "FK",
        58.10,
        "fluoride base",
        "[F-].[K+]",
        "KF"
    ),
    reagent!(
        "NaH",
        ["sodium hydride"],
        "HNa",
        24.00,
        "strong hydride base",
        "[H-].[Na+]",
        "NaH"
    ),
    reagent!(
        "KH",
        ["potassium hydride"],
        "HK",
        40.11,
        "strong hydride base",
        "[H-].[K+]",
        "KH"
    ),
    reagent!(
        "n-BuLi",
        ["n-butyllithium", "BuLi", "nBuLi"],
        "C4H9Li",
        64.06,
        "organolithium base / nucleophile",
        "CCC[CH2-].[Li+]",
        "*n*-BuLi"
    ),
    reagent!(
        "s-BuLi",
        ["sec-butyllithium", "sBuLi"],
        "C4H9Li",
        64.06,
        "organolithium base",
        "CC[CH-]C.[Li+]",
        "*s*-BuLi"
    ),
    reagent!(
        "t-BuLi",
        ["tert-butyllithium", "tBuLi"],
        "C4H9Li",
        64.06,
        "organolithium base",
        "C[C-](C)C.[Li+]",
        "*t*-BuLi"
    ),
    reagent!(
        "MeLi",
        ["methyllithium"],
        "CH3Li",
        21.98,
        "organolithium nucleophile / base",
        "[CH3-].[Li+]",
        "MeLi"
    ),
    reagent!(
        "LDA",
        ["lithium diisopropylamide"],
        "C6H14LiN",
        107.12,
        "strong non-nucleophilic amide base",
        "CC(C)[N-]C(C)C.[Li+]",
        "LDA"
    ),
    reagent!(
        "LiHMDS",
        ["LHMDS", "lithium bis(trimethylsilyl)amide"],
        "C6H18LiNSi2",
        167.33,
        "strong non-nucleophilic amide base",
        "C[Si](C)(C)[N-][Si](C)(C)C.[Li+]",
        "LiHMDS"
    ),
    reagent!(
        "NaHMDS",
        ["sodium bis(trimethylsilyl)amide"],
        "C6H18NNaSi2",
        183.37,
        "strong non-nucleophilic amide base",
        "C[Si](C)(C)[N-][Si](C)(C)C.[Na+]",
        "NaHMDS"
    ),
    reagent!(
        "KHMDS",
        ["potassium bis(trimethylsilyl)amide"],
        "C6H18KNSi2",
        199.48,
        "strong non-nucleophilic amide base",
        "C[Si](C)(C)[N-][Si](C)(C)C.[K+]",
        "KHMDS"
    ),
    reagent!(
        "iPrMgCl·LiCl",
        ["Turbo Grignard", "Knochel's reagent", "isopropylmagnesium chloride lithium chloride complex"],
        "C3H7Cl2LiMg",
        145.24,
        "halogen-magnesium exchange reagent",
        "C[CH-]C.[Mg+2].[Cl-].[Li+].[Cl-]",
        "organometallic Grignard-LiCl ate complex",
        "*i*-PrMgCl·LiCl"
    ),
    reagent!(
        "MeMgBr",
        ["methylmagnesium bromide"],
        "CH3BrMg",
        119.24,
        "Grignard reagent",
        "[CH3-].[Mg+2].[Br-]",
        "MeMgBr"
    ),

    // =========================================================================
    // 8. Mitsunobu, Activation, Borylation, Formylation & Special Reagents
    // =========================================================================
    reagent!(
        "DEAD",
        ["diethyl azodicarboxylate"],
        "C6H10N2O4",
        174.15,
        "Mitsunobu reagent",
        "CCOC(=O)N=NC(=O)OCC",
        "DEAD"
    ),
    reagent!(
        "DIAD",
        ["diisopropyl azodicarboxylate"],
        "C8H14N2O4",
        202.21,
        "Mitsunobu reagent",
        "CC(C)OC(=O)N=NC(=O)OC(C)C",
        "DIAD"
    ),
    reagent!(
        "DBAD",
        ["di-tert-butyl azodicarboxylate"],
        "C10H18N2O4",
        230.26,
        "Mitsunobu reagent",
        "CC(C)(C)OC(=O)N=NC(=O)OC(C)(C)C",
        "DBAD"
    ),
    reagent!(
        "ADDP",
        ["1,1'-(azodicarbonyl)dipiperidine"],
        "C12H20N4O2",
        252.31,
        "Mitsunobu reagent",
        "O=C(N=NC(=O)N1CCCCC1)N1CCCCC1",
        "ADDP"
    ),
    reagent!(
        "SOCl2",
        ["thionyl chloride"],
        "Cl2OS",
        118.97,
        "chlorinating / activating reagent",
        "O=S(Cl)Cl",
        "SOCl_{2}"
    ),
    reagent!(
        "POCl3",
        ["phosphorus oxychloride", "phosphoryl chloride"],
        "Cl3OP",
        153.33,
        "chlorinating / Vilsmeier reagent",
        "O=P(Cl)(Cl)Cl",
        "POCl_{3}"
    ),
    reagent!(
        "(COCl)2",
        ["oxalyl chloride", "ClCOCOCl"],
        "C2Cl2O2",
        126.93,
        "acyl chloride / Swern reagent",
        "O=C(Cl)C(=O)Cl",
        "(COCl)_{2}"
    ),
    reagent!(
        "B2pin2",
        ["bis(pinacolato)diboron", "(Bpin)2"],
        "C12H24B2O4",
        253.94,
        "borylation reagent",
        "CC1(C)OB(B2OC(C)(C)C(C)(C)O2)OC1(C)C",
        "B_{2}pin_{2}"
    ),
    reagent!(
        "HBpin",
        ["pinacolborane", "4,4,5,5-tetramethyl-1,3,2-dioxaborolane"],
        "C6H13BO2",
        127.98,
        "hydroboration / borylation reagent",
        "CC1(C)OBOC1(C)C",
        "HBpin"
    ),
    reagent!(
        "9-BBN",
        ["9-borabicyclo[3.3.1]nonane"],
        "C8H15B",
        122.02,
        "hydroboration reagent",
        "B1C2CCCC1CCC2",
        "9-BBN"
    ),
    reagent!(
        "DMFDMA",
        ["DMF-DMA", "N,N-dimethylformamide dimethyl acetal"],
        "C5H13NO2",
        119.16,
        "formylation / enaminone reagent",
        "COC(OC)N(C)C",
        "DMF-DMA"
    ),
    reagent!(
        "Lawesson's reagent",
        ["LR", "2,4-bis(4-methoxyphenyl)-1,3,2,4-dithiadiphosphetane-2,4-disulfide"],
        "C14H14O2P2S4",
        404.47,
        "thionation reagent",
        "COc1ccc(P2(=S)SP(=S)(c3ccc(OC)cc3)S2)cc1",
        "Lawesson's reagent"
    ),
    reagent!(
        "Burgess reagent",
        ["methyl N-(triethylammoniumsulfonyl)carbamate"],
        "C8H18N2O4S",
        238.30,
        "dehydrating reagent",
        "CC[N+](CC)(CC)S(=O)(=O)[N-]C(=O)OC",
        "Burgess reagent"
    ),
    reagent!(
        "TMSCHN2",
        ["trimethylsilyldiazomethane", "TMS-diazomethane"],
        "C4H10N2Si",
        114.22,
        "methylating / homologation reagent",
        "C[Si](C)(C)C=[N+]=[N-]",
        "TMSCHN_{2}"
    ),
    reagent!(
        "MeI",
        ["iodomethane", "methyl iodide"],
        "CH3I",
        141.94,
        "methylating reagent",
        "CI",
        "MeI"
    ),
    reagent!(
        "Me2SO4",
        ["dimethyl sulfate"],
        "C2H6O4S",
        126.13,
        "methylating reagent",
        "COS(=O)(=O)OC",
        "Me_{2}SO_{4}"
    ),
    reagent!(
        "Me3OBF4",
        ["Meerwein's salt", "trimethyloxonium tetrafluoroborate"],
        "C3H9BF4O",
        147.91,
        "strong methylating reagent",
        "C[O+](C)C.[B-](F)(F)(F)F",
        "Me_{3}OBF_{4}"
    ),
    reagent!(
        "SO3·pyridine",
        ["sulfur trioxide pyridine complex", "Py·SO3", "Parikh-Doering oxidant"],
        "C5H5NO3S",
        159.16,
        "oxidant / sulfonating reagent",
        "O=S(=O)([O-])[n+]1ccccc1",
        "SO_{3}·py"
    ),
    reagent!(
        "Cyanuric chloride",
        ["2,4,6-trichloro-1,3,5-triazine", "TCT"],
        "C3Cl3N3",
        184.41,
        "dehydrating / activating reagent",
        "Clc1nc(Cl)nc(Cl)n1",
        "cyanuric chloride"
    ),

    // =========================================================================
    // 9. Oxidants
    // =========================================================================
    reagent!(
        "mCPBA",
        ["m-CPBA", "meta-chloroperoxybenzoic acid", "3-chloroperbenzoic acid"],
        "C7H5ClO3",
        172.57,
        "oxidant / epoxidation",
        "O=C(OO)c1cccc(Cl)c1",
        "*m*-CPBA"
    ),
    reagent!(
        "DDQ",
        ["2,3-dichloro-5,6-dicyano-1,4-benzoquinone"],
        "C8Cl2N2O2",
        227.00,
        "oxidant / PMB deprotection",
        "N#CC1=C(C#N)C(=O)C(Cl)=C(Cl)C1=O",
        "DDQ"
    ),
    reagent!(
        "DMP",
        ["Dess-Martin periodinane", "Dess-Martin", "1,1,1-triacetoxy-1,1-dihydro-1,2-benziodoxol-3(1H)-one"],
        "C13H13IO8",
        424.14,
        "mild alcohol oxidant",
        "CC(=O)OI1(OC(C)=O)(OC(C)=O)OC(=O)c2ccccc21",
        "DMP"
    ),
    reagent!(
        "IBX",
        ["2-iodoxybenzoic acid"],
        "C7H5IO4",
        280.02,
        "oxidant",
        "O=C1OI(=O)(O)c2ccccc21",
        "IBX"
    ),
    reagent!(
        "PCC",
        ["pyridinium chlorochromate"],
        "C5H6ClCrNO3",
        215.56,
        "oxidant",
        "O=[Cr](=O)([O-])Cl.[nH+]1ccccc1",
        "PCC"
    ),
    reagent!(
        "PDC",
        ["pyridinium dichromate", "Corey-Schmidt reagent"],
        "C10H12Cr2N2O7",
        376.20,
        "oxidant",
        "O=[Cr](=O)([O-])O[Cr](=O)(=O)[O-].[nH+]1ccccc1.[nH+]1ccccc1",
        "PDC"
    ),
    reagent!(
        "Oxone",
        ["potassium peroxymonosulfate", "2KHSO5·KHSO4·K2SO4"],
        "H3K5O18S4",
        614.74,
        "oxidant",
        "O=S(=O)([O-])OO.[K+]",
        "active KHSO5 component of triple-salt Oxone",
        "Oxone"
    ),
    reagent!(
        "TEMPO",
        ["2,2,6,6-tetramethylpiperidin-1-yloxyl"],
        "C9H18NO",
        156.25,
        "nitroxyl radical oxidant / catalyst",
        "CC1(C)CCCC(C)(C)N1[O]",
        "TEMPO"
    ),
    reagent!(
        "PIDA",
        ["PhI(OAc)2", "BAIB", "(diacetoxyiodo)benzene", "iodobenzene diacetate"],
        "C10H11IO4",
        322.10,
        "hypervalent iodine oxidant",
        "CC(=O)OI(OC(C)=O)c1ccccc1",
        "PhI(OAc)_{2}"
    ),
    reagent!(
        "PIFA",
        ["PhI(OCOCF3)2", "PhI(TFA)2", "[bis(trifluoroacetoxy)iodo]benzene"],
        "C10H5F6IO4",
        430.04,
        "hypervalent iodine oxidant",
        "O=C(OI(OC(=O)C(F)(F)F)c1ccccc1)C(F)(F)F",
        "PhI(OCOCF_{3})_{2}"
    ),
    reagent!(
        "H2O2",
        ["hydrogen peroxide"],
        "H2O2",
        34.01,
        "oxidant",
        "OO",
        "H_{2}O_{2}"
    ),
    reagent!(
        "TBHP",
        ["tert-butyl hydroperoxide", "t-BuOOH"],
        "C4H10O2",
        90.12,
        "oxidant",
        "CC(C)(C)OO",
        "TBHP"
    ),
    reagent!(
        "NaIO4",
        ["sodium periodate"],
        "INaO4",
        213.89,
        "oxidative cleavage reagent",
        "O=I(=O)(=O)[O-].[Na+]",
        "NaIO_{4}"
    ),
    reagent!(
        "OsO4",
        ["osmium tetroxide"],
        "O4Os",
        254.23,
        "dihydroxylation oxidant",
        "O=[Os](=O)(=O)=O",
        "OsO_{4}"
    ),
    reagent!(
        "NMO",
        ["4-methylmorpholine N-oxide", "N-methylmorpholine N-oxide"],
        "C5H11NO2",
        117.15,
        "co-oxidant",
        "C[N+]1([O-])CCOCC1",
        "NMO"
    ),
    reagent!(
        "NaClO2",
        ["sodium chlorite", "Pinnick oxidant"],
        "ClNaO2",
        90.44,
        "Pinnick aldehyde oxidant",
        "O=Cl[O-].[Na+]",
        "NaClO_{2}"
    ),
    reagent!(
        "NaOCl",
        ["sodium hypochlorite", "bleach"],
        "ClNaO",
        74.44,
        "oxidant",
        "[O-]Cl.[Na+]",
        "NaOCl"
    ),
    reagent!(
        "MnO2",
        ["manganese(IV) oxide", "manganese dioxide"],
        "MnO2",
        86.94,
        "allylic/benzylic oxidant",
        "O=[Mn]=O",
        "MnO_{2}"
    ),
    reagent!(
        "KMnO4",
        ["potassium permanganate"],
        "KMnO4",
        158.03,
        "strong oxidant",
        "O=[Mn](=O)(=O)[O-].[K+]",
        "KMnO_{4}"
    ),
    reagent!(
        "SeO2",
        ["selenium dioxide", "Riley oxidant"],
        "O2Se",
        110.96,
        "allylic oxidant",
        "O=[Se]=O",
        "SeO_{2}"
    ),
    reagent!(
        "TPAP",
        ["tetrapropylammonium perruthenate", "Ley-Griffith oxidant"],
        "C12H28NO4Ru",
        351.43,
        "catalytic oxidant",
        "CCC[N+](CCC)(CCC)CCC.O=[Ru](=O)(=O)[O-]",
        "TPAP"
    ),
    reagent!(
        "CAN",
        ["ceric ammonium nitrate", "(NH4)2Ce(NO3)6"],
        "H8CeN8O18",
        548.22,
        "single-electron oxidant / PMB deprotection",
        "",
        "lanthanide Ce(IV) hexanitrato coordination salt",
        "CAN"
    ),
    reagent!(
        "K2S2O8",
        ["potassium persulfate", "potassium peroxydisulfate"],
        "K2O8S2",
        270.32,
        "radical oxidant",
        "O=S(=O)([O-])OOS(=O)(=O)[O-].[K+].[K+]",
        "K_{2}S_{2}O_{8}"
    ),
    reagent!(
        "Na2S2O8",
        ["sodium persulfate"],
        "Na2O8S2",
        238.10,
        "radical oxidant",
        "O=S(=O)([O-])OOS(=O)(=O)[O-].[Na+].[Na+]",
        "Na_{2}S_{2}O_{8}"
    ),
    reagent!(
        "DMDO",
        ["dimethyldioxirane"],
        "C3H6O2",
        74.08,
        "mild epoxidation oxidant",
        "CC1(C)OO1",
        "DMDO"
    ),
    reagent!(
        "O2",
        ["oxygen", "dioxygen", "molecular oxygen"],
        "O2",
        32.00,
        "terminal oxidant",
        "O=O",
        "O_{2}"
    ),

    // =========================================================================
    // 10. Reductants
    // =========================================================================
    reagent!(
        "NaBH4",
        ["sodium borohydride"],
        "BH4Na",
        37.83,
        "hydride reductant",
        "[BH4-].[Na+]",
        "NaBH_{4}"
    ),
    reagent!(
        "NaBH3CN",
        ["sodium cyanoborohydride"],
        "CH3BNNa",
        62.84,
        "reductive amination reductant",
        "N#C[BH3-].[Na+]",
        "NaBH_{3}CN"
    ),
    reagent!(
        "NaBH(OAc)3",
        ["STAB", "sodium triacetoxyborohydride"],
        "C6H10BNaO6",
        211.94,
        "reductive amination reductant",
        "CC(=O)O[BH-](OC(C)=O)OC(C)=O.[Na+]",
        "NaBH(OAc)_{3}"
    ),
    reagent!(
        "LiAlH4",
        ["LAH", "lithium aluminum hydride"],
        "AlH4Li",
        37.95,
        "strong hydride reductant",
        "[AlH4-].[Li+]",
        "LiAlH_{4}"
    ),
    reagent!(
        "DIBAL-H",
        ["DIBAL", "DIBAH", "diisobutylaluminum hydride"],
        "C8H19Al",
        142.22,
        "selective hydride reductant",
        "CC(C)C[AlH]CC(C)C",
        "DIBAL-H"
    ),
    reagent!(
        "BH3·THF",
        ["borane tetrahydrofuran complex", "BH3-THF"],
        "C4H11BO",
        85.94,
        "borane reductant / hydroboration",
        "B.C1CCOC1",
        "BH_{3}·THF"
    ),
    reagent!(
        "BH3·SMe2",
        ["BMS", "borane dimethyl sulfide complex", "BH3-DMS"],
        "C2H9BS",
        75.97,
        "borane reductant / hydroboration",
        "B.CSC",
        "BH_{3}·SMe_{2}"
    ),
    reagent!(
        "LiBH4",
        ["lithium borohydride"],
        "BH4Li",
        21.78,
        "ester/lactone hydride reductant",
        "[BH4-].[Li+]",
        "LiBH_{4}"
    ),
    reagent!(
        "L-Selectride",
        ["lithium tri-sec-butylborohydride"],
        "C12H28BLi",
        190.10,
        "stereoselective bulky hydride reductant",
        "CCC(C)[BH-](C(C)CC)C(C)CC.[Li+]",
        "L-Selectride"
    ),
    reagent!(
        "Super-Hydride",
        ["LiBHEt3", "lithium triethylborohydride"],
        "C6H16BLi",
        105.94,
        "strong nucleophilic hydride reductant",
        "CC[BH-](CC)CC.[Li+]",
        "LiBHEt_{3}"
    ),
    reagent!(
        "Et3SiH",
        ["triethylsilane", "TES-H"],
        "C6H16Si",
        116.28,
        "ionic hydrogenation / silane reductant",
        "CC[SiH](CC)CC",
        "Et_{3}SiH"
    ),
    reagent!(
        "PhSiH3",
        ["phenylsilane"],
        "C6H8Si",
        108.21,
        "silane reductant",
        "[SiH3]c1ccccc1",
        "PhSiH_{3}"
    ),
    reagent!(
        "Hantzsch ester",
        ["HEH", "diethyl 1,4-dihydro-2,6-dimethyl-3,5-pyridinedicarboxylate"],
        "C13H19NO4",
        253.29,
        "photoredox / biomimetic reductant",
        "CCOC(=O)C1=C(C)NC(C)=C(C(=O)OCC)C1",
        "Hantzsch ester"
    ),
    reagent!(
        "Zn",
        ["zinc dust", "zinc powder"],
        "Zn",
        65.38,
        "metal reductant",
        "[Zn]",
        "Zn"
    ),
    reagent!(
        "Fe",
        ["iron powder"],
        "Fe",
        55.85,
        "nitro reductant",
        "[Fe]",
        "Fe"
    ),
    reagent!(
        "SnCl2",
        ["tin(II) chloride", "stannous chloride"],
        "Cl2Sn",
        189.62,
        "nitro reductant",
        "[Cl-].[Cl-].[Sn+2]",
        "SnCl_{2}"
    ),
    reagent!(
        "SmI2",
        ["samarium(II) iodide", "Kagan's reagent"],
        "I2Sm",
        404.17,
        "single-electron reductant",
        "[I-].[I-].[Sm+2]",
        "SmI_{2}"
    ),
    reagent!(
        "Na2S2O4",
        ["sodium dithionite", "sodium hydrosulfite"],
        "Na2O4S2",
        174.11,
        "aqueous reductant",
        "O=S([O-])S(=O)[O-].[Na+].[Na+]",
        "Na_{2}S_{2}O_{4}"
    ),
    reagent!(
        "Na2S2O3",
        ["sodium thiosulfate"],
        "Na2O3S2",
        158.11,
        "halogen/peroxide quench",
        "O=S(=O)([O-])[S-].[Na+].[Na+]",
        "Na_{2}S_{2}O_{3}"
    ),
    reagent!(
        "H2",
        ["hydrogen", "dihydrogen"],
        "H2",
        2.02,
        "hydrogenation reductant",
        "[H][H]",
        "H_{2}"
    ),
    reagent!(
        "TCEP",
        ["tris(2-carboxyethyl)phosphine"],
        "C9H15O6P",
        250.19,
        "disulfide reductant",
        "O=C(O)CCP(CCC(=O)O)CCC(=O)O",
        "TCEP"
    ),
    reagent!(
        "DTT",
        ["dithiothreitol", "Cleland's reagent"],
        "C4H10O2S2",
        154.25,
        "disulfide reductant",
        "O[C@@H](CS)[C@@H](O)CS",
        "DTT"
    ),

    // =========================================================================
    // 11. Radical Initiators, H-Atom Donors & HAT Mediators
    // =========================================================================
    reagent!(
        "AIBN",
        ["azobisisobutyronitrile", "2,2'-azobis(2-methylpropionitrile)"],
        "C8H12N4",
        164.21,
        "radical initiator",
        "CC(C)(C#N)N=NC(C)(C)C#N",
        "AIBN"
    ),
    reagent!(
        "BPO",
        ["benzoyl peroxide", "dibenzoyl peroxide"],
        "C14H10O4",
        242.23,
        "radical initiator / oxidant",
        "O=C(OOC(=O)c1ccccc1)c1ccccc1",
        "BPO"
    ),
    reagent!(
        "DTBP",
        ["di-tert-butyl peroxide", "(t-BuO)2"],
        "C8H18O2",
        146.23,
        "radical initiator / oxidant",
        "CC(C)(C)OOC(C)(C)C",
        "DTBP"
    ),
    reagent!(
        "Bu3SnH",
        ["tributyltin hydride", "n-Bu3SnH", "TBTH"],
        "C12H28Sn",
        291.06,
        "radical H-atom donor / reductant",
        "CCCC[SnH](CCCC)CCCC",
        "Bu_{3}SnH"
    ),
    reagent!(
        "TTMSS",
        ["tris(trimethylsilyl)silane", "(TMS)3SiH"],
        "C9H28Si4",
        248.66,
        "radical H-atom donor / XAT reagent",
        "C[Si](C)(C)[SiH]([Si](C)(C)C)[Si](C)(C)C",
        "(TMS)_{3}SiH"
    ),
    reagent!(
        "Et3B",
        ["triethylborane"],
        "C6H15B",
        97.99,
        "low-temperature radical initiator",
        "CCB(CC)CC",
        "Et_{3}B"
    ),
    reagent!(
        "NHPI",
        ["N-hydroxyphthalimide"],
        "C8H5NO3",
        163.13,
        "HAT catalyst / redox-active ester precursor",
        "O=C1c2ccccc2C(=O)N1O",
        "NHPI"
    ),
    reagent!(
        "Quinuclidine",
        ["1-azabicyclo[2.2.2]octane"],
        "C7H13N",
        111.18,
        "photoredox HAT catalyst / base",
        "C1CN2CCC1CC2",
        "quinuclidine"
    ),
    reagent!(
        "Thiophenol",
        ["PhSH", "benzenethiol"],
        "C6H6S",
        110.18,
        "HAT co-catalyst / nucleophile",
        "Sc1ccccc1",
        "PhSH"
    ),
    reagent!(
        "Methyl thioglycolate",
        ["methyl 2-mercaptoacetate"],
        "C3H6O2S",
        106.14,
        "photoredox HAT co-catalyst",
        "COC(=O)CS",
        "HSCH_{2}CO_{2}Me"
    ),

    // =========================================================================
    // 12. Common Organic & NMR Solvents
    // =========================================================================
    reagent!(
        "DCM",
        ["CH2Cl2", "dichloromethane", "methylene chloride"],
        "CH2Cl2",
        84.93,
        "solvent",
        "ClCCl",
        "CH_{2}Cl_{2}"
    ),
    reagent!(
        "THF",
        ["tetrahydrofuran"],
        "C4H8O",
        72.11,
        "solvent",
        "C1CCOC1",
        "THF"
    ),
    reagent!(
        "DMF",
        ["N,N-dimethylformamide"],
        "C3H7NO",
        73.09,
        "polar aprotic solvent",
        "CN(C)C=O",
        "DMF"
    ),
    reagent!(
        "DMSO",
        ["dimethyl sulfoxide"],
        "C2H6OS",
        78.13,
        "polar aprotic solvent",
        "CS(C)=O",
        "DMSO"
    ),
    reagent!(
        "MeCN",
        ["ACN", "CH3CN", "acetonitrile"],
        "C2H3N",
        41.05,
        "polar aprotic solvent",
        "CC#N",
        "MeCN"
    ),
    reagent!(
        "MeOH",
        ["CH3OH", "methanol"],
        "CH4O",
        32.04,
        "polar protic solvent",
        "CO",
        "MeOH"
    ),
    reagent!(
        "EtOH",
        ["C2H5OH", "ethanol"],
        "C2H6O",
        46.07,
        "polar protic solvent",
        "CCO",
        "EtOH"
    ),
    reagent!(
        "EtOAc",
        ["EA", "ethyl acetate"],
        "C4H8O2",
        88.11,
        "solvent",
        "CCOC(C)=O",
        "EtOAc"
    ),
    reagent!(
        "Toluene",
        ["PhMe", "MePh", "methylbenzene"],
        "C7H8",
        92.14,
        "aromatic solvent",
        "Cc1ccccc1",
        "toluene"
    ),
    reagent!(
        "1,4-dioxane",
        ["dioxane"],
        "C4H8O2",
        88.11,
        "ethereal solvent",
        "C1COCCO1",
        "1,4-dioxane"
    ),
    reagent!(
        "DCE",
        ["1,2-dichloroethane", "1,2-DCE"],
        "C2H4Cl2",
        98.96,
        "chlorinated solvent",
        "ClCCCl",
        "DCE"
    ),
    reagent!(
        "HFIP",
        ["1,1,1,3,3,3-hexafluoro-2-propanol", "hexafluoroisopropanol"],
        "C3H2F6O",
        168.04,
        "fluorinated protic solvent",
        "OC(C(F)(F)F)C(F)(F)F",
        "HFIP"
    ),
    reagent!(
        "TFE",
        ["2,2,2-trifluoroethanol"],
        "C2H3F3O",
        100.04,
        "fluorinated protic solvent",
        "OCC(F)(F)F",
        "TFE"
    ),
    reagent!(
        "NMP",
        ["N-methyl-2-pyrrolidone", "1-methyl-2-pyrrolidinone"],
        "C5H9NO",
        99.13,
        "polar aprotic solvent",
        "CN1CCCC1=O",
        "NMP"
    ),
    reagent!(
        "DMAc",
        ["DMA", "N,N-dimethylacetamide"],
        "C4H9NO",
        87.12,
        "polar aprotic solvent",
        "CC(=O)N(C)C",
        "DMAc"
    ),
    reagent!(
        "Et2O",
        ["diethyl ether", "ether"],
        "C4H10O",
        74.12,
        "ethereal solvent",
        "CCOCC",
        "Et_{2}O"
    ),
    reagent!(
        "MTBE",
        ["tert-butyl methyl ether", "TBME"],
        "C5H12O",
        88.15,
        "ethereal solvent",
        "COC(C)(C)C",
        "MTBE"
    ),
    reagent!(
        "CPME",
        ["cyclopentyl methyl ether"],
        "C6H12O",
        100.16,
        "ethereal solvent",
        "COC1CCCC1",
        "CPME"
    ),
    reagent!(
        "2-MeTHF",
        ["2-methyltetrahydrofuran"],
        "C5H10O",
        86.13,
        "bio-derived ethereal solvent",
        "CC1CCCO1",
        "2-MeTHF"
    ),
    reagent!(
        "DME",
        ["1,2-dimethoxyethane", "glyme", "monoglyme"],
        "C4H10O2",
        90.12,
        "ethereal solvent",
        "COCCOC",
        "DME"
    ),
    reagent!(
        "CHCl3",
        ["chloroform"],
        "CHCl3",
        119.38,
        "chlorinated solvent",
        "ClC(Cl)Cl",
        "CHCl_{3}"
    ),
    reagent!(
        "Hexane",
        ["n-hexane", "hexanes"],
        "C6H14",
        86.18,
        "non-polar solvent",
        "CCCCCC",
        "hexane"
    ),
    reagent!(
        "Pentane",
        ["n-pentane"],
        "C5H12",
        72.15,
        "non-polar solvent",
        "CCCCC",
        "pentane"
    ),
    reagent!(
        "Heptane",
        ["n-heptane"],
        "C7H16",
        100.20,
        "non-polar solvent",
        "CCCCCCC",
        "heptane"
    ),
    reagent!(
        "Cyclohexane",
        ["CyH"],
        "C6H12",
        84.16,
        "non-polar solvent",
        "C1CCCCC1",
        "cyclohexane"
    ),
    reagent!(
        "Acetone",
        ["Me2CO", "propan-2-one"],
        "C3H6O",
        58.08,
        "solvent",
        "CC(C)=O",
        "acetone"
    ),
    reagent!(
        "iPrOH",
        ["IPA", "isopropanol", "2-propanol", "i-PrOH"],
        "C3H8O",
        60.10,
        "polar protic solvent",
        "CC(C)O",
        "*i*-PrOH"
    ),
    reagent!(
        "tBuOH",
        ["tert-butanol", "t-BuOH", "2-methylpropan-2-ol"],
        "C4H10O",
        74.12,
        "bulky protic solvent",
        "CC(C)(C)O",
        "*t*-BuOH"
    ),
    reagent!(
        "H2O",
        ["water"],
        "H2O",
        18.02,
        "aqueous solvent",
        "O",
        "H_{2}O"
    ),
    reagent!(
        "AcOH",
        ["acetic acid", "HOAc", "glacial acetic acid"],
        "C2H4O2",
        60.05,
        "protic acid / solvent",
        "CC(=O)O",
        "AcOH"
    ),
    reagent!(
        "PhCF3",
        ["trifluorotoluene", "benzotrifluoride", "BTF"],
        "C7H5F3",
        146.11,
        "fluorous aromatic solvent",
        "FC(F)(F)c1ccccc1",
        "PhCF_{3}"
    ),
    reagent!(
        "PhCl",
        ["chlorobenzene"],
        "C6H5Cl",
        112.56,
        "aromatic solvent",
        "Clc1ccccc1",
        "PhCl"
    ),
    reagent!(
        "o-DCB",
        ["1,2-dichlorobenzene", "o-dichlorobenzene"],
        "C6H4Cl2",
        147.00,
        "high-boiling aromatic solvent",
        "Clc1ccccc1Cl",
        "*o*-DCB"
    ),
    reagent!(
        "Nitromethane",
        ["MeNO2", "CH3NO2"],
        "CH3NO2",
        61.04,
        "polar solvent / nucleophile",
        "C[N+](=O)[O-]",
        "MeNO_{2}"
    ),
    reagent!(
        "Sulfolane",
        ["tetramethylene sulfone"],
        "C4H8O2S",
        120.17,
        "high-boiling polar aprotic solvent",
        "O=S1(=O)CCCC1",
        "sulfolane"
    ),
    reagent!(
        "DMPU",
        ["1,3-dimethyl-3,4,5,6-tetrahydro-2(1H)-pyrimidinone"],
        "C6H12N2O",
        128.17,
        "polar aprotic co-solvent",
        "CN1CCCN(C)C1=O",
        "DMPU"
    ),
    reagent!(
        "HMPA",
        ["hexamethylphosphoramide"],
        "C6H18N3OP",
        179.20,
        "polar aprotic co-solvent",
        "CN(C)P(=O)(N(C)C)N(C)C",
        "HMPA"
    ),
    reagent!(
        "CDCl3",
        ["chloroform-d", "deuterated chloroform"],
        "CDCl3",
        120.38,
        "NMR solvent",
        "[2H]C(Cl)(Cl)Cl",
        "CDCl_{3}"
    ),
    reagent!(
        "DMSO-d6",
        ["dimethyl sulfoxide-d6", "d6-DMSO"],
        "C2D6OS",
        84.17,
        "NMR solvent",
        "[2H]C([2H])([2H])S(=O)C([2H])([2H])[2H]",
        "DMSO-*d*_{6}"
    ),
    reagent!(
        "CD3OD",
        ["methanol-d4", "CD3OD-d4", "MeOD"],
        "CD4O",
        36.07,
        "NMR solvent",
        "[2H]OC([2H])([2H])[2H]",
        "CD_{3}OD"
    ),
    reagent!(
        "D2O",
        ["deuterium oxide", "heavy water"],
        "D2O",
        20.03,
        "NMR solvent",
        "[2H]O[2H]",
        "D_{2}O"
    ),
    reagent!(
        "CD3CN",
        ["acetonitrile-d3", "MeCN-d3"],
        "C2D3N",
        44.07,
        "NMR solvent",
        "[2H]C([2H])([2H])C#N",
        "CD_{3}CN"
    ),
    reagent!(
        "Acetone-d6",
        ["d6-acetone"],
        "C3D6O",
        64.12,
        "NMR solvent",
        "[2H]C([2H])([2H])C(=O)C([2H])([2H])[2H]",
        "acetone-*d*_{6}"
    ),
    reagent!(
        "C6D6",
        ["benzene-d6"],
        "C6D6",
        84.15,
        "NMR solvent",
        "[2H]c1c([2H])c([2H])c([2H])c([2H])c1[2H]",
        "C_{6}D_{6}"
    ),
];

/// Returns the entire static offline reagent & catalyst catalog.
#[must_use]
pub fn all_reagents() -> &'static [ReagentEntry] {
    REAGENTS
}

/// Fuzzy, case-insensitive lookup across canonical names, aliases, formulas, and roles.
///
/// Results are ranked from strongest match to weakest:
/// 1. Exact case-insensitive or punctuation-normalized match on `canonical_name` or an alias
/// 2. Prefix match on `canonical_name`, alias, or formula
/// 3. Substring match on `canonical_name`, alias, formula, or role
/// 4. Levenshtein fuzzy match (edit distance <= 2) on normalized `canonical_name` or aliases
#[must_use]
pub fn lookup_reagent(query: &str) -> Vec<&'static ReagentEntry> {
    let q_trim = query.trim();
    if q_trim.is_empty() {
        return Vec::new();
    }
    let q_lower = q_trim.to_ascii_lowercase();
    let q_norm = normalize_key(q_trim);

    let mut scored: Vec<(u32, usize, &'static ReagentEntry)> = Vec::new();

    for (idx, entry) in REAGENTS.iter().enumerate() {
        if let Some(score) = score_entry(entry, &q_lower, &q_norm) {
            scored.push((score, idx, entry));
        }
    }

    scored.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    scored.into_iter().map(|(_, _, e)| e).collect()
}

fn score_entry(entry: &ReagentEntry, q_lower: &str, q_norm: &str) -> Option<u32> {
    let cname_lower = entry.canonical_name.to_ascii_lowercase();
    let cname_norm = normalize_key(entry.canonical_name);

    // Tier 0: exact canonical name
    if cname_lower == q_lower || (!q_norm.is_empty() && cname_norm == q_norm) {
        return Some(0);
    }
    // Tier 1: exact alias or formula
    for alias in entry.aliases {
        let a_lower = alias.to_ascii_lowercase();
        let a_norm = normalize_key(alias);
        if a_lower == q_lower || (!q_norm.is_empty() && a_norm == q_norm) {
            return Some(1);
        }
    }
    if entry.formula.eq_ignore_ascii_case(q_lower)
        || (!q_norm.is_empty() && normalize_key(entry.formula) == q_norm)
    {
        return Some(2);
    }

    // Tier 2: prefix match
    if cname_lower.starts_with(q_lower)
        || (!q_norm.is_empty() && cname_norm.starts_with(q_norm))
    {
        return Some(10);
    }
    for alias in entry.aliases {
        let a_lower = alias.to_ascii_lowercase();
        let a_norm = normalize_key(alias);
        if a_lower.starts_with(q_lower) || (!q_norm.is_empty() && a_norm.starts_with(q_norm)) {
            return Some(15);
        }
    }

    // Tier 3: substring match
    if cname_lower.contains(q_lower) || (!q_norm.is_empty() && cname_norm.contains(q_norm)) {
        return Some(25);
    }
    for alias in entry.aliases {
        let a_lower = alias.to_ascii_lowercase();
        let a_norm = normalize_key(alias);
        if a_lower.contains(q_lower) || (!q_norm.is_empty() && a_norm.contains(q_norm)) {
            return Some(30);
        }
    }
    if entry.role.to_ascii_lowercase().contains(q_lower) {
        return Some(40);
    }
    if entry.formula.to_ascii_lowercase().contains(q_lower) {
        return Some(45);
    }

    // Tier 4: Levenshtein fuzzy match for typo tolerance on queries >= 3 chars
    if q_norm.len() >= 3 {
        let max_dist = if q_norm.len() >= 6 { 2 } else { 1 };
        let mut best_dist = usize::MAX;
        if !cname_norm.is_empty() && cname_norm.len().abs_diff(q_norm.len()) <= max_dist {
            best_dist = best_dist.min(levenshtein(q_norm, &cname_norm));
        }
        for alias in entry.aliases {
            let a_norm = normalize_key(alias);
            if !a_norm.is_empty() && a_norm.len().abs_diff(q_norm.len()) <= max_dist {
                best_dist = best_dist.min(levenshtein(q_norm, &a_norm));
            }
        }
        if best_dist <= max_dist {
            return Some(60 + best_dist as u32);
        }
    }

    None
}

fn normalize_key(s: &str) -> String {
    s.chars()
        .filter(|c| c.is_ascii_alphanumeric())
        .map(|c| c.to_ascii_lowercase())
        .collect()
}

fn levenshtein(a: &str, b: &str) -> usize {
    let a_bytes = a.as_bytes();
    let b_bytes = b.as_bytes();
    let m = a_bytes.len();
    let n = b_bytes.len();
    if m == 0 {
        return n;
    }
    if n == 0 {
        return m;
    }
    let mut prev: Vec<usize> = (0..=n).collect();
    let mut curr = vec![0usize; n + 1];
    for i in 1..=m {
        curr[0] = i;
        for j in 1..=n {
            let cost = usize::from(a_bytes[i - 1] != b_bytes[j - 1]);
            curr[j] = (prev[j] + 1)
                .min(curr[j - 1] + 1)
                .min(prev[j - 1] + cost);
        }
        std::mem::swap(&mut prev, &mut curr);
    }
    prev[n]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn catalog_has_curated_317_entries_with_unique_names() {
        assert_eq!(
            REAGENTS.len(),
            317,
            "expected 317 curated reagents, got {}",
            REAGENTS.len()
        );
        let nabh3cn = lookup_reagent("NaBH3CN")[0];
        assert_eq!(nabh3cn.canonical_name, "NaBH3CN");
        assert_eq!(nabh3cn.formula, "CH3BNNa");
        let mut names = std::collections::BTreeSet::new();
        for entry in REAGENTS {
            assert!(
                names.insert(entry.canonical_name),
                "duplicate canonical_name: {}",
                entry.canonical_name
            );
            assert!(entry.mw > 0.0 && entry.mw.is_finite());
            assert!(!entry.formula.is_empty());
            assert!(!entry.role.is_empty());
            assert!(!entry.condition_markup.is_empty());
            if entry.smiles.is_empty() {
                assert!(
                    entry.smiles_note.is_some(),
                    "entry `{}` has empty smiles without smiles_note",
                    entry.canonical_name
                );
            }
        }
    }

    #[test]
    fn lookup_reagent_exact_alias_case_and_fuzzy() {
        assert_eq!(lookup_reagent("HATU")[0].canonical_name, "HATU");
        assert_eq!(lookup_reagent("hatu")[0].canonical_name, "HATU");
        assert_eq!(lookup_reagent("4czipn")[0].canonical_name, "4CzIPN");
        assert_eq!(lookup_reagent("ir(ppy)3")[0].canonical_name, "Ir(ppy)3");
        assert_eq!(lookup_reagent("Ru(bpy)3(PF6)2")[0].canonical_name, "Ru(bpy)3(PF6)2");
        assert_eq!(lookup_reagent("dess-martin")[0].canonical_name, "DMP");
        assert_eq!(lookup_reagent("x-phos")[0].canonical_name, "XPhos");
        assert_eq!(lookup_reagent("Pd(PPh3)4")[0].canonical_name, "Pd(PPh3)4");
        assert_eq!(lookup_reagent("K2CO3")[0].condition_markup, "K_{2}CO_{3}");
        assert_eq!(lookup_reagent("Pd(PPh3)4")[0].condition_markup, "Pd(PPh_{3})_{4}");
        assert_eq!(lookup_reagent("selektfluor")[0].canonical_name, "Selectfluor");
        assert_eq!(lookup_reagent("Hunig's base")[0].canonical_name, "DIPEA");
        assert_eq!(lookup_reagent("Lawesson")[0].canonical_name, "Lawesson's reagent");
        assert!(lookup_reagent("photocatalyst").len() >= 10);
        assert!(lookup_reagent("   ").is_empty());
    }

    #[test]
    fn all_non_empty_reagent_smiles_parse_in_rdkit() {
        let bridge = match chem_rdkit_bridge::bridge() {
            Ok(b) => b,
            Err(_) if std::env::var("BONDSMITH_REQUIRE_RDKIT").as_deref() != Ok("1") => return,
            Err(e) => panic!("BONDSMITH_REQUIRE_RDKIT=1 but RDKit unavailable: {e}"),
        };
        let mut parsed_count = 0usize;
        let mut failures = Vec::new();
        for entry in REAGENTS {
            if entry.smiles.is_empty() {
                continue;
            }
            match bridge.from_smiles(entry.smiles) {
                Ok(_) => parsed_count += 1,
                Err(err) => failures.push(format!(
                    "{} ({}): {err}",
                    entry.canonical_name, entry.smiles
                )),
            }
        }
        assert!(
            failures.is_empty(),
            "RDKit failed to parse reagent SMILES:\n{}",
            failures.join("\n")
        );
        assert!(
            parsed_count >= 175,
            "expected >= 175 RDKit-parseable reagent SMILES, got {parsed_count}"
        );
    }
}
