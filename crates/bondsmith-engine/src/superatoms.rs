//! Clean-room 300+ superatom / functional-group abbreviation library, 2D subgraph layout,
//! non-destructive expand/contract (`Mod+E`), and substructure auto-abbreviation (`Shift+Mod+A`).
//!
//! All coordinates are laid out in proper 2D scene space (Y-up, scaled to the active style's bond
//! length) — never flat `y = 0` — and oriented along the outward valence vector of the parent
//! attachment bond when expanded.

use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::f64::consts::PI;

use chem_model::{
    AtomId, BondId, BondOrder, Point2D, SceneAtom, SceneBond, SceneGraph, SuperatomGroup,
    SuperatomSubgraph,
};

use crate::draw_ops::{element_z, recompute_implicit_h};
use crate::scheme_ops::{next_atom_id, next_bond_id, next_superatom_id};

/// `(display_formula, aliases, mini_smiles_with_attachment_atom_first)`.
pub const ABBREVIATIONS: &[(&str, &[&str], &str)] = &[
    // --- Core Alkyl & Branched Hydrocarbon Substituents ---
    ("Me", &["Me"], "C"),
    ("CH3", &["CH3", "CH\u{2083}"], "C"),
    ("Et", &["Et"], "CC"),
    ("nPr", &["Pr", "nPr", "n-Pr"], "CCC"),
    ("iPr", &["iPr", "i-Pr"], "C(C)C"),
    ("nBu", &["Bu", "nBu", "n-Bu"], "CCCC"),
    ("iBu", &["iBu", "i-Bu"], "CC(C)C"),
    ("sBu", &["sBu", "s-Bu"], "C(C)CC"),
    ("tBu", &["tBu", "t-Bu"], "C(C)(C)C"),
    ("nPent", &["nPent", "n-Pent", "nPen"], "CCCCC"),
    ("iPent", &["iPent", "i-Pent", "iPen"], "CCC(C)C"),
    ("neoPent", &["neoPent", "Np-alkyl", "CH2tBu"], "CC(C)(C)C"),
    ("tAmyl", &["tAmyl", "t-Amyl", "tPen"], "C(C)(C)CC"),
    ("nHex", &["Hex", "nHex", "n-Hex"], "CCCCCC"),
    ("nHept", &["Hept", "nHept", "n-Hept"], "CCCCCCC"),
    ("nOct", &["Oct", "nOct", "n-Oct"], "CCCCCCCC"),
    ("nNon", &["Non", "nNon", "n-Non"], "CCCCCCCCC"),
    ("nDec", &["Dec", "nDec", "n-Dec"], "CCCCCCCCCC"),
    ("nDodec", &["Dodec", "nDodec", "C12H25"], "CCCCCCCCCCCC"),
    ("nC16", &["nC16", "Hexadecyl"], "CCCCCCCCCCCCCCCC"),
    ("cPr", &["cPr", "c-Pr", "Cyp"], "C1CC1"),
    ("cBu", &["cBu", "c-Bu"], "C1CCC1"),
    ("cPent", &["cPent", "c-Pent", "cPen"], "C1CCCC1"),
    ("Cy", &["Cy", "cHex", "c-Hex"], "C1CCCCC1"),
    ("cHept", &["cHept", "c-Hept"], "C1CCCCCC1"),
    ("cOct", &["cOct", "c-Oct"], "C1CCCCCCC1"),
    ("CH2Cy", &["CH2Cy"], "CC1CCCCC1"),
    ("CH2cPr", &["CH2cPr"], "CC1CC1"),
    ("1-Ad", &["Ad", "1-Ad", "Adamantyl"], "C12CC3CC(C1)CC(C2)C3"),
    ("Vinyl", &["Vinyl", "Vin", "CH=CH2"], "C=C"),
    ("Allyl", &["Allyl", "All"], "CC=C"),
    ("Homoallyl", &["Homoallyl"], "CCC=C"),
    ("Crotyl", &["Crotyl"], "CC=CC"),
    ("Prenyl", &["Prenyl"], "CC=C(C)C"),
    ("Methallyl", &["Methallyl"], "CC(=C)C"),
    ("Ethynyl", &["Ethynyl", "CCH"], "C#C"),
    ("Propargyl", &["Propargyl", "Prg"], "CC#C"),
    ("Cinnamyl", &["Cinnamyl"], "CC=CC1=CC=CC=C1"),
    ("Styryl", &["Styryl"], "C=CC1=CC=CC=C1"),
    // --- Aryl & Heteroaryl Groups ---
    ("Ph", &["Ph"], "C1=CC=CC=C1"),
    ("Bn", &["Bn"], "CC1=CC=CC=C1"),
    ("Phenethyl", &["Phenethyl", "CH2CH2Ph"], "CCC1=CC=CC=C1"),
    ("Bzh", &["Bzh", "CHPh2"], "C(C1=CC=CC=C1)C2=CC=CC=C2"),
    ("Tr", &["Tr", "Trt", "CPh3"], "C(C1=CC=CC=C1)(C2=CC=CC=C2)C3=CC=CC=C3"),
    ("o-Tol", &["o-Tol", "oTol"], "C1=CC=CC=C1C"),
    ("m-Tol", &["m-Tol", "mTol"], "C1=CC=CC(C)=C1"),
    ("p-Tol", &["p-Tol", "pTol", "Tol"], "C1=CC=C(C)C=C1"),
    ("Mes", &["Mes"], "C1=C(C)C=C(C)C=C1C"),
    ("Xyl", &["Xyl", "3,5-Xyl"], "C1=CC(C)=CC(C)=C1"),
    ("Dipp", &["Dipp", "2,6-iPr2Ph"], "C1=C(C(C)C)C=CC=C1C(C)C"),
    ("Tipp", &["Tipp", "2,4,6-iPr3Ph"], "C1=C(C(C)C)C=C(C(C)C)C=C1C(C)C"),
    ("1-Np", &["1-Np", "1-Nap", "Np"], "C1=CC=C2C=CC=CC2=C1"),
    ("2-Np", &["2-Np", "2-Nap"], "C1=CC2=CC=CC=C2C=C1"),
    ("Biph", &["Biph", "4-PhPh"], "C1=CC=C(C2=CC=CC=C2)C=C1"),
    ("C6F5", &["C6F5", "Pfp"], "C1=C(F)C(F)=C(F)C(F)=C1F"),
    ("p-Anis", &["p-Anis", "PMP"], "C1=CC=C(OC)C=C1"),
    ("o-Anis", &["o-Anis"], "C1=CC=CC=C1OC"),
    ("p-ClPh", &["p-ClPh"], "C1=CC=C(Cl)C=C1"),
    ("p-BrPh", &["p-BrPh"], "C1=CC=C(Br)C=C1"),
    ("p-FPh", &["p-FPh"], "C1=CC=C(F)C=C1"),
    ("p-CF3Ph", &["p-CF3Ph"], "C1=CC=C(C(F)(F)F)C=C1"),
    ("p-NO2Ph", &["p-NO2Ph", "PNP"], "C1=CC=C([N+](=O)[O-])C=C1"),
    ("p-CNPh", &["p-CNPh"], "C1=CC=C(C#N)C=C1"),
    ("p-NMe2Ph", &["p-NMe2Ph"], "C1=CC=C(N(C)C)C=C1"),
    ("p-tBuPh", &["p-tBuPh"], "C1=CC=C(C(C)(C)C)C=C1"),
    ("ArF", &["ArF", "3,5-(CF3)2Ph"], "C1=CC(C(F)(F)F)=CC(C(F)(F)F)=C1"),
    ("2-Py", &["2-Py", "2Py"], "C1=CC=CC=N1"),
    ("3-Py", &["3-Py", "3Py"], "C1=CC=CN=C1"),
    ("4-Py", &["4-Py", "4Py"], "C1=CC=NC=C1"),
    ("2-Fur", &["2-Fur", "2Fur"], "C1=CC=CO1"),
    ("3-Fur", &["3-Fur", "3Fur"], "C1=COC=C1"),
    ("2-Th", &["2-Th", "2Th"], "C1=CC=CS1"),
    ("3-Th", &["3-Th", "3Th"], "C1=CSC=C1"),
    ("2-Pyrrol", &["2-Pyrrol"], "C1=CC=CN1"),
    ("2-Imid", &["2-Imid"], "C1=NC=CN1"),
    ("1-Imid", &["1-Imid", "Imid"], "N1C=CN=C1"),
    ("2-Oxaz", &["2-Oxaz"], "C1=NC=CO1"),
    ("2-Thiaz", &["2-Thiaz"], "C1=NC=CS1"),
    ("3-Indol", &["3-Indol", "Indol-3-yl"], "C1=CNC2=CC=CC=C12"),
    ("1-Indol", &["1-Indol"], "N1C=CC2=CC=CC=C12"),
    ("2-Quin", &["2-Quin"], "C1=NC2=CC=CC=C2C=C1"),
    ("2-Pyrim", &["2-Pyrim"], "C1=NC=CC=N1"),
    ("2-Pyraz", &["2-Pyraz"], "C1=CN=CC=N1"),
    ("Tetraz", &["Tetraz", "5-Tetraz"], "C1=NN=NN1"),
    ("1-Pyraz", &["1-Pyraz"], "N1N=CC=C1"),
    ("1-Triaz", &["1-Triaz"], "N1N=NC=C1"),
    ("2-Benzox", &["2-Benzox"], "C1=NC2=CC=CC=C2O1"),
    ("2-Benzth", &["2-Benzth"], "C1=NC2=CC=CC=C2S1"),
    ("2-Benzim", &["2-Benzim"], "C1=NC2=CC=CC=C2N1"),
    // --- Saturated Heterocyclic Substituents ---
    ("NPyrr", &["NPyrr", "Pyrr"], "N1CCCC1"),
    ("NPip", &["NPip", "Pip"], "N1CCCCC1"),
    ("NMorph", &["NMorph", "Morph", "Mor"], "N1CCOCC1"),
    ("NThioMor", &["NThioMor"], "N1CCSCC1"),
    ("NPiperaz", &["NPiperaz"], "N1CCNCC1"),
    ("NMePip", &["NMePip"], "N1CCN(C)CC1"),
    ("NAzet", &["NAzet", "Azet"], "N1CCC1"),
    ("3-Oxet", &["3-Oxet", "Oxet"], "C1COC1"),
    ("2-THF", &["2-THF", "THF-2-yl"], "C1CCCO1"),
    ("3-THF", &["3-THF"], "C1COCC1"),
    ("THP", &["THP", "2-THP"], "C1CCCCO1"),
    ("4-THP", &["4-THP"], "C1COCCC1"),
    ("Dioxol", &["Dioxol", "1,3-Dioxolan-2-yl"], "C1OCCO1"),
    // --- Oxygen Functional Groups & Protecting Groups ---
    ("OMe", &["OMe"], "OC"),
    ("OEt", &["OEt"], "OCC"),
    ("OnPr", &["OPr", "OnPr", "O-nPr"], "OCCC"),
    ("OiPr", &["OiPr", "O-iPr"], "OC(C)C"),
    ("OnBu", &["OBu", "OnBu", "O-nBu"], "OCCCC"),
    ("OiBu", &["OiBu", "O-iBu"], "OCC(C)C"),
    ("OsBu", &["OsBu", "O-sBu"], "OC(C)CC"),
    ("OtBu", &["OtBu", "O-tBu"], "OC(C)(C)C"),
    ("OCy", &["OCy"], "OC1CCCCC1"),
    ("OPh", &["OPh"], "OC1=CC=CC=C1"),
    ("OBn", &["OBn"], "OCC1=CC=CC=C1"),
    ("PMB", &["PMB"], "CC1=CC=C(OC)C=C1"),
    ("OPMB", &["OPMB"], "OCC1=CC=C(OC)C=C1"),
    ("DMB", &["DMB"], "CC1=CC=C(OC)C(OC)=C1"),
    ("ODMB", &["ODMB"], "OCC1=CC=C(OC)C(OC)=C1"),
    ("OAllyl", &["OAllyl", "OAll"], "OCC=C"),
    ("OPrg", &["OPrg", "OPropargyl"], "OCC#C"),
    ("MOM", &["MOM"], "COC"),
    ("OMOM", &["OMOM"], "OCOC"),
    ("MEM", &["MEM"], "COCCOC"),
    ("OMEM", &["OMEM"], "OCOCCOC"),
    ("SEM", &["SEM"], "COCC[Si](C)(C)C"),
    ("OSEM", &["OSEM"], "OCOCC[Si](C)(C)C"),
    ("BOM", &["BOM"], "COCC1=CC=CC=C1"),
    ("OBOM", &["OBOM"], "OCOCC1=CC=CC=C1"),
    ("MTM", &["MTM"], "CSC"),
    ("OMTM", &["OMTM"], "OCSC"),
    ("EOM", &["EOM"], "COCC"),
    ("OEOM", &["OEOM"], "OCOCC"),
    ("OTHP", &["OTHP"], "OC1CCCCO1"),
    ("OEE", &["OEE"], "OC(C)OCC"),
    ("OTr", &["OTr", "OTrt"], "OC(C1=CC=CC=C1)(C2=CC=CC=C2)C3=CC=CC=C3"),
    ("DMT", &["DMT", "DMTr"], "C(C1=CC=CC=C1)(C2=CC=C(OC)C=C2)C3=CC=C(OC)C=C3"),
    ("ODMT", &["ODMT", "ODMTr"], "OC(C1=CC=CC=C1)(C2=CC=C(OC)C=C2)C3=CC=C(OC)C=C3"),
    ("MMT", &["MMT", "MMTr"], "C(C1=CC=CC=C1)(C2=CC=CC=C2)C3=CC=C(OC)C=C3"),
    ("OMMT", &["OMMT"], "OC(C1=CC=CC=C1)(C2=CC=CC=C2)C3=CC=C(OC)C=C3"),
    ("OAc", &["OAc"], "OC(=O)C"),
    ("OPiv", &["OPiv"], "OC(=O)C(C)(C)C"),
    ("OBz", &["OBz"], "OC(=O)C1=CC=CC=C1"),
    ("OTFA", &["OTFA"], "OC(=O)C(F)(F)F"),
    ("OCHO", &["OCHO", "OFormyl"], "OC=O"),
    ("OProp", &["OProp"], "OC(=O)CC"),
    ("OiBuCO", &["OiPrCO", "OiBuCO"], "OC(=O)C(C)C"),
    ("OCbz", &["OCbz"], "OC(=O)OCC1=CC=CC=C1"),
    ("OBoc", &["OBoc"], "OC(=O)OC(C)(C)C"),
    ("OAlloc", &["OAlloc"], "OC(=O)OCC=C"),
    ("OTMS", &["OTMS"], "O[Si](C)(C)C"),
    ("OTES", &["OTES"], "O[Si](CC)(CC)CC"),
    ("OTBS", &["OTBS", "OTBDMS"], "O[Si](C)(C)C(C)(C)C"),
    ("OTIPS", &["OTIPS"], "O[Si](C(C)C)(C(C)C)C(C)C"),
    ("OTBDPS", &["OTBDPS"], "O[Si](C(C)(C)C)(C1=CC=CC=C1)C2=CC=CC=C2"),
    ("OTPS", &["OTPS", "OSiPh3"], "O[Si](C1=CC=CC=C1)(C2=CC=CC=C2)C3=CC=CC=C3"),
    ("OMs", &["OMs"], "OS(=O)(=O)C"),
    ("OTs", &["OTs"], "OS(=O)(=O)C1=CC=C(C)C=C1"),
    ("ONs", &["ONs"], "OS(=O)(=O)C1=CC=C([N+](=O)[O-])C=C1"),
    ("OBs", &["OBs"], "OS(=O)(=O)C1=CC=C(Br)C=C1"),
    ("OTf", &["OTf"], "OS(=O)(=O)C(F)(F)F"),
    ("ONf", &["ONf"], "OS(=O)(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"),
    ("OSO2Ph", &["OSO2Ph"], "OS(=O)(=O)C1=CC=CC=C1"),
    ("OSO2NMe2", &["OSO2NMe2"], "OS(=O)(=O)N(C)C"),
    ("OSO3H", &["OSO3H"], "OS(=O)(=O)O"),
    ("OCF3", &["OCF3", "OCF\u{2083}"], "OC(F)(F)F"),
    ("OCHF2", &["OCHF2", "OCHF\u{2082}"], "OC(F)F"),
    ("OCH2CF3", &["OCH2CF3"], "OCC(F)(F)F"),
    ("OCH2OH", &["OCH2OH"], "OCO"),
    ("CH2OH", &["CH2OH"], "CO"),
    ("CH2OMe", &["CH2OMe"], "COC"),
    ("CH2OEt", &["CH2OEt"], "COCC"),
    ("CH2OBn", &["CH2OBn"], "COCC1=CC=CC=C1"),
    ("CH2OAc", &["CH2OAc"], "COC(=O)C"),
    ("CH2OTBS", &["CH2OTBS"], "CO[Si](C)(C)C(C)(C)C"),
    ("CH2OTMS", &["CH2OTMS"], "CO[Si](C)(C)C"),
    ("CH2OTs", &["CH2OTs"], "COS(=O)(=O)C1=CC=C(C)C=C1"),
    ("CH2OMs", &["CH2OMs"], "COS(=O)(=O)C"),
    ("CH2NH2", &["CH2NH2"], "CN"),
    ("CH2NHBoc", &["CH2NHBoc"], "CNC(=O)OC(C)(C)C"),
    ("CH2N3", &["CH2N3"], "CN=[N+]=[N-]"),
    ("CH2CN", &["CH2CN"], "CC#N"),
    ("CH2COOH", &["CH2COOH", "CH2CO2H"], "CC(=O)O"),
    ("CH2CO2Me", &["CH2CO2Me"], "CC(=O)OC"),
    ("CH2CO2Et", &["CH2CO2Et"], "CC(=O)OCC"),
    ("CH2CO2tBu", &["CH2CO2tBu"], "CC(=O)OC(C)(C)C"),
    ("CH2CH2OH", &["CH2CH2OH"], "CCO"),
    ("CH2CH2NH2", &["CH2CH2NH2"], "CCN"),
    ("CH2CH2OMe", &["CH2CH2OMe"], "CCOC"),
    // --- Nitrogen Functional Groups & Protecting Groups ---
    ("NH2", &["NH2", "NH\u{2082}"], "N"),
    ("NHMe", &["NHMe"], "NC"),
    ("NHEt", &["NHEt"], "NCC"),
    ("NHPr", &["NHPr", "NHnPr"], "NCCC"),
    ("NHiPr", &["NHiPr"], "NC(C)C"),
    ("NHBu", &["NHBu", "NHnBu"], "NCCCC"),
    ("NHtBu", &["NHtBu"], "NC(C)(C)C"),
    ("NHCy", &["NHCy"], "NC1CCCCC1"),
    ("NHPh", &["NHPh"], "NC1=CC=CC=C1"),
    ("NHBn", &["NHBn"], "NCC1=CC=CC=C1"),
    ("NHPMB", &["NHPMB"], "NCC1=CC=C(OC)C=C1"),
    ("NHAllyl", &["NHAllyl"], "NCC=C"),
    ("NMe2", &["NMe2", "NMe\u{2082}"], "N(C)C"),
    ("NEt2", &["NEt2", "NEt\u{2082}"], "N(CC)CC"),
    ("NPr2", &["NPr2"], "N(CCC)CCC"),
    ("NiPr2", &["NiPr2", "N(iPr)2"], "N(C(C)C)C(C)C"),
    ("NBu2", &["NBu2"], "N(CCCC)CCCC"),
    ("NPh2", &["NPh2"], "N(C1=CC=CC=C1)C2=CC=CC=C2"),
    ("NBn2", &["NBn2"], "N(CC1=CC=CC=C1)CC2=CC=CC=C2"),
    ("NMeBn", &["NMeBn"], "N(C)CC1=CC=CC=C1"),
    ("NMePh", &["NMePh"], "N(C)C1=CC=CC=C1"),
    ("N(OMe)Me", &["N(OMe)Me", "NMeOMe"], "N(OC)C"),
    ("N3", &["N3", "N\u{2083}"], "N=[N+]=[N-]"),
    ("NCO", &["NCO"], "N=C=O"),
    ("NCS", &["NCS"], "N=C=S"),
    ("NO", &["NO"], "N=O"),
    ("NO2", &["NO2", "NO\u{2082}"], "[N+](=O)[O-]"),
    ("NHAc", &["NHAc"], "NC(=O)C"),
    ("NHTFA", &["NHTFA"], "NC(=O)C(F)(F)F"),
    ("NHBz", &["NHBz"], "NC(=O)C1=CC=CC=C1"),
    ("NHPiv", &["NHPiv"], "NC(=O)C(C)(C)C"),
    ("NHCHO", &["NHCHO", "NHFormyl"], "NC=O"),
    ("Boc", &["Boc"], "C(=O)OC(C)(C)C"),
    ("NHBoc", &["NHBoc"], "NC(=O)OC(C)(C)C"),
    ("NBoc2", &["NBoc2", "N(Boc)2"], "N(C(=O)OC(C)(C)C)C(=O)OC(C)(C)C"),
    ("NBocMe", &["NBocMe", "NMeBoc"], "N(C)C(=O)OC(C)(C)C"),
    ("Cbz", &["Cbz", "Z"], "C(=O)OCC1=CC=CC=C1"),
    ("NHCbz", &["NHCbz", "NHZ"], "NC(=O)OCC1=CC=CC=C1"),
    ("Fmoc", &["Fmoc"], "C(=O)OCC1C2=CC=CC=C2C3=CC=CC=C31"),
    ("NHFmoc", &["NHFmoc"], "NC(=O)OCC1C2=CC=CC=C2C3=CC=CC=C31"),
    ("Alloc", &["Alloc"], "C(=O)OCC=C"),
    ("NHAlloc", &["NHAlloc"], "NC(=O)OCC=C"),
    ("Troc", &["Troc"], "C(=O)OCC(Cl)(Cl)Cl"),
    ("NHTroc", &["NHTroc"], "NC(=O)OCC(Cl)(Cl)Cl"),
    ("Teoc", &["Teoc"], "C(=O)OCC[Si](C)(C)C"),
    ("NHTeoc", &["NHTeoc"], "NC(=O)OCC[Si](C)(C)C"),
    ("NHTs", &["NHTs"], "NS(=O)(=O)C1=CC=C(C)C=C1"),
    ("NHMs", &["NHMs"], "NS(=O)(=O)C"),
    ("NHNs", &["NHNs"], "NS(=O)(=O)C1=CC=C([N+](=O)[O-])C=C1"),
    ("NHTf", &["NHTf"], "NS(=O)(=O)C(F)(F)F"),
    ("NHSO2Ph", &["NHSO2Ph"], "NS(=O)(=O)C1=CC=CC=C1"),
    ("NHTMS", &["NHTMS"], "N[Si](C)(C)C"),
    ("N(TMS)2", &["N(TMS)2", "NTMS2"], "N([Si](C)(C)C)[Si](C)(C)C"),
    ("NPhth", &["NPhth", "Phth"], "N1C(=O)C2=CC=CC=C2C1=O"),
    ("NSucc", &["NSucc"], "N1C(=O)CCC1=O"),
    ("NMal", &["NMal", "Mal"], "N1C(=O)C=CC1=O"),
    ("NHNH2", &["NHNH2"], "NN"),
    ("NHNHBoc", &["NHNHBoc"], "NNC(=O)OC(C)(C)C"),
    ("NHOH", &["NHOH"], "NO"),
    ("NHOMe", &["NHOMe"], "NOC"),
    ("NHOBn", &["NHOBn"], "NOCC1=CC=CC=C1"),
    ("NHCN", &["NHCN"], "NC#N"),
    ("NHCO2Me", &["NHCO2Me"], "NC(=O)OC"),
    ("NHCO2Et", &["NHCO2Et"], "NC(=O)OCC"),
    ("NHCONH2", &["NHCONH2"], "NC(=O)N"),
    ("NHCONHMe", &["NHCONHMe"], "NC(=O)NC"),
    ("NHCONHPh", &["NHCONHPh"], "NC(=O)NC1=CC=CC=C1"),
    ("NHCSNHPh", &["NHCSNHPh"], "NC(=S)NC1=CC=CC=C1"),
    ("NC(O)CF3", &["NCOCF3"], "NC(=O)C(F)(F)F"),
    // --- Carbonyl, Carboxyl, Ester, Amide & Carbamate Groups ---
    ("CHO", &["CHO"], "C=O"),
    ("Ac", &["Ac"], "C(=O)C"),
    ("PrCO", &["PrCO", "EtCO"], "C(=O)CC"),
    ("iPrCO", &["iPrCO"], "C(=O)C(C)C"),
    ("Piv", &["Piv"], "C(=O)C(C)(C)C"),
    ("Bz", &["Bz"], "C(=O)C1=CC=CC=C1"),
    ("Tfa", &["Tfa", "COCF3"], "C(=O)C(F)(F)F"),
    ("CCl3CO", &["CCl3CO", "COCCl3"], "C(=O)C(Cl)(Cl)Cl"),
    ("COCl", &["COCl"], "C(=O)Cl"),
    ("COF", &["COF"], "C(=O)F"),
    ("COOH", &["COOH", "CO2H", "CO\u{2082}H"], "C(=O)O"),
    ("CO2Me", &["CO2Me", "COOMe", "CO\u{2082}Me"], "C(=O)OC"),
    ("CO2Et", &["CO2Et", "COOEt", "CO\u{2082}Et"], "C(=O)OCC"),
    ("CO2nPr", &["CO2nPr", "CO2Pr"], "C(=O)OCCC"),
    ("CO2iPr", &["CO2iPr", "COOiPr"], "C(=O)OC(C)C"),
    ("CO2nBu", &["CO2nBu", "CO2Bu"], "C(=O)OCCCC"),
    ("CO2tBu", &["CO2tBu", "COOtBu", "CO\u{2082}tBu"], "C(=O)OC(C)(C)C"),
    ("CO2Bn", &["CO2Bn", "COOBn"], "C(=O)OCC1=CC=CC=C1"),
    ("CO2Ph", &["CO2Ph", "COOPh"], "C(=O)OC1=CC=CC=C1"),
    ("CO2Allyl", &["CO2Allyl", "CO2All"], "C(=O)OCC=C"),
    ("CO2TMS", &["CO2TMS"], "C(=O)O[Si](C)(C)C"),
    ("CO2TCE", &["CO2TCE"], "C(=O)OCC(Cl)(Cl)Cl"),
    ("CO2PFP", &["CO2PFP"], "C(=O)OC1=C(F)C(F)=C(F)C(F)=C1F"),
    ("CO2NHS", &["CO2NHS", "CONHS"], "C(=O)ON1C(=O)CCC1=O"),
    ("CONH2", &["CONH2", "CONH\u{2082}"], "C(=O)N"),
    ("CONHMe", &["CONHMe"], "C(=O)NC"),
    ("CONHEt", &["CONHEt"], "C(=O)NCC"),
    ("CONHiPr", &["CONHiPr"], "C(=O)NC(C)C"),
    ("CONHtBu", &["CONHtBu"], "C(=O)NC(C)(C)C"),
    ("CONHPh", &["CONHPh"], "C(=O)NC1=CC=CC=C1"),
    ("CONHBn", &["CONHBn"], "C(=O)NCC1=CC=CC=C1"),
    ("CONMe2", &["CONMe2", "CONMe\u{2082}"], "C(=O)N(C)C"),
    ("CONEt2", &["CONEt2", "CONEt\u{2082}"], "C(=O)N(CC)CC"),
    ("CON(OMe)Me", &["CON(OMe)Me", "Weinreb"], "C(=O)N(OC)C"),
    ("CONMorph", &["CONMorph"], "C(=O)N1CCOCC1"),
    ("CONPip", &["CONPip"], "C(=O)N1CCCCC1"),
    ("CONPyrr", &["CONPyrr"], "C(=O)N1CCCC1"),
    ("OCONH2", &["OCONH2"], "OC(=O)N"),
    ("OCONHMe", &["OCONHMe"], "OC(=O)NC"),
    ("OCONMe2", &["OCONMe2"], "OC(=O)N(C)C"),
    ("OCONEt2", &["OCONEt2"], "OC(=O)N(CC)CC"),
    ("OCONHPh", &["OCONHPh"], "OC(=O)NC1=CC=CC=C1"),
    ("COSH", &["COSH"], "C(=O)S"),
    ("COSMe", &["COSMe"], "C(=O)SC"),
    ("COSEt", &["COSEt"], "C(=O)SCC"),
    ("COSPh", &["COSPh"], "C(=O)SC1=CC=CC=C1"),
    ("CN", &["CN"], "C#N"),
    ("NC", &["NC", "Isocyano"], "[N+]#[C-]"),
    ("C(=NH)NH2", &["Amidine", "C(=NH)NH2"], "C(=N)N"),
    ("C(=NOH)H", &["Oxime", "CH=NOH"], "C=NO"),
    // --- Sulfur, Sulfonyl, Sulfinyl & Sulfonamide Groups ---
    ("SMe", &["SMe"], "SC"),
    ("SEt", &["SEt"], "SCC"),
    ("SPr", &["SPr", "SnPr"], "SCCC"),
    ("SiPr", &["SiPr"], "SC(C)C"),
    ("SBu", &["SBu", "SnBu"], "SCCCC"),
    ("StBu", &["StBu"], "SC(C)(C)C"),
    ("SPh", &["SPh"], "SC1=CC=CC=C1"),
    ("SBn", &["SBn"], "SCC1=CC=CC=C1"),
    ("SAc", &["SAc"], "SC(=O)C"),
    ("SBz", &["SBz"], "SC(=O)C1=CC=CC=C1"),
    ("STr", &["STr", "STrt"], "SC(C1=CC=CC=C1)(C2=CC=CC=C2)C3=CC=CC=C3"),
    ("SCF3", &["SCF3", "SCF\u{2083}"], "SC(F)(F)F"),
    ("SCN", &["SCN"], "SC#N"),
    ("SOMe", &["SOMe"], "S(=O)C"),
    ("SOEt", &["SOEt"], "S(=O)CC"),
    ("SOPh", &["SOPh"], "S(=O)C1=CC=CC=C1"),
    ("SOtBu", &["SOtBu"], "S(=O)C(C)(C)C"),
    ("SO2H", &["SO2H"], "S(=O)(=O)"),
    ("Ms", &["Ms"], "S(=O)(=O)C"),
    ("SO2Me", &["SO2Me", "SO\u{2082}Me"], "S(=O)(=O)C"),
    ("SO2Et", &["SO2Et"], "S(=O)(=O)CC"),
    ("SO2iPr", &["SO2iPr"], "S(=O)(=O)C(C)C"),
    ("SO2tBu", &["SO2tBu", "Bus"], "S(=O)(=O)C(C)(C)C"),
    ("SO2Ph", &["SO2Ph"], "S(=O)(=O)C1=CC=CC=C1"),
    ("Ts", &["Ts", "Tos"], "S(=O)(=O)C1=CC=C(C)C=C1"),
    ("Ns", &["Ns", "p-Ns"], "S(=O)(=O)C1=CC=C([N+](=O)[O-])C=C1"),
    ("o-Ns", &["o-Ns"], "S(=O)(=O)C1=CC=CC=C1[N+](=O)[O-]"),
    ("Bs", &["Bs"], "S(=O)(=O)C1=CC=C(Br)C=C1"),
    ("Tf", &["Tf", "SO2CF3"], "S(=O)(=O)C(F)(F)F"),
    ("Nf", &["Nf"], "S(=O)(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"),
    ("Ses", &["Ses"], "S(=O)(=O)CC[Si](C)(C)C"),
    ("SO2Cl", &["SO2Cl"], "S(=O)(=O)Cl"),
    ("SO2F", &["SO2F"], "S(=O)(=O)F"),
    ("SO2NH2", &["SO2NH2"], "S(=O)(=O)N"),
    ("SO2NHMe", &["SO2NHMe"], "S(=O)(=O)NC"),
    ("SO2NMe2", &["SO2NMe2"], "S(=O)(=O)N(C)C"),
    ("SO2NEt2", &["SO2NEt2"], "S(=O)(=O)N(CC)CC"),
    ("SO2NHPh", &["SO2NHPh"], "S(=O)(=O)NC1=CC=CC=C1"),
    ("SO3H", &["SO3H", "SO\u{2083}H"], "S(=O)(=O)O"),
    ("SO3Me", &["SO3Me"], "S(=O)(=O)OC"),
    ("SO3Et", &["SO3Et"], "S(=O)(=O)OCC"),
    ("SF5", &["SF5", "SF\u{2085}"], "S(F)(F)(F)(F)F"),
    // --- Silicon Groups ---
    ("TMS", &["TMS"], "[Si](C)(C)C"),
    ("TES", &["TES"], "[Si](CC)(CC)CC"),
    ("TBS", &["TBS", "TBDMS"], "[Si](C)(C)C(C)(C)C"),
    ("TIPS", &["TIPS"], "[Si](C(C)C)(C(C)C)C(C)C"),
    ("TBDPS", &["TBDPS"], "[Si](C(C)(C)C)(C1=CC=CC=C1)C2=CC=CC=C2"),
    ("TPS", &["TPS", "SiPh3"], "[Si](C1=CC=CC=C1)(C2=CC=CC=C2)C3=CC=CC=C3"),
    ("SiMe2Ph", &["SiMe2Ph", "DMPS"], "[Si](C)(C)C1=CC=CC=C1"),
    ("SiMePh2", &["SiMePh2", "MDPS"], "[Si](C)(C1=CC=CC=C1)C2=CC=CC=C2"),
    ("Si(OMe)3", &["Si(OMe)3"], "[Si](OC)(OC)OC"),
    ("Si(OEt)3", &["Si(OEt)3"], "[Si](OCC)(OCC)OCC"),
    ("CH2TMS", &["CH2TMS"], "C[Si](C)(C)C"),
    // --- Boron Groups ---
    ("B(OH)2", &["B(OH)2", "B(OH)\u{2082}"], "B(O)O"),
    ("Bpin", &["Bpin", "BPin"], "B1OC(C)(C)C(C)(C)O1"),
    ("Bneop", &["Bneop"], "B1OCC(C)(C)CO1"),
    ("Bcat", &["Bcat"], "B1OC2=CC=CC=C2O1"),
    ("BMIDA", &["BMIDA"], "B1OC(=O)CN(C)CC(=O)O1"),
    ("B(OMe)2", &["B(OMe)2"], "B(OC)OC"),
    ("B(OEt)2", &["B(OEt)2"], "B(OCC)OCC"),
    ("B(OiPr)2", &["B(OiPr)2"], "B(OC(C)C)OC(C)C"),
    ("BBu2", &["BBu2"], "B(CCCC)CCCC"),
    ("BCy2", &["BCy2"], "B(C1CCCCC1)C2CCCCC2"),
    ("BPh2", &["BPh2"], "B(C1=CC=CC=C1)C2=CC=CC=C2"),
    ("BF3-", &["BF3-", "BF3K"], "[B-](F)(F)F"),
    ("Bdan", &["Bdan"], "B1NC2=CC=CC3=CC=CC(N1)=C23"),
    // --- Phosphorus, Tin, Germanium & Selenium Groups ---
    ("PMe2", &["PMe2"], "P(C)C"),
    ("PEt2", &["PEt2"], "P(CC)CC"),
    ("PiPr2", &["PiPr2"], "P(C(C)C)C(C)C"),
    ("PtBu2", &["PtBu2"], "P(C(C)(C)C)C(C)(C)C"),
    ("PCy2", &["PCy2"], "P(C1CCCCC1)C2CCCCC2"),
    ("PPh2", &["PPh2"], "P(C1=CC=CC=C1)C2=CC=CC=C2"),
    ("POPh2", &["POPh2", "P(O)Ph2"], "P(=O)(C1=CC=CC=C1)C2=CC=CC=C2"),
    ("PO3H2", &["PO3H2", "PO\u{2083}H\u{2082}", "PO(OH)2"], "P(=O)(O)O"),
    ("PO(OMe)2", &["PO(OMe)2", "PO3Me2"], "P(=O)(OC)OC"),
    ("PO(OEt)2", &["PO(OEt)2", "PO3Et2"], "P(=O)(OCC)OCC"),
    ("PO(OiPr)2", &["PO(OiPr)2"], "P(=O)(OC(C)C)OC(C)C"),
    ("PO(OBn)2", &["PO(OBn)2"], "P(=O)(OCC1=CC=CC=C1)OCC2=CC=CC=C2"),
    ("PO(OPh)2", &["PO(OPh)2"], "P(=O)(OC1=CC=CC=C1)OC2=CC=CC=C2"),
    ("OPO(OEt)2", &["OPO(OEt)2"], "OP(=O)(OCC)OCC"),
    ("OPO(OPh)2", &["OPO(OPh)2"], "OP(=O)(OC1=CC=CC=C1)OC2=CC=CC=C2"),
    ("OPO(OBn)2", &["OPO(OBn)2"], "OP(=O)(OCC1=CC=CC=C1)OCC2=CC=CC=C2"),
    ("OPO3H2", &["OPO3H2"], "OP(=O)(O)O"),
    ("PPh3+", &["PPh3+"], "[P+](C1=CC=CC=C1)(C2=CC=CC=C2)C3=CC=CC=C3"),
    ("SnMe3", &["SnMe3"], "[Sn](C)(C)C"),
    ("SnBu3", &["SnBu3", "SnBu\u{2083}", "Sn(nBu)3"], "[Sn](CCCC)(CCCC)CCCC"),
    ("SnPh3", &["SnPh3"], "[Sn](C1=CC=CC=C1)(C2=CC=CC=C2)C3=CC=CC=C3"),
    ("GeMe3", &["GeMe3"], "[Ge](C)(C)C"),
    ("SeMe", &["SeMe"], "[Se]C"),
    ("SePh", &["SePh"], "[Se]C1=CC=CC=C1"),
    // --- Halogenated & Fluorous Groups ---
    ("CF3", &["CF3", "CF\u{2083}"], "C(F)(F)F"),
    ("CHF2", &["CHF2", "CHF\u{2082}"], "C(F)F"),
    ("CH2F", &["CH2F"], "CF"),
    ("C2F5", &["C2F5", "CF2CF3"], "C(F)(F)C(F)(F)F"),
    ("C3F7", &["C3F7", "n-C3F7"], "C(F)(F)C(F)(F)C(F)(F)F"),
    ("C4F9", &["C4F9", "n-C4F9"], "C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"),
    ("CH2CF3", &["CH2CF3"], "CC(F)(F)F"),
    ("C(CF3)2OH", &["C(CF3)2OH", "HFIP-yl"], "C(O)(C(F)(F)F)C(F)(F)F"),
    ("CCl3", &["CCl3", "CCl\u{2083}"], "C(Cl)(Cl)Cl"),
    ("CHCl2", &["CHCl2"], "C(Cl)Cl"),
    ("CH2Cl", &["CH2Cl"], "CCl"),
    ("CBr3", &["CBr3"], "C(Br)(Br)Br"),
    ("CHBr2", &["CHBr2"], "C(Br)Br"),
    ("CH2Br", &["CH2Br"], "CBr"),
    ("CI3", &["CI3"], "C(I)(I)I"),
    ("CH2I", &["CH2I"], "CI"),
    // --- Linkers, PEG Chains & Bioconjugation Handles ---
    ("PEG2", &["PEG2", "OEG2"], "OCCOCCO"),
    ("PEG3", &["PEG3", "OEG3"], "OCCOCCOCCO"),
    ("PEG4", &["PEG4", "OEG4"], "OCCOCCOCCOCCO"),
    ("mPEG2", &["mPEG2"], "OCCOCCOC"),
    ("mPEG3", &["mPEG3"], "OCCOCCOCCOC"),
    ("mPEG4", &["mPEG4"], "OCCOCCOCCOCCOC"),
    ("NHPEG2", &["NHPEG2"], "NCCOCCO"),
    ("NHPEG3", &["NHPEG3"], "NCCOCCOCCO"),
    ("NHS", &["NHS", "OSu"], "ON1C(=O)CCC1=O"),
    ("OBt", &["OBt"], "ON1N=NC2=CC=CC=C12"),
    ("OAt", &["OAt"], "ON1N=NC2=C1N=CC=C2"),
    ("Maleimido", &["Maleimido", "Mal-yl"], "N1C(=O)C=CC1=O"),
    ("AzidoEt", &["AzidoEt", "CH2CH2N3"], "CCN=[N+]=[N-]"),
    ("NHPropargyl", &["NHPropargyl", "NHPrg"], "NCC#C"),
    ("CH2SH", &["CH2SH"], "CS"),
    ("CH2SMe", &["CH2SMe"], "CSC"),
    ("CH2SPh", &["CH2SPh"], "CSC1=CC=CC=C1"),
    ("CH2OPh", &["CH2OPh"], "COC1=CC=CC=C1"),
    ("CH2NMe2", &["CH2NMe2"], "CN(C)C"),
    ("CH2NEt2", &["CH2NEt2"], "CN(CC)CC"),
    ("CH2NHMe", &["CH2NHMe"], "CNC"),
    ("CH2NHEt", &["CH2NHEt"], "CNCC"),
    ("CH2NMorph", &["CH2NMorph"], "CN1CCOCC1"),
    ("CH2NPip", &["CH2NPip"], "CN1CCCCC1"),
    ("CH2NPyrr", &["CH2NPyrr"], "CN1CCCC1"),
    ("C(Me)2OH", &["C(Me)2OH", "CMe2OH"], "C(C)(C)O"),
    ("C(Me)2CN", &["C(Me)2CN", "CMe2CN"], "C(C)(C)C#N"),
    ("CH(OH)Me", &["CH(OH)Me"], "C(O)C"),
    ("CH(OH)Ph", &["CH(OH)Ph"], "C(O)C1=CC=CC=C1"),
    ("CH(OMe)2", &["CH(OMe)2"], "C(OC)OC"),
    ("CH(OEt)2", &["CH(OEt)2"], "C(OCC)OCC"),
    ("C(OMe)3", &["C(OMe)3"], "C(OC)(OC)OC"),
    ("C(=O)CH2Cl", &["COCH2Cl", "C(=O)CH2Cl"], "C(=O)CCl"),
    ("C(=O)CH=CH2", &["Acryloyl", "COCH=CH2"], "C(=O)C=C"),
    ("C(=O)C(Me)=CH2", &["Methacryloyl"], "C(=O)C(C)=C"),
    ("NHAcryl", &["NHAcryl"], "NC(=O)C=C"),
    ("NHC(=O)CH2Cl", &["NHCOCH2Cl"], "NC(=O)CCl"),
];

/// Abbreviation display formula + mini-SMILES for a typed label (case-sensitive, aliases allowed).
#[must_use]
pub fn lookup_abbreviation(text: &str) -> Option<(&'static str, &'static str)> {
    ABBREVIATIONS
        .iter()
        .find(|(_, aliases, _)| aliases.contains(&text))
        .map(|(display, _, smiles)| (*display, *smiles))
}

/// All supported abbreviation display names (for UI hints).
#[must_use]
pub fn abbreviation_names() -> Vec<&'static str> {
    ABBREVIATIONS.iter().map(|(d, _, _)| *d).collect()
}

/// Mini-SMILES parse result: `(element, formal charge)` atoms + `(from, to, order)` bonds.
pub type MiniGraph = (Vec<(String, i8)>, Vec<(usize, usize, BondOrder)>);

/// Minimal SMILES subset parser for the abbreviation table (organic subset, `[El±]` brackets,
/// branches, `=`/`#` bonds, single-digit ring closures). First atom = attachment atom.
pub fn parse_mini_smiles(src: &str) -> Result<MiniGraph, String> {
    let chars: Vec<char> = src.chars().collect();
    let mut atoms: Vec<(String, i8)> = Vec::new();
    let mut bonds = Vec::new();
    let mut stack: Vec<usize> = Vec::new();
    let mut prev: Option<usize> = None;
    let mut pending = BondOrder::Single;
    let mut rings: BTreeMap<char, (usize, BondOrder)> = BTreeMap::new();
    let mut i = 0;
    while i < chars.len() {
        let c = chars[i];
        match c {
            '(' => {
                stack.push(prev.ok_or("branch before atom")?);
                i += 1;
            }
            ')' => {
                prev = Some(stack.pop().ok_or("unbalanced branch")?);
                i += 1;
            }
            '=' => {
                pending = BondOrder::Double;
                i += 1;
            }
            '#' => {
                pending = BondOrder::Triple;
                i += 1;
            }
            '-' => {
                pending = BondOrder::Single;
                i += 1;
            }
            d if d.is_ascii_digit() => {
                let cur = prev.ok_or("ring closure before atom")?;
                if let Some((other, ord)) = rings.remove(&d) {
                    let order = if pending == BondOrder::Single {
                        ord
                    } else {
                        pending
                    };
                    bonds.push((other, cur, order));
                } else {
                    rings.insert(d, (cur, pending));
                }
                pending = BondOrder::Single;
                i += 1;
            }
            '[' => {
                let close = chars[i..]
                    .iter()
                    .position(|&x| x == ']')
                    .ok_or("unclosed [")?
                    + i;
                let inner: String = chars[i + 1..close].iter().collect();
                let (sym, charge) = if let Some(s) = inner.strip_suffix('+') {
                    (s.to_owned(), 1)
                } else if let Some(s) = inner.strip_suffix('-') {
                    (s.to_owned(), -1)
                } else {
                    (inner, 0)
                };
                if element_z(&sym).is_none() {
                    return Err(format!("unknown bracket element `{sym}` in `{src}`"));
                }
                let idx = atoms.len();
                atoms.push((sym, charge));
                if let Some(p) = prev {
                    bonds.push((p, idx, pending));
                }
                pending = BondOrder::Single;
                prev = Some(idx);
                i = close + 1;
            }
            _ => {
                let two: String = chars[i..chars.len().min(i + 2)].iter().collect();
                let sym = if two == "Cl" || two == "Br" {
                    i += 2;
                    two
                } else {
                    i += 1;
                    c.to_string()
                };
                if element_z(&sym).is_none() {
                    return Err(format!("unknown element `{sym}` in `{src}`"));
                }
                let idx = atoms.len();
                atoms.push((sym, 0));
                if let Some(p) = prev {
                    bonds.push((p, idx, pending));
                }
                pending = BondOrder::Single;
                prev = Some(idx);
            }
        }
    }
    if !rings.is_empty() || !stack.is_empty() {
        return Err(format!("unbalanced mini-SMILES `{src}`"));
    }
    Ok((atoms, bonds))
}

/// Computes clean 2D coordinates (attachment atom 0 at origin `(0, 0)`, growing outward along
/// `+X` with realistic ring polygons and 120°/90°/180° valence angles — NEVER flat `y = 0`).
#[must_use]
pub fn layout_mini_graph_2d(
    atoms: &[(String, i8)],
    bonds: &[(usize, usize, BondOrder)],
    bond_len: f64,
) -> Vec<Point2D> {
    let n = atoms.len();
    if n == 0 {
        return Vec::new();
    }
    if n == 1 {
        return vec![Point2D::new(0.0, 0.0)];
    }

    let len = if bond_len.is_finite() && bond_len > 1.0 {
        bond_len
    } else {
        14.4
    };

    // Build adjacency list with bond order.
    let mut adj: Vec<Vec<(usize, BondOrder)>> = vec![Vec::new(); n];
    for &(u, v, ord) in bonds {
        if u < n && v < n && u != v {
            adj[u].push((v, ord));
            adj[v].push((u, ord));
        }
    }

    // Detect smallest cycle through each edge (up to size 8) for clean regular polygons.
    let mut ring_list: Vec<Vec<usize>> = Vec::new();
    let mut seen_ring_sets: BTreeSet<Vec<usize>> = BTreeSet::new();
    for &(u, v, _) in bonds {
        if let Some(cycle) = shortest_cycle_for_edge(n, &adj, u, v, 8) {
            let mut key = cycle.clone();
            key.sort_unstable();
            if seen_ring_sets.insert(key) {
                ring_list.push(cycle);
            }
        }
    }
    // Sort rings so rings containing atom 0 come first, then smaller rings first.
    ring_list.sort_by_key(|c| (!c.contains(&0), c.len()));

    let mut pos: Vec<Option<Point2D>> = vec![None; n];
    let mut in_angle: Vec<f64> = vec![0.0; n]; // incoming direction toward this atom
    pos[0] = Some(Point2D::new(0.0, 0.0));
    in_angle[0] = 0.0; // virtual parent sits at (-len, 0), so outward growth is +X (0 rad)

    // Helper: check whether all atoms of a ring are placed, or 1/2 adjacent atoms are placed.
    let mut progress = true;
    while progress {
        progress = false;

        // Pass 1: place any ring that has 1 or 2 placed atoms (fusing or sprouting cleanly).
        for ring in &ring_list {
            let placed_indices: Vec<usize> = (0..ring.len())
                .filter(|&k| pos[ring[k]].is_some())
                .collect();
            if placed_indices.is_empty() || placed_indices.len() == ring.len() {
                continue;
            }
            if placed_indices.len() == 1 {
                let anchor_pos_in_ring = placed_indices[0];
                let anchor_atom = ring[anchor_pos_in_ring];
                let anchor_pt = pos[anchor_atom].unwrap();
                let rsize = ring.len() as f64;
                let radius = len / (2.0 * (PI / rsize).sin());
                let dir = in_angle[anchor_atom];
                let cx = anchor_pt.x + radius * dir.cos();
                let cy = anchor_pt.y + radius * dir.sin();
                let base_ang = (anchor_pt.y - cy).atan2(anchor_pt.x - cx);
                for offset in 1..ring.len() {
                    let idx = (anchor_pos_in_ring + offset) % ring.len();
                    let a = ring[idx];
                    if pos[a].is_none() {
                        let ang = base_ang + 2.0 * PI * (offset as f64) / rsize;
                        let pt = Point2D::new(cx + radius * ang.cos(), cy + radius * ang.sin());
                        pos[a] = Some(pt);
                        in_angle[a] = (pt.y - cy).atan2(pt.x - cx);
                    }
                }
                progress = true;
            } else {
                // Fused ring: find a consecutive placed edge (ring[k], ring[(k+1)%m]) and build
                // the polygon on the outward side away from already-placed centroid.
                let m = ring.len();
                let mut fused_edge = None;
                for k in 0..m {
                    let k2 = (k + 1) % m;
                    if pos[ring[k]].is_some() && pos[ring[k2]].is_some() {
                        fused_edge = Some((k, k2));
                        break;
                    }
                }
                if let Some((k1, k2)) = fused_edge {
                    let p1 = pos[ring[k1]].unwrap();
                    let p2 = pos[ring[k2]].unwrap();
                    let edge_dx = p2.x - p1.x;
                    let edge_dy = p2.y - p1.y;
                    let edge_len = edge_dx.hypot(edge_dy).max(1e-6);
                    let mx = 0.5 * (p1.x + p2.x);
                    let my = 0.5 * (p1.y + p2.y);
                    let apothem = (edge_len * 0.5) / (PI / m as f64).tan();
                    let nx = -edge_dy / edge_len;
                    let ny = edge_dx / edge_len;

                    // Pick normal pointing away from already-placed atoms.
                    let (sum_x, sum_y, cnt) = pos.iter().flatten().fold((0.0, 0.0, 0usize), |acc, p| {
                        (acc.0 + p.x, acc.1 + p.y, acc.2 + 1)
                    });
                    let ref_cx = sum_x / cnt.max(1) as f64;
                    let ref_cy = sum_y / cnt.max(1) as f64;
                    let cand_pos = Point2D::new(mx + nx * apothem, my + ny * apothem);
                    let cand_neg = Point2D::new(mx - nx * apothem, my - ny * apothem);
                    let d_pos = (cand_pos.x - ref_cx).hypot(cand_pos.y - ref_cy);
                    let d_neg = (cand_neg.x - ref_cx).hypot(cand_neg.y - ref_cy);
                    let center = if d_pos >= d_neg { cand_pos } else { cand_neg };
                    let radius = (p1.x - center.x).hypot(p1.y - center.y).max(len * 0.5);
                    let a1 = (p1.y - center.y).atan2(p1.x - center.x);
                    let a2 = (p2.y - center.y).atan2(p2.x - center.x);
                    let mut step = a2 - a1;
                    while step > PI {
                        step -= 2.0 * PI;
                    }
                    while step < -PI {
                        step += 2.0 * PI;
                    }
                    let sign = if step >= 0.0 { 1.0 } else { -1.0 };
                    let delta = sign * 2.0 * PI / m as f64;
                    for offset in 2..m {
                        let idx = (k1 + offset) % m;
                        let a = ring[idx];
                        if pos[a].is_none() {
                            let ang = a1 + delta * offset as f64;
                            let pt = Point2D::new(
                                center.x + radius * ang.cos(),
                                center.y + radius * ang.sin(),
                            );
                            pos[a] = Some(pt);
                            in_angle[a] = (pt.y - center.y).atan2(pt.x - center.x);
                        }
                    }
                    progress = true;
                }
            }
        }

        // Pass 2: expand unplaced tree/branch neighbors from placed atoms using clean valence angles.
        let placed_now: Vec<usize> = (0..n).filter(|&i| pos[i].is_some()).collect();
        for u in placed_now {
            let unplaced: Vec<(usize, BondOrder)> = adj[u]
                .iter()
                .copied()
                .filter(|&(v, _)| pos[v].is_none())
                .collect();
            if unplaced.is_empty() {
                continue;
            }
            let pu = pos[u].unwrap();
            // Determine occupied neighbor angles around u (including virtual external parent for u==0).
            let mut occupied: Vec<f64> = adj[u]
                .iter()
                .filter_map(|&(v, _)| {
                    pos[v].map(|pv| (pv.y - pu.y).atan2(pv.x - pu.x))
                })
                .collect();
            if u == 0 {
                occupied.push(PI); // virtual parent bond lies along -X
            }

            let base_dir = if occupied.len() == 1 {
                occupied[0] + PI // opposite the single parent bond
            } else if !occupied.is_empty() {
                // Bisector away from average of occupied neighbor unit vectors.
                let sx: f64 = occupied.iter().map(|a| a.cos()).sum();
                let sy: f64 = occupied.iter().map(|a| a.sin()).sum();
                if sx.hypot(sy) > 1e-4 {
                    (-sy).atan2(-sx)
                } else {
                    in_angle[u]
                }
            } else {
                0.0
            };

            let is_linear = unplaced.len() == 1
                && (unplaced[0].1 == BondOrder::Triple
                    || (adj[u].len() == 2
                        && adj[u]
                            .iter()
                            .all(|&(_, ord)| ord == BondOrder::Double || ord == BondOrder::Triple)));

            let target_angles: Vec<f64> = match unplaced.len() {
                1 => {
                    if is_linear {
                        vec![base_dir]
                    } else if u == 0 && n == 2 {
                        // Single 2-atom stub (e.g. Et, CHO, OMe): slight 30° zig-zag from +X
                        vec![PI / 6.0]
                    } else if occupied.len() == 1 {
                        // Zig-zag alternation at ±60° (120° bond angle)
                        let zig = if (u % 2) == 0 { PI / 3.0 } else { -PI / 3.0 };
                        vec![base_dir + zig]
                    } else {
                        vec![base_dir]
                    }
                }
                2 => {
                    // Clean trigonal 120° fork (±60° around base_dir)
                    vec![base_dir + PI / 3.0, base_dir - PI / 3.0]
                }
                3 => {
                    // Tetrahedral projection: +90°, 0°, -90° around base_dir
                    vec![base_dir + PI / 2.0, base_dir, base_dir - PI / 2.0]
                }
                4 => {
                    // Hypervalent 4-way fan (e.g., SF5): ±72°, ±24°
                    vec![
                        base_dir + 0.4 * PI,
                        base_dir + 0.14 * PI,
                        base_dir - 0.14 * PI,
                        base_dir - 0.4 * PI,
                    ]
                }
                k => (0..k)
                    .map(|idx| {
                        let frac = (idx as f64 + 0.5) / k as f64 - 0.5;
                        base_dir + frac * PI * 1.1
                    })
                    .collect(),
            };

            for ((v, _), ang) in unplaced.into_iter().zip(target_angles) {
                let pv = Point2D::new(pu.x + len * ang.cos(), pu.y + len * ang.sin());
                pos[v] = Some(pv);
                in_angle[v] = ang;
                progress = true;
            }
        }
    }

    // Fallback for any disconnected vertex (should never happen in valid mini-SMILES).
    for (idx, slot) in pos.iter_mut().enumerate() {
        if slot.is_none() {
            *slot = Some(Point2D::new(len * idx as f64, len * 0.5));
        }
    }

    pos.into_iter().map(|p| p.unwrap()).collect()
}

fn shortest_cycle_for_edge(
    n: usize,
    adj: &[Vec<(usize, BondOrder)>],
    start: usize,
    goal: usize,
    max_len: usize,
) -> Option<Vec<usize>> {
    let mut prev: Vec<Option<usize>> = vec![None; n];
    let mut dist: Vec<usize> = vec![usize::MAX; n];
    let mut q = VecDeque::new();
    dist[start] = 0;
    q.push_back(start);

    while let Some(u) = q.pop_front() {
        if dist[u] + 1 >= max_len {
            continue;
        }
        for &(v, _) in &adj[u] {
            if (u == start && v == goal) || (u == goal && v == start) {
                continue;
            }
            if dist[v] == usize::MAX {
                dist[v] = dist[u] + 1;
                prev[v] = Some(u);
                if v == goal {
                    let mut path = vec![goal];
                    let mut cur = goal;
                    while let Some(p) = prev[cur] {
                        path.push(p);
                        cur = p;
                    }
                    path.reverse();
                    return Some(path);
                }
                q.push_back(v);
            }
        }
    }
    None
}

/// Builds a non-destructive [`SuperatomSubgraph`] with clean 2D coordinates (never flat `y = 0`).
pub fn build_superatom_subgraph(smiles: &str, bond_len: f64) -> Result<SuperatomSubgraph, String> {
    let (atoms, bonds) = parse_mini_smiles(smiles)?;
    let coords = layout_mini_graph_2d(&atoms, &bonds, bond_len);
    let mut sg = SceneGraph::new("internal");
    for (i, ((el, q), pt)) in atoms.iter().zip(coords.iter()).enumerate() {
        let mut a = SceneAtom::new(AtomId(i as u64 + 1), el.clone(), pt.x, pt.y);
        a.formal_charge = *q;
        sg.atoms.push(a);
    }
    for (k, (u, v, o)) in bonds.iter().enumerate() {
        sg.bonds.push(SceneBond::new(
            BondId(k as u64 + 1),
            AtomId(*u as u64 + 1),
            AtomId(*v as u64 + 1),
            *o,
        ));
    }
    // The attachment atom carries one extra (external) bond: perceive H as if it existed.
    recompute_implicit_h(&mut sg);
    if let Some(a0) = sg.atoms.first_mut() {
        a0.implicit_h = a0.implicit_h.saturating_sub(1);
    }
    Ok(SuperatomSubgraph {
        atoms: sg.atoms,
        bonds: sg.bonds,
        internal_attachment_atom: AtomId(1),
    })
}

/// Re-computes clean 2D coordinates for a [`SuperatomSubgraph`] if it was stored flat (`y == 0`)
/// or with zeroed coordinates (backwards compatibility with legacy `.chemz` files).
fn ensure_clean_2d_subgraph(sub: &SuperatomSubgraph, bond_len: f64) -> Vec<Point2D> {
    if sub.atoms.len() <= 2 {
        return sub.atoms.iter().map(|a| a.position).collect();
    }
    let y_span = sub
        .atoms
        .iter()
        .map(|a| a.position.y)
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), y| {
            (lo.min(y), hi.max(y))
        });
    if (y_span.1 - y_span.0).abs() > 1e-2 {
        // Already has clean 2D layout; shift so internal_attachment_atom sits at (0, 0).
        let anchor = sub
            .atoms
            .iter()
            .find(|a| a.id == sub.internal_attachment_atom)
            .map_or(Point2D::new(0.0, 0.0), |a| a.position);
        return sub
            .atoms
            .iter()
            .map(|a| Point2D::new(a.position.x - anchor.x, a.position.y - anchor.y))
            .collect();
    }

    // Legacy flat subgraph: re-layout cleanly using internal topology.
    let mut id_to_idx: BTreeMap<AtomId, usize> = BTreeMap::new();
    let mut ordered_atoms: Vec<(String, i8)> = Vec::with_capacity(sub.atoms.len());
    // Put internal_attachment_atom first (index 0).
    let mut ordered_ids: Vec<AtomId> = Vec::with_capacity(sub.atoms.len());
    if let Some(att) = sub
        .atoms
        .iter()
        .find(|a| a.id == sub.internal_attachment_atom)
    {
        id_to_idx.insert(att.id, 0);
        ordered_ids.push(att.id);
        ordered_atoms.push((att.element.clone(), att.formal_charge));
    }
    for a in &sub.atoms {
        if let std::collections::btree_map::Entry::Vacant(e) = id_to_idx.entry(a.id) {
            let idx = ordered_atoms.len();
            e.insert(idx);
            ordered_ids.push(a.id);
            ordered_atoms.push((a.element.clone(), a.formal_charge));
        }
    }
    let mut bonds: Vec<(usize, usize, BondOrder)> = Vec::new();
    for b in &sub.bonds {
        if let (Some(&u), Some(&v)) = (id_to_idx.get(&b.begin), id_to_idx.get(&b.end)) {
            bonds.push((u, v, b.order));
        }
    }
    let laid = layout_mini_graph_2d(&ordered_atoms, &bonds, bond_len);
    let mut by_id: BTreeMap<AtomId, Point2D> = BTreeMap::new();
    for (id, pt) in ordered_ids.into_iter().zip(laid) {
        by_id.insert(id, pt);
    }
    sub.atoms
        .iter()
        .map(|a| by_id.get(&a.id).copied().unwrap_or(Point2D::new(0.0, 0.0)))
        .collect()
}

/// Computes the outward direction angle from `attachment` away from its parent neighbors in `g`.
fn outward_angle(g: &SceneGraph, attachment: AtomId) -> f64 {
    let Some(att_pt) = g.atom(attachment).map(|a| a.position) else {
        return 0.0;
    };
    let mut sx = 0.0;
    let mut sy = 0.0;
    let mut count = 0usize;
    for b in &g.bonds {
        let other = if b.begin == attachment {
            Some(b.end)
        } else if b.end == attachment {
            Some(b.begin)
        } else {
            None
        };
        if let Some(oid) = other
            && let Some(op) = g.atom(oid).map(|a| a.position)
        {
            let dx = att_pt.x - op.x;
            let dy = att_pt.y - op.y;
            let d = dx.hypot(dy);
            if d > 1e-6 {
                sx += dx / d;
                sy += dy / d;
                count += 1;
            }
        }
    }
    if count > 0 && sx.hypot(sy) > 1e-4 {
        sy.atan2(sx)
    } else {
        0.0
    }
}

/// Expands one collapsed superatom (or all collapsed superatoms when `target_atom` is `None`)
/// into full 2D atoms and bonds, oriented along the outward attachment bond direction.
///
/// Preserves the [`SuperatomGroup`] metadata with `collapsed = false` so [`contract_superatom`]
/// can fold it back non-destructively at any time.
pub fn expand_superatom(
    g: &mut SceneGraph,
    target_atom: Option<AtomId>,
    bond_len: f64,
) -> Result<String, String> {
    let indices: Vec<usize> = g
        .superatoms
        .iter()
        .enumerate()
        .filter(|(_, s)| {
            s.collapsed && target_atom.is_none_or(|t| s.attachment_atom == t)
        })
        .map(|(i, _)| i)
        .collect();

    if indices.is_empty() {
        return Err(match target_atom {
            Some(a) => format!("no collapsed superatom on {a}"),
            None => "no collapsed superatoms to expand".to_owned(),
        });
    }

    let mut expanded_labels = Vec::new();
    for sup_idx in indices {
        let sup = g.superatoms[sup_idx].clone();
        let att_id = sup.attachment_atom;
        let att_pt = g
            .atom(att_id)
            .map(|a| a.position)
            .ok_or_else(|| format!("superatom attachment {att_id} missing"))?;
        let theta = outward_angle(g, att_id);
        let (cos_t, sin_t) = (theta.cos(), theta.sin());

        let local_pts = ensure_clean_2d_subgraph(&sup.internal_subgraph, bond_len);
        let mut id_map: BTreeMap<AtomId, AtomId> = BTreeMap::new();
        let mut new_internal_atoms: Vec<SceneAtom> =
            Vec::with_capacity(sup.internal_subgraph.atoms.len());

        for (ia, local_pt) in sup.internal_subgraph.atoms.iter().zip(local_pts.iter()) {
            let world_pt = Point2D::new(
                att_pt.x + local_pt.x * cos_t - local_pt.y * sin_t,
                att_pt.y + local_pt.x * sin_t + local_pt.y * cos_t,
            );
            if ia.id == sup.internal_subgraph.internal_attachment_atom {
                id_map.insert(ia.id, att_id);
                if let Some(existing) = g.atoms.iter_mut().find(|a| a.id == att_id) {
                    existing.element = ia.element.clone();
                    existing.formal_charge = ia.formal_charge;
                    existing.isotope = ia.isotope;
                    existing.radical_electrons = ia.radical_electrons;
                    existing.label_override = None;
                    existing.position = world_pt;
                }
                let mut cloned = ia.clone();
                cloned.id = att_id;
                cloned.position = *local_pt;
                new_internal_atoms.push(cloned);
            } else {
                let fresh = next_atom_id(g);
                id_map.insert(ia.id, fresh);
                let mut world_atom = ia.clone();
                world_atom.id = fresh;
                world_atom.position = world_pt;
                g.atoms.push(world_atom);

                let mut cloned = ia.clone();
                cloned.id = fresh;
                cloned.position = *local_pt;
                new_internal_atoms.push(cloned);
            }
        }

        let mut new_internal_bonds: Vec<SceneBond> =
            Vec::with_capacity(sup.internal_subgraph.bonds.len());
        for ib in &sup.internal_subgraph.bonds {
            if let (Some(&u), Some(&v)) = (id_map.get(&ib.begin), id_map.get(&ib.end)) {
                let bid = next_bond_id(g);
                let mut wb = ib.clone();
                wb.id = bid;
                wb.begin = u;
                wb.end = v;
                g.bonds.push(wb.clone());
                new_internal_bonds.push(wb);
            }
        }

        g.superatoms[sup_idx].collapsed = false;
        g.superatoms[sup_idx].internal_subgraph = SuperatomSubgraph {
            atoms: new_internal_atoms,
            bonds: new_internal_bonds,
            internal_attachment_atom: att_id,
        };
        expanded_labels.push(sup.display_formula);
    }

    recompute_implicit_h(g);
    Ok(format!("Expanded superatom(s): {}", expanded_labels.join(", ")))
}

/// Contracts an expanded (`collapsed == false`) superatom back into its non-destructive
/// abbreviated node (or all expanded superatoms when `target_atom` is `None`).
pub fn contract_superatom(
    g: &mut SceneGraph,
    target_atom: Option<AtomId>,
) -> Result<String, String> {
    let indices: Vec<usize> = g
        .superatoms
        .iter()
        .enumerate()
        .filter(|(_, s)| {
            !s.collapsed
                && target_atom.is_none_or(|t| {
                    s.attachment_atom == t
                        || s.internal_subgraph.atoms.iter().any(|a| a.id == t)
                })
        })
        .map(|(i, _)| i)
        .collect();

    if indices.is_empty() {
        return Err(match target_atom {
            Some(a) => format!("no expanded superatom containing {a}"),
            None => "no expanded superatoms to contract".to_owned(),
        });
    }

    let mut contracted_labels = Vec::new();
    for sup_idx in indices {
        let sup = g.superatoms[sup_idx].clone();
        let att_id = sup.attachment_atom;
        let remove_atoms: BTreeSet<AtomId> = sup
            .internal_subgraph
            .atoms
            .iter()
            .map(|a| a.id)
            .filter(|&id| id != att_id)
            .collect();
        let member_atoms: BTreeSet<AtomId> =
            sup.internal_subgraph.atoms.iter().map(|a| a.id).collect();

        // Remove all internal non-attachment atoms and all internal bonds.
        g.atoms.retain(|a| !remove_atoms.contains(&a.id));
        g.bonds
            .retain(|b| !(member_atoms.contains(&b.begin) && member_atoms.contains(&b.end)));
        g.ring_fills
            .retain(|rf| rf.atom_ids.iter().all(|a| !remove_atoms.contains(a)));

        if let Some(att) = g.atoms.iter_mut().find(|a| a.id == att_id) {
            att.element = "*".to_owned();
            att.formal_charge = 0;
            att.radical_electrons = 0;
            att.explicit_h = 0;
            att.label_override = None;
            att.isotope = None;
        }
        g.superatoms[sup_idx].collapsed = true;
        contracted_labels.push(sup.display_formula);
    }

    recompute_implicit_h(g);
    Ok(format!(
        "Contracted superatom(s): {}",
        contracted_labels.join(", ")
    ))
}

/// Toggles expand/contract (`Mod+E`): expands if collapsed, contracts if expanded.
pub fn toggle_superatom_expand(
    g: &mut SceneGraph,
    target_atom: Option<AtomId>,
    bond_len: f64,
) -> Result<String, String> {
    if let Some(t) = target_atom {
        if g.superatoms
            .iter()
            .any(|s| s.collapsed && s.attachment_atom == t)
        {
            return expand_superatom(g, Some(t), bond_len);
        }
        if g.superatoms.iter().any(|s| {
            !s.collapsed
                && (s.attachment_atom == t
                    || s.internal_subgraph.atoms.iter().any(|a| a.id == t))
        }) {
            return contract_superatom(g, Some(t));
        }
        return Err(format!("no superatom associated with {t}"));
    }

    if g.superatoms.iter().any(|s| s.collapsed) {
        expand_superatom(g, None, bond_len)
    } else if g.superatoms.iter().any(|s| !s.collapsed) {
        contract_superatom(g, None)
    } else {
        Err("no superatoms in scene to expand or contract".to_owned())
    }
}

/// Auto-abbreviation pattern priorities (largest protecting groups & substituents first so e.g.
/// `NHBoc` / `OTBS` / `Fmoc` / `Cbz` collapse before smaller `tBu` / `OMe` fragments).
const AUTO_ABBREV_CATALOG: &[&str] = &[
    "NHFmoc", "Fmoc", "NHCbz", "Cbz", "OTBDPS", "TBDPS", "OTIPS", "TIPS", "NHBoc", "Boc",
    "OTBS", "TBS", "OTMS", "TMS", "OTES", "TES", "OTr", "Tr", "OPMB", "PMB", "OBn", "Bn",
    "NHTs", "OTs", "Ts", "OMs", "Ms", "OTf", "Tf", "Ns", "Bpin", "SnBu3", "OPiv", "Piv",
    "OBz", "Bz", "OAc", "Ac", "CO2tBu", "CO2Bn", "CO2Et", "CO2Me", "COOH", "CONMe2", "CONH2",
    "OCF3", "CF3", "CCl3", "NO2", "N3", "CN", "Ph", "Cy", "tBu", "iPr", "NEt2", "NMe2",
    "OEt", "OMe", "SMe",
];

/// Substructure auto-abbreviation (`Shift+Mod+A`): detects terminal protecting groups and common
/// substituents in `g` via graph isomorphism against canonical substituent patterns (largest-first,
/// strictly preserving the remaining core scaffold) and collapses them into non-destructive
/// [`SuperatomGroup`] nodes.
pub fn auto_abbreviate_scene(
    g: &mut SceneGraph,
    bond_len: f64,
) -> Result<(usize, Vec<String>), String> {
    if g.atoms.len() < 3 {
        return Ok((0, Vec::new()));
    }

    // Pre-parse candidate patterns once per call (fast: ~50 tiny graphs).
    struct Pattern {
        display: &'static str,
        smiles: &'static str,
        atoms: Vec<(String, i8)>,
        bonds: Vec<(usize, usize, BondOrder)>,
        adj: Vec<Vec<(usize, BondOrder)>>,
    }

    let mut patterns: Vec<Pattern> = Vec::new();
    for &name in AUTO_ABBREV_CATALOG {
        if let Some((disp, smi)) = lookup_abbreviation(name)
            && let Ok((atoms, bonds)) = parse_mini_smiles(smi)
            && atoms.len() >= 2
        {
            let mut adj = vec![Vec::new(); atoms.len()];
            for &(u, v, o) in &bonds {
                adj[u].push((v, o));
                adj[v].push((u, o));
            }
            patterns.push(Pattern {
                display: disp,
                smiles: smi,
                atoms,
                bonds,
                adj,
            });
        }
    }
    patterns.sort_by_key(|a| std::cmp::Reverse(a.atoms.len()));

    let mut collapsed_labels: Vec<String> = Vec::new();

    // Greedy loop: match largest terminal substituent attached by exactly 1 single bond to a
    // non-matched parent atom (so we never collapse an entire standalone molecule into a single
    // superatom with 0 remaining parent atoms!).
    loop {
        let mut found_match: Option<(&'static str, &'static str, AtomId, Vec<AtomId>)> = None;

        // Build current scene adjacency.
        let mut scene_adj: BTreeMap<AtomId, Vec<(AtomId, BondOrder)>> = BTreeMap::new();
        for a in &g.atoms {
            scene_adj.insert(a.id, Vec::new());
        }
        for b in &g.bonds {
            scene_adj.entry(b.begin).or_default().push((b.end, b.order));
            scene_adj.entry(b.end).or_default().push((b.begin, b.order));
        }
        let atom_map: BTreeMap<AtomId, &SceneAtom> = g.atoms.iter().map(|a| (a.id, a)).collect();
        let existing_sup_atoms: BTreeSet<AtomId> =
            g.superatoms.iter().map(|s| s.attachment_atom).collect();

        'pattern_loop: for pat in &patterns {
            if g.atoms.len() <= pat.atoms.len() {
                continue;
            }
            for a in &g.atoms {
                if existing_sup_atoms.contains(&a.id) || a.element == "*" {
                    continue;
                }
                if a.element != pat.atoms[0].0 || a.formal_charge != pat.atoms[0].1 {
                    continue;
                }
                // Attachment atom in the scene must have degree == pat_deg(0) + 1 (one external bond).
                let sc_deg = scene_adj.get(&a.id).map_or(0, Vec::len);
                if sc_deg != pat.adj[0].len() + 1 {
                    continue;
                }

                let mut mapping: Vec<Option<AtomId>> = vec![None; pat.atoms.len()];
                let mut used: BTreeSet<AtomId> = BTreeSet::new();
                mapping[0] = Some(a.id);
                used.insert(a.id);

                if match_pattern_dfs(
                    1,
                    &pat.atoms,
                    &pat.adj,
                    &atom_map,
                    &scene_adj,
                    &existing_sup_atoms,
                    &mut mapping,
                    &mut used,
                ) {
                    let matched_ids: Vec<AtomId> = mapping.into_iter().flatten().collect();
                    let matched_set: BTreeSet<AtomId> = matched_ids.iter().copied().collect();
                    // Verify strictly terminal: exactly ONE bond connects matched_set to outside,
                    // it is a single bond attached to matched_ids[0], and at least 1 atom remains.
                    let mut external_bonds = 0usize;
                    let mut valid_ext = true;
                    for b in &g.bonds {
                        let in_b = matched_set.contains(&b.begin);
                        let in_e = matched_set.contains(&b.end);
                        if in_b ^ in_e {
                            external_bonds += 1;
                            let inner = if in_b { b.begin } else { b.end };
                            if inner != a.id || b.order != BondOrder::Single {
                                valid_ext = false;
                                break;
                            }
                        }
                    }
                    // Also ensure internal bond count equals pattern bond count (no extra internal
                    // ring closures).
                    let internal_bonds = g
                        .bonds
                        .iter()
                        .filter(|b| matched_set.contains(&b.begin) && matched_set.contains(&b.end))
                        .count();
                    if valid_ext
                        && external_bonds == 1
                        && internal_bonds == pat.bonds.len()
                        && g.atoms.len() > matched_set.len()
                    {
                        found_match = Some((pat.display, pat.smiles, a.id, matched_ids));
                        break 'pattern_loop;
                    }
                }
            }
        }

        let Some((display, smiles, att_id, matched_ids)) = found_match else {
            break;
        };

        let subgraph = build_superatom_subgraph(smiles, bond_len)?;
        let remove_atoms: BTreeSet<AtomId> = matched_ids
            .iter()
            .copied()
            .filter(|&id| id != att_id)
            .collect();
        let matched_set: BTreeSet<AtomId> = matched_ids.into_iter().collect();

        g.atoms.retain(|a| !remove_atoms.contains(&a.id));
        g.bonds
            .retain(|b| !(matched_set.contains(&b.begin) && matched_set.contains(&b.end)));
        g.ring_fills
            .retain(|rf| rf.atom_ids.iter().all(|id| !remove_atoms.contains(id)));

        if let Some(att) = g.atoms.iter_mut().find(|a| a.id == att_id) {
            att.element = "*".to_owned();
            att.formal_charge = 0;
            att.radical_electrons = 0;
            att.explicit_h = 0;
            att.label_override = None;
            att.isotope = None;
        }
        let sid = next_superatom_id(g);
        g.superatoms.push(SuperatomGroup {
            id: sid,
            attachment_atom: att_id,
            display_formula: display.to_owned(),
            collapsed: true,
            auto_rtl: true,
            internal_subgraph: subgraph,
        });
        collapsed_labels.push(display.to_owned());
    }

    if !collapsed_labels.is_empty() {
        recompute_implicit_h(g);
    }
    Ok((collapsed_labels.len(), collapsed_labels))
}

#[allow(clippy::too_many_arguments)]
fn match_pattern_dfs(
    p_idx: usize,
    pat_atoms: &[(String, i8)],
    pat_adj: &[Vec<(usize, BondOrder)>],
    atom_map: &BTreeMap<AtomId, &SceneAtom>,
    scene_adj: &BTreeMap<AtomId, Vec<(AtomId, BondOrder)>>,
    existing_sup_atoms: &BTreeSet<AtomId>,
    mapping: &mut [Option<AtomId>],
    used: &mut BTreeSet<AtomId>,
) -> bool {
    if p_idx == pat_atoms.len() {
        return true;
    }
    // Find an already-mapped neighbor of p_idx in the pattern to constrain candidates.
    let anchor = pat_adj[p_idx]
        .iter()
        .copied()
        .find(|&(nb, _)| nb < p_idx && mapping[nb].is_some());
    let Some((anchor_pat, req_order)) = anchor else {
        return false;
    };
    let anchor_scene = mapping[anchor_pat].unwrap();
    let Some(neighbors) = scene_adj.get(&anchor_scene) else {
        return false;
    };

    let (ref req_el, req_charge) = pat_atoms[p_idx];
    let req_deg = pat_adj[p_idx].len();

    for &(cand_id, cand_ord) in neighbors {
        if cand_ord != req_order || used.contains(&cand_id) || existing_sup_atoms.contains(&cand_id)
        {
            continue;
        }
        let Some(cand_atom) = atom_map.get(&cand_id) else {
            continue;
        };
        if cand_atom.element != *req_el || cand_atom.formal_charge != req_charge {
            continue;
        }
        // Non-attachment atoms in a terminal substituent must have exact degree match.
        if scene_adj.get(&cand_id).map_or(0, Vec::len) != req_deg {
            continue;
        }
        // Check all bonds back to already-mapped pattern vertices (ring closures).
        let mut closures_ok = true;
        for &(nb_pat, nb_ord) in &pat_adj[p_idx] {
            if nb_pat < p_idx
                && let Some(nb_scene) = mapping[nb_pat]
            {
                let has_edge = scene_adj
                    .get(&cand_id)
                    .is_some_and(|list| list.iter().any(|&(id, o)| id == nb_scene && o == nb_ord));
                if !has_edge {
                    closures_ok = false;
                    break;
                }
            }
        }
        if !closures_ok {
            continue;
        }

        mapping[p_idx] = Some(cand_id);
        used.insert(cand_id);
        if match_pattern_dfs(
            p_idx + 1,
            pat_atoms,
            pat_adj,
            atom_map,
            scene_adj,
            existing_sup_atoms,
            mapping,
            used,
        ) {
            return true;
        }
        used.remove(&cand_id);
        mapping[p_idx] = None;
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn abbreviations_has_300_plus_unique_valid_2d_entries() {
        assert!(
            ABBREVIATIONS.len() >= 300,
            "expected >= 300 superatoms, found {}",
            ABBREVIATIONS.len()
        );
        let mut seen_aliases: BTreeSet<&str> = BTreeSet::new();
        for &(disp, aliases, smiles) in ABBREVIATIONS {
            assert!(!disp.is_empty());
            assert!(!aliases.is_empty(), "empty aliases for {disp}");
            for &alias in aliases {
                assert!(
                    seen_aliases.insert(alias),
                    "duplicate alias `{alias}` (on {disp})"
                );
            }
            let sub = build_superatom_subgraph(smiles, 14.4)
                .unwrap_or_else(|e| panic!("superatom `{disp}` ({smiles}) failed to build: {e}"));
            assert!(!sub.atoms.is_empty(), "empty subgraph for {disp}");
            for a in &sub.atoms {
                assert!(
                    a.position.x.is_finite() && a.position.y.is_finite(),
                    "non-finite coords in {disp}"
                );
            }
            // Any nonlinear group with >= 3 atoms (excluding pure triple/cumulene linear groups
            // like N3) must have non-zero 2D Y spread (never flat y = 0).
            let is_linear_3 = smiles == "N=[N+]=[N-]" || smiles == "N=C=O" || smiles == "N=C=S";
            if sub.atoms.len() >= 3 && !is_linear_3 {
                let (min_y, max_y) = sub
                    .atoms
                    .iter()
                    .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), a| {
                        (lo.min(a.position.y), hi.max(a.position.y))
                    });
                assert!(
                    (max_y - min_y).abs() > 1.0,
                    "superatom `{disp}` ({smiles}) laid out flat on y=0: min_y={min_y}, max_y={max_y}"
                );
            }
        }
    }
}
