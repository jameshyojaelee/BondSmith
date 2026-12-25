# BOATS-100: BondSmith Open Analytical Torture Suite

A deterministic, zero-faking, 100-case pure-Rust analytical verification benchmark spanning 10 core organic chemistry, NMR spectroscopy, LC-MS/chiral chromatography, CAD layout, vector capture, polycyclic IUPAC naming, and publication-workflow domains.

## Executive Scorecard

| Field | Measured Value |
| :--- | :--- |
| **Suite Version** | `BOATS-100 v1.2.0` |
| **Build Profile** | `release` |
| **Pass Rate** | **100/100 PASS (100.0%)** |
| **Total Suite Runtime** | `1076.59 ms` |
| **Machine-Readable Scorecard** | [`docs/benchmarks/BOATS-100.json`](./BOATS-100.json) |
| **Benchmark Harness** | [`crates/bondsmith-cli/tests/boats_100_benchmark.rs`](../../crates/bondsmith-cli/tests/boats_100_benchmark.rs) |

## Reproducibility

Every case runs locally with fixed deterministic seeds, zero network calls, and zero proprietary runtime dependencies. To reproduce this exact scorecard from source:

```bash
cargo test --manifest-path crates/bondsmith-cli/Cargo.toml --release --test boats_100_benchmark -- --nocapture
```

## Per-Category Summary

| # | Category | Crates | Pass | Worst Latency (ms) | Total (ms) |
| ---: | :--- | :--- | :---: | ---: | ---: |
| 1 | Cat 1: NUS 2D IST-S & IN0 F1 Phase | `nmr-dsp`, `spectra-io` | 10/10 | 22.028 | 92.652 |
| 2 | Cat 2: Messy-Solvent O1P/FQ1LIST & Heteronuclei | `nmr-dsp`, `spectra-io` | 10/10 | 22.455 | 66.314 |
| 3 | Cat 3: Quantum Spin Hamiltonians & Multiplet Physics | `nmr-dsp` | 10/10 | 23.360 | 34.772 |
| 4 | Cat 4: Bench Dynamics & Selective 1D | `nmr-dsp` | 10/10 | 1.720 | 5.368 |
| 5 | Cat 5: Reviewer #2 Anti-PubPeer Audit & qNMR | `chem-render`, `nmr-dsp` | 10/10 | 3.546 | 4.931 |
| 6 | Cat 6: LC-MS, MS-Numpress & Chiral HPLC/SFC %ee | `spectra-io` | 10/10 | 13.016 | 15.495 |
| 7 | Cat 7: Lossless .cdx/.sdf & Stereo Integrity | `chem-model`, `chem-layout` | 10/10 | 3.315 | 5.266 |
| 8 | Cat 8: Pure-Rust <50 ms PDF/SVG Vector Capture | `chem-render`, `chem-layout` | 10/10 | 45.312 | 51.888 |
| 9 | Cat 9: Smart Schemes & >60-Atom Polycyclic Naming | `chem-layout`, `chem-model` | 10/10 | 371.151 | 625.627 |
| 10 | Cat 10: Metadata-Only PhD Vault, OOXML & Macro Parity | `bondsmith-cli`, `chem-model`, `chem-render` | 10/10 | 27.364 | 77.673 |

## Complete 100-Case Analytical Verification Ledger

### Cat 1: NUS 2D IST-S & IN0 F1 Phase (10/10)

| ID | Case | Measured Metric | Threshold | Latency (ms) | Status |
| :--- | :--- | :--- | :--- | ---: | :---: |
| `B001` | 25% NUS Edited-HSQC (States-TPPI, 256x128) | `r=0.99171, polarity=10/10` | Pearson r >= 0.98, 10/10 polarities preserved | 22.028 | **PASS** |
| `B002` | 35% NUS Edited-HSQC (Echo-Antiecho, 256x128) | `r=0.99696` | Pearson r >= 0.98 | 16.391 | **PASS** |
| `B003` | 50% NUS HSQC (States, 256x128) | `r=0.99273, max_f1_drift=0.600 ppm` | Pearson r >= 0.99, <=1 bin drift | 18.838 | **PASS** |
| `B004` | 30% NUS HMBC (MagnitudeQF, 256x128) | `r=0.98494` | Pearson r >= 0.98 | 17.753 | **PASS** |
| `B005` | 40% NUS Homonuclear COSY (MagnitudeQF, 128x128) | `r=0.99043` | Pearson r >= 0.98 | 7.511 | **PASS** |
| `B006` | FnTYPE=2 Missing nuslist Uniform-FFT Block | `blocked=2/2, cached=0` | 0 uniform-FFT aliasings, 2/2 rejected | 0.355 | **PASS** |
| `B007` | Corrupt NUS Schedule Rejection Matrix | `rejected=8/8` | 8/8 malformed schedules rejected | 0.006 | **PASS** |
| `B008` | IN0 Half-Dwell F1 Phase Derivation | `exact=9/9` | 9/9 exact phase pairs (-90,+180) vs (0,0) | 0.000 | **PASS** |
| `B009` | End-to-End IN0 Half-Dwell F1 Auto-Phasing | `r_unphased=0.2724 -> r_auto=0.99394` | r_auto > 0.99 (from r_unphased < 0.35) | 5.650 | **PASS** |
| `B010` | F1-Edge 3% Folding & Narrow-SW Opposite-Phase Guard | `edge_hi=true, edge_lo=true, narrow_opp=true, edited_false=0` | 2 edge + 1 narrow-SW warnings, 0 false edited warnings | 4.120 | **PASS** |

### Cat 2: Messy-Solvent O1P/FQ1LIST & Heteronuclei (10/10)

| ID | Case | Measured Metric | Threshold | Latency (ms) | Status |
| :--- | :--- | :--- | :--- | ---: | :---: |
| `B011` | Wet DMSO-d6 (O1P=3.33 ppm) zgpr Presat Auto-Phase | `\|dPH0\|=0.137 deg, vinyl_ratio=0.822, mask_ok=true` | \|dPH0\| <= 3.0 deg, vinylic 4.80 ppm unmasked | 14.201 | **PASS** |
| `B012` | Wet CD3CN (O1P=2.13 ppm) zgpr Presat Auto-Phase | `\|dPH0\|=0.048 deg, vinyl_ratio=0.850, mask_ok=true` | \|dPH0\| <= 3.0 deg, vinylic 4.80 ppm unmasked | 14.687 | **PASS** |
| `B013` | D2O HOD Fallback Mask & DMSO-d6 Non-Fallback Guard | `dmso_masks=0, d2o_masks=1, HOD(298K)=4.768, HOD(310K)=4.639` | D2O=1 mask, DMSO=0 masks, HOD(310K) < HOD(298K) | 0.002 | **PASS** |
| `B014` | Multi-Frequency FQ1LIST Dual-WET Masking & Auto-Phase | `bands=2, mid_unmasked=true, \|dPH0\|=0.031 deg` | 2 disjoint WET bands, \|dPH0\| <= 3.0 deg, 3.40 ppm unmasked | 11.683 | **PASS** |
| `B015` | Time-Domain Solvent Notch (Gaussian & MovingAverage) | `min_cut=99.74%, max_analyte_err=0.192%` | >98% dual-WET cut, <1% analyte drift vs ground truth | 22.455 | **PASS** |
| `B016` | 11B LPbr Borosilicate Background Stripping | `hump_cut=96.25%, non_quant=false, replaced_pts=22` | >92% glass hump cut at -10 ppm, quantitative=true | 0.472 | **PASS** |
| `B017` | 11B LPbr FWHM > 300 Hz Non-Quantitative Guard (ADV-4) | `in_band_fwhm=479.6 Hz (flagged=true), far_flagged=false` | in-band 480 Hz flagged, out-of-band +82 ppm clean | 0.563 | **PASS** |
| `B018` | Sibling-expno IUPAC Xi Lock (19F/31P/11B/15N/13C/29Si) | `locked=6/6, max_err=2.24e-11 ppm` | max \|ppm_err\| < 1e-9 ppm across all 6 heteronuclei | 1.015 | **PASS** |
| `B019` | Wide-Sweep -64..+165 ppm Hydrides & Paramagnetic FID | `matched=5/5 (hydrides=2, para=2), max_err=0.0017 ppm` | 5/5 unclipped peaks (2 hydrides + 2 paramagnetic), err < 0.25 ppm | 1.228 | **PASS** |
| `B020` | Heteronuclear Spec Catalog & Nucleus Normalization | `catalog=7, aliases=7/7` | 7/7 supported nuclei, 7/7 alias normalizations | 0.008 | **PASS** |

### Cat 3: Quantum Spin Hamiltonians & Multiplet Physics (10/10)

| ID | Case | Measured Metric | Threshold | Latency (ms) | Status |
| :--- | :--- | :--- | :--- | ---: | :---: |
| `B021` | Strongly Coupled AB Quartet Analytical & Iterative Fit | `\|dnu\|=0.00000 Hz, \|dJ\|=0.00000 Hz, fit=0.34 ms` | \|dJ\| <= 0.05 Hz, \|dnu\| <= 0.03 Hz, <16 ms release | 0.354 | **PASS** |
| `B022` | 3-Spin ABX Second-Order Simulation & Fit | `\|dnu\|=0.00000 Hz, \|dJ\|=0.00000 Hz, fit=1.51 ms` | \|dJ\| <= 0.05 Hz, \|dnu\| <= 0.03 Hz, <16 ms release | 1.534 | **PASS** |
| `B023` | 4-Spin AA'BB' Aromatic Symmetry-Tied Fit | `lines=28, \|dnu\|=0.00000 Hz, \|dJ/K\|=0.00000 Hz, fit=2.32 ms` | \|dJ\| <= 0.05 Hz, \|dnu\| <= 0.03 Hz, <16 ms release | 2.367 | **PASS** |
| `B024` | 8-Line ddd Multiplet J-Tree & Iterative Fit | `leaves=8, \|dnu\|=0.00000 Hz, \|dJ\|=0.00000 Hz, fit=1.14 ms` | 8 J-tree leaves, \|dJ\| <= 0.05 Hz, \|dnu\| <= 0.03 Hz, <16 ms release | 1.171 | **PASS** |
| `B025` | Heteronuclear 1H-19F CF3 Composite Symmetry & Fit | `\|dnu\|=0.00000 Hz, \|dJ\|=0.00000 Hz, fit=0.31 ms` | 1:3:3:1 quartet, \|dJ\| <= 0.05 Hz, \|dnu\| <= 0.03 Hz, <16 ms release | 0.322 | **PASS** |
| `B026` | >6-Block Interactive Fit Guard & 8-Spin Forward Sim | `7blk_rejected=true, 8spin_area=8.00000` | 7-block fit rejected (cap=6), 8-spin forward area=8.0 | 3.212 | **PASS** |
| `B027` | 13C{1H} -CF3 Quartet Clustering (No 4-Singlet Shatter) | `groups=6, max_\|dJ\|=0.0457 Hz` | 6 grouped multiplets, \|dJ_CF/CP\| <= 0.05 Hz, ACS q string | 1.993 | **PASS** |
| `B028` | Recursive 2^k Multiplet Peeling & Line-Shape Deconv CHCl3 Rescue | `trees=7/7, gsd_ddd_rescued=true` | 7/7 trees exact + GLD rescues 8-line ddd (\|dJ\| <= 0.05 Hz) | 23.360 | **PASS** |
| `B029` | Stereo-Exact (E)/(Z) Alkene Shift Separation | `cinn_beta=0.520, cinn_alpha=0.430, crot_beta=0.520 ppm` | cinnamate & crotonate \|d_E - d_Z\| >= 0.35 ppm | 0.106 | **PASS** |
| `B030` | 4-Ring Strain Shifts & Prochiral NOE / Karplus 90 deg Gate | `ox_delta=+1.13 ppm, syn_margin=22.18, karplus90_contradictions=0` | oxetane +0.90 ppm vs Et2O, syn NOE #1 margin >8, Karplus 90 deg 0 contradictions | 0.353 | **PASS** |

### Cat 4: Bench Dynamics & Selective 1D (10/10)

| ID | Case | Measured Metric | Threshold | Latency (ms) | Status |
| :--- | :--- | :--- | :--- | ---: | :---: |
| `B031` | Selective 1D NOESY % NOE & Distance Calibration | `max_\|dNOE\|=0.009%, \|dr\|=0.0012 A` | 3 tiers (Strong/Med/Weak) within +/-0.25%, r^-6 <0.08 A | 0.090 | **PASS** |
| `B032` | Selective 1D TOCSY Spin-System Isolation | `partners=2, irr_err=0.0000 ppm` | 2 coupled partners isolated, irradiation drift <0.005 ppm | 0.069 | **PASS** |
| `B033` | D2O-Shake Exchangeable OH/NH Identification | `exch=2, OH=91.6%, NH=83.7%, HOD_grow=4.07` | 2/2 OH/NH flagged (>80% drop), aromatic <5%, HOD grows >3.0 | 0.490 | **PASS** |
| `B034` | 75:25 Unequal-Population VT Bloch-McConnell Eyring Fit | `\|ddG‡\|=0.0000, \|ddH‡\|=0.0000 kcal/mol, R^2=1.000000` | \|ddG‡\| <= 0.15 & \|ddH‡\| <= 0.15 kcal/mol, R^2 > 0.999 | 0.861 | **PASS** |
| `B035` | VT +/-1.0 K Probe Temperature Uncertainty Propagation | `sigma_dG(1K)=0.0578, sigma_dG(2K)=0.1156 kcal/mol, sigma_dS=1.18 eu` | sigma_T=1.0 K propagated to dS‡ (>0.5) & dG‡ (>0.01), monotonic at 2.0 K | 1.720 | **PASS** |
| `B036` | VT Single-Point Coalescence Refusal on 75:25 Populations | `direct_refused=true, fit_refused=true, 50_50_ok=true` | 75:25 refused (both direct & Eyring), 50:50 accepted | 0.006 | **PASS** |
| `B037` | VT Probe Thermometer Warning & Calibration Clearance | `uncal_warn=true, cal_cleared=true` | uncalibrated cites methanol+ethylene glycol, calibrated=None | 1.707 | **PASS** |
| `B038` | PSYCHE Pure-Shift Stitching Collapses 4-Line dd -> 1 Singlet | `conv=4->ps=1, bin_err=0.48, jump_cut=90.0%` | 4 lines -> 1 singlet within <=1.5 bins, jump cut >75% | 0.255 | **PASS** |
| `B039` | PSYCHE Pure-Shift Two-Multiplet Resolution (dd + t -> 2 Singlets) | `resolved_singlets=2` | exactly 2 singlets at true offsets (<=1.5 bin error) | 0.156 | **PASS** |
| `B040` | Bloch-McConnell Slow/Coalesced/Fast Exchange Regimes | `slow=2pks, fast=1pk@1518.75 Hz (err=0.00), area_rel=0.30%` | slow=2 peaks, fast=1 peak at 1518.75 Hz, area rel_diff < 1% | 0.014 | **PASS** |

### Cat 5: Reviewer #2 Anti-PubPeer Audit & qNMR (10/10)

| ID | Case | Measured Metric | Threshold | Latency (ms) | Status |
| :--- | :--- | :--- | :--- | ---: | :---: |
| `B041` | Duplicate FID SHA-256 Hard Blocker | `submittable=false, blockers=1, dup_sha256=true` | DuplicateFid blocker emitted, is_submittable=false | 0.097 | **PASS** |
| `B042` | Repackaged Duplicate FID Solvent-Masked Cosine > 0.995 | `masked_cos=1.000000, dup_blocked=true` | DuplicateFid fired despite distinct SHA-256 (cos > 0.995) | 0.570 | **PASS** |
| `B043` | Dilute CDCl3 Negative Control (0% False Duplicate) | `masked_cos=0.0956, blockers=0` | masked_cos < 0.25, 0 hard blockers | 0.569 | **PASS** |
| `B044` | Missing & Out-of-Spec HRMS (\|dppm\| > 5) Hard Blockers | `missing_blocked=true, 7.5ppm_blocked=true, 1.1ppm_ok=true` | missing & 7.5 ppm blocked, 1.1 ppm passes | 0.005 | **PASS** |
| `B045` | Missing Mandatory 19F & 31P Heteronucleus Blockers | `missing_blockers=2/2, present_submittable=true` | missing 19F & 31P blocked, present 19F/31P passes | 0.027 | **PASS** |
| `B046` | Stale/Broken AssignmentLink Hard Blocker | `stale_link_blocked=true, submittable=false` | deleted AtomId(999) + ghost multiplet triggers blocker | 0.051 | **PASS** |
| `B047` | D1 + AQ < 5*T1 qNMR Saturation Audit & Ernst Equation | `audit_blocked=true, ernst_err=1.11e-16, D1_28s_clean=true` | audit blocks 2.5s < 15s, Ernst 90/30 deg exact <1e-12, D1=28s clean | 0.014 | **PASS** |
| `B048` | Fulmer (2010) 22-Impurity x 10-Solvent Confirmation | `solv=10, cmpds=22, EtOAc_conf=0.960, DMF_1of3_conf=0.150` | 10 solvents, 22 compounds, EtOAc 3/3 conf >0.90, 1/3 coincidence <0.45 | 0.028 | **PASS** |
| `B049` | Boc Rotamer Physics Advisories & Override Control | `blockers=0, advisories=6/6, override=true` | 0 hard blockers, 6 advisories emitted, override honored, 0 pharma jargon | 0.024 | **PASS** |
| `B050` | DOI-Only SI Link Enforcement (ADV-2/ADV-3 Guard) | `valid=6/6, rejected=12/12` | 6/6 valid DOIs accepted, 12/12 hostile/ephemeral URLs rejected | 3.546 | **PASS** |

### Cat 6: LC-MS, MS-Numpress & Chiral HPLC/SFC %ee (10/10)

| ID | Case | Measured Metric | Threshold | Latency (ms) | Status |
| :--- | :--- | :--- | :--- | ---: | :---: |
| `B051` | Pure-Rust MS-Numpress Linear Wire Vector & Round-Trip | `wire_exact=true, max_err=0.0002 ppm` | bit-exact wire vector, 128-pt max err < 0.5 ppm | 0.008 | **PASS** |
| `B052` | Pure-Rust MS-Numpress Pic & Slof Codecs | `pic_exact=true, slof_max_rel=1.07e-4` | Pic bit-exact, Slof rel err < 5e-4 | 0.005 | **PASS** |
| `B053` | End-to-End .mzML 6 MS-Numpress CV Accessions + Zlib | `max_ppm=0.0002, min_cos=1.000000` | 3/3 scans HRMS <1.0 ppm, cosine >0.9999, TIC decoded | 0.118 | **PASS** |
| `B054` | MS-Numpress Hostile Inputs & Amplification Bomb Rejection | `trunc_ok=true, nan_ok=true, bomb_rejected=true, fuzz_ok=true` | truncation/overflow/bomb rejected, 200 fuzz inputs 0 panics | 13.016 | **PASS** |
| `B055` | LC-HRMS Brominated Isotope Envelope & EIC Matching | `mono_err=0.600 ppm, cos=1.00000, eic_area_err=0.01%` | 4/4 peaks matched, \|dppm\| <= 2.0, cosine >0.999, EIC area <1% err | 0.198 | **PASS** |
| `B056` | Window-Averaged MS1 HRMS & Adductome Isotope Simulation | `avg_err=0.588 ppm, sim_err=0.2731 ppm` | avg HRMS <2.0 ppm, simulated C8H8BrO+ <0.5 ppm vs theory | 0.179 | **PASS** |
| `B057` | UV-DAD (214/254 nm) Drifting-Baseline Area-% Integration | `peaks=3, 214nm=true, max_\|d%_area\|=0.003%` | 214/254 nm resolved, 3 peaks [7.5, 88.5, 4.0%] within +/-0.25% | 0.307 | **PASS** |
| `B058` | ELSD Area-% Integration & Solvent-Front Windowing | `elsd_peaks=2, max_\|d%_area\|=0.000%` | 75%/25% ELSD within +/-0.20%, rt_window isolates 2/2 peaks | 0.259 | **PASS** |
| `B059` | 2-Trace Racemate vs Enantiomer Chiral %ee/er (CSV/TSV & mzML) | `csv=92.00%ee (96.0 : 4.0), mzml=92.40%ee (96.2 : 3.8), Rs=2.51` | 92.0% ee (96:4 er) & 92.4% ee (96.2:3.8 er) within +/-0.25% | 1.214 | **PASS** |
| `B060` | Chiral Edge Cases (100% ee, Valley-Split, Skewed, Unmatched) | `pure=100.0%ee, valley=60.4%ee (Rs_warn=true), unmatched_err=true` | 100% ee exact, valley-split 60%+/-2% + Rs warn, unmatched Err | 0.191 | **PASS** |

### Cat 7: Lossless .cdx/.sdf & Stereo Integrity (10/10)

| ID | Case | Measured Metric | Threshold | Latency (ms) | Status |
| :--- | :--- | :--- | :--- | ---: | :---: |
| `B061` | ABS/OR1/AND1 Enhanced Stereo .cdx & .cdxml Round-Trip | `stereo_atoms=4, cdx_exact=true, cdxml_exact=true` | 0x0435/0x0436 tags present, lossless ABS/OR1/AND1 parity | 0.260 | **PASS** |
| `B062` | Markush & eta5-CpFe Ring-Crossing .cdx Interchange | `markush_atoms=7, haptic_atoms=6, dative_0x1000=true` | dative 0x1000 + compat warnings, 0 leaked synthetic nodes | 0.036 | **PASS** |
| `B063` | OBJ_REACTION_STEP & Extended Arrows/Brackets .cdx Round-Trip | `steps=1, links_ok=true, ext_arrows=true, brackets=2` | 0x800E tag + reactant/product/agent links + 4 arrow kinds preserved | 0.075 | **PASS** |
| `B064` | Tag-Preserving SAR .sdf Import & Study Export | `records=2, total_tags_exact=9/9` | 100% retention of IC50, Batch_ID, ELN_ID, Purity, multiline notes | 0.076 | **PASS** |
| `B065` | Multi-Compound NMReData .sdf Export & Tamper Detection | `records=3/3, prov_valid=true, tamper_caught=true` | 3/3 compounds exported, provenance valid, tamper detected | 0.148 | **PASS** |
| `B066` | Zero-Drop emit_solid_wedge Under Crowded Bulky Labels | `emitted=4/4, min_area=2.28 pt^2` | 4/4 solid wedges emitted (0 dropped), tapered area > 0.5 pt^2 | 3.315 | **PASS** |
| `B067` | 7 Conformational & Bridged Templates (ACS 14.4 pt) | `templates_passed=7/7` | 7/7 exact formula, 14.4+/-0.01 pt, 0 dropped wedges, 0 overlaps | 1.248 | **PASS** |
| `B068` | Aromatic Auto-Kekulization (SEAr/SNAr) & sp2 Wedge Clearing | `sear_kekulized=true, sp2_cleared_sp3_kept=true` | 0 Aromatic bonds left, charge conserved, sp2 wedges cleared, sp3 kept | 0.041 | **PASS** |
| `B069` | StudyDAG @ref Renumbering, HRMS Guard & Provenance Chain | `hrms_guard=true, atomic_swap=true, coll_rejected=true, chain_tamper=true` | forged HRMS blocked, atomic swap 4a<->4b exact, tamper caught | 0.034 | **PASS** |
| `B070` | Parent+Salt 1.4 equiv TFA Stoichiometry Separation | `free_MH+=102.1277, salt_MW=260.82, yield=90.00%` | free-base HRMS 102.1277 Da, salt MW 260.83 g/mol -> 90.0% yield | 0.033 | **PASS** |

### Cat 8: Pure-Rust <50 ms PDF/SVG Vector Capture (10/10)

| ID | Case | Measured Metric | Threshold | Latency (ms) | Status |
| :--- | :--- | :--- | :--- | ---: | :---: |
| `B071` | Metadata-Stripped SVG Heterocycle + Nitrile Capture | `atoms=9, bonds=9 (dbl=3, trp=1), L=14.40 pt, 0.05 ms` | 9 atoms, 9 bonds (3 dbl, 1 trp, 2 N, 1 O), <50 ms release | 1.115 | **PASS** |
| `B072` | Metadata-Stripped PDF 1.4 Heterocycle & Outlined-Glyph Flag | `atoms=9, bonds=9, glyph_flag=true, 0.11 ms` | 9 atoms, 9 bonds, OutlinedGlyphUnresolved flag, <50 ms release | 1.423 | **PASS** |
| `B073` | Born-Digital /FlateDecode PDF Superatom Text Extraction | `superatoms=3/3, 0.02 ms` | Boc, CO2Me, OTBS recovered from FlateDecode stream, <50 ms | 0.039 | **PASS** |
| `B074` | SVG & PDF Solid/Hashed Wedge Stereo Capture | `modalities_ok=2/2, min_certainty=0.974` | 1 solid + 1 hashed wedge, certainty >=0.90, apex at deg-3 center | 1.041 | **PASS** |
| `B075` | SVG & PDF Reaction Arrow & Curved Mechanism Capture | `svg_straight=true, pdf_straight=true, curved_mech=true` | straight arrow+conditions (SVG/PDF) + cubic curved arrow recovered | 1.120 | **PASS** |
| `B076` | Degraded Wedge AmberVerifyStereo Safety Guard | `solid_safe=true (cert=0.50), hash_safe=true` | 0 invented stereocenters, AmberVerifyStereo emitted on solid & hash | 0.019 | **PASS** |
| `B077` | Dense Bond Crossing & Canvas-Clipped Label Safety Flags | `DenseCrossing=true, ClippedLabel=true` | DenseCrossing + ClippedLabel amber flags emitted | 0.006 | **PASS** |
| `B078` | 1D NMR Spectrum Digitization from SVG | `rms=0.00000 ppm, max_pk_err=0.00215 ppm, allow_quant=false, 0.21 ms` | RMS <=0.01 ppm, 5/5 peaks <=0.01 ppm, allow_quant=false, <50 ms | 0.585 | **PASS** |
| `B079` | 1D NMR Spectrum Digitization from /FlateDecode PDF | `rms=0.00000 ppm, max_pk_err=0.00208 ppm, allow_quant=false, 0.39 ms` | RMS <=0.01 ppm, 5/5 peaks <=0.01 ppm, allow_quant=false, <50 ms | 1.228 | **PASS** |
| `B080` | PDF Zlib Decompression-Bomb Rejection | `compressed=334390 B -> 33 MiB rejected=true` | 33 MiB bomb rejected as CaptureError::DecompressionBomb | 45.312 | **PASS** |

### Cat 9: Smart Schemes & >60-Atom Polycyclic Naming (10/10)

| ID | Case | Measured Metric | Threshold | Latency (ms) | Status |
| :--- | :--- | :--- | :--- | ---: | :---: |
| `B081` | ReactionRow Auto-Stretch, Hanging-Indent & Pin Preservation | `arrow1=140.8 pt, clearance=58.90 pt, overlaps=0, pin=true` | arrow >80 pt, 14.4 pt invariant, 0 overlaps, pin exact | 1.977 | **PASS** |
| `B082` | CatalyticCycle 5->6->4 Instant Reflow & Pin Preservation | `5->6->4 pins_ok=true, overlaps=0, arrows5=9` | 0 overlaps, 14.4 pt invariant, clearance >=1.5 pt, 100% pin kept | 2.124 | **PASS** |
| `B083` | 12-Substrate ScopeGrid 2-col -> 1-col -> TOC Reflow | `cols=(4,2,2), overlaps=0, min_clear=3.50 pt` | 0 overlaps, 14.4 pt invariant, fits width, 100% pin preserved | 7.019 | **PASS** |
| `B084` | Retrosynthetic Disconnection Slash & Wavy-Cut Bond | `slash_segs=24, wavy_segs=21` | exact midpoint/normal, 24+21 segments & vector paths | 0.006 | **PASS** |
| `B085` | Newman, Haworth Pyranose & Fischer Projection Builders | `projections_overlap_free=4/4` | 4/4 projections valid & 0 ink overlaps in compile_scene | 2.103 | **PASS** |
| `B086` | 66-Atom Poly-Silyl Ester (TBDPS/TBS/TIPS/Bn/PMB) Naming | `atoms=67, roundtrip=true, motifs=true` | >60 heavy atoms, deterministic round-trip with all PG prefixes | 111.366 | **PASS** |
| `B087` | 73-Atom Orthogonal Fmoc/Boc/TBDPS Intermediate Naming | `atoms=74, roundtrip=true, motifs=true` | >70 heavy atoms, deterministic round-trip with Fmoc/Boc/TBDPS | 47.517 | **PASS** |
| `B088` | 83-Atom & 95+-Atom Giant Protected Synthesis Intermediates | `atoms=(83, 107), roundtrip=(true, true)` | both >80 and >=95 heavy atoms round-trip deterministically | 371.151 | **PASS** |
| `B089` | 12 Bridged, Tricyclic, Fused & Spiro Polycycles Naming | `polycycles_roundtripped=12/12` | 12/12 polycyclic scaffolds round-trip deterministically | 12.453 | **PASS** |
| `B090` | 66-Atom Polycyclic Protected Carbazole + Von Baeyer Equivalence | `poly_atoms=67 (ok=true), von_baeyer_eq=6/6` | >60-atom polycycle round-trip + 6/6 von Baeyer equivalences | 69.911 | **PASS** |

### Cat 10: Metadata-Only PhD Vault, OOXML & Macro Parity (10/10)

| ID | Case | Measured Metric | Threshold | Latency (ms) | Status |
| :--- | :--- | :--- | :--- | ---: | :---: |
| `B091` | 500-Folder PhD Vault Build (0 Binary fid/ser Reads) | `entries=500, binary_opened=0, skipped=0` | 500 entries, 0 binary opens, 0 skipped, gzip reload exact | 27.364 | **PASS** |
| `B092` | 500-Folder Vault Text, Nucleus+Solvent & 2D Queries | `max_query=0.030 ms (nb=3, 31P=50, HSQC=50, HMBC=50)` | 5/5 queries exact hits & <15 ms each | 0.127 | **PASS** |
| `B093` | 500-Folder Vault Formula & 128-Bit SMILES Substructure Search | `formula_hits=41, sub_hits=41, max_query=0.037 ms` | 41/41 C6H5F & c1ccccc1F hits, <15 ms each | 0.087 | **PASS** |
| `B094` | Multi-Format Vault Indexing (.mol/.sdf/.cdxml/.chemz/.chem) | `indexed=5/5, cf_matches=3/3` | 5/5 formats indexed (0 skipped), 3/3 CF substructure matches | 5.487 | **PASS** |
| `B095` | Macro Recorder L2 <= 1e-12 Replay Parity & Script Emission | `L2=0.00e0, blake3_match=true` | L2 <= 1e-12 vs Pipeline1D, BLAKE3 exact, bash & py3 emitted | 13.155 | **PASS** |
| `B096` | Headless Deterministic Batch 1D + 2D NMR Processing | `1D=1, 2D=1, failed=0` | 1D=1, 2D=1, failed=0, canonical JSON summary emitted | 6.266 | **PASS** |
| `B097` | Semantic Study & Snapshot Diff (Flipped Wedge + dph0=+12.5 deg) | `flipped_wedge=true, dph0=+12.5 deg, dLB=+0.7 Hz` | flipped wedge b_3, dph0=+12.5 deg, dLB=+0.7 Hz, 4a->5a caught | 0.035 | **PASS** |
| `B098` | Track-Changes-Safe In-Place OOXML .docx Patching | `revisions_kept=3, outcomes=4/4, xml_valid=true` | comments + 3 <w:del>/<w:ins> preserved, PI diff emitted, all XML valid | 1.627 | **PASS** |
| `B099` | Overleaf compounds.sty Deterministic Minimal Renumbering Diff | `changed_lines=3/3, macros_ok=true` | only 3 cmpd_001 lines change on 4a->4b, 0 diff on cmpd_002 | 0.054 | **PASS** |
| `B100` | Headless bondsmith CLI End-to-End (audit 0/2, diff, compile-si) | `audit=(Some(0),Some(2)), diff_flip=true, si=(pdf:true,docx:true,sty:true)` | audit exits 0/2, diff JSON catches flip, compile-si emits PDF/DOCX/STY | 23.471 | **PASS** |

