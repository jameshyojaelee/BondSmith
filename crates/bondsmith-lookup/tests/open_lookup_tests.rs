use std::collections::BTreeMap;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Duration;

use bondsmith_lookup::{
    ByocCatalog, CompoundLookupQuery, DataLicense, EgressLruCache, FederatedAllowlist,
    FederatedGateway, FederatedTransport, GreenSolventRating, HostRateLimiter,
    IsolatedShardManager, LookupError, LookupPrivacyMode, NmrRefLookupQuery, NoveltyStatus,
    OrdCharacterizationInput, OrdComponentInput, OrdComponentRole, OrdConditionInput,
    OrdDepositLicense, OrdDepositRequest, ProvenanceRecord, ReactionLookupQuery, ScaleClass,
    ShardIsolationTier, blur_reaction_center, classify_green_solvent,
    enforce_ingestion_policy, export_verified_ord_deposit, k_anonymity_inchikey_prefix,
    lookup_compound_novelty, lookup_reference_nmr, lookup_reaction_precedents,
    materialize_seed_pack, open_in_memory_seed_pack, resolve_privacy_mode_with_env,
    strip_banned_identifiers,
};

#[derive(Debug, Default)]
struct CountingMockTransport {
    calls: AtomicUsize,
}

impl FederatedTransport for CountingMockTransport {
    fn fetch_https_json(
        &self,
        url: &url::Url,
        _payload_json: Option<&str>,
    ) -> Result<String, LookupError> {
        let n = self.calls.fetch_add(1, Ordering::SeqCst) + 1;
        Ok(format!(r#"{{"ok":true,"host":"{}","call":{n}}}"#, url.host_str().unwrap_or("")))
    }
}

fn unique_temp_dir(label: &str) -> std::path::PathBuf {
    let nanos = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default()
        .as_nanos();
    let dir = std::env::temp_dir().join(format!(
        "bondsmith_lookup_{label}_{}_{nanos}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).expect("create temp dir");
    dir
}

// ============================================================================
// 1. Privacy & Zero-Egress Adversarial Tests
// ============================================================================

#[test]
fn strict_offline_blocks_all_egress_with_zero_transport_instantiated() {
    assert_eq!(
        resolve_privacy_mode_with_env(false, true, Some("1")),
        LookupPrivacyMode::StrictOffline
    );
    assert_eq!(
        resolve_privacy_mode_with_env(true, true, None),
        LookupPrivacyMode::StrictOffline
    );
    assert_eq!(
        resolve_privacy_mode_with_env(false, false, None),
        LookupPrivacyMode::StrictOffline
    );
    assert_eq!(
        resolve_privacy_mode_with_env(false, true, None),
        LookupPrivacyMode::KAnonymityAndBlurred
    );

    let tmp = unique_temp_dir("offline_audit");
    let audit_path = tmp.join("egress_audit.jsonl");
    let gw = FederatedGateway::strict_offline(Some(audit_path.clone()));
    assert_eq!(gw.mode(), LookupPrivacyMode::StrictOffline);
    assert!(!gw.has_transport_instantiated());

    let err = gw
        .execute_federated_json(
            "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchikey/BSYN/JSON",
            Some(r#"{"inchikey_prefix_4":"BSYN"}"#),
        )
        .expect_err("StrictOffline must hard-block outbound egress");
    assert!(matches!(err, LookupError::EgressBlockedOffline { .. }));

    let audit_text = std::fs::read_to_string(&audit_path).expect("read audit log");
    assert!(audit_text.contains("\"decision\":\"blocked_offline\""));
    let _ = std::fs::remove_dir_all(&tmp);
}

#[test]
fn federated_allowlist_rate_limiter_cache_and_audit_log() {
    let allowlist = FederatedAllowlist::default();
    // Approved HTTPS hosts
    for ok_url in [
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/aspirin/JSON",
        "https://www.ebi.ac.uk/chembl/api/data/molecule.json",
        "https://api.openalex.org/works/https://doi.org/10.1021/cr00039a007",
        "https://chemrxiv.org/engage/chemrxiv/public-api/v1/items",
    ] {
        assert!(allowlist.validate_url(ok_url).is_ok(), "should allow {ok_url}");
    }

    // Forbidden HTTP, IP literals, loopback, private CIDRs, unapproved domains, suffix spoofs, ports
    assert!(matches!(
        allowlist.validate_url("http://pubchem.ncbi.nlm.nih.gov/test"),
        Err(LookupError::EgressSchemeNotHttps { .. })
    ));
    for bad_ip in [
        "https://127.0.0.1/secret",
        "https://[::1]/secret",
        "https://169.254.169.254/latest/meta-data/",
        "https://10.0.0.1/internal",
        "https://localhost/api",
    ] {
        assert!(
            matches!(allowlist.validate_url(bad_ip), Err(LookupError::EgressPrivateOrIpHost { .. })),
            "expected IP/private block for {bad_ip}"
        );
    }
    for bad_host in [
        "https://evil-pubchem.ncbi.nlm.nih.gov/steal",
        "https://example.com/leak",
        "https://api.openalex.org.evil.tld/steal",
    ] {
        assert!(
            matches!(allowlist.validate_url(bad_host), Err(LookupError::EgressHostNotAllowed { .. })),
            "expected host block for {bad_host}"
        );
    }
    assert!(matches!(
        allowlist.validate_url("https://api.openalex.org:8443/works"),
        Err(LookupError::EgressUrlPolicyViolation { .. })
    ));

    // Verify LRU cache + rate limiting + append-only audit log in opt-in hybrid mode
    let tmp = unique_temp_dir("hybrid_egress");
    let cache = EgressLruCache::open_file(&tmp.join("egress_cache.sqlite"), 2, 3600).unwrap();
    let audit_path = tmp.join("egress_audit.jsonl");
    let gw = FederatedGateway::hybrid_opt_in(
        Box::new(CountingMockTransport::default()),
        cache,
        HostRateLimiter::new(2, Duration::from_secs(60)),
        Some(audit_path.clone()),
    );

    let u1 = "https://api.openalex.org/works/1";
    let u2 = "https://api.openalex.org/works/2";
    let u3 = "https://api.openalex.org/works/3";

    let r1 = gw.execute_federated_json(u1, None).unwrap();
    let r1_cached = gw.execute_federated_json(u1, None).unwrap();
    assert_eq!(r1, r1_cached, "second identical call must hit SQLite LRU cache");

    let _r2 = gw.execute_federated_json(u2, None).unwrap();
    // Third unique call within window triggers per-host rate limit
    assert!(matches!(
        gw.execute_federated_json(u3, None),
        Err(LookupError::RateLimitExceeded { .. })
    ));

    let audit_lines: Vec<String> = std::fs::read_to_string(&audit_path)
        .unwrap()
        .lines()
        .map(str::to_string)
        .collect();
    assert_eq!(audit_lines.len(), 3);
    assert!(audit_lines[0].contains("\"decision\":\"allowed\""));
    assert!(audit_lines[1].contains("\"decision\":\"cache_hit\""));
    assert!(audit_lines[2].contains("\"decision\":\"allowed\""));

    let _ = std::fs::remove_dir_all(&tmp);
}

#[test]
fn k_anonymity_inchikey_emits_only_4_char_prefix_and_verifies_locally() {
    let aspirin_ik = "BSYNRYMUTXBXSQ-UHFFFAOYSA-N";
    let bucket = k_anonymity_inchikey_prefix(aspirin_ik).unwrap();

    assert_eq!(bucket.prefix_4, "BSYN");
    assert_eq!(bucket.prefix_4.len(), 4);

    // Proof: neither the full InChIKey nor the 14-char connectivity layer ever leaks into outbound JSON or serialized struct!
    assert!(!bucket.outbound_payload_json.contains(aspirin_ik));
    assert!(!bucket.outbound_payload_json.contains("BSYNRYMUTXBXSQ"));
    assert!(bucket.outbound_payload_json.contains("\"inchikey_prefix_4\":\"BSYN\""));

    let serialized_bucket = serde_json::to_string(&bucket).unwrap();
    assert!(!serialized_bucket.contains("BSYNRYMUTXBXSQ"));
    assert!(!serialized_bucket.contains(aspirin_ik));

    // Local post-filter verifier works for exact and connectivity-layer matches
    assert!(bucket.matches_local_candidate(aspirin_ik, false));
    assert!(!bucket.matches_local_candidate("BSYNRYMUTXBXSQ-JTQLQIEISA-N", false));
    assert!(bucket.matches_local_candidate("BSYNRYMUTXBXSQ-JTQLQIEISA-N", true));
    assert!(!bucket.matches_local_candidate("BSYNAAAAAAAAAA-UHFFFAOYSA-N", true));

    // Malformed InChIKeys rejected
    assert!(matches!(
        k_anonymity_inchikey_prefix("BSYN-SHORT"),
        Err(LookupError::InvalidInchiKey { .. })
    ));
}

#[test]
fn blur_reaction_center_strips_proprietary_scaffold_into_dummy_points() {
    // Proprietary distal scaffold (Boc-piperidine-substituted fluorophenyl bromide + boronic acid -> biaryl product)
    let reactants = "CC(C)(C)OC(=O)N1CCC(c2cc(F)c(Br)cc2)CC1.OB(O)c1ccc(OC)cc1";
    let product = "CC(C)(C)OC(=O)N1CCC(c2cc(F)c(-c3ccc(OC)cc3)cc2)CC1";

    let preview = blur_reaction_center(reactants, product, 2).unwrap();

    assert!(preview.atoms_stripped >= 10, "distal Boc-piperidine scaffold must be stripped: {preview:?}");
    assert!(preview.atoms_retained > 0);
    assert!(
        preview.blurred_reaction_smiles.contains("[*]"),
        "severed scaffold edges must become dummy attachment points [*]: {}",
        preview.blurred_reaction_smiles
    );
    assert!(preview.blurred_reaction_smiles.contains(">>"));
    assert!(
        preview
            .reactive_center_tags
            .iter()
            .any(|t| t == "aryl_halide" || t == "boronic_acid_or_ester" || t == "biaryl_bond"),
        "expected Suzuki reactive tags, got {:?}",
        preview.reactive_center_tags
    );

    // Proof: original reaction SMILES & Boc-piperidine moiety NEVER appear in outbound_payload_json!
    assert!(!preview.outbound_payload_json.contains(reactants));
    assert!(!preview.outbound_payload_json.contains(product));
    assert!(!preview.outbound_payload_json.contains("CC(C)(C)OC(=O)N1"));
}

// ============================================================================
// 2. Legal Data License Firewall Adversarial Tests
// ============================================================================

#[test]
fn license_firewall_enforces_green_yellow_and_hard_red_invariants() {
    // HARD RED: Bulk CAS RN / Wikidata P231
    assert!(matches!(
        enforce_ingestion_policy("Wikidata", DataLicense::Cc0, false, true),
        Err(LookupError::LicenseFirewallRejected { .. })
    ));
    assert!(matches!(
        enforce_ingestion_policy("CAS Common Chemistry", DataLicense::CcByNc, false, false),
        Err(LookupError::LicenseFirewallRejected { .. })
    ));

    // HARD RED: ODbL / NMRShiftDB2
    assert!(matches!(
        enforce_ingestion_policy("NMRShiftDB2", DataLicense::Odbl, false, false),
        Err(LookupError::LicenseFirewallRejected { .. })
    ));

    // HARD RED: NP-MRD (CC BY-NC 4.0)
    assert!(matches!(
        enforce_ingestion_policy("NP-MRD", DataLicense::CcByNc, false, false),
        Err(LookupError::LicenseFirewallRejected { .. })
    ));

    // HARD RED: Paywalled publisher full-text / SI PDFs
    for publisher in ["ACS SI PDF", "Wiley FullText", "Elsevier", "RSC_SI", "Thieme"] {
        assert!(
            matches!(
                enforce_ingestion_policy(publisher, DataLicense::AllRightsReserved, true, false),
                Err(LookupError::LicenseFirewallRejected { .. })
            ),
            "publisher '{publisher}' must be hard-rejected"
        );
    }

    // YELLOW: Organic Syntheses procedure text MUST be stripped -> external DOI link only
    let orgsynth = enforce_ingestion_policy(
        "Organic Syntheses",
        DataLicense::AllRightsReserved,
        true,
        false,
    )
    .unwrap();
    assert_eq!(orgsynth.tier, ShardIsolationTier::YellowMetadataLinkOnly);
    assert!(!orgsynth.allowed_to_store_body);
    assert!(orgsynth.strip_procedure_text);
    assert_eq!(orgsynth.badge_label, "[OrgSynth Checked — External DOI]");

    // YELLOW: Europe PMC / ChemRxiv NC & ND demoted to metadata link-only; CC BY allowed
    let epmc_nc = enforce_ingestion_policy("Europe PMC OA", DataLicense::CcByNc, true, false).unwrap();
    assert_eq!(epmc_nc.tier, ShardIsolationTier::YellowMetadataLinkOnly);
    assert!(!epmc_nc.allowed_to_store_body);
    assert!(epmc_nc.strip_procedure_text);

    let chemrxiv_nd = enforce_ingestion_policy("ChemRxiv", DataLicense::CcByNd, true, false).unwrap();
    assert_eq!(chemrxiv_nd.tier, ShardIsolationTier::YellowMetadataLinkOnly);
    assert!(chemrxiv_nd.strip_procedure_text);

    let chemrxiv_by = enforce_ingestion_policy("ChemRxiv", DataLicense::CcBy4, true, false).unwrap();
    assert_eq!(chemrxiv_by.tier, ShardIsolationTier::GreenClean);
    assert!(chemrxiv_by.allowed_to_store_body);

    // YELLOW: ZINC22 directs to BYOC local loader (no bulk re-hosting)
    let zinc = enforce_ingestion_policy("ZINC22", DataLicense::Cc0, false, false).unwrap();
    assert_eq!(zinc.tier, ShardIsolationTier::YellowMetadataLinkOnly);
    assert!(!zinc.allowed_to_store_body);

    // GREEN ISOLATED SHAREALIKE: ORD (CC BY-SA 4.0) & ChEMBL (CC BY-SA 3.0)
    let ord = enforce_ingestion_policy("ORD", DataLicense::CcBySa4, true, false).unwrap();
    assert_eq!(ord.tier, ShardIsolationTier::GreenIsolatedShareAlike);
    assert_eq!(ord.target_shard_name, "ord_cc_by_sa_4.sqlite");

    let chembl = enforce_ingestion_policy("ChEMBL", DataLicense::CcBySa3, false, false).unwrap();
    assert_eq!(chembl.tier, ShardIsolationTier::GreenIsolatedShareAlike);
    assert_eq!(chembl.target_shard_name, "chembl_cc_by_sa_3.sqlite");

    // GREEN CLEAN: USPTO/Lowe, OpenAlex, SureChEMBL, BMRB, scrubbed Wikidata
    let uspto = enforce_ingestion_policy("USPTO/Lowe", DataLicense::Cc0, true, false).unwrap();
    assert_eq!(uspto.tier, ShardIsolationTier::GreenClean);
    assert_eq!(uspto.target_shard_name, "uspto_cc0.sqlite");

    // strip_banned_identifiers removes P231 and CAS RNs while preserving open primary IDs
    let mut rec = ProvenanceRecord {
        source: "Wikidata".to_string(),
        license: DataLicense::Cc0,
        attribution_tasl: "Wikidata CC0-1.0".to_string(),
        doi_or_patent: "10.1021/example".to_string(),
        inchikey: Some("BSYNRYMUTXBXSQ-UHFFFAOYSA-N".to_string()),
        pubchem_cid: Some(2244),
        chembl_id: Some("CHEMBL25".to_string()),
        docdb_family_id: Some("DOCDB-FAM-1000001".to_string()),
        extra_identifiers: BTreeMap::from([
            ("wikidata_p231".to_string(), "50-78-2".to_string()),
            ("cas_rn".to_string(), "50-78-2".to_string()),
            ("hidden_legacy_code".to_string(), "50-78-2".to_string()),
            ("wikidata_qid".to_string(), "Q18216".to_string()),
        ]),
    };
    let audit = strip_banned_identifiers(&mut rec);
    assert_eq!(audit.stripped_keys.len(), 3);
    assert!(audit.clean_provenance_valid);
    assert!(!rec.extra_identifiers.contains_key("wikidata_p231"));
    assert!(!rec.extra_identifiers.contains_key("cas_rn"));
    assert!(!rec.extra_identifiers.contains_key("hidden_legacy_code"));
    assert_eq!(rec.extra_identifiers.get("wikidata_qid").map(String::as_str), Some("Q18216"));
}

// ============================================================================
// 3. Isolated Shards, Seed Pack, DOCDB 11x->1 Dedup, Prophetic Quarantine & HTE
// ============================================================================

#[test]
fn seed_pack_materializes_isolated_readonly_shards_and_blocks_path_collision() {
    let tmp = unique_temp_dir("seed_pack");
    let (paths, stats) = materialize_seed_pack(&tmp).unwrap();

    assert!(
        stats.uspto_reactions + stats.ord_reactions >= 120,
        "expected >= 120 seed reactions, got {}",
        stats.uspto_reactions + stats.ord_reactions
    );
    assert!(
        stats.transformation_classes >= 25,
        "expected >= 25 synthesis classes, got {}",
        stats.transformation_classes
    );
    assert!(stats.reference_nmr_spectra >= 40);
    assert!(stats.openalex_metadata_pointers >= 25);

    // Open all 6 shards read-only and verify zero ATTACHed DBs
    let mgr = IsolatedShardManager::open_dir(&tmp, LookupPrivacyMode::StrictOffline).unwrap();
    mgr.verify_zero_attached_databases().unwrap();
    assert_eq!(mgr.audit_meta().len(), 6);
    assert!(mgr.audit_meta().iter().all(|m| m.read_only_handle));

    // Verify ShareAlike isolation tier is tagged strictly on ORD and ChEMBL
    let sa_shards: Vec<&str> = mgr
        .audit_meta()
        .iter()
        .filter(|m| m.isolation_tier == ShardIsolationTier::GreenIsolatedShareAlike)
        .map(|m| m.shard_name.as_str())
        .collect();
    assert_eq!(sa_shards, vec!["ord_cc_by_sa_4.sqlite", "chembl_cc_by_sa_3.sqlite"]);

    // Verify colliding ShareAlike + Clean paths are rejected at open time!
    let mut bad_paths = paths.clone();
    bad_paths.ord_cc_by_sa_4 = bad_paths.uspto_cc0.clone();
    assert!(matches!(
        IsolatedShardManager::open_paths(bad_paths, LookupPrivacyMode::StrictOffline),
        Err(LookupError::ShardIsolationViolation { .. })
    ));

    let _ = std::fs::remove_dir_all(&tmp);
}

#[test]
fn reactions_lookup_dedups_docdb_11x_to_1_quarantines_prophetic_and_separates_hte() {
    let shards = open_in_memory_seed_pack(LookupPrivacyMode::StrictOffline).unwrap();

    // Query all Suzuki-Miyaura precedents (including prophetic + HTE)
    let resp = lookup_reaction_precedents(
        &shards,
        &ReactionLookupQuery {
            transformation_class: Some("suzuki_miyaura".to_string()),
            include_share_alike_shards: true,
            ..Default::default()
        },
    )
    .unwrap();

    // 1. Verify DOCDB 11x -> 1 family collapse on DOCDB-FAM-52849102!
    let dup_exemplar = resp
        .clusters
        .iter()
        .flat_map(|c| c.exemplars.iter())
        .find(|ex| ex.docdb_family_id == "DOCDB-FAM-52849102")
        .expect("DOCDB-FAM-52849102 canonical exemplar must exist");
    assert_eq!(
        dup_exemplar.collapsed_family_count, 11,
        "11 duplicate patent filings must collapse into 1 canonical family with count=11"
    );
    assert_eq!(dup_exemplar.collapsed_publications.len(), 11);
    assert!(resp.total_raw_matches >= resp.total_after_docdb_dedup + 10);

    // 2. Verify Flask-Scale Preps are cleanly separated from Nanomole HTE Screens!
    assert!(!resp.flask_prep_clusters.is_empty());
    assert!(!resp.nanomole_hte_clusters.is_empty());
    assert!(
        resp.flask_prep_clusters
            .iter()
            .all(|c| c.scale_class == ScaleClass::FlaskPrep && !c.prophetic_only)
    );
    assert!(
        resp.nanomole_hte_clusters
            .iter()
            .all(|c| c.scale_class == ScaleClass::NanomoleHte && !c.prophetic_only)
    );

    // 3. Verify Prophetic Claim Quarantine (ranked after experimental, excluded when exclude_prophetic=true)
    assert_eq!(resp.prophetic_quarantine.len(), 1);
    assert!(resp.prophetic_quarantine[0].prophetic);
    assert!(resp.prophetic_quarantine[0].yield_pct.is_none());
    assert!(
        resp.clusters.last().unwrap().prophetic_only,
        "prophetic-only cluster must rank strictly behind verified experimental clusters"
    );

    // 4. Verify [Send to Stoichiometry] payload and [OrgSynth Checked — External DOI] strip
    let top_cluster = &resp.flask_prep_clusters[0];
    assert!(top_cluster.stoichiometry_payload.catalyst.is_some());
    assert!(!top_cluster.stoichiometry_payload.solvent.is_empty());
    assert!(
        resp.secondary_literature_strip
            .iter()
            .any(|p| p.badge == "[OrgSynth Checked — External DOI]"),
        "expected OrgSynth external DOI link in secondary strip"
    );
    assert!(
        resp.secondary_literature_strip
            .iter()
            .all(|p| p.license == DataLicense::Cc0)
    );

    // 5. Verify filters: exclude_prophetic + green_solvent_only + FlaskPrep
    let green_resp = lookup_reaction_precedents(
        &shards,
        &ReactionLookupQuery {
            transformation_class: Some("suzuki_miyaura".to_string()),
            exclude_prophetic: true,
            green_solvent_only: true,
            scale_filter: Some(ScaleClass::FlaskPrep),
            include_share_alike_shards: true,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(green_resp.prophetic_quarantine.is_empty());
    assert!(green_resp.nanomole_hte_clusters.is_empty());
    assert!(!green_resp.flask_prep_clusters.is_empty());
    assert!(
        green_resp
            .clusters
            .iter()
            .all(|c| c.green_solvent_rating == GreenSolventRating::Recommended)
    );

    // Verify solvent classifier distinguishes 2-MeTHF (Recommended) vs THF (Problematic) vs DMF (Hazardous)
    assert_eq!(classify_green_solvent("2-MeTHF/H2O (4:1)"), GreenSolventRating::Recommended);
    assert_eq!(classify_green_solvent("THF"), GreenSolventRating::Problematic);
    assert_eq!(classify_green_solvent("DMF/H2O (5:1)"), GreenSolventRating::Hazardous);
    assert_eq!(classify_green_solvent("DCE"), GreenSolventRating::HighlyHazardous);
}

// ============================================================================
// 4. Compound Novelty, Connectivity Layer, BYOC .sdf/.smi Isolation & NMR Overlay
// ============================================================================

#[test]
fn compound_novelty_and_byoc_sdf_smi_isolation() {
    let tmp = unique_temp_dir("byoc_iso");
    let (paths, _) = materialize_seed_pack(&tmp).unwrap();
    let mut shards = IsolatedShardManager::open_dir(&tmp, LookupPrivacyMode::StrictOffline).unwrap();

    // Attach BYOC in a physically separate SQLite file
    let byoc_path = tmp.join("byoc_user_catalog.sqlite");
    let byoc = ByocCatalog::open_file(&byoc_path).unwrap();

    // Import .smi with an accidental CAS RN in the 3rd column (must be stripped!)
    let smi_data = "\
SMILES\tCATALOG_ID\tINCHIKEY\tSUPPLIER\tNAME\tSTOCK_STATUS\tPRICE_USD
CC(=O)Oc1ccccc1C(=O)O\tZINC-LOCAL-001\tBSYNRYMUTXBXSQ-UHFFFAOYSA-N\tEnamine-Local\tAspirin-BuildingBlock\tin_stock\t12.50
COc1ccc(Br)cc1\tINTERNAL-002\t104-92-7\tInternal-Inventory\t4-Bromoanisole\tin_stock\t4.00
";
    let smi_summary = byoc.import_smi_str("local.smi", "Local", smi_data).unwrap();
    assert_eq!(smi_summary.records_imported, 2);
    assert_eq!(smi_summary.cas_fields_stripped, 1);

    // Import .sdf with hostile CAS_RN & WIKIDATA_P231 fields (must be stripped!)
    let sdf_data = "\
NovelLead01
  BondSmith  3D

  1  0  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
M  END
> <CATALOG_ID>
ZINC22-BYOC-999

> <SMILES>
COc1ccc(-c2ccc(C#N)cc2)cc1

> <INCHIKEY>
NQUKQXWZQJQZQA-UHFFFAOYSA-N

> <CAS_RN>
50-78-2

> <WIKIDATA_P231>
50-78-2

> <SUPPLIER>
ChemBridge-BYOC

> <PRICE_USD>
45.00

$$$$
";
    let sdf_summary = byoc.import_sdf_str("local.sdf", "Local", sdf_data).unwrap();
    assert_eq!(sdf_summary.records_imported, 1);
    assert_eq!(sdf_summary.cas_fields_stripped, 2);

    // Confirm BYOC file path is physically distinct from ChEMBL/ORD ShareAlike shards
    paths.verify_separation(Some(&byoc_path)).unwrap();
    shards.attach_byoc(byoc).unwrap();

    // 1. Exact novelty lookup on Aspirin: finds SureChEMBL + ChEMBL (CC BY-SA 3.0) + BYOC
    let aspirin = lookup_compound_novelty(
        &shards,
        &CompoundLookupQuery {
            inchikey: Some("BSYNRYMUTXBXSQ-UHFFFAOYSA-N".to_string()),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(aspirin.novelty_status, NoveltyStatus::ExactPriorArtFound);
    assert!(aspirin.patent_family_count >= 100);
    assert_eq!(aspirin.earliest_priority_year, Some(1900));
    let chembl = aspirin.chembl_summary.expect("expected ChEMBL summary");
    assert_eq!(chembl.chembl_id, "CHEMBL25");
    assert_eq!(chembl.license, DataLicense::CcBySa3);
    assert_eq!(aspirin.byoc_hits.len(), 1);
    assert_eq!(aspirin.byoc_hits[0].catalog_id, "ZINC-LOCAL-001");
    // Ensure ZERO CAS links exist
    assert!(aspirin.external_links.iter().all(|l| !l.id_type.to_ascii_lowercase().contains("cas")));

    // 2. Connectivity-layer match (novel R-enantiomer / salt sharing Ibuprofen connectivity HEFNNWSXXWATRW)
    let r_ibuprofen = lookup_compound_novelty(
        &shards,
        &CompoundLookupQuery {
            inchikey: Some("HEFNNWSXXWATRW-SECBINFHSA-N".to_string()),
            include_connectivity_layer_matches: true,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(r_ibuprofen.novelty_status, NoveltyStatus::ConnectivityLayerMatchOnly);
    assert!(!r_ibuprofen.surechembl_hits.is_empty());

    // 3. Truly novel molecule
    let novel = lookup_compound_novelty(
        &shards,
        &CompoundLookupQuery {
            inchikey: Some("ZZZZZZZZZZZZZZ-YYYYYYYYYY-N".to_string()),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(novel.novelty_status, NoveltyStatus::NoLocalPriorArtFound);

    // 4. Attempting to attach a BYOC catalog pointing to the ChEMBL ShareAlike file MUST FAIL!
    let bad_byoc = ByocCatalog::open_file(&tmp.join("chembl_cc_by_sa_3.sqlite")).unwrap();
    let bad_paths_check = paths.verify_separation(bad_byoc.path());
    assert!(matches!(bad_paths_check, Err(LookupError::ShardIsolationViolation { .. })));

    let _ = std::fs::remove_dir_all(&tmp);
}

#[test]
fn reference_nmr_lookup_returns_overlay_spec_for_active_fid() {
    let shards = open_in_memory_seed_pack(LookupPrivacyMode::StrictOffline).unwrap();

    // Lookup by InChIKey + 1H nucleus
    let resp = lookup_reference_nmr(
        &shards,
        &NmrRefLookupQuery {
            inchikey: Some("NQUKQXWZQJQZQA-UHFFFAOYSA-N".to_string()),
            nucleus: Some("1H".to_string()),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(resp.overlays.len(), 1);
    let ov = &resp.overlays[0];
    assert_eq!(ov.nucleus, "1H");
    assert_eq!(ov.solvent, "CDCl3");
    assert_eq!(ov.license, DataLicense::CcBy4);
    assert!(!ov.peaks.is_empty());
    assert!(ov.overlay_disclaimer.contains("BMRB"));

    // Peak-list matching search (Caffeine 1H shifts: 7.51, 3.99, 3.58, 3.40)
    let peak_resp = lookup_reference_nmr(
        &shards,
        &NmrRefLookupQuery {
            nucleus: Some("1H".to_string()),
            target_peaks_ppm: vec![7.50, 4.00, 3.58, 3.41],
            ppm_tolerance: Some(0.05),
            limit: Some(3),
            ..Default::default()
        },
    )
    .unwrap();
    assert!(!peak_resp.overlays.is_empty());
    assert_eq!(peak_resp.overlays[0].compound_name, "Caffeine");
    assert_eq!(peak_resp.overlays[0].match_score, Some(1.0));
}

// ============================================================================
// 5. Verified SI-to-ORD Deposit Exporter & PII Scrubbing Tests
// ============================================================================

#[test]
fn ord_export_enforces_embargo_scrubs_local_paths_and_pii_and_hashes_bundle() {
    let fake_nmr_sha = "a".repeat(64);
    let req = OrdDepositRequest {
        reaction_id: "BS-EXP-2026-042".to_string(),
        title: "Suzuki coupling from /Users/alice/lab_notebook/exp42.cdx (CAS 50-78-2)".to_string(),
        components: vec![
            OrdComponentInput {
                name: "4-bromobenzonitrile".to_string(),
                smiles: "Brc1ccc(C#N)cc1".to_string(),
                inchikey: Some("GJKZLQZQKAKYQK-UHFFFAOYSA-N".to_string()),
                role: OrdComponentRole::Reactant,
                equiv: Some(1.0),
                amount_mmol: Some(2.0),
                volume_ml: None,
            },
            OrdComponentInput {
                name: "4-methoxyphenylboronic acid".to_string(),
                smiles: "OB(O)c1ccc(OC)cc1".to_string(),
                inchikey: Some("YMQZHGVBHUUBOD-UHFFFAOYSA-N".to_string()),
                role: OrdComponentRole::Reactant,
                equiv: Some(1.2),
                amount_mmol: Some(2.4),
                volume_ml: None,
            },
            OrdComponentInput {
                name: "4'-methoxy-[1,1'-biphenyl]-4-carbonitrile".to_string(),
                smiles: "COc1ccc(-c2ccc(C#N)cc2)cc1".to_string(),
                inchikey: Some("NQUKQXWZQJQZQA-UHFFFAOYSA-N".to_string()),
                role: OrdComponentRole::Product,
                equiv: None,
                amount_mmol: Some(1.82),
                volume_ml: None,
            },
        ],
        yield_pct: Some(91.0),
        conditions: OrdConditionInput {
            temperature_c: Some(75.0),
            time_hours: Some(6.0),
            atmosphere: Some("NITROGEN".to_string()),
            stirring_rpm: Some(500),
            pressure_atm: Some(1.0),
        },
        characterization: OrdCharacterizationInput {
            nmredata_sha256: Some(fake_nmr_sha.clone()),
            nmr_nuclei: vec!["1H".to_string(), "13C".to_string()],
            nmr_solvent: Some("CDCl3".to_string()),
            hrms_verified: true,
            hrms_formula: Some("C14H11NO".to_string()),
            hrms_calc_mz: Some(210.0913),
            hrms_found_mz: Some(210.0915),
        },
        doi_or_preprint: None,
        depositor_license: OrdDepositLicense::CcBySa4,
        embargo_until_doi: true,
        allow_depositor_email: false,
        depositor_email: Some("alice.chemist@secretpharma.example".to_string()),
        notes: Some(
            "Raw FID stored at /gpfs/commons/home/alice/fid/10 and C:\\Users\\alice\\data.fid; contact alice.chemist@secretpharma.example"
                .to_string(),
        ),
    };

    let bundle = export_verified_ord_deposit(&req).unwrap();

    // Embargo enforced when DOI is absent
    assert!(bundle.embargo_until_doi);
    assert!(!bundle.ready_for_public_submission);
    assert_eq!(bundle.schema_version, "ord-schema-v0.3");
    assert_eq!(bundle.ord_json_sha256.len(), 64);
    assert_eq!(bundle.manifest_sha256.len(), 64);
    assert_eq!(bundle.bundle_sha256.len(), 64);

    // Proof: ALL local paths, unapproved emails, and CAS RNs are completely absent from output JSON!
    let ord_text = serde_json::to_string(&bundle.ord_reaction_json).unwrap();
    assert!(!ord_text.contains("/Users/alice"));
    assert!(!ord_text.contains("/gpfs/commons"));
    assert!(!ord_text.contains("C:\\\\Users\\\\alice"));
    assert!(!ord_text.contains("alice.chemist@secretpharma.example"));
    assert!(!ord_text.contains("50-78-2"));
    assert!(bundle.pii_redactions_applied.len() >= 5);

    // Now supply a DOI and opt-in email -> embargo lifts & email retained
    let mut req_ready = req;
    req_ready.doi_or_preprint = Some("10.26434/chemrxiv-2026-00042".to_string());
    req_ready.allow_depositor_email = true;
    let ready_bundle = export_verified_ord_deposit(&req_ready).unwrap();
    assert!(ready_bundle.ready_for_public_submission);
    let ready_text = serde_json::to_string(&ready_bundle.ord_reaction_json).unwrap();
    assert!(ready_text.contains("alice.chemist@secretpharma.example"));
    assert!(ready_text.contains("10.26434/chemrxiv-2026-00042"));
}

#[test]
fn blur_reaction_center_handles_amide_and_buchwald_scaffolds_and_feeds_reaction_lookup() {
    let shards = open_in_memory_seed_pack(LookupPrivacyMode::StrictOffline).unwrap();

    // Proprietary indole-bearing carboxylic acid + morpholine -> amide
    let amide_preview = blur_reaction_center(
        "O=C(O)CCCc1c[nH]c2ccc(OC)cc12.C1COCCN1",
        "O=C(CCCc1c[nH]c2ccc(OC)cc12)N1CCOCC1",
        2,
    )
    .unwrap();
    assert!(amide_preview.atoms_stripped >= 6);
    assert!(amide_preview.blurred_reaction_smiles.contains("[*]"));
    assert!(
        amide_preview
            .reactive_center_tags
            .iter()
            .any(|t| t == "carboxylic_acid" || t == "amide")
    );

    // Query reaction precedents using ONLY the blurred reaction center SMILES + green solvent filter
    let resp = lookup_reaction_precedents(
        &shards,
        &ReactionLookupQuery {
            blurred_center_smiles: Some(amide_preview.blurred_reaction_smiles),
            green_solvent_only: true,
            exclude_prophetic: true,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(!resp.flask_prep_clusters.is_empty());
    assert!(
        resp.flask_prep_clusters
            .iter()
            .any(|c| c.transformation_class == "amide_coupling")
    );

    // Verify metal_filter & max_temp_c filtering
    let cu_room_temp = lookup_reaction_precedents(
        &shards,
        &ReactionLookupQuery {
            metal_filter: Some("Cu".to_string()),
            max_temp_c: Some(30.0),
            exclude_prophetic: true,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(!cu_room_temp.flask_prep_clusters.is_empty());
    assert!(
        cu_room_temp
            .flask_prep_clusters
            .iter()
            .all(|c| c.stoichiometry_payload.temp_c.unwrap_or(0.0) <= 30.0)
    );
}

#[test]
fn ord_export_rejects_invalid_requests_and_cache_evicts_lru() {
    // Invalid yield (>100) rejected
    let bad_req = OrdDepositRequest {
        reaction_id: "BAD-01".to_string(),
        title: "Invalid yield".to_string(),
        components: vec![
            OrdComponentInput {
                name: "r".to_string(),
                smiles: "CCBr".to_string(),
                inchikey: None,
                role: OrdComponentRole::Reactant,
                equiv: Some(1.0),
                amount_mmol: Some(1.0),
                volume_ml: None,
            },
            OrdComponentInput {
                name: "p".to_string(),
                smiles: "CCO".to_string(),
                inchikey: None,
                role: OrdComponentRole::Product,
                equiv: None,
                amount_mmol: Some(1.0),
                volume_ml: None,
            },
        ],
        yield_pct: Some(140.0),
        conditions: OrdConditionInput::default(),
        characterization: OrdCharacterizationInput::default(),
        doi_or_preprint: None,
        depositor_license: OrdDepositLicense::Cc0,
        embargo_until_doi: false,
        allow_depositor_email: false,
        depositor_email: None,
        notes: None,
    };
    assert!(matches!(
        export_verified_ord_deposit(&bad_req),
        Err(LookupError::InvalidExportRequest { .. })
    ));

    // Invalid nmredata_sha256 rejected
    let mut bad_sha_req = bad_req;
    bad_sha_req.yield_pct = Some(85.0);
    bad_sha_req.characterization.nmredata_sha256 = Some("not-a-valid-sha256".to_string());
    assert!(matches!(
        export_verified_ord_deposit(&bad_sha_req),
        Err(LookupError::InvalidExportRequest { .. })
    ));

    // EgressLruCache enforces max_entries eviction
    let cache = EgressLruCache::open_in_memory(2, 3600).unwrap();
    cache.put("k1", "api.openalex.org", "v1").unwrap();
    cache.put("k2", "api.openalex.org", "v2").unwrap();
    cache.put("k3", "api.openalex.org", "v3").unwrap();
    assert_eq!(cache.len().unwrap(), 2);
}

#[test]
fn python_etl_shards_open_and_query_cleanly_in_rust() {
    let tmp = unique_temp_dir("py_rust_interop");
    let raw_dir = tmp.join("raw");
    let out_dir = tmp.join("pack");
    std::fs::create_dir_all(&raw_dir).unwrap();

    let bulk_jsonl = [
        r#"{"record_id":"PY-USPTO-1","source":"USPTO/Lowe","license":"CC0-1.0","transformation_class":"suzuki_miyaura","condition_cluster":"Pd(dppf)Cl2 / K2CO3","reaction_smiles":"Brc1ccccc1.OB(O)c1ccccc1>>c1ccc(-c2ccccc2)cc1","yield_pct":90.0,"docdb_family_id":"DOCDB-INTEROP-1","publication_id":"US9999001B2","year":2019,"P231":"50-78-2"}"#,
        r#"{"record_id":"PY-ORD-1","source":"ORD","license":"CC-BY-SA-4.0","transformation_class":"suzuki_miyaura","condition_cluster":"XPhos Pd G3 HTE","reaction_smiles":"Clc1ccccn1.OB(O)c1ccccc1>>c1ccc(-c2ccccn2)cc1","yield_pct":84.0,"scale_mmol":0.002,"docdb_family_id":"ord-interop-1","publication_id":"ord-interop-1","year":2023}"#,
        r#"{"source":"ChEMBL","license":"CC-BY-SA-3.0","chembl_id":"CHEMBL25","inchikey":"BSYNRYMUTXBXSQ-UHFFFAOYSA-N","smiles":"CC(=O)Oc1ccccc1C(=O)O","preferred_name":"Aspirin","max_phase":4.0,"target_count":214,"bioactivity_count":1850,"pubchem_cid":2244}"#,
        r#"{"source":"SureChEMBL","license":"CC-BY-4.0","surechembl_id":"SCHEMBL1242","inchikey":"BSYNRYMUTXBXSQ-UHFFFAOYSA-N","smiles":"CC(=O)Oc1ccccc1C(=O)O","preferred_name":"Aspirin","docdb_family_id":"DOCDB-ASP","patent_id":"US644077A","priority_year":1900,"patent_family_count":142}"#,
        r#"{"source":"BMRB","license":"CC-BY-4.0","spectrum_id":"BMRB-INTEROP-1","compound_name":"Benzene","inchikey":"UHOVQNZJYSORNB-UHFFFAOYSA-N","smiles":"c1ccccc1","nucleus":"1H","solvent":"CDCl3","frequency_mhz":500.0,"peaks":[{"ppm":7.36,"multiplicity":"s","j_hz":[],"integration":6.0}],"source_id":"bmse000801","source_doi":"10.13018/BMSE000801"}"#,
        r#"{"source":"Organic Syntheses","license":"All-Rights-Reserved","doi":"10.15227/orgsyn.090.0251","title":"Checked Suzuki","journal":"Organic Syntheses","year":2013,"transformation_class":"suzuki_miyaura","procedure_text":"MUST BE STRIPPED"}"#,
        r#"{"source":"NMRShiftDB2","license":"ODbL-1.0","spectrum_id":"BANNED-ODBL"}"#,
    ]
    .join("\n");
    std::fs::write(raw_dir.join("bulk.jsonl"), bulk_jsonl).unwrap();

    let script = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../scripts/open_lookup_etl/build_bench_pack.py");
    let status = std::process::Command::new("python3")
        .arg(&script)
        .arg("--input-dir")
        .arg(&raw_dir)
        .arg("--output-dir")
        .arg(&out_dir)
        .status()
        .expect("run Python build_bench_pack.py");
    assert!(status.success(), "Python ETL CLI failed");

    let mgr = IsolatedShardManager::open_dir(&out_dir, LookupPrivacyMode::StrictOffline).unwrap();
    mgr.verify_zero_attached_databases().unwrap();

    let rxn = lookup_reaction_precedents(
        &mgr,
        &ReactionLookupQuery {
            transformation_class: Some("suzuki_miyaura".to_string()),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(rxn.flask_prep_clusters.len(), 1);
    assert_eq!(rxn.nanomole_hte_clusters.len(), 1);
    assert_eq!(rxn.secondary_literature_strip.len(), 1);
    assert_eq!(
        rxn.secondary_literature_strip[0].badge,
        "[OrgSynth Checked — External DOI]"
    );

    let comp = lookup_compound_novelty(
        &mgr,
        &CompoundLookupQuery {
            inchikey: Some("BSYNRYMUTXBXSQ-UHFFFAOYSA-N".to_string()),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(comp.novelty_status, NoveltyStatus::ExactPriorArtFound);
    assert!(comp.chembl_summary.is_some());

    let nmr = lookup_reference_nmr(
        &mgr,
        &NmrRefLookupQuery {
            inchikey: Some("UHOVQNZJYSORNB-UHFFFAOYSA-N".to_string()),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(nmr.overlays.len(), 1);

    let _ = std::fs::remove_dir_all(&tmp);
}
