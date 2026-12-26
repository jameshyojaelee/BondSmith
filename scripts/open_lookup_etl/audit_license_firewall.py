#!/usr/bin/env python3
"""BondSmith v1.3 Legal Data License Firewall & ETL Audit Module.

Mirrors `crates/bondsmith-lookup/src/license_firewall.rs` so bulk open-data ingestion
enforces identical GREEN / YELLOW / HARD RED boundaries and Collective Database Isolation
for `CC BY-SA` shards (`ORD`, `ChEMBL`).
"""

from __future__ import annotations

import copy
import enum
import re
import sqlite3
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

CAS_RN_RE = re.compile(r"^\d{2,7}-\d{2}-\d$")

PAYWALLED_PUBLISHERS = (
    "acs",
    "american chemical society",
    "wiley",
    "elsevier",
    "rsc",
    "royal society of chemistry",
    "thieme",
)

BANNED_ID_KEYS = {
    "p231",
    "wikidata_p231",
    "cas",
    "cas_rn",
    "casrn",
    "cas_number",
    "cas_registry_number",
}


class DataLicense(str, enum.Enum):
    CC0 = "CC0-1.0"
    US_GOV_PD = "US-Gov-PD"
    CC_BY_4 = "CC-BY-4.0"
    CC_BY_SA_3 = "CC-BY-SA-3.0"
    CC_BY_SA_4 = "CC-BY-SA-4.0"
    CC_BY_NC = "CC-BY-NC"
    CC_BY_ND = "CC-BY-ND"
    ODBL = "ODbL-1.0"
    ALL_RIGHTS_RESERVED = "All-Rights-Reserved"
    UNKNOWN = "Unknown"


class ShardIsolationTier(str, enum.Enum):
    GREEN_CLEAN = "green_clean"
    GREEN_ISOLATED_SHARE_ALIKE = "green_isolated_share_alike"
    YELLOW_METADATA_LINK_ONLY = "yellow_metadata_link_only"
    HARD_RED_BANNED = "hard_red_banned"


class LicenseFirewallError(ValueError):
    """Raised when a HARD RED source, license, or unstripped bulk CAS record hits the firewall."""


@dataclass(frozen=True)
class FirewallDecision:
    source: str
    license: DataLicense
    tier: ShardIsolationTier
    allowed_to_store_body: bool
    demoted_to_metadata_link_only: bool
    strip_procedure_text: bool
    target_shard_name: str
    badge_label: str
    reason: str


def parse_license_tag(raw: str) -> DataLicense:
    """Normalize XML `<license>` strings, SPDX IDs, or bulk metadata tags into `DataLicense`."""
    norm = (raw or "").strip().lower().replace("_", "-").replace(" ", "-")
    if "odbl" in norm or "open-database-license" in norm:
        return DataLicense.ODBL
    if "cc-by-nc" in norm or "by-nc" in norm or "noncommercial" in norm:
        return DataLicense.CC_BY_NC
    if "cc-by-nd" in norm or "by-nd" in norm or "noderivs" in norm:
        return DataLicense.CC_BY_ND
    if "cc-by-sa-4" in norm or "by-sa/4" in norm:
        return DataLicense.CC_BY_SA_4
    if "cc-by-sa-3" in norm or "by-sa/3" in norm:
        return DataLicense.CC_BY_SA_3
    if "cc-by-4" in norm or "cc-by" in norm or "by/4.0" in norm:
        return DataLicense.CC_BY_4
    if "cc0" in norm or "cc-zero" in norm or "publicdomain/zero" in norm:
        return DataLicense.CC0
    if "us-gov" in norm or "public-domain" in norm or norm == "pd":
        return DataLicense.US_GOV_PD
    if "all-rights-reserved" in norm or "proprietary" in norm or norm == "copyright":
        return DataLicense.ALL_RIGHTS_RESERVED
    return DataLicense.UNKNOWN


def looks_like_cas_rn(value: Any) -> bool:
    """Return True if `value` matches standard CAS Registry Number formatting."""
    if not isinstance(value, str):
        return False
    return bool(CAS_RN_RE.match(value.strip()))


def _is_paywalled_publisher(norm_source: str) -> bool:
    for tok in PAYWALLED_PUBLISHERS:
        if tok in ("acs", "rsc"):
            if (
                norm_source == tok
                or norm_source.startswith(f"{tok}_")
                or norm_source.startswith(f"{tok}-")
                or norm_source.startswith(f"{tok} ")
                or f" {tok} " in norm_source
                or norm_source.endswith(f" {tok}")
                or f"{tok}_si" in norm_source
                or f"{tok}_fulltext" in norm_source
            ):
                return True
        elif tok in norm_source:
            return True
    return False


def _is_organic_syntheses(norm_source: str) -> bool:
    return any(
        k in norm_source
        for k in ("organic syntheses", "organic_syntheses", "orgsynth", "org. synth")
    )


def _is_epmc_or_chemrxiv(norm_source: str) -> bool:
    return any(
        k in norm_source
        for k in ("europe pmc", "europe_pmc", "europepmc", "epmc", "chemrxiv")
    )


def _is_zinc(norm_source: str) -> bool:
    return "zinc22" in norm_source or norm_source == "zinc" or norm_source.startswith("zinc_")


def enforce_ingestion_policy(
    source: str,
    license_tag: DataLicense | str,
    has_procedure_text: bool = False,
    contains_bulk_cas_rn: bool = False,
) -> FirewallDecision:
    """Classify a source/record against the BondSmith Legal Data Firewall.

    Raises `LicenseFirewallError` for any HARD RED source/license/payload.
    """
    lic = (
        license_tag
        if isinstance(license_tag, DataLicense)
        else parse_license_tag(str(license_tag))
    )
    norm = (source or "").strip().lower()

    # 1. HARD RED: Bulk CAS RN / Wikidata P231 / CAS Common Chemistry
    if (
        contains_bulk_cas_rn
        or "cas_common_chemistry" in norm
        or "cas common chemistry" in norm
        or "cas-common" in norm
        or "wikidata_p231" in norm
    ):
        raise LicenseFirewallError(
            f"HARD RED rejected '{source}' ({lic.value}): bulk CAS RN / Wikidata P231 prohibited"
        )

    # 2. HARD RED: ODbL / NMRShiftDB2
    if lic == DataLicense.ODBL or "nmrshiftdb" in norm:
        raise LicenseFirewallError(
            f"HARD RED rejected '{source}' ({lic.value}): ODbL / NMRShiftDB2 banned from MIT core"
        )

    # 3. HARD RED: NP-MRD (CC BY-NC 4.0)
    if "np-mrd" in norm or "npmrd" in norm or "np_mrd" in norm:
        raise LicenseFirewallError(
            f"HARD RED rejected '{source}' ({lic.value}): NP-MRD (CC BY-NC 4.0) banned from core"
        )

    # 4. HARD RED: Paywalled publisher full-text / SI PDFs
    if _is_paywalled_publisher(norm):
        raise LicenseFirewallError(
            f"HARD RED rejected '{source}' ({lic.value}): paywalled publisher full-text/SI banned"
        )

    # 5. YELLOW: Organic Syntheses -> NEVER ingest procedure text; CC0 DOI link only
    if _is_organic_syntheses(norm):
        return FirewallDecision(
            source=source,
            license=DataLicense.ALL_RIGHTS_RESERVED,
            tier=ShardIsolationTier.YELLOW_METADATA_LINK_ONLY,
            allowed_to_store_body=False,
            demoted_to_metadata_link_only=True,
            strip_procedure_text=True,
            target_shard_name="openalex_cc0_meta.sqlite",
            badge_label="[OrgSynth Checked — External DOI]",
            reason="Organic Syntheses procedure text stripped; demoted to external DOI pointer.",
        )

    # 6. YELLOW: ZINC22 -> no bulk re-hosting; BYOC local loader only
    if _is_zinc(norm):
        return FirewallDecision(
            source=source,
            license=lic,
            tier=ShardIsolationTier.YELLOW_METADATA_LINK_ONLY,
            allowed_to_store_body=False,
            demoted_to_metadata_link_only=True,
            strip_procedure_text=True,
            target_shard_name="byoc_user_catalog.sqlite",
            badge_label="[BYOC Local Catalog Only]",
            reason="ZINC22 bulk re-hosting disabled; use local BYOC .sdf/.smi.",
        )

    # 7. YELLOW: Europe PMC OA & ChemRxiv record-level license filtering
    if _is_epmc_or_chemrxiv(norm):
        if lic in (DataLicense.CC0, DataLicense.US_GOV_PD, DataLicense.CC_BY_4):
            return FirewallDecision(
                source=source,
                license=lic,
                tier=ShardIsolationTier.GREEN_CLEAN,
                allowed_to_store_body=True,
                demoted_to_metadata_link_only=False,
                strip_procedure_text=False,
                target_shard_name="openalex_cc0_meta.sqlite",
                badge_label=f"[{lic.value} OA]",
                reason="Record-level license verified permissive (CC0/CC BY).",
            )
        if lic in (DataLicense.CC_BY_SA_3, DataLicense.CC_BY_SA_4):
            return FirewallDecision(
                source=source,
                license=lic,
                tier=ShardIsolationTier.GREEN_ISOLATED_SHARE_ALIKE,
                allowed_to_store_body=True,
                demoted_to_metadata_link_only=False,
                strip_procedure_text=False,
                target_shard_name="ord_cc_by_sa_4.sqlite",
                badge_label=f"[{lic.value} Isolated SA]",
                reason="Record-level license is ShareAlike; routed to isolated SA shard.",
            )
        return FirewallDecision(
            source=source,
            license=lic,
            tier=ShardIsolationTier.YELLOW_METADATA_LINK_ONLY,
            allowed_to_store_body=False,
            demoted_to_metadata_link_only=True,
            strip_procedure_text=True,
            target_shard_name="openalex_cc0_meta.sqlite",
            badge_label="[OpenAlex CC0 — External DOI]",
            reason=f"Record license {lic.value} demoted to CC0 DOI metadata link-only.",
        )

    # 8. General Green / Isolated ShareAlike / Yellow / Hard Red rules
    if lic in (DataLicense.CC0, DataLicense.US_GOV_PD, DataLicense.CC_BY_4):
        if "uspto" in norm or "lowe" in norm:
            target = "uspto_cc0.sqlite"
        elif "surechembl" in norm:
            target = "surechembl_cc_by_4.sqlite"
        elif "bmrb" in norm or "nmr" in norm:
            target = "open_nmr_cc0_ccby.sqlite"
        else:
            target = "openalex_cc0_meta.sqlite"
        return FirewallDecision(
            source=source,
            license=lic,
            tier=ShardIsolationTier.GREEN_CLEAN,
            allowed_to_store_body=True,
            demoted_to_metadata_link_only=False,
            strip_procedure_text=False,
            target_shard_name=target,
            badge_label=f"[{lic.value}]",
            reason="Permissive Green Clean shard eligible.",
        )

    if lic == DataLicense.CC_BY_SA_4:
        return FirewallDecision(
            source=source,
            license=lic,
            tier=ShardIsolationTier.GREEN_ISOLATED_SHARE_ALIKE,
            allowed_to_store_body=True,
            demoted_to_metadata_link_only=False,
            strip_procedure_text=False,
            target_shard_name="ord_cc_by_sa_4.sqlite",
            badge_label="[CC-BY-SA-4.0 Isolated]",
            reason="Routed to physically isolated ORD CC BY-SA 4.0 shard.",
        )

    if lic == DataLicense.CC_BY_SA_3:
        return FirewallDecision(
            source=source,
            license=lic,
            tier=ShardIsolationTier.GREEN_ISOLATED_SHARE_ALIKE,
            allowed_to_store_body=True,
            demoted_to_metadata_link_only=False,
            strip_procedure_text=False,
            target_shard_name="chembl_cc_by_sa_3.sqlite",
            badge_label="[CC-BY-SA-3.0 Isolated]",
            reason="Routed to physically isolated ChEMBL CC BY-SA 3.0 shard.",
        )

    if lic in (DataLicense.CC_BY_NC, DataLicense.CC_BY_ND):
        return FirewallDecision(
            source=source,
            license=lic,
            tier=ShardIsolationTier.YELLOW_METADATA_LINK_ONLY,
            allowed_to_store_body=False,
            demoted_to_metadata_link_only=True,
            strip_procedure_text=True,
            target_shard_name="openalex_cc0_meta.sqlite",
            badge_label="[Metadata Link-Only — External DOI]",
            reason=f"License {lic.value} demoted to metadata link-only (procedure text stripped).",
        )

    raise LicenseFirewallError(
        f"HARD RED rejected '{source}' ({lic.value}): unverified or All-Rights-Reserved body ingestion forbidden"
    )


def _is_banned_key(key: str) -> bool:
    k = key.strip().lower()
    return (
        k in BANNED_ID_KEYS
        or "p231" in k
        or k.startswith("cas_")
        or k.endswith("_cas")
    )


def strip_banned_identifiers(record: Dict[str, Any]) -> Tuple[Dict[str, Any], List[str]]:
    """Deeply strip `P231` / CAS Registry Numbers from a record dict while preserving open IDs."""
    cleaned = copy.deepcopy(record)
    stripped: List[str] = []

    def _scrub_dict(obj: Dict[str, Any], prefix: str = "") -> None:
        for key in list(obj.keys()):
            val = obj[key]
            full_key = f"{prefix}.{key}" if prefix else key
            if _is_banned_key(key) or looks_like_cas_rn(val):
                del obj[key]
                stripped.append(full_key)
            elif isinstance(val, dict):
                _scrub_dict(val, full_key)
            elif isinstance(val, list):
                new_list = []
                for idx, item in enumerate(val):
                    if looks_like_cas_rn(item):
                        stripped.append(f"{full_key}[{idx}]")
                    elif isinstance(item, dict):
                        _scrub_dict(item, f"{full_key}[{idx}]")
                        new_list.append(item)
                    else:
                        new_list.append(item)
                obj[key] = new_list

    _scrub_dict(cleaned)
    return cleaned, stripped


def classify_prophetic_and_scale(record: Dict[str, Any]) -> Tuple[bool, str]:
    """Deterministically classify `(prophetic, scale_class)` for a reaction record."""
    notes = " ".join(
        str(record.get(k, "")) for k in ("notes", "workup_tags", "condition_cluster", "procedure")
    ).lower()
    yield_val = record.get("yield_pct")
    prophetic_flag = bool(record.get("prophetic", False))
    if (
        prophetic_flag
        or "prophetic" in notes
        or "hypothetical" in notes
        or "no experimental yield" in notes
        or (yield_val is None and str(record.get("source", "")).lower().startswith("uspto"))
    ):
        prophetic = True
    else:
        prophetic = False

    explicit_scale = str(record.get("scale_class", "")).strip().lower()
    scale_mmol = record.get("scale_mmol")
    if explicit_scale in ("flask_prep", "nanomole_hte", "process_scale"):
        scale_class = explicit_scale
    elif "nanomole" in notes or "hte" in notes or "microscale" in notes:
        scale_class = "nanomole_hte"
    elif isinstance(scale_mmol, (int, float)) and scale_mmol <= 0.02:
        scale_class = "nanomole_hte"
    elif isinstance(scale_mmol, (int, float)) and scale_mmol >= 500.0:
        scale_class = "process_scale"
    else:
        scale_class = "flask_prep"

    return prophetic, scale_class


def deduplicate_docdb_families(records: Sequence[Dict[str, Any]]) -> Tuple[List[Dict[str, Any]], int]:
    """Collapse duplicate DOCDB patent family filings into canonical entries.

    Returns `(canonical_records, duplicates_collapsed)`.
    """
    groups: Dict[Tuple[str, str, str, bool, str], List[Dict[str, Any]]] = {}
    for rec in records:
        prophetic, scale_class = classify_prophetic_and_scale(rec)
        fam_id = str(rec.get("docdb_family_id") or rec.get("record_id") or "")
        key = (
            str(rec.get("transformation_class", "")),
            str(rec.get("condition_cluster", "")),
            scale_class,
            prophetic,
            fam_id,
        )
        groups.setdefault(key, []).append(rec)

    canonical: List[Dict[str, Any]] = []
    collapsed_total = 0
    for _key, items in groups.items():
        items.sort(
            key=lambda r: (
                bool(r.get("prophetic", False)),
                -(r.get("yield_pct") if isinstance(r.get("yield_pct"), (int, float)) else -1.0),
                not (
                    str(r.get("publication_id", "")).startswith("US")
                    and str(r.get("publication_id", "")).endswith("B2")
                ),
                int(r.get("year") or 9999),
                str(r.get("record_id", "")),
            )
        )
        rep = copy.deepcopy(items[0])
        rep["collapsed_family_count"] = len(items)
        rep["collapsed_publications"] = [str(r.get("publication_id", "")) for r in items]
        canonical.append(rep)
        collapsed_total += len(items) - 1

    return canonical, collapsed_total


def verify_shard_isolation(shard_files: Dict[str, Path]) -> None:
    """Verify every SQLite shard is a physically distinct file with audited `_shard_meta`."""
    resolved: Dict[Path, str] = {}
    for name, path in shard_files.items():
        canon = path.resolve()
        if canon in resolved:
            raise LicenseFirewallError(
                f"Collective Database Isolation violated: '{name}' and '{resolved[canon]}' point to {canon}"
            )
        resolved[canon] = name

        if not path.exists():
            raise LicenseFirewallError(f"Expected isolated shard missing: {path}")

        conn = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
        try:
            meta = dict(conn.execute("SELECT key, value FROM _shard_meta").fetchall())
        finally:
            conn.close()

        source = meta.get("source", "")
        lic = parse_license_tag(meta.get("license", ""))
        decision = enforce_ingestion_policy(source, lic, has_procedure_text=False, contains_bulk_cas_rn=False)
        expected_tier = meta.get("isolation_tier", "")
        if decision.tier.value != expected_tier:
            raise LicenseFirewallError(
                f"Shard '{name}' metadata mismatch: policy tier={decision.tier.value}, stored={expected_tier}"
            )
