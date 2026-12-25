#!/usr/bin/env python3
"""Automated CI expansion guardrail checker for BondSmith.

Modes:
  --report   Emit full positioning, cross-crate splice, file LOC, modal count,
             and artifact size budget report. Fails on positioning regressions;
             tracks cross-crate #[path = "..."] splices as Phase 0A advisory.
  --strict   Enforce all hard gates: zero price-anchoring strings, zero
             unapproved cross-crate #[path = "..."] splices, and size budgets
             on all discovered build artifacts (plus --require-artifacts if set).
"""

from __future__ import annotations

import argparse
import gzip
import json
import os
import pathlib
import re
import sys
from typing import Any

# Price-anchoring patterns forbidden in public positioning docs.
PRICE_ANCHORING_PATTERNS: tuple[tuple[str, re.Pattern[str]], ...] = (
    ("$5,000", re.compile(r"\$\s*5,?000\b", re.IGNORECASE)),
    ("Two Paid Suites", re.compile(r"\bTwo\s+Paid\s+Suites\b", re.IGNORECASE)),
    ("multi-thousand-dollar", re.compile(r"\bmulti[- ]thousand[- ]dollar\b", re.IGNORECASE)),
)

POSITIONING_FILES: tuple[str, ...] = (
    "README.md",
    "docs/site/index.html",
    "docs/site/download/index.html",
)

# Match Rust #[path = "..."] module attributes.
RUST_PATH_ATTR_RE = re.compile(r'#\[\s*path\s*=\s*"([^"]+)"\s*\]')

# Match initial entry JS (<script ... src="...">) and CSS (<link ... rel="stylesheet" ... href="...">) in index.html.
HTML_SCRIPT_SRC_RE = re.compile(r'<script\b[^>]*\bsrc\s*=\s*["\']([^"\']+)["\'][^>]*>', re.IGNORECASE)
HTML_LINK_TAG_RE = re.compile(r'<link\b[^>]*>', re.IGNORECASE)
HTML_REL_STYLESHEET_RE = re.compile(r'\brel\s*=\s*["\']stylesheet["\']', re.IGNORECASE)
HTML_HREF_RE = re.compile(r'\bhref\s*=\s*["\']([^"\']+)["\']', re.IGNORECASE)

# Size budgets (explicit SI vs binary units per expansion specification).
INSTALLER_BUDGET_BYTES = 28 * 1_000_000       # <= 28 MB
FULL_WASM_BUDGET_BYTES = 6 * 1024 * 1024      # <= 6 MiB
VIEWER_WASM_BUDGET_BYTES = 2 * 1024 * 1024    # <= 2 MiB
GZIP_JSCSS_BUDGET_BYTES = 350 * 1_000         # <= 350 KB gzip

INSTALLER_EXTS = (".dmg", ".exe", ".msi", ".deb", ".appimage")
SKIP_DIRS = {"target", "node_modules", ".git", "dist", "dist-ios", ".pnpm-store", "build", "deps"}


def fmt_si_mb(num_bytes: int) -> str:
    return f"{num_bytes / 1_000_000:.2f} MB"


def fmt_mib(num_bytes: int) -> str:
    return f"{num_bytes / (1024 * 1024):.2f} MiB"


def fmt_si_kb(num_bytes: int) -> str:
    return f"{num_bytes / 1_000:.1f} KB"


def check_price_anchoring(repo_root: pathlib.Path) -> list[dict[str, Any]]:
    hits: list[dict[str, Any]] = []
    for rel in POSITIONING_FILES:
        path = repo_root / rel
        if not path.is_file():
            continue
        text = path.read_text(encoding="utf-8", errors="replace")
        for lineno, line in enumerate(text.splitlines(), start=1):
            for label, pattern in PRICE_ANCHORING_PATTERNS:
                if pattern.search(line):
                    hits.append({
                        "file": rel,
                        "line": lineno,
                        "pattern": label,
                        "excerpt": line.strip()[:140],
                    })
    return hits


def load_approved_splices(repo_root: pathlib.Path) -> set[str]:
    allow_path = repo_root / "scripts" / "approved_path_splices.txt"
    if not allow_path.is_file():
        return set()
    entries: set[str] = set()
    for raw in allow_path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if line and not line.startswith("#"):
            entries.add(line)
    return entries


def check_cross_crate_path_splices(repo_root: pathlib.Path) -> list[dict[str, Any]]:
    approved = load_approved_splices(repo_root)
    splices: list[dict[str, Any]] = []
    for base_name in ("crates", "apps"):
        base_dir = repo_root / base_name
        if not base_dir.is_dir():
            continue
        for dirpath, dirnames, filenames in os.walk(base_dir):
            dirnames[:] = sorted(d for d in dirnames if d not in SKIP_DIRS)
            for fname in sorted(filenames):
                if not fname.endswith(".rs"):
                    continue
                fpath = pathlib.Path(dirpath) / fname
                rel = fpath.relative_to(repo_root).as_posix()
                text = fpath.read_text(encoding="utf-8", errors="replace")
                for lineno, line in enumerate(text.splitlines(), start=1):
                    for match in RUST_PATH_ATTR_RE.finditer(line):
                        target = match.group(1)
                        # Cross-crate splices traverse parent directories outside crate src/.
                        if ".." in pathlib.PurePosixPath(target).parts:
                            key = f"{rel}:{target}"
                            splices.append({
                                "file": rel,
                                "line": lineno,
                                "target": target,
                                "approved": key in approved,
                            })
    return splices


def collect_loc_and_modals(repo_root: pathlib.Path) -> dict[str, Any]:
    file_locs: list[tuple[int, str]] = []
    modals: list[dict[str, Any]] = []
    source_roots = (
        repo_root / "crates",
        repo_root / "apps" / "desktop" / "src",
        repo_root / "apps" / "desktop" / "src-tauri" / "src",
    )
    seen: set[str] = set()
    for root in source_roots:
        if not root.is_dir():
            continue
        for dirpath, dirnames, filenames in os.walk(root):
            dirnames[:] = sorted(d for d in dirnames if d not in SKIP_DIRS)
            for fname in sorted(filenames):
                if not fname.endswith((".rs", ".ts", ".tsx")):
                    continue
                fpath = pathlib.Path(dirpath) / fname
                rel = fpath.relative_to(repo_root).as_posix()
                if rel in seen:
                    continue
                seen.add(rel)
                with fpath.open("rb") as fh:
                    loc = sum(1 for _ in fh)
                file_locs.append((loc, rel))
                if fname.endswith(".tsx") and "Modal" in fname:
                    modals.append({"file": rel, "loc": loc})

    file_locs.sort(key=lambda item: (-item[0], item[1]))
    modals.sort(key=lambda item: item["file"])
    total_loc = sum(loc for loc, _ in file_locs)
    monoliths = [{"file": rel, "loc": loc} for loc, rel in file_locs if loc > 2500]
    return {
        "total_files": len(file_locs),
        "total_loc": total_loc,
        "monolith_count_gt_2500": len(monoliths),
        "top_10_files": [{"file": rel, "loc": loc} for loc, rel in file_locs[:10]],
        "modal_count": len(modals),
        "modals": modals,
    }


def collect_artifact_budgets(
    repo_root: pathlib.Path,
    installer_dir: pathlib.Path | None,
    wasm_dir: pathlib.Path | None,
    dist_dir: pathlib.Path | None,
) -> dict[str, Any]:
    # 1. Installers
    installer_dirs = [installer_dir] if installer_dir else [
        repo_root / "release-artifacts",
        repo_root / "final-release",
        repo_root / "apps" / "desktop" / "src-tauri" / "target" / "release" / "bundle",
    ]
    installers: list[dict[str, Any]] = []
    seen_installers: set[pathlib.Path] = set()
    for d in installer_dirs:
        if not d or not d.is_dir():
            continue
        for path in sorted(d.rglob("*")):
            if not path.is_file():
                continue
            if path.suffix.lower() in INSTALLER_EXTS and path.resolve() not in seen_installers:
                seen_installers.add(path.resolve())
                size = path.stat().st_size
                installers.append({
                    "file": path.relative_to(repo_root).as_posix() if path.is_relative_to(repo_root) else str(path),
                    "bytes": size,
                    "budget_bytes": INSTALLER_BUDGET_BYTES,
                    "pass": size <= INSTALLER_BUDGET_BYTES,
                })

    # 2. WASM binaries
    wasm_dirs = [wasm_dir] if wasm_dir else [
        repo_root / "apps" / "desktop" / "dist-ios",
        repo_root / "apps" / "desktop" / "dist",
        repo_root / "apps" / "desktop" / "src" / "wasm",
        repo_root / "crates" / "bondsmith-wasm" / "pkg",
    ]
    wasm_items: list[dict[str, Any]] = []
    seen_wasm: set[pathlib.Path] = set()
    for d in wasm_dirs:
        if not d or not d.is_dir():
            continue
        for path in sorted(d.rglob("*.wasm")):
            if not path.is_file() or path.resolve() in seen_wasm:
                continue
            seen_wasm.add(path.resolve())
            raw = path.read_bytes()
            is_viewer = "viewer" in path.name.lower()
            budget = VIEWER_WASM_BUDGET_BYTES if is_viewer else FULL_WASM_BUDGET_BYTES
            wasm_items.append({
                "file": path.relative_to(repo_root).as_posix() if path.is_relative_to(repo_root) else str(path),
                "kind": "viewer" if is_viewer else "full",
                "bytes": len(raw),
                "gzip_bytes": len(gzip.compress(raw, compresslevel=9)),
                "budget_bytes": budget,
                "pass": len(raw) <= budget,
            })

    # 3. Frontend initial entry gzip JS + CSS bundles (parsed from index.html <script>/<link> tags)
    dist_candidates = [dist_dir] if dist_dir else [
        repo_root / "apps" / "desktop" / "dist",
        repo_root / "apps" / "desktop" / "dist-ios",
    ]
    bundles: list[dict[str, Any]] = []
    for d in dist_candidates:
        if not d or not d.is_dir():
            continue
        all_asset_files = [
            p for p in sorted(d.rglob("*"))
            if p.is_file() and p.suffix.lower() in (".js", ".mjs", ".css")
        ]
        if not all_asset_files:
            continue

        entry_files: list[pathlib.Path] = []
        index_html = d / "index.html"
        if index_html.is_file():
            html_text = index_html.read_text(encoding="utf-8", errors="replace")
            refs: list[str] = []
            refs.extend(HTML_SCRIPT_SRC_RE.findall(html_text))
            for tag in HTML_LINK_TAG_RE.findall(html_text):
                if HTML_REL_STYLESHEET_RE.search(tag):
                    href_m = HTML_HREF_RE.search(tag)
                    if href_m:
                        refs.append(href_m.group(1))
            seen_entry: set[pathlib.Path] = set()
            for ref in refs:
                clean = ref.split("?", 1)[0].split("#", 1)[0].lstrip("/")
                if clean.startswith("./"):
                    clean = clean[2:]
                candidate = (d / clean).resolve()
                if (
                    candidate.is_file()
                    and candidate.is_relative_to(d.resolve())
                    and candidate.suffix.lower() in (".js", ".mjs", ".css")
                    and candidate not in seen_entry
                ):
                    seen_entry.add(candidate)
                    entry_files.append(candidate)

        measured_files = entry_files if entry_files else all_asset_files
        raw_total = 0
        gz_total = 0
        for p in measured_files:
            data = p.read_bytes()
            raw_total += len(data)
            gz_total += len(gzip.compress(data, compresslevel=9))

        all_gz_total = sum(len(gzip.compress(p.read_bytes(), compresslevel=9)) for p in all_asset_files)
        bundles.append({
            "dir": d.relative_to(repo_root).as_posix() if d.is_relative_to(repo_root) else str(d),
            "entry_measured": bool(entry_files),
            "entry_files": [p.relative_to(d.resolve()).as_posix() for p in measured_files],
            "file_count": len(measured_files),
            "total_chunk_count": len(all_asset_files),
            "total_all_chunks_gzip_bytes": all_gz_total,
            "raw_bytes": raw_total,
            "gzip_bytes": gz_total,
            "budget_bytes": GZIP_JSCSS_BUDGET_BYTES,
            "pass": gz_total <= GZIP_JSCSS_BUDGET_BYTES,
        })

    return {
        "budgets": {
            "installer_max_bytes": INSTALLER_BUDGET_BYTES,
            "full_wasm_max_bytes": FULL_WASM_BUDGET_BYTES,
            "viewer_wasm_max_bytes": VIEWER_WASM_BUDGET_BYTES,
            "gzip_js_css_max_bytes": GZIP_JSCSS_BUDGET_BYTES,
        },
        "installers": installers,
        "wasm": wasm_items,
        "js_css_bundles": bundles,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="BondSmith CI expansion guardrail checker")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--report", action="store_true", help="Report all guardrails and budgets (default)")
    mode.add_argument("--strict", action="store_true", help="Fail on unapproved cross-crate splices and budget overruns")
    parser.add_argument("--require-artifacts", action="store_true", help="In --strict mode, also fail if build artifacts are missing")
    parser.add_argument("--json", action="store_true", help="Output JSON summary instead of human-readable text")
    parser.add_argument("--repo-root", type=pathlib.Path, default=pathlib.Path(__file__).resolve().parent.parent)
    parser.add_argument("--installer-dir", type=pathlib.Path, default=None)
    parser.add_argument("--wasm-dir", type=pathlib.Path, default=None)
    parser.add_argument("--dist-dir", type=pathlib.Path, default=None)
    args = parser.parse_args(argv)

    repo_root = args.repo_root.resolve()
    strict = bool(args.strict)

    price_hits = check_price_anchoring(repo_root)
    splices = check_cross_crate_path_splices(repo_root)
    unapproved_splices = [s for s in splices if not s["approved"]]
    loc_report = collect_loc_and_modals(repo_root)
    budget_report = collect_artifact_budgets(repo_root, args.installer_dir, args.wasm_dir, args.dist_dir)

    failures: list[str] = []
    if price_hits:
        failures.append(f"Found {len(price_hits)} forbidden price-anchoring string(s) in public docs.")
    if strict and unapproved_splices:
        failures.append(f"Found {len(unapproved_splices)} unapproved cross-crate #[path = \"...\"] splice(s).")

    for item in budget_report["installers"]:
        if not item["pass"]:
            failures.append(f"Installer exceeds 28 MB budget: {item['file']} ({fmt_si_mb(item['bytes'])})")
    for item in budget_report["wasm"]:
        if not item["pass"]:
            limit = "2 MiB" if item["kind"] == "viewer" else "6 MiB"
            failures.append(f"WASM ({item['kind']}) exceeds {limit} budget: {item['file']} ({fmt_mib(item['bytes'])})")
    for item in budget_report["js_css_bundles"]:
        if not item["pass"]:
            failures.append(f"Gzip JS+CSS exceeds 350 KB budget: {item['dir']} ({fmt_si_kb(item['gzip_bytes'])})")

    if strict and args.require_artifacts:
        if not budget_report["installers"]:
            failures.append("No installer artifacts found (--require-artifacts).")
        if not budget_report["wasm"]:
            failures.append("No WASM artifacts found (--require-artifacts).")
        if not budget_report["js_css_bundles"]:
            failures.append("No built JS+CSS dist bundles found (--require-artifacts).")

    payload = {
        "mode": "strict" if strict else "report",
        "ok": len(failures) == 0,
        "failures": failures,
        "price_anchoring_hits": price_hits,
        "cross_crate_path_splices": {
            "total": len(splices),
            "unapproved": len(unapproved_splices),
            "items": splices,
        },
        "loc_and_modals": loc_report,
        "size_budgets": budget_report,
    }

    if args.json:
        print(json.dumps(payload, indent=2))
        return 0 if payload["ok"] else 1

    print(f"=== BondSmith Expansion Guardrails ({payload['mode'].upper()} MODE) ===")
    print()

    # 1. Price-anchoring check
    if not price_hits:
        print(f"[PASS] Zero price-anchoring strings across {', '.join(POSITIONING_FILES)}")
    else:
        print(f"[FAIL] Found {len(price_hits)} price-anchoring hit(s):")
        for hit in price_hits:
            print(f"       - {hit['file']}:{hit['line']} ({hit['pattern']}): {hit['excerpt']}")

    # 2. Cross-crate #[path = "..."] splices
    if not unapproved_splices:
        print("[PASS] Zero unapproved cross-crate #[path = \"...\"] splices")
    else:
        tag = "FAIL" if strict else "TRACKED"
        note = "enforced in --strict" if not strict else "must be removed after Phase 0A"
        print(f"[{tag}] {len(unapproved_splices)} unapproved cross-crate #[path = \"...\"] splice(s) ({note}):")
        by_file: dict[str, list[dict[str, Any]]] = {}
        for item in unapproved_splices:
            by_file.setdefault(item["file"], []).append(item)
        for fname, items in sorted(by_file.items()):
            print(f"       - {fname}: {len(items)} splice(s) (e.g. L{items[0]['line']} -> {items[0]['target']})")

    # 3. File LOC & modal count
    print()
    print(f"[INFO] Source inventory: {loc_report['total_files']} files, {loc_report['total_loc']:,} LOC "
          f"({loc_report['monolith_count_gt_2500']} file(s) > 2,500 LOC)")
    print(f"[INFO] Desktop modal count (*Modal*.tsx): {loc_report['modal_count']}")
    for modal in loc_report["modals"]:
        print(f"       - {modal['file']} ({modal['loc']:,} LOC)")
    print("[INFO] Top 5 largest source files:")
    for entry in loc_report["top_10_files"][:5]:
        print(f"       - {entry['file']} ({entry['loc']:,} LOC)")

    # 4. Size budgets
    print()
    print("[INFO] Size budgets: Installer <= 28 MB | Full WASM <= 6 MiB | Viewer WASM <= 2 MiB | Gzip JS+CSS <= 350 KB")
    if budget_report["installers"]:
        for item in budget_report["installers"]:
            status = "PASS" if item["pass"] else "FAIL"
            print(f"  [{status}] Installer: {item['file']} = {fmt_si_mb(item['bytes'])} (budget <= 28.00 MB)")
    else:
        print("  [SKIP] Installers: none built in workspace")

    if budget_report["wasm"]:
        for item in budget_report["wasm"]:
            status = "PASS" if item["pass"] else "FAIL"
            limit = "2.00 MiB" if item["kind"] == "viewer" else "6.00 MiB"
            print(
                f"  [{status}] WASM ({item['kind']}): {item['file']} = {fmt_mib(item['bytes'])} "
                f"(gzip {fmt_mib(item['gzip_bytes'])}; budget <= {limit})"
            )
    else:
        print("  [SKIP] WASM binaries: none built in workspace")

    if budget_report["js_css_bundles"]:
        for item in budget_report["js_css_bundles"]:
            status = "PASS" if item["pass"] else "FAIL"
            scope = "initial entry" if item.get("entry_measured") else "all assets"
            extra = (
                f" (all {item['total_chunk_count']} chunks incl. lazy: "
                f"{fmt_si_kb(item['total_all_chunks_gzip_bytes'])} gzip)"
                if item.get("entry_measured") and item.get("total_chunk_count", 0) > item["file_count"]
                else ""
            )
            print(
                f"  [{status}] Frontend JS+CSS ({item['dir']}, {scope}, {item['file_count']} files): "
                f"gzip {fmt_si_kb(item['gzip_bytes'])} / raw {fmt_si_kb(item['raw_bytes'])} "
                f"(budget <= 350.0 KB gzip){extra}"
            )
    else:
        print("  [SKIP] Frontend JS+CSS dist bundles: none built in workspace")

    print()
    if payload["ok"]:
        print(f"RESULT: PASS ({payload['mode']} mode)")
        return 0

    print(f"RESULT: FAIL ({len(failures)} violation(s)):")
    for err in failures:
        print(f"  - {err}")
    return 1


if __name__ == "__main__":
    sys.exit(main())
