# Regenerating BondSmith Guide & Showcase Assets (`paclitaxel-studio.png` & `og-card.png`)

This document records the asset audit of `docs/site/guide/assets/paclitaxel-studio.png` (and related poster PNGs) performed during Wave 3 (`W3-2-SITE-PROOF-AND-GUIDE`), along with the exact source coordinates and regeneration procedure.

## 1. Asset Audit Findings

| Asset Path | Dimensions / Format | `OHO` Label Collision Status | Legacy Copy Status | Notes |
|---|---|---|---|---|
| `docs/site/guide/assets/paclitaxel-studio.png` | `1920 × 1080`, 8-bit RGB PNG | **STALE — `OHO` COLLISION PRESENT** (C1-OH rendered LTR `OH` colliding with C2-benzoate `O`) | **STALE** — rasterized `"No $5,000 annual seats. No license servers."` and `v0.4.0` footer | Static raster PNG; no `.svg`/`.json` source under `docs/`. Must stay byte-identical to `apps/desktop/public/guide/assets/paclitaxel-studio.png` per `.github/workflows/ci.yml`. |
| `docs/site/og-card.png` | `1200 × 630`, 8-bit RGB PNG | **FIXED** (`HO` flipped RTL with clean gap) | **STALE** — rasterized `"No $5,000 annual seats. No license servers."` | Static social card referenced by `<meta property="og:image">` across `docs/site/`. |
| `assets/bondsmith-commercial-poster.png` | `1920 × 1080`, 8-bit RGB PNG | **FIXED** (`HO` flipped RTL with clean gap) | **STALE** — rasterized `"No $5,000 annual seats. No license servers."` | Referenced by `README.md` (`prefers-reduced-motion`). |

### Why `docs/site/guide/assets/paclitaxel-studio.png` Was Not Edited Directly in Wave 3
1. It is a pre-rendered static raster PNG with no vector/script source under `docs/`.
2. `.github/workflows/ci.yml` (`clean-room-ip-gate` → **Verify web and desktop guide parity**) runs `diff -rq docs/site/guide apps/desktop/public/guide`. Modifying `docs/site/guide/assets/paclitaxel-studio.png` without running `scripts/sync-guide.sh` (which writes to `apps/desktop/public/guide/`) would break CI guide parity.

## 2. Exact Root Cause & Verified Rust Layout Fix

The `OHO` collision in the `v0.4.0` render of Paclitaxel (`C47H51NO14`, 62 heavy atoms, 11 stereocenters) occurred between:
- **C1–OH** (`AtomId(60)`): exact CoordGen ACS 14.4 pt anchor at `(25.2444, -6.7626)`
- **C2–benzoate O** (`AtomId(28)`): exact CoordGen ACS 14.4 pt anchor at `(40.5408, -5.2303)`

This defect is **already fixed** in `crates/chem-layout` and covered by a deterministic regression test in `crates/chem-layout/tests/organic_rendering_regressions.rs`:
- Fixture: `build_paclitaxel_fixture("acs_journal_14_4pt")` (lines 38–150)
- Regression test: `paclitaxel_eliminates_oho_collision_with_clean_label_spacing` (lines 768–845)
  - Verifies `count_bond_label_overlaps() == 0`
  - Verifies `count_label_label_overlaps(MIN_LABEL_CLEARANCE_PT) == 0`
  - Verifies C1–OH flips to RTL `HO` (`tight_ink.min_x < 19.0`) with **≥ 5.0 pt** clearance from C2–benzoate `O`.

Verify the pure-Rust layout invariant at any time:

```bash
cargo test -p chem-layout --test organic_rendering_regressions \
  paclitaxel_eliminates_oho_collision_with_clean_label_spacing -- --nocapture
```

## 3. Clean Regeneration Procedure (Post-Wave-2 Integration Gate)

When regenerating the showcase posters on a desktop/CI host with the updated `chem-render` stack:

1. **Render clean Paclitaxel vector plate** from `build_paclitaxel_fixture("acs_journal_14_4pt")` using `chem_render::render_svg` (Obsidian Dark `#0c0d10` canvas, `#f4f6f8` bonds/labels, verified RTL `HO` at `AtomId(60)` with ≥ 5.0 pt clearance from `AtomId(28)`).
2. **Replace legacy rasterized copy** on the left poster column (remove `"No $5,000 annual seats. No license servers."` and `v0.4.0` per `ADV-6`):
   - Headline: `From Bruker folder to JACS SI in 90 seconds.` (or `Open software for modern chemistry.`)
   - Subtitle: `Native chemical drawing, 1D/2D NMR, and pre-submission verification — offline & MIT.`
   - Footer metadata: `OPEN SCIENCE INFRA / CHEMISTRY / v1.2`
3. **Export raster outputs at exact target dimensions:**
   - `docs/site/guide/assets/paclitaxel-studio.png` (`1920 × 1080`, PNG)
   - `docs/site/og-card.png` (`1200 × 630`, PNG)
   - `assets/bondsmith-commercial-poster.png` (`1920 × 1080`, PNG)
4. **Sync web and desktop Guide Book copies and verify CI parity:**

```bash
./scripts/sync-guide.sh
diff -rq docs/site/guide apps/desktop/public/guide
python3 scripts/check_expansion_guardrails.py --report
```
