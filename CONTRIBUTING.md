# Contributing to BondSmith

Thank you for your interest in contributing to **BondSmith**, part of the **Bio for Humanity** open-source scientific software suite.

## 1. Clean-Room Development Policy & Developer Certificate of Origin (DCO)

BondSmith is developed under a strict **100% clean-room, MIT-licensed** engineering protocol. Every commit **must** include a `Signed-off-by` line (`git commit -s`), certifying both the standard Developer Certificate of Origin (v1.1) and the **BondSmith Clean-Room Certification** below:

```text
Developer Certificate of Origin + BondSmith Clean-Room Certification

By making a contribution to this project, I certify that:

(a) The contribution was created in whole or in part by me and I have the
    right to submit it under the MIT License indicated in the repository; or

(b) The contribution is based upon previous work that, to the best of my
    knowledge, is covered under an appropriate permissive open-source license
    compatible with MIT (see deny.toml) and I have the right under that
    license to submit that work with modifications; or

(c) The contribution was provided directly to me by some other person who
    certified (a), (b), or (c) and I have not modified it.

(d) Clean-Room Originality: My submission is clean-room original work. I have
    never had access to proprietary source code from Revvity Signals,
    PerkinElmer Informatics, CambridgeSoft, or Mestrelab Research, and I have
    not reverse-engineered any proprietary binaries, undocumented file tags,
    or commercial software in violation of any license or EULA.

(e) I understand and agree that this project and the contribution are public
    and that a record of the contribution (including all personal information
    I submit with it, including my sign-off) is maintained indefinitely and
    may be redistributed consistent with this project or the open-source
    license(s) involved.
```

## 2. Hard Legal, License & IP Guardrails

Every pull request is automatically gated by CI (`.github/workflows/ci.yml`):

1. **Strict Permissive Licenses Only (`deny.toml`):**
   - `cargo deny check licenses advisories bans` must pass with **0 errors**.
   - Allowed core licenses: `MIT`, `Apache-2.0`, `BSD-2-Clause`, `BSD-3-Clause`, `ISC`, `Zlib`, `BSL-1.0`, `Unicode-3.0`, `OFL-1.1`.
   - Zero `GPL-*`, `LGPL-*`, `AGPL-*`, `SSPL`, `ODbL`, `LPPL`, or proprietary dependencies are permitted in the core workspace.
2. **Zero Competitor Trademarks or Assets in Code, Presets & UI:**
   - Never use third-party commercial product trademarks or stationery names in crate names, code identifiers, style/keymap presets, or UI strings.
   - Use neutral scientific designations (`Organic Hover Keymap`, `Spectroscopy Keymap`, `ACS Journal Style (14.4 pt)`, `Multi-Scale Spectral Deconvolution`).
   - All icons, layouts, style definitions, and keymaps must be 100% original Bio for Humanity assets derived solely from published scientific guidelines and open specifications.
3. **Permissive Fonts & Clean Data Provenance:**
   - Only metric-exact permissive fonts (`Arimo` Apache-2.0, `Liberation Sans`, `STIX Two`, `Inter`, `JetBrains Mono` SIL OFL 1.1) are bundled in `assets/fonts/`.
   - Core datasets and test fixtures must be strictly CC0 / Public Domain / CC-BY / MIT — never ODbL or academic-EULA-tainted artifacts.
4. **Canonical Styles & Collision-Free Keymaps:**
   - All journal style constants live in `styles/*.toml` (citing official publisher author guidelines).
   - All keyboard bindings live in `keymaps/*.toml` and must pass `cargo test -p chem-model` with zero intra-scope or global shortcut collisions.

## 3. Local Verification Before Opening a PR

```bash
cargo check --workspace
cargo test -p chem-model
cargo deny check licenses advisories bans
```
