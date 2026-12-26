# Security Policy

## Supported Versions

Security fixes are provided for the latest minor release line of BondSmith.

| Version | Supported |
| :--- | :--- |
| `1.2.x` (latest) | Yes |
| `< 1.2.0` | No |

## Reporting a Vulnerability

Please report suspected security vulnerabilities privately rather than opening a public GitHub issue.

1. **Preferred channel:** Submit a private report through GitHub Security Advisories at:
   `https://github.com/jameshyojaelee/BondSmith/security/advisories/new`
2. **Direct maintainer contact:** If you cannot use GitHub Security Advisories, contact the repository maintainer via the contact information listed on the GitHub profile `https://github.com/jameshyojaelee` with the subject prefix `[BondSmith Security]`.

Please include:
- A clear description of the vulnerability and its potential impact.
- Minimal steps to reproduce (or a sanitized proof-of-concept file/command).
- Affected BondSmith version, operating system, and build/installer type.

## Scope

In-scope components include:
- Desktop and mobile Tauri host security boundaries (IPC permissions, OSI Vault path confinement, host picker grants, and update verification).
- Core Rust parsers and archive handlers (`.chem`, `.chemz`, `.cdx`, `.cdxml`, `.mol`, `.sdf`, Bruker/JCAMP-DX/Varian/CSV NMR inputs).
- The local `bondsmith-mcp` stdio server and loopback Live Canvas Bridge.
- The native `libchem_rdkit` C ABI bridge and release/installer integrity checks.

Out of scope:
- Issues originating solely in user-configured external AI providers or third-party APIs.
- Attacks requiring prior local code execution or compromise of the host operating system outside BondSmith's security boundary.

## Response Targets

- **Acknowledgment:** Within 72 hours of receiving a report.
- **Initial triage and severity assessment:** Within 7 days.
- **Remediation and coordinated disclosure:** Target 30 to 90 days depending on severity and complexity. We will coordinate disclosure timing with the reporter and credit reporters who wish to be acknowledged.
