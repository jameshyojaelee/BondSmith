import React, { useCallback, useMemo, useState } from "react";
import {
  lookupExportVerifiedOrd,
  type OrdDepositBundleDto,
  type OrdDepositLicenseDto,
  type StoichTableDto,
} from "../ipc/client";
import type { SiCompoundEntry } from "./SupportingInfoModal";

export interface OrdDepositModalProps {
  readonly compounds: readonly SiCompoundEntry[];
  readonly defaultTitle: string;
  readonly defaultDoiUrl?: string;
  readonly stoichTable?: StoichTableDto | null;
}

function downloadJsonFile(data: unknown, fileName: string): void {
  if (typeof document === "undefined" || typeof URL === "undefined") return;
  const blob = new Blob([JSON.stringify(data, null, 2)], { type: "application/json" });
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url;
  a.download = fileName;
  a.style.display = "none";
  document.body.appendChild(a);
  try {
    a.click();
  } finally {
    document.body.removeChild(a);
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }
}

export const OrdDepositModal: React.FC<OrdDepositModalProps> = ({
  compounds,
  defaultTitle,
  defaultDoiUrl = "",
  stoichTable,
}) => {
  const [expanded, setExpanded] = useState(false);
  const [license, setLicense] = useState<OrdDepositLicenseDto>("cc_by_sa_4");
  const [embargoUntilDoi, setEmbargoUntilDoi] = useState(true);
  const [doiInput, setDoiInput] = useState(defaultDoiUrl);
  const [allowEmail, setAllowEmail] = useState(false);
  const [depositorEmail, setDepositorEmail] = useState("");
  const [notes, setNotes] = useState("");
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const [bundle, setBundle] = useState<OrdDepositBundleDto | null>(null);
  const [previewTab, setPreviewTab] = useState<"ord" | "manifest">("ord");

  const reactionSlug = useMemo(() => {
    const clean = (defaultTitle || "bondsmith_rxn")
      .toLowerCase()
      .replace(/[^a-z0-9]+/g, "_")
      .replace(/^_|_$/g, "");
    return `bs_ord_${clean || "study"}`;
  }, [defaultTitle]);

  const buildReactionSmiles = useCallback((): string => {
    const reactants: string[] = [];
    const agents: string[] = [];
    const products: string[] = [];
    if (stoichTable && stoichTable.rows.length > 0) {
      for (const row of stoichTable.rows) {
        const smi = row.smiles?.trim();
        if (!smi) continue;
        if (row.role === "product") products.push(smi);
        else if (row.role === "reactant") reactants.push(smi);
        else agents.push(smi);
      }
    }
    if (reactants.length === 0 && compounds.length > 0) {
      reactants.push(compounds[0]!.smiles?.trim() || "c1ccccc1");
    }
    if (products.length === 0 && compounds.length > 0) {
      products.push(compounds[compounds.length - 1]!.smiles?.trim() || "c1ccccc1");
    }
    return `${reactants.join(".")}>${agents.join(".")}>${products.join(".")}`;
  }, [compounds, stoichTable]);

  const handleExportOrd = useCallback(async () => {
    setBusy(true);
    setError(null);
    try {
      const primaryComp = compounds[compounds.length - 1] ?? compounds[0];
      const rawHash = primaryComp?.completeness.rawFidSha256?.trim() ?? "";
      const validSha = /^[0-9a-fA-F]{64}$/.test(rawHash) ? rawHash : null;

      const res = await lookupExportVerifiedOrd({
        reaction_id: reactionSlug,
        title: defaultTitle || "Verified BondSmith Reaction Deposit",
        reaction_smiles: buildReactionSmiles(),
        conditions_json: JSON.stringify({
          atmosphere: "N2",
          solvent: primaryComp?.completeness.solvent ?? null,
        }),
        yield_pct: stoichTable?.yield_pct ?? null,
        nmredata_sha256: validSha,
        hrms_verified: Boolean(primaryComp?.completeness.hasHrms),
        doi_or_preprint: (doiInput || defaultDoiUrl).trim() || null,
        depositor_license: license,
        embargo_until_doi: embargoUntilDoi,
        allow_depositor_email: allowEmail,
        depositor_email: depositorEmail.trim() || null,
        notes: notes.trim() || null,
      });
      setBundle(res);
    } catch (err) {
      setError(err instanceof Error ? err.message : String(err));
    } finally {
      setBusy(false);
    }
  }, [
    allowEmail,
    buildReactionSmiles,
    compounds,
    defaultDoiUrl,
    defaultTitle,
    depositorEmail,
    doiInput,
    embargoUntilDoi,
    license,
    notes,
    reactionSlug,
    stoichTable?.yield_pct,
  ]);

  return (
    <section
      className="bs-si-section"
      aria-label="Export Verified ORD Deposit"
      style={{
        border: "1px solid var(--border-subtle)",
        borderRadius: 9,
        padding: "10px 12px",
        background: "var(--bg-panel)",
      }}
    >
      <div
        style={{
          display: "flex",
          alignItems: "center",
          justifyContent: "space-between",
          gap: 8,
        }}
      >
        <div>
          <div style={{ fontWeight: 700, fontSize: 12 }}>
            Export Verified ORD Deposit (CC BY-SA / CC0) + NMReData
          </div>
          <div style={{ fontSize: 10.5, color: "var(--ink-secondary)" }}>
            PII-scrubbed ORD Reaction v0.3 JSON &amp; SHA-256 NMReData manifest with optional DOI embargo.
          </div>
        </div>
        <button
          type="button"
          className="secondary-btn"
          style={{ whiteSpace: "nowrap" }}
          onClick={() => setExpanded((v) => !v)}
          aria-expanded={expanded}
        >
          {expanded ? "Hide ORD Exporter" : "Configure ORD Deposit"}
        </button>
      </div>

      {expanded && (
        <div style={{ display: "flex", flexDirection: "column", gap: 8, marginTop: 10 }}>
          <div style={{ display: "flex", flexWrap: "wrap", gap: 10, alignItems: "center" }}>
            <div role="radiogroup" aria-label="ORD deposit license" style={{ display: "flex", gap: 6 }}>
              <button
                type="button"
                role="radio"
                aria-checked={license === "cc_by_sa_4"}
                className={license === "cc_by_sa_4" ? "primary-btn" : "secondary-btn"}
                style={{ fontSize: 11, padding: "4px 9px" }}
                onClick={() => setLicense("cc_by_sa_4")}
              >
                CC BY-SA 4.0
              </button>
              <button
                type="button"
                role="radio"
                aria-checked={license === "cc0"}
                className={license === "cc0" ? "primary-btn" : "secondary-btn"}
                style={{ fontSize: 11, padding: "4px 9px" }}
                onClick={() => setLicense("cc0")}
              >
                CC0-1.0 (Public Domain)
              </button>
            </div>

            <label style={{ display: "inline-flex", alignItems: "center", gap: 6, fontSize: 11.5 }}>
              <input
                type="checkbox"
                checked={embargoUntilDoi}
                onChange={(e) => setEmbargoUntilDoi(e.target.checked)}
              />
              <span>
                <strong>Embargo until DOI published</strong>
              </span>
            </label>
          </div>

          <div style={{ display: "grid", gridTemplateColumns: "1fr 1fr", gap: 8 }}>
            <label style={{ display: "flex", flexDirection: "column", gap: 3, fontSize: 10.5 }}>
              <span style={{ color: "var(--ink-secondary)" }}>DOI / Preprint (lifts embargo when set)</span>
              <input
                type="text"
                className="bs-si-input"
                value={doiInput}
                onChange={(e) => setDoiInput(e.target.value)}
                placeholder="10.1021/jacs.xxxxxx or ChemRxiv DOI"
              />
            </label>

            <label style={{ display: "flex", flexDirection: "column", gap: 3, fontSize: 10.5 }}>
              <span style={{ color: "var(--ink-secondary)" }}>Procedure / Deposit Notes (auto-scrubbed)</span>
              <input
                type="text"
                className="bs-si-input"
                value={notes}
                onChange={(e) => setNotes(e.target.value)}
                placeholder="Local paths & stray IDs are automatically redacted"
              />
            </label>
          </div>

          <div style={{ display: "flex", alignItems: "center", gap: 10, flexWrap: "wrap" }}>
            <label style={{ display: "inline-flex", alignItems: "center", gap: 5, fontSize: 11 }}>
              <input
                type="checkbox"
                checked={allowEmail}
                onChange={(e) => setAllowEmail(e.target.checked)}
              />
              <span>Opt-in depositor email in ORD provenance</span>
            </label>
            {allowEmail && (
              <input
                type="email"
                className="bs-si-input"
                style={{ maxWidth: 240 }}
                value={depositorEmail}
                onChange={(e) => setDepositorEmail(e.target.value)}
                placeholder="chemist@university.edu"
              />
            )}
            <button
              type="button"
              className="primary-btn"
              style={{ marginLeft: "auto" }}
              disabled={busy || compounds.length === 0}
              onClick={() => void handleExportOrd()}
            >
              {busy ? "Generating ORD Bundle…" : "Generate Verified ORD Deposit"}
            </button>
          </div>

          {error && (
            <div role="alert" style={{ color: "#dc2626", fontSize: 11, fontWeight: 600 }}>
              ✕ {error}
            </div>
          )}

          {bundle && (
            <div
              style={{
                border: "1px solid var(--border-strong)",
                borderRadius: 8,
                padding: 9,
                background: "var(--bg-elevated)",
                display: "flex",
                flexDirection: "column",
                gap: 6,
              }}
            >
              <div
                style={{
                  display: "flex",
                  alignItems: "center",
                  justifyContent: "space-between",
                  flexWrap: "wrap",
                  gap: 6,
                }}
              >
                <span style={{ fontWeight: 700, fontSize: 11.5 }}>
                  {bundle.ready_for_public_submission
                    ? "✓ Ready for Public ORD Submission"
                    : "⏳ Embargoed — Held Locally Until DOI Published"}
                </span>
                <span className="mono" style={{ fontSize: 10, color: "var(--ink-secondary)" }}>
                  {bundle.schema_version} ·{" "}
                  {bundle.depositor_license === "cc0" ? "CC0-1.0" : "CC-BY-SA-4.0"}
                </span>
              </div>

              <div className="mono" style={{ fontSize: 10, color: "var(--ink-secondary)", lineHeight: 1.5 }}>
                ORD SHA-256: {bundle.ord_json_sha256.slice(0, 24)}… · Manifest:{" "}
                {bundle.manifest_sha256.slice(0, 24)}…
              </div>

              {bundle.pii_redactions_applied.length > 0 && (
                <div style={{ fontSize: 10.5, color: "#b45309" }}>
                  PII scrubber applied ({bundle.pii_redactions_applied.length}):{" "}
                  {bundle.pii_redactions_applied.join(", ")}
                </div>
              )}

              <div style={{ display: "flex", alignItems: "center", gap: 6, flexWrap: "wrap" }}>
                <button
                  type="button"
                  className={previewTab === "ord" ? "primary-btn" : "secondary-btn"}
                  style={{ fontSize: 10.5, padding: "3px 8px" }}
                  onClick={() => setPreviewTab("ord")}
                >
                  ORD Reaction JSON
                </button>
                <button
                  type="button"
                  className={previewTab === "manifest" ? "primary-btn" : "secondary-btn"}
                  style={{ fontSize: 10.5, padding: "3px 8px" }}
                  onClick={() => setPreviewTab("manifest")}
                >
                  NMReData Manifest
                </button>
                <button
                  type="button"
                  className="secondary-btn"
                  style={{ fontSize: 10.5, padding: "3px 8px", marginLeft: "auto" }}
                  onClick={() => downloadJsonFile(bundle.ord_reaction_json, `${bundle.reaction_id}.ord.json`)}
                >
                  Download ORD JSON
                </button>
                <button
                  type="button"
                  className="secondary-btn"
                  style={{ fontSize: 10.5, padding: "3px 8px" }}
                  onClick={() =>
                    downloadJsonFile(
                      bundle.nmredata_manifest_json,
                      `${bundle.reaction_id}.nmredata.manifest.json`,
                    )
                  }
                >
                  Download Manifest
                </button>
              </div>

              <pre
                className="mono"
                style={{
                  margin: 0,
                  maxHeight: 170,
                  overflow: "auto",
                  fontSize: 10,
                  padding: 8,
                  borderRadius: 6,
                  background: "var(--bg-panel)",
                  border: "1px solid var(--border-subtle)",
                }}
              >
                {JSON.stringify(
                  previewTab === "ord" ? bundle.ord_reaction_json : bundle.nmredata_manifest_json,
                  null,
                  2,
                )}
              </pre>
            </div>
          )}
        </div>
      )}
    </section>
  );
};

export default OrdDepositModal;
