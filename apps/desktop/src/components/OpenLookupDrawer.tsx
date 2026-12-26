import React, { useCallback, useEffect, useLayoutEffect, useMemo, useState } from "react";
import {
  lookupBlurReactionPreview,
  lookupCompoundNovelty,
  lookupGetStatus,
  lookupReactionPrecedents,
  lookupReferenceNmr,
  type BlurredReactionPreviewDto,
  type CompoundLookupResponseDto,
  type DataLicenseDto,
  type GreenSolventRatingDto,
  type LitNmrOverlaySpecDto,
  type LookupPrivacyModeDto,
  type LookupStatusDto,
  type ReactionLookupResponseDto,
  type RuntimeCapabilities,
  type StoichiometryTransferPayloadDto,
  type TransformationClusterCardDto,
} from "../ipc/client";
import { ResizeHandle } from "./ResizeHandle";

export type OpenLookupMode = "reactions" | "compound";

export interface OpenLookupInitialContext {
  readonly seq: number;
  readonly mode: OpenLookupMode;
  readonly reactionSmiles?: string;
  readonly reactantSmiles?: string;
  readonly productSmiles?: string;
  readonly transformationHint?: string;
  readonly compoundName?: string;
  readonly smiles?: string;
  readonly inchikey?: string;
  readonly activeNucleus?: string;
  readonly activeSolvent?: string;
}

export interface OpenLookupDrawerProps {
  readonly open: boolean;
  readonly onClose: () => void;
  readonly initialContext?: OpenLookupInitialContext | null;
  readonly capabilities?: RuntimeCapabilities;
  readonly activeCompoundName?: string;
  readonly activeSmiles?: string;
  readonly activeInchiKey?: string;
  readonly activeNucleus?: string;
  readonly activeSolvent?: string;
  readonly onSendToStoichiometry: (payload: StoichiometryTransferPayloadDto) => void;
  readonly onOverlayLitNmr: (spec: LitNmrOverlaySpecDto) => void;
  readonly onToast: (kind: "ok" | "info" | "error", text: string) => void;
  readonly widthPx?: number;
  readonly onResizeWidth?: (nextPx: number) => void;
  readonly resizable?: boolean;
}

const DRAWER_STYLE_ID = "bondsmith-open-lookup-drawer-styles";

const DRAWER_STYLES = `
.bs-lookup-drawer {
  position: fixed;
  top: var(--titlebar-h, 40px);
  right: 0;
  bottom: var(--statusbar-h, 24px);
  width: 440px;
  max-width: 94vw;
  z-index: 44;
  display: flex;
  flex-direction: column;
  background: var(--bg-elevated);
  border-left: 1px solid var(--border-strong);
  box-shadow: -12px 0 32px rgba(var(--shadow-rgb), 0.16);
  color: var(--ink-primary);
  font-size: 12px;
}
.bs-lookup-head {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 8px;
  padding: 10px 12px 8px;
  border-bottom: 1px solid var(--border-subtle);
}
.bs-lookup-title-row {
  display: flex;
  align-items: center;
  gap: 7px;
  min-width: 0;
}
.bs-lookup-title {
  font-size: 13px;
  font-weight: 700;
  letter-spacing: -0.01em;
}
.bs-lookup-privacy-bar {
  padding: 8px 12px;
  background: var(--bg-panel);
  border-bottom: 1px solid var(--border-subtle);
  display: flex;
  flex-direction: column;
  gap: 6px;
}
.bs-lookup-shield-row {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 6px;
  flex-wrap: wrap;
}
.bs-lookup-shield-label {
  font-size: 10.5px;
  font-weight: 700;
  text-transform: uppercase;
  letter-spacing: 0.04em;
  color: var(--ink-secondary);
}
.bs-lookup-pill-group {
  display: grid;
  grid-template-columns: repeat(3, minmax(0, 1fr));
  gap: 4px;
}
.bs-lookup-mode-pill {
  border: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
  color: var(--ink-secondary);
  border-radius: 6px;
  padding: 4px 5px;
  font-size: 10px;
  font-weight: 600;
  line-height: 1.25;
  text-align: center;
  cursor: pointer;
  transition: border-color 120ms ease, background 120ms ease, color 120ms ease;
}
.bs-lookup-mode-pill:hover:not(:disabled) {
  border-color: var(--border-strong);
  color: var(--ink-primary);
}
.bs-lookup-mode-pill.is-active {
  border-color: var(--accent);
  background: color-mix(in srgb, var(--accent) 12%, var(--bg-elevated));
  color: var(--ink-primary);
}
.bs-lookup-mode-pill:disabled {
  opacity: 0.45;
  cursor: not-allowed;
}
.bs-lookup-shard-strip {
  display: flex;
  flex-wrap: wrap;
  gap: 4px;
}
.bs-lookup-shard-chip {
  display: inline-flex;
  align-items: center;
  gap: 3px;
  padding: 2px 6px;
  border-radius: 999px;
  font-size: 9.5px;
  font-family: var(--font-mono);
  border: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
  color: var(--ink-secondary);
}
.bs-lookup-shard-chip.is-sa {
  border-color: rgba(217, 119, 6, 0.42);
  color: #b45309;
}
[data-theme="dark"] .bs-lookup-shard-chip.is-sa {
  color: #fbbf24;
}
.bs-lookup-shard-chip.is-clean {
  border-color: rgba(15, 118, 110, 0.36);
  color: #0f766e;
}
[data-theme="dark"] .bs-lookup-shard-chip.is-clean {
  color: #5eead4;
}
.bs-lookup-tabs {
  display: grid;
  grid-template-columns: 1fr 1fr;
  gap: 6px;
  padding: 8px 12px;
  border-bottom: 1px solid var(--border-subtle);
}
.bs-lookup-tab {
  border: 1px solid var(--border-subtle);
  background: var(--bg-panel);
  color: var(--ink-secondary);
  border-radius: 7px;
  padding: 6px 8px;
  font-size: 11.5px;
  font-weight: 600;
  cursor: pointer;
}
.bs-lookup-tab.is-active {
  border-color: var(--accent);
  background: color-mix(in srgb, var(--accent) 14%, var(--bg-elevated));
  color: var(--ink-primary);
}
.bs-lookup-body {
  flex: 1 1 auto;
  overflow-y: auto;
  padding: 10px 12px 16px;
  display: flex;
  flex-direction: column;
  gap: 10px;
}
.bs-lookup-form {
  display: flex;
  flex-direction: column;
  gap: 6px;
  padding: 9px;
  border-radius: 8px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-panel);
}
.bs-lookup-input-row {
  display: flex;
  gap: 6px;
  align-items: center;
}
.bs-lookup-input {
  flex: 1 1 auto;
  min-width: 0;
  border: 1px solid var(--border-strong);
  background: var(--bg-elevated);
  color: var(--ink-primary);
  border-radius: 6px;
  padding: 5px 8px;
  font-size: 11.5px;
  font-family: var(--font-mono);
}
.bs-lookup-filters {
  display: flex;
  flex-wrap: wrap;
  align-items: center;
  gap: 8px;
  font-size: 10.5px;
  color: var(--ink-secondary);
}
.bs-lookup-blur-box {
  border: 1px solid rgba(37, 99, 235, 0.36);
  background: color-mix(in srgb, #2563eb 7%, var(--bg-elevated));
  border-radius: 8px;
  padding: 8px 10px;
  display: flex;
  flex-direction: column;
  gap: 5px;
}
.bs-lookup-blur-code {
  font-family: var(--font-mono);
  font-size: 10px;
  padding: 4px 6px;
  border-radius: 5px;
  background: var(--bg-panel);
  border: 1px solid var(--border-subtle);
  word-break: break-all;
}
.bs-lookup-scale-tabs {
  display: flex;
  gap: 5px;
  flex-wrap: wrap;
}
.bs-lookup-scale-tab {
  border: 1px solid var(--border-subtle);
  background: var(--bg-panel);
  color: var(--ink-secondary);
  border-radius: 999px;
  padding: 3px 9px;
  font-size: 10.5px;
  font-weight: 600;
  cursor: pointer;
}
.bs-lookup-scale-tab.is-active {
  border-color: var(--accent);
  color: var(--ink-primary);
  background: color-mix(in srgb, var(--accent) 12%, var(--bg-elevated));
}
.bs-lookup-card {
  border: 1px solid var(--border-subtle);
  background: var(--bg-panel);
  border-radius: 8px;
  padding: 9px 10px;
  display: flex;
  flex-direction: column;
  gap: 6px;
}
.bs-lookup-card-head {
  display: flex;
  align-items: flex-start;
  justify-content: space-between;
  gap: 8px;
}
.bs-lookup-card-title {
  font-size: 12px;
  font-weight: 700;
  color: var(--ink-primary);
  line-height: 1.3;
}
.bs-lookup-yield-badge {
  font-family: var(--font-mono);
  font-size: 11px;
  font-weight: 700;
  padding: 2px 7px;
  border-radius: 6px;
  background: rgba(15, 118, 110, 0.14);
  color: #0f766e;
  white-space: nowrap;
}
[data-theme="dark"] .bs-lookup-yield-badge {
  color: #5eead4;
}
.bs-lookup-badge-row {
  display: flex;
  flex-wrap: wrap;
  gap: 4px;
  align-items: center;
}
.bs-lookup-badge {
  font-size: 9.5px;
  font-weight: 600;
  font-family: var(--font-mono);
  padding: 2px 6px;
  border-radius: 4px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
  color: var(--ink-secondary);
}
.bs-lookup-badge.is-green {
  border-color: rgba(16, 185, 129, 0.42);
  color: #047857;
  background: rgba(16, 185, 129, 0.1);
}
[data-theme="dark"] .bs-lookup-badge.is-green {
  color: #6ee7b7;
}
.bs-lookup-badge.is-amber {
  border-color: rgba(217, 119, 6, 0.42);
  color: #b45309;
  background: rgba(217, 119, 6, 0.1);
}
[data-theme="dark"] .bs-lookup-badge.is-amber {
  color: #fcd34d;
}
.bs-lookup-badge.is-red {
  border-color: rgba(220, 38, 38, 0.42);
  color: #b91c1c;
  background: rgba(220, 38, 38, 0.1);
}
[data-theme="dark"] .bs-lookup-badge.is-red {
  color: #fca5a5;
}
.bs-lookup-meta-line {
  font-size: 10.5px;
  color: var(--ink-secondary);
  line-height: 1.4;
}
.bs-lookup-lit-strip {
  border: 1px dashed var(--border-strong);
  border-radius: 8px;
  padding: 8px 10px;
  display: flex;
  flex-direction: column;
  gap: 5px;
  background: var(--bg-elevated);
}
.bs-lookup-lit-item {
  display: flex;
  flex-direction: column;
  gap: 2px;
  padding-top: 4px;
  border-top: 1px solid var(--border-subtle);
}
.bs-lookup-lit-item:first-of-type {
  border-top: none;
  padding-top: 0;
}
.bs-lookup-link {
  color: var(--accent);
  text-decoration: none;
  font-weight: 600;
  font-size: 10.5px;
}
.bs-lookup-link:hover {
  text-decoration: underline;
}
.bs-lookup-empty {
  padding: 16px 12px;
  text-align: center;
  border: 1px dashed var(--border-subtle);
  border-radius: 8px;
  color: var(--ink-secondary);
  font-size: 11px;
  line-height: 1.5;
}
.bs-lookup-stat-grid {
  display: grid;
  grid-template-columns: repeat(3, minmax(0, 1fr));
  gap: 6px;
}
.bs-lookup-stat {
  border: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
  border-radius: 6px;
  padding: 6px 8px;
  display: flex;
  flex-direction: column;
  gap: 2px;
}
.bs-lookup-stat-k {
  font-size: 9.5px;
  color: var(--ink-secondary);
  text-transform: uppercase;
  letter-spacing: 0.04em;
}
.bs-lookup-stat-v {
  font-family: var(--font-mono);
  font-size: 13px;
  font-weight: 700;
}
`;

function ensureDrawerStyles(): void {
  if (typeof document === "undefined") return;
  if (document.getElementById(DRAWER_STYLE_ID)) return;
  const style = document.createElement("style");
  style.id = DRAWER_STYLE_ID;
  style.textContent = DRAWER_STYLES;
  document.head.appendChild(style);
}

function formatLicenseBadge(lic: DataLicenseDto): string {
  switch (lic) {
    case "cc0":
      return "CC0-1.0";
    case "us_gov_public_domain":
      return "US-Gov-PD";
    case "cc_by4":
      return "CC BY 4.0";
    case "cc_by_sa3":
      return "CC BY-SA 3.0";
    case "cc_by_sa4":
      return "CC BY-SA 4.0";
    default:
      return String(lic).toUpperCase();
  }
}

function greenSolventMeta(rating: GreenSolventRatingDto): { label: string; cls: string } {
  switch (rating) {
    case "recommended":
      return { label: "ACS Green: Recommended", cls: "is-green" };
    case "problematic":
      return { label: "ACS Solvent: Problematic", cls: "is-amber" };
    case "hazardous":
      return { label: "ACS Solvent: Hazardous", cls: "is-red" };
    case "highly_hazardous":
      return { label: "ACS Solvent: Highly Hazardous", cls: "is-red" };
    default:
      return { label: "ACS Solvent: Unrated", cls: "" };
  }
}

function splitReactionSmiles(raw: string): { reactant: string; product: string } | null {
  const parts = raw.split(">>");
  if (parts.length !== 2) return null;
  const r = parts[0]!.trim();
  const p = parts[1]!.trim();
  if (!r || !p) return null;
  return { reactant: r, product: p };
}

export const OpenLookupDrawer: React.FC<OpenLookupDrawerProps> = ({
  open,
  onClose,
  initialContext,
  capabilities,
  activeCompoundName,
  activeSmiles,
  activeInchiKey,
  activeNucleus,
  activeSolvent,
  onSendToStoichiometry,
  onOverlayLitNmr,
  onToast,
  widthPx = 440,
  onResizeWidth,
  resizable = false,
}) => {
  const [mode, setMode] = useState<OpenLookupMode>("reactions");
  const [status, setStatus] = useState<LookupStatusDto | null>(null);
  const [privacyMode, setPrivacyMode] = useState<LookupPrivacyModeDto>("strict_offline");

  // Reaction search state
  const [rxnQuery, setRxnQuery] = useState<string>("");
  const [transformationClass, setTransformationClass] = useState<string>("");
  const [greenOnly, setGreenOnly] = useState<boolean>(false);
  const [maxTempC, setMaxTempC] = useState<string>("");
  const [metalFilter, setMetalFilter] = useState<string>("");
  const [scaleTab, setScaleTab] = useState<"flask" | "hte">("flask");
  const [showProphetic, setShowProphetic] = useState<boolean>(false);
  const [blurPreview, setBlurPreview] = useState<BlurredReactionPreviewDto | null>(null);
  const [blurApproved, setBlurApproved] = useState<boolean>(false);
  const [rxnBusy, setRxnBusy] = useState<boolean>(false);
  const [rxnResult, setRxnResult] = useState<ReactionLookupResponseDto | null>(null);
  const [rxnError, setRxnError] = useState<string | null>(null);

  // Compound novelty & Reference NMR state
  const [compoundQuery, setCompoundQuery] = useState<string>("");
  const [compoundInchiKey, setCompoundInchiKey] = useState<string>("");
  const [compoundBusy, setCompoundBusy] = useState<boolean>(false);
  const [compoundResult, setCompoundResult] = useState<CompoundLookupResponseDto | null>(null);
  const [nmrOverlays, setNmrOverlays] = useState<readonly LitNmrOverlaySpecDto[]>([]);
  const [compoundError, setCompoundError] = useState<string | null>(null);

  useLayoutEffect(() => {
    ensureDrawerStyles();
  }, []);

  // Load shard & privacy status when drawer opens
  useEffect(() => {
    if (!open) return;
    let cancelled = false;
    void lookupGetStatus()
      .then((st) => {
        if (cancelled) return;
        setStatus(st);
        if (st.zero_egress_locked) {
          setPrivacyMode("strict_offline");
        } else {
          setPrivacyMode(st.privacy_mode);
        }
      })
      .catch(() => {
        if (!cancelled) setStatus(null);
      });
    return () => {
      cancelled = true;
    };
  }, [open]);

  const runReactionSearch = useCallback(
    async (opts?: {
      rxnSmiles?: string;
      tClass?: string;
      blurredCenter?: string | null;
      modeOverride?: LookupPrivacyModeDto;
    }) => {
      const effectiveRxn = (opts?.rxnSmiles ?? rxnQuery).trim();
      const effectiveClass = (opts?.tClass ?? transformationClass).trim();
      const effectivePrivacy = opts?.modeOverride ?? privacyMode;

      // When k-anonymity + Reaction-Center Blur is active with a full reaction SMILES,
      // generate the Visual Stub Preview first unless already approved.
      if (
        effectivePrivacy === "k_anonymity_and_blurred" &&
        effectiveRxn.includes(">>") &&
        !opts?.blurredCenter &&
        !blurApproved
      ) {
        const split = splitReactionSmiles(effectiveRxn);
        if (split) {
          setRxnBusy(true);
          setRxnError(null);
          try {
            const preview = await lookupBlurReactionPreview({
              reactant_smiles: split.reactant,
              product_smiles: split.product,
              radius_bonds: 2,
            });
            setBlurPreview(preview);
            setRxnBusy(false);
            return;
          } catch (err) {
            setRxnError(err instanceof Error ? err.message : String(err));
            setRxnBusy(false);
            return;
          }
        }
      }

      setRxnBusy(true);
      setRxnError(null);
      try {
        const parsedMaxTemp = maxTempC.trim() ? Number(maxTempC) : null;
        const effectiveBlurred =
          effectivePrivacy === "k_anonymity_and_blurred"
            ? opts?.blurredCenter ?? blurPreview?.blurred_reaction_smiles ?? null
            : null;
        const res = await lookupReactionPrecedents({
          transformation_class: effectiveClass || null,
          reaction_smiles: effectiveBlurred ? null : effectiveRxn || null,
          blurred_center_smiles: effectiveBlurred,
          use_blurred_center: effectivePrivacy === "k_anonymity_and_blurred",
          exclude_prophetic: !showProphetic,
          green_solvent_only: greenOnly,
          max_temp_c: parsedMaxTemp !== null && Number.isFinite(parsedMaxTemp) ? parsedMaxTemp : null,
          metal_filter: metalFilter.trim() || null,
          include_share_alike_shards: true,
          limit_clusters: 24,
          privacy_mode: effectivePrivacy,
        });
        setRxnResult(res);
      } catch (err) {
        setRxnError(err instanceof Error ? err.message : String(err));
      } finally {
        setRxnBusy(false);
      }
    },
    [
      blurApproved,
      blurPreview?.blurred_reaction_smiles,
      greenOnly,
      maxTempC,
      metalFilter,
      privacyMode,
      rxnQuery,
      showProphetic,
      transformationClass,
    ],
  );

  const runCompoundSearch = useCallback(
    async (opts?: { nameOrSmiles?: string; inchikey?: string }) => {
      const qText = (opts?.nameOrSmiles ?? compoundQuery).trim();
      const ik = (opts?.inchikey ?? compoundInchiKey).trim();
      setCompoundBusy(true);
      setCompoundError(null);
      try {
        const looksLikeSmiles = /[=#@\[\]()\\/]/.test(qText) && !/\s/.test(qText);
        const [compRes, nmrRes] = await Promise.all([
          lookupCompoundNovelty({
            inchikey: ik || null,
            smiles: looksLikeSmiles ? qText : activeSmiles || null,
            name: !looksLikeSmiles ? qText || activeCompoundName || null : activeCompoundName || null,
            include_connectivity_layer_matches: true,
            include_byoc: true,
            include_chembl_share_alike: true,
            privacy_mode: privacyMode,
          }),
          lookupReferenceNmr({
            inchikey: ik || null,
            compound_name: !looksLikeSmiles ? qText || activeCompoundName || null : activeCompoundName || null,
            nucleus: activeNucleus === "13C" ? "13C" : activeNucleus === "1H" ? "1H" : null,
            solvent: activeSolvent || null,
            limit: 12,
          }),
        ]);
        setCompoundResult(compRes);
        setNmrOverlays(nmrRes.overlays);
      } catch (err) {
        setCompoundError(err instanceof Error ? err.message : String(err));
      } finally {
        setCompoundBusy(false);
      }
    },
    [activeCompoundName, activeNucleus, activeSmiles, activeSolvent, compoundInchiKey, compoundQuery, privacyMode],
  );

  // Sync context when opened from DrawCanvas right-click or Mod+Shift+F
  useEffect(() => {
    if (!open || !initialContext) return;
    setMode(initialContext.mode);
    setBlurPreview(null);
    setBlurApproved(false);

    if (initialContext.mode === "reactions") {
      const nextRxn =
        initialContext.reactionSmiles ||
        (initialContext.reactantSmiles && initialContext.productSmiles
          ? `${initialContext.reactantSmiles}>>${initialContext.productSmiles}`
          : "");
      const nextClass = initialContext.transformationHint || "";
      setRxnQuery(nextRxn);
      setTransformationClass(nextClass);
      void runReactionSearch({ rxnSmiles: nextRxn, tClass: nextClass });
    } else {
      const nextName = initialContext.compoundName || activeCompoundName || "";
      const nextIk = initialContext.inchikey || activeInchiKey || "";
      setCompoundQuery(nextName || initialContext.smiles || activeSmiles || "");
      setCompoundInchiKey(nextIk);
      void runCompoundSearch({
        nameOrSmiles: nextName || initialContext.smiles || activeSmiles || "",
        inchikey: nextIk,
      });
    }
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [open, initialContext?.seq]);

  const handleRequestBlurPreview = useCallback(async () => {
    const split = splitReactionSmiles(rxnQuery);
    if (!split) {
      onToast("info", "Enter a reaction SMILES (reactants>>products) to preview Reaction-Center Blur");
      return;
    }
    setRxnBusy(true);
    setRxnError(null);
    try {
      const prev = await lookupBlurReactionPreview({
        reactant_smiles: split.reactant,
        product_smiles: split.product,
        radius_bonds: 2,
      });
      setBlurPreview(prev);
      setBlurApproved(false);
    } catch (err) {
      setRxnError(err instanceof Error ? err.message : String(err));
    } finally {
      setRxnBusy(false);
    }
  }, [onToast, rxnQuery]);

  const zeroEgressLocked = Boolean(status?.zero_egress_locked || capabilities?.zeroEgressPolicy);
  const openLookupNative = capabilities?.open_lookup !== false;

  const displayedClusters = useMemo<readonly TransformationClusterCardDto[]>(() => {
    if (!rxnResult) return [];
    const primary =
      scaleTab === "flask"
        ? rxnResult.flask_prep_clusters
        : rxnResult.nanomole_hte_clusters;
    if (primary.length > 0) return primary;
    if (scaleTab === "flask") {
      return rxnResult.clusters.filter((c) => c.scale_class !== "nanomole_hte" && !c.prophetic_only);
    }
    return rxnResult.clusters.filter((c) => c.scale_class === "nanomole_hte" && !c.prophetic_only);
  }, [rxnResult, scaleTab]);

  if (!open) return null;

  const shards = status?.shards ?? [];
  const kAnonPrefix = (compoundInchiKey || activeInchiKey || "").trim().toUpperCase().slice(0, 4);

  return (
    <aside
      className="bs-lookup-drawer"
      style={{ width: widthPx }}
      role="complementary"
      aria-label="BondSmith Open Lookup"
      data-testid="open-lookup-drawer"
    >
      {resizable && onResizeWidth && (
        <ResizeHandle
          direction={-1}
          value={widthPx}
          min={340}
          max={680}
          defaultValue={440}
          onChange={onResizeWidth}
          label="Resize Open Lookup drawer"
        />
      )}

      <header className="bs-lookup-head">
        <div className="bs-lookup-title-row">
          <span className="bs-lookup-title">Open Lookup</span>
          <span className="bs-lookup-badge">v1.3 Offline-First</span>
          {!openLookupNative && (
            <span className="bs-lookup-badge is-amber" title="Local SQLite shards run on Desktop / Native">
              Desktop Shards
            </span>
          )}
        </div>
        <button
          type="button"
          className="mini-link-btn"
          onClick={onClose}
          aria-label="Close Open Lookup drawer"
          title="Close (Esc)"
        >
          ✕
        </button>
      </header>

      {/* Always-Visible Privacy Shield Header */}
      <div className="bs-lookup-privacy-bar" aria-label="Privacy Shield and Shard Provenance">
        <div className="bs-lookup-shield-row">
          <span className="bs-lookup-shield-label">Privacy Shield</span>
          <span className="mono" style={{ fontSize: 10, color: "var(--ink-secondary)" }}>
            {privacyMode === "strict_offline"
              ? "0 B egress · Air-gapped"
              : privacyMode === "k_anonymity_and_blurred"
                ? `k-Anon ${kAnonPrefix ? `[${kAnonPrefix}]` : "[0..4]"} + Blur`
                : `Allowlist (${status?.federated_allowlist.length ?? 4} hosts)`}
          </span>
        </div>

        <div className="bs-lookup-pill-group" role="radiogroup" aria-label="Lookup privacy mode">
          <button
            type="button"
            role="radio"
            aria-checked={privacyMode === "strict_offline"}
            className={`bs-lookup-mode-pill ${privacyMode === "strict_offline" ? "is-active" : ""}`}
            onClick={() => {
              setPrivacyMode("strict_offline");
              setBlurPreview(null);
            }}
          >
            StrictOffline (0 B egress)
          </button>
          <button
            type="button"
            role="radio"
            aria-checked={privacyMode === "k_anonymity_and_blurred"}
            disabled={zeroEgressLocked}
            title={
              zeroEgressLocked
                ? "Locked to StrictOffline by BONDSMITH_ZERO_EGRESS"
                : "Transmit only 4-char InChIKey prefix or peripheral-stripped reaction center"
            }
            className={`bs-lookup-mode-pill ${privacyMode === "k_anonymity_and_blurred" ? "is-active" : ""}`}
            onClick={() => {
              setPrivacyMode("k_anonymity_and_blurred");
              setBlurApproved(false);
            }}
          >
            k-Anon [0..4] + Blur
          </button>
          <button
            type="button"
            role="radio"
            aria-checked={privacyMode === "federated_open_allowlist"}
            disabled={zeroEgressLocked}
            title={
              zeroEgressLocked
                ? "Locked to StrictOffline by BONDSMITH_ZERO_EGRESS"
                : "Hardcoded HTTPS allowlist: PubChem, EBI/ChEMBL, OpenAlex, ChemRxiv"
            }
            className={`bs-lookup-mode-pill ${privacyMode === "federated_open_allowlist" ? "is-active" : ""}`}
            onClick={() => setPrivacyMode("federated_open_allowlist")}
          >
            Federated Allowlist
          </button>
        </div>

        <div className="bs-lookup-shard-strip" aria-label="Physically isolated open shards">
          {shards.length > 0 ? (
            shards.map((sh) => {
              const isSa =
                sh.isolation_tier === "green_isolated_share_alike" ||
                sh.license === "cc_by_sa3" ||
                sh.license === "cc_by_sa4";
              return (
                <span
                  key={sh.shard_name}
                  className={`bs-lookup-shard-chip ${isSa ? "is-sa" : "is-clean"}`}
                  title={`${sh.shard_name} · ${sh.attribution_tasl} (read-only isolated handle)`}
                >
                  {sh.source} · {formatLicenseBadge(sh.license)}
                </span>
              );
            })
          ) : (
            <>
              <span className="bs-lookup-shard-chip is-clean">USPTO CC0</span>
              <span className="bs-lookup-shard-chip is-sa">ORD CC BY-SA 4.0</span>
              <span className="bs-lookup-shard-chip is-sa">ChEMBL CC BY-SA 3.0</span>
              <span className="bs-lookup-shard-chip is-clean">SureChEMBL CC BY 4.0</span>
              <span className="bs-lookup-shard-chip is-clean">BMRB Open NMR</span>
            </>
          )}
          {status?.byoc_loaded && (
            <span className="bs-lookup-shard-chip is-clean" title="Isolated user BYOC .sdf/.smi catalog">
              BYOC ({status.byoc_count ?? 0})
            </span>
          )}
        </div>
      </div>

      {/* Mode Switcher: Surface 1 (Reactions) vs Surface 2 (Compound Novelty & Ref NMR) */}
      <div className="bs-lookup-tabs" role="tablist" aria-label="Open Lookup surfaces">
        <button
          type="button"
          role="tab"
          aria-selected={mode === "reactions"}
          className={`bs-lookup-tab ${mode === "reactions" ? "is-active" : ""}`}
          onClick={() => setMode("reactions")}
        >
          Find Proven Conditions
        </button>
        <button
          type="button"
          role="tab"
          aria-selected={mode === "compound"}
          className={`bs-lookup-tab ${mode === "compound" ? "is-active" : ""}`}
          onClick={() => setMode("compound")}
        >
          Novelty, Patents &amp; Ref NMR
        </button>
      </div>

      <div className="bs-lookup-body">
        {mode === "reactions" && (
          <>
            <form
              className="bs-lookup-form"
              onSubmit={(e) => {
                e.preventDefault();
                void runReactionSearch();
              }}
            >
              <div className="bs-lookup-input-row">
                <input
                  type="text"
                  className="bs-lookup-input"
                  value={rxnQuery}
                  onChange={(e) => {
                    setRxnQuery(e.target.value);
                    setBlurApproved(false);
                  }}
                  placeholder="Reaction SMILES (e.g. Brc1ccccc1.OB(O)c1ccccc1>>c1ccc(-c2ccccc2)cc1)"
                  aria-label="Reaction SMILES"
                />
              </div>
              <div className="bs-lookup-input-row">
                <input
                  type="text"
                  className="bs-lookup-input"
                  value={transformationClass}
                  onChange={(e) => setTransformationClass(e.target.value)}
                  placeholder="Transformation class (e.g. suzuki_miyaura, buchwald_hartwig, amide_coupling)"
                  aria-label="Transformation class"
                />
                <button type="submit" className="primary-btn" disabled={rxnBusy}>
                  {rxnBusy ? "Searching…" : "Search"}
                </button>
              </div>
              <div className="bs-lookup-filters">
                <label style={{ display: "inline-flex", alignItems: "center", gap: 4 }}>
                  <input
                    type="checkbox"
                    checked={greenOnly}
                    onChange={(e) => setGreenOnly(e.target.checked)}
                  />
                  <span>ACS Green solvents only</span>
                </label>
                <label style={{ display: "inline-flex", alignItems: "center", gap: 4 }}>
                  <span>Max °C</span>
                  <input
                    type="number"
                    className="bs-lookup-input"
                    style={{ width: 56, flex: "none", padding: "2px 5px" }}
                    value={maxTempC}
                    onChange={(e) => setMaxTempC(e.target.value)}
                    placeholder="120"
                  />
                </label>
                <label style={{ display: "inline-flex", alignItems: "center", gap: 4 }}>
                  <span>Metal</span>
                  <input
                    type="text"
                    className="bs-lookup-input"
                    style={{ width: 56, flex: "none", padding: "2px 5px" }}
                    value={metalFilter}
                    onChange={(e) => setMetalFilter(e.target.value)}
                    placeholder="Pd"
                  />
                </label>
                {privacyMode === "k_anonymity_and_blurred" && rxnQuery.includes(">>") && (
                  <button
                    type="button"
                    className="mini-link-btn"
                    onClick={() => void handleRequestBlurPreview()}
                  >
                    Preview Blur Stub
                  </button>
                )}
              </div>
            </form>

            {/* Visual Stub Preview before sending Reaction-Center Blur hybrid request */}
            {blurPreview && (
              <div className="bs-lookup-blur-box" role="region" aria-label="Reaction-Center Blur visual stub preview">
                <div className="bs-lookup-shield-row">
                  <strong style={{ fontSize: 11 }}>
                    Visual Stub Preview · {blurPreview.atoms_stripped} peripheral atoms stripped
                  </strong>
                  <span className="bs-lookup-badge">r = {blurPreview.radius_bonds} bonds</span>
                </div>
                <div className="bs-lookup-meta-line">Original (stays local):</div>
                <div className="bs-lookup-blur-code">{blurPreview.original_reaction_smiles}</div>
                <div className="bs-lookup-meta-line">Blurred Reactive Center [*] (outbound stub):</div>
                <div className="bs-lookup-blur-code">{blurPreview.blurred_reaction_smiles}</div>
                {blurPreview.reactive_center_tags.length > 0 && (
                  <div className="bs-lookup-badge-row">
                    {blurPreview.reactive_center_tags.map((tag) => (
                      <span key={tag} className="bs-lookup-badge">
                        {tag}
                      </span>
                    ))}
                  </div>
                )}
                <div className="bs-lookup-shield-row" style={{ marginTop: 2 }}>
                  <span className="bs-lookup-meta-line">
                    Retained {blurPreview.atoms_retained} reactive atoms · 0 peripheral scaffold leaked
                  </span>
                  <button
                    type="button"
                    className="primary-btn"
                    style={{ padding: "3px 9px", fontSize: 10.5 }}
                    onClick={() => {
                      setBlurApproved(true);
                      void runReactionSearch({
                        blurredCenter: blurPreview.blurred_reaction_smiles,
                      });
                    }}
                  >
                    Approve &amp; Query Stub
                  </button>
                </div>
              </div>
            )}

            {rxnError && (
              <div className="bs-lookup-badge is-red" role="alert" style={{ padding: "6px 8px" }}>
                {rxnError}
              </div>
            )}

            {rxnResult && (
              <>
                <div className="bs-lookup-shield-row">
                  <div className="bs-lookup-scale-tabs" role="tablist" aria-label="Scale class partition">
                    <button
                      type="button"
                      role="tab"
                      aria-selected={scaleTab === "flask"}
                      className={`bs-lookup-scale-tab ${scaleTab === "flask" ? "is-active" : ""}`}
                      onClick={() => setScaleTab("flask")}
                    >
                      Flask-Scale Preps ({rxnResult.flask_prep_clusters.length})
                    </button>
                    <button
                      type="button"
                      role="tab"
                      aria-selected={scaleTab === "hte"}
                      className={`bs-lookup-scale-tab ${scaleTab === "hte" ? "is-active" : ""}`}
                      onClick={() => setScaleTab("hte")}
                    >
                      Nanomole HTE Screens ({rxnResult.nanomole_hte_clusters.length})
                    </button>
                  </div>
                  <span className="mono" style={{ fontSize: 10, color: "var(--ink-secondary)" }}>
                    {rxnResult.total_raw_matches} raw → {rxnResult.total_after_docdb_dedup} DOCDB
                  </span>
                </div>

                {displayedClusters.length === 0 ? (
                  <div className="bs-lookup-empty">
                    No {scaleTab === "flask" ? "Flask-Scale Prep" : "Nanomole HTE"} clusters matched this query.
                    Try broadening the transformation class or toggling ACS green-solvent filter.
                  </div>
                ) : (
                  displayedClusters.map((card) => {
                    const solv = greenSolventMeta(card.green_solvent_rating);
                    const yieldStr =
                      card.representative_yield_median_pct !== null
                        ? `${card.representative_yield_median_pct.toFixed(0)}% med${
                            card.yield_min_pct !== null &&
                            card.yield_max_pct !== null &&
                            Math.abs(card.yield_max_pct - card.yield_min_pct) >= 1
                              ? ` (${card.yield_min_pct.toFixed(0)}–${card.yield_max_pct.toFixed(0)}%)`
                              : ""
                          }`
                        : "Yield n/r";
                    const famCount = Math.max(1, card.collapsed_family_count);
                    const uniqueFams = Math.max(1, card.experimental_count + card.prophetic_count);
                    return (
                      <article key={card.cluster_id} className="bs-lookup-card">
                        <div className="bs-lookup-card-head">
                          <div>
                            <div className="bs-lookup-card-title">{card.condition_label}</div>
                            <div className="bs-lookup-meta-line">
                              {card.transformation_class.replace(/_/g, " ")} ·{" "}
                              {card.stoichiometry_payload.solvent || "—"}
                              {card.stoichiometry_payload.temp_c != null
                                ? ` · ${card.stoichiometry_payload.temp_c}°C`
                                : ""}
                              {card.stoichiometry_payload.time_hours != null
                                ? ` · ${card.stoichiometry_payload.time_hours} h`
                                : ""}
                            </div>
                          </div>
                          <span className="bs-lookup-yield-badge">{yieldStr}</span>
                        </div>

                        <div className="bs-lookup-badge-row">
                          <span
                            className="bs-lookup-badge"
                            title="DOCDB patent-family deduplication collapses regional filings into canonical families"
                          >
                            {famCount} {famCount === 1 ? "filing" : "filings"} → {uniqueFams}{" "}
                            {uniqueFams === 1 ? "family" : "families"}
                          </span>
                          <span className={`bs-lookup-badge ${solv.cls}`}>{solv.label}</span>
                          {card.license_badges.map((lb) => (
                            <span
                              key={lb}
                              className={`bs-lookup-badge ${lb.includes("SA") ? "is-amber" : "is-green"}`}
                              title={card.attribution_tasl.join(" | ")}
                            >
                              {lb}
                            </span>
                          ))}
                        </div>

                        {card.workup_tags.length > 0 && (
                          <div className="bs-lookup-badge-row">
                            {card.workup_tags.map((w) => (
                              <span key={w} className="bs-lookup-badge">
                                workup: {w.replace(/_/g, " ")}
                              </span>
                            ))}
                          </div>
                        )}

                        <div className="bs-lookup-shield-row" style={{ marginTop: 2 }}>
                          <span className="mono" style={{ fontSize: 10, color: "var(--ink-secondary)" }}>
                            {card.stoichiometry_payload.citation_doi_or_patent ||
                              card.stoichiometry_payload.citation_id}
                          </span>
                          <button
                            type="button"
                            className="primary-btn"
                            style={{ padding: "4px 9px", fontSize: 10.5 }}
                            onClick={() => {
                              onSendToStoichiometry(card.stoichiometry_payload);
                              onToast("ok", `Sent "${card.condition_label}" to Stoichiometry`);
                            }}
                          >
                            Send to Stoichiometry
                          </button>
                        </div>
                      </article>
                    );
                  })
                )}

                {/* Prophetic Patent Claims Quarantine (Collapsed / Excluded by Default) */}
                <div className="bs-lookup-card" style={{ borderStyle: "dashed" }}>
                  <div className="bs-lookup-shield-row">
                    <span className="bs-lookup-meta-line">
                      <strong>Prophetic Patent Claims Quarantine</strong> (
                      {rxnResult.prophetic_quarantine.length} quarantined · excluded by default)
                    </span>
                    <button
                      type="button"
                      className="mini-link-btn"
                      onClick={() => {
                        const next = !showProphetic;
                        setShowProphetic(next);
                        if (next && rxnResult.prophetic_quarantine.length === 0) {
                          void lookupReactionPrecedents({
                            transformation_class: transformationClass.trim() || null,
                            reaction_smiles: rxnQuery.trim() || null,
                            exclude_prophetic: false,
                            green_solvent_only: greenOnly,
                            include_share_alike_shards: true,
                            privacy_mode: privacyMode,
                          }).then(setRxnResult);
                        }
                      }}
                    >
                      {showProphetic ? "Hide Prophetic" : "Inspect Quarantined"}
                    </button>
                  </div>
                  {showProphetic && (
                    rxnResult.prophetic_quarantine.length === 0 ? (
                      <div className="bs-lookup-meta-line">No prophetic claims in current result set.</div>
                    ) : (
                      rxnResult.prophetic_quarantine.slice(0, 6).map((ex) => (
                        <div key={ex.record_id} className="bs-lookup-lit-item">
                          <div className="bs-lookup-shield-row">
                            <span className="mono" style={{ fontSize: 10 }}>
                              {ex.canonical_publication_id} ({ex.year})
                            </span>
                            <span className="bs-lookup-badge is-amber">Prophetic · Unverified</span>
                          </div>
                          <div className="bs-lookup-meta-line">
                            {ex.solvent} · {ex.collapsed_family_count} filings collapsed
                          </div>
                        </div>
                      ))
                    )
                  )}
                </div>

                {/* Secondary Literature Strip (Strictly CC0 OpenAlex + OrgSynth External DOI Links) */}
                {rxnResult.secondary_literature_strip.length > 0 && (
                  <section className="bs-lookup-lit-strip" aria-label="Secondary literature metadata strip">
                    <div className="bs-lookup-shield-row">
                      <strong style={{ fontSize: 11 }}>Secondary Literature (CC0 Metadata Links)</strong>
                      <span className="bs-lookup-badge is-green">CC0-1.0</span>
                    </div>
                    {rxnResult.secondary_literature_strip.slice(0, 6).map((ptr) => (
                      <div key={ptr.doi} className="bs-lookup-lit-item">
                        <div className="bs-lookup-shield-row">
                          <a
                            href={ptr.external_url}
                            target="_blank"
                            rel="noopener noreferrer"
                            className="bs-lookup-link"
                          >
                            {ptr.title}
                          </a>
                          <span className="bs-lookup-badge">
                            {ptr.badge ||
                              (ptr.source_kind.toLowerCase().includes("orgsynth")
                                ? "OrgSynth Checked — External DOI"
                                : "OpenAlex CC0")}
                          </span>
                        </div>
                        <div className="bs-lookup-meta-line">
                          {ptr.journal} ({ptr.year}) · DOI: {ptr.doi}
                        </div>
                      </div>
                    ))}
                  </section>
                )}
              </>
            )}

            {!rxnResult && !rxnBusy && !blurPreview && (
              <div className="bs-lookup-empty">
                Right-click any reaction arrow on the canvas or press <kbd>⌘⇧F</kbd> to query physically
                isolated <strong>USPTO (CC0)</strong> and <strong>ORD (CC BY-SA 4.0)</strong> shards
                with DOCDB patent-family deduplication and 1-click Stoichiometry transfer.
              </div>
            )}
          </>
        )}

        {mode === "compound" && (
          <>
            <form
              className="bs-lookup-form"
              onSubmit={(e) => {
                e.preventDefault();
                void runCompoundSearch();
              }}
            >
              <div className="bs-lookup-input-row">
                <input
                  type="text"
                  className="bs-lookup-input"
                  value={compoundInchiKey}
                  onChange={(e) => setCompoundInchiKey(e.target.value)}
                  placeholder="InChIKey (27-char, e.g. BSYNRYMUTXBXSQ-UHFFFAOYSA-N)"
                  aria-label="Compound InChIKey"
                />
              </div>
              <div className="bs-lookup-input-row">
                <input
                  type="text"
                  className="bs-lookup-input"
                  value={compoundQuery}
                  onChange={(e) => setCompoundQuery(e.target.value)}
                  placeholder="Name or SMILES (e.g. Aspirin, Ibuprofen)"
                  aria-label="Compound name or SMILES"
                />
                <button type="submit" className="primary-btn" disabled={compoundBusy}>
                  {compoundBusy ? "Checking…" : "Check"}
                </button>
              </div>
            </form>

            {compoundError && (
              <div className="bs-lookup-badge is-red" role="alert" style={{ padding: "6px 8px" }}>
                {compoundError}
              </div>
            )}

            {compoundResult && (
              <>
                <div className="bs-lookup-card">
                  <div className="bs-lookup-shield-row">
                    <strong style={{ fontSize: 12 }}>Novelty &amp; Patent Prior Art</strong>
                    <span
                      className={`bs-lookup-badge ${
                        compoundResult.novelty_status === "no_local_prior_art_found"
                          ? "is-green"
                          : compoundResult.novelty_status === "connectivity_layer_match_only"
                            ? "is-amber"
                            : "is-red"
                      }`}
                    >
                      {compoundResult.novelty_status === "exact_prior_art_found"
                        ? "Exact Prior Art Found"
                        : compoundResult.novelty_status === "connectivity_layer_match_only"
                          ? "Connectivity-Layer Match"
                          : "No Local Prior Art"}
                    </span>
                  </div>

                  {compoundResult.query_inchikey && (
                    <div className="mono" style={{ fontSize: 10, color: "var(--ink-secondary)" }}>
                      InChIKey: {compoundResult.query_inchikey}
                    </div>
                  )}

                  <div className="bs-lookup-stat-grid">
                    <div className="bs-lookup-stat">
                      <span className="bs-lookup-stat-k">Patent Families</span>
                      <span className="bs-lookup-stat-v">{compoundResult.patent_family_count}</span>
                    </div>
                    <div className="bs-lookup-stat">
                      <span className="bs-lookup-stat-k">Earliest Priority</span>
                      <span className="bs-lookup-stat-v">
                        {compoundResult.earliest_priority_year ?? "—"}
                      </span>
                    </div>
                    <div className="bs-lookup-stat">
                      <span className="bs-lookup-stat-k">USPTO Rxns</span>
                      <span className="bs-lookup-stat-v">{compoundResult.uspto_reaction_count}</span>
                    </div>
                  </div>

                  {compoundResult.surechembl_hits.length > 0 && (
                    <div style={{ display: "flex", flexDirection: "column", gap: 4 }}>
                      {compoundResult.surechembl_hits.slice(0, 4).map((hit) => (
                        <div key={hit.record_id} className="bs-lookup-lit-item">
                          <div className="bs-lookup-shield-row">
                            <span style={{ fontWeight: 600, fontSize: 11 }}>
                              {hit.preferred_name} · {hit.patent_id}
                            </span>
                            <span className="bs-lookup-badge is-green">
                              {formatLicenseBadge(hit.license)}
                            </span>
                          </div>
                          <div className="bs-lookup-meta-line">
                            {hit.surechembl_id} · DOCDB {hit.docdb_family_id} ({hit.patent_family_count}{" "}
                            filings) · Priority {hit.priority_year} · {hit.match_type.replace(/_/g, " ")}
                          </div>
                        </div>
                      ))}
                    </div>
                  )}

                  {compoundResult.external_links.length > 0 && (
                    <div className="bs-lookup-badge-row" style={{ marginTop: 2 }}>
                      {compoundResult.external_links.map((lnk) => (
                        <a
                          key={`${lnk.id_type}:${lnk.identifier}`}
                          href={lnk.url}
                          target="_blank"
                          rel="noopener noreferrer"
                          className="bs-lookup-badge bs-lookup-link"
                        >
                          {lnk.id_type}: {lnk.identifier} ↗
                        </a>
                      ))}
                    </div>
                  )}
                </div>

                {/* Physically Isolated ChEMBL SAR Summary (CC BY-SA 3.0) */}
                {compoundResult.chembl_summary && (
                  <div className="bs-lookup-card">
                    <div className="bs-lookup-shield-row">
                      <strong style={{ fontSize: 12 }}>
                        ChEMBL SAR · {compoundResult.chembl_summary.chembl_id}
                      </strong>
                      <span
                        className="bs-lookup-badge is-amber"
                        title={compoundResult.chembl_summary.attribution_tasl}
                      >
                        {compoundResult.chembl_summary.license_badge || "CC BY-SA 3.0 (Isolated)"}
                      </span>
                    </div>
                    <div className="bs-lookup-meta-line">
                      Max Clinical Phase: <strong>{compoundResult.chembl_summary.max_phase}</strong> ·{" "}
                      {compoundResult.chembl_summary.target_count} targets ·{" "}
                      {compoundResult.chembl_summary.bioactivity_count} bioactivities
                    </div>
                    <div className="bs-lookup-meta-line">
                      {compoundResult.chembl_summary.top_target_summary}
                    </div>
                  </div>
                )}

                {/* Isolated User BYOC Internal Catalog Hits */}
                {compoundResult.byoc_hits.length > 0 && (
                  <div className="bs-lookup-card">
                    <div className="bs-lookup-shield-row">
                      <strong style={{ fontSize: 12 }}>BYOC Internal Catalog Hits</strong>
                      <span className="bs-lookup-badge is-green">Local Isolated</span>
                    </div>
                    {compoundResult.byoc_hits.slice(0, 4).map((b) => (
                      <div key={b.catalog_id} className="bs-lookup-lit-item">
                        <div className="bs-lookup-shield-row">
                          <span style={{ fontWeight: 600 }}>{b.compound_name}</span>
                          <span className="bs-lookup-badge">{b.stock_status}</span>
                        </div>
                        <div className="bs-lookup-meta-line">
                          {b.supplier} · {b.source_file}
                          {b.notes ? ` · ${b.notes}` : ""}
                        </div>
                      </div>
                    ))}
                  </div>
                )}
              </>
            )}

            {/* Open ¹H / ¹³C Reference NMR Overlays (BMRB / CC BY 4.0) */}
            <div className="bs-lookup-card">
              <div className="bs-lookup-shield-row">
                <strong style={{ fontSize: 12 }}>Open Reference ¹H / ¹³C NMR ({nmrOverlays.length})</strong>
                <span className="bs-lookup-badge is-green">BMRB / CC BY 4.0</span>
              </div>
              {nmrOverlays.length === 0 ? (
                <div className="bs-lookup-meta-line">
                  No open BMRB reference spectra matched this compound query yet.
                </div>
              ) : (
                nmrOverlays.map((ov) => (
                  <div key={ov.spectrum_id} className="bs-lookup-lit-item" style={{ gap: 5 }}>
                    <div className="bs-lookup-shield-row">
                      <div>
                        <strong style={{ fontSize: 11.5 }}>
                          {ov.compound_name} ({ov.nucleus})
                        </strong>
                        <div className="bs-lookup-meta-line">
                          {ov.solvent} · {ov.frequency_mhz} MHz · {ov.peaks.length} shifts ·{" "}
                          {ov.source_id}
                        </div>
                      </div>
                      <button
                        type="button"
                        className="primary-btn"
                        style={{ padding: "4px 9px", fontSize: 10.5, whiteSpace: "nowrap" }}
                        onClick={() => {
                          onOverlayLitNmr(ov);
                          onToast(
                            "ok",
                            `Overlaid ${ov.compound_name} ${ov.nucleus} reference shifts on active FID`,
                          );
                        }}
                      >
                        Overlay on Active FID
                      </button>
                    </div>
                    <div className="bs-lookup-badge-row">
                      <span className="bs-lookup-badge is-green">{formatLicenseBadge(ov.license)}</span>
                      {ov.source_doi && (
                        <span className="bs-lookup-badge">DOI: {ov.source_doi}</span>
                      )}
                      {ov.match_score !== null && (
                        <span className="bs-lookup-badge">
                          Match {(ov.match_score * 100).toFixed(0)}%
                        </span>
                      )}
                    </div>
                    <div className="mono" style={{ fontSize: 10, color: "var(--ink-secondary)" }}>
                      δ{" "}
                      {ov.peaks
                        .slice(0, 8)
                        .map((p) => `${p.ppm.toFixed(2)} (${p.multiplicity})`)
                        .join(", ")}
                      {ov.peaks.length > 8 ? ` +${ov.peaks.length - 8} more` : ""}
                    </div>
                  </div>
                ))
              )}
            </div>
          </>
        )}
      </div>
    </aside>
  );
};

export default OpenLookupDrawer;
