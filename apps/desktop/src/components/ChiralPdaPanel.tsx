import React, { useCallback, useState } from "react";
import {
  msAnalyzeChiralCertified,
  msAnalyzePdaHomogeneity,
  type ChiralCertifiedResultDto,
  type ChiralPeakSplitModeDto,
  type PdaHomogeneityResultDto,
  type PharmacopeiaConventionDto,
} from "../ipc/client";

export interface ChiralPdaPanelProps {
  readonly activeMzmlName?: string | null;
  readonly pdaAvailable?: boolean;
  readonly defaultWindowStartMin?: number;
  readonly defaultWindowEndMin?: number;
  readonly onChiralResult?: (result: ChiralCertifiedResultDto) => void;
}

const CONVENTIONS: readonly {
  readonly id: PharmacopeiaConventionDto;
  readonly shortLabel: string;
  readonly fullLabel: string;
}[] = [
  {
    id: "usp621_harmonized",
    shortLabel: "USP <621> / Ph. Eur.",
    fullLabel: "USP <621> Harmonized / Ph. Eur. [FWHM, T@5%]",
  },
  {
    id: "usp_legacy_tangent",
    shortLabel: "USP Legacy",
    fullLabel: "USP Legacy [Tangent, T@5%]",
  },
  {
    id: "foley_dorsey_emg",
    shortLabel: "Foley-Dorsey EMG",
    fullLabel: "Foley-Dorsey EMG [As@10%]",
  },
];

const SPLIT_MODES: readonly {
  readonly id: ChiralPeakSplitModeDto;
  readonly label: string;
}[] = [
  { id: "auto", label: "Auto" },
  { id: "exponential_tangent_skim", label: "Exponential Tangent Skim" },
  { id: "perpendicular_drop", label: "Perpendicular Drop" },
];

/**
 * Small-molecule Chiral HPLC/SFC `%ee` certification and 3D PDA spectral homogeneity controls.
 * Strictly small-molecule organic chemistry LC-MS/DAD analytics.
 */
export const ChiralPdaPanel: React.FC<ChiralPdaPanelProps> = ({
  activeMzmlName,
  pdaAvailable = false,
  defaultWindowStartMin = 4.0,
  defaultWindowEndMin = 4.6,
  onChiralResult,
}) => {
  const [convention, setConvention] = useState<PharmacopeiaConventionDto>("usp621_harmonized");
  const [splitMode, setSplitMode] = useState<ChiralPeakSplitModeDto>("auto");
  const [chiralBusy, setChiralBusy] = useState(false);
  const [chiralRes, setChiralRes] = useState<ChiralCertifiedResultDto | null>(null);
  const [chiralErr, setChiralErr] = useState<string | null>(null);

  const [winStart, setWinStart] = useState<string>(defaultWindowStartMin.toFixed(2));
  const [winEnd, setWinEnd] = useState<string>(defaultWindowEndMin.toFixed(2));
  const [pdaBusy, setPdaBusy] = useState(false);
  const [pdaRes, setPdaRes] = useState<PdaHomogeneityResultDto | null>(null);
  const [pdaErr, setPdaErr] = useState<string | null>(null);

  const runChiral = useCallback(
    async (nextConv = convention, nextSplit = splitMode) => {
      setChiralBusy(true);
      setChiralErr(null);
      try {
        const res = await msAnalyzeChiralCertified({
          convention: nextConv,
          split_mode: nextSplit,
          min_resolution_rs: 1.5,
          max_racemate_ee_pct: 2.0,
        });
        setChiralRes(res);
        onChiralResult?.(res);
      } catch (err) {
        setChiralErr(err instanceof Error ? err.message : String(err));
      } finally {
        setChiralBusy(false);
      }
    },
    [convention, onChiralResult, splitMode],
  );

  const runPda = useCallback(async () => {
    const start = Number(winStart);
    const end = Number(winEnd);
    if (!Number.isFinite(start) || !Number.isFinite(end) || end <= start) {
      setPdaErr("Enter a valid peak RT window (start < end in min).");
      return;
    }
    setPdaBusy(true);
    setPdaErr(null);
    try {
      const res = await msAnalyzePdaHomogeneity({
        start_min: start,
        end_min: end,
      });
      setPdaRes(res);
    } catch (err) {
      setPdaErr(err instanceof Error ? err.message : String(err));
    } finally {
      setPdaBusy(false);
    }
  }, [winEnd, winStart]);

  const activeConvObj = CONVENTIONS.find((c) => c.id === convention) ?? CONVENTIONS[0]!;

  return (
    <div className="bs-spec-subcard" style={{ marginTop: 7, display: "flex", flexDirection: "column", gap: 8 }}>
      {activeMzmlName && (
        <div className="bs-spec-row" style={{ fontSize: 10 }}>
          <span className="muted">Active LC-MS / DAD</span>
          <span className="mono" title={activeMzmlName}>
            {activeMzmlName.length > 22 ? `${activeMzmlName.slice(0, 21)}…` : activeMzmlName}
          </span>
        </div>
      )}

      {/* Pharmacopeia Method Convention Pill */}
      <div style={{ display: "flex", flexDirection: "column", gap: 4 }}>
        <span className="bs-spec-label">Pharmacopeia Method Convention</span>
        <div className="segmented-choice" role="radiogroup" aria-label="Pharmacopeia method convention">
          {CONVENTIONS.map((c) => (
            <button
              key={c.id}
              type="button"
              role="radio"
              aria-checked={convention === c.id}
              title={c.fullLabel}
              className={`choice-btn ${convention === c.id ? "is-active" : ""}`}
              style={{ fontSize: 9.5, padding: "3px 4px" }}
              onClick={() => {
                setConvention(c.id);
                if (chiralRes) void runChiral(c.id, splitMode);
              }}
            >
              {c.shortLabel}
            </button>
          ))}
        </div>
        <span className="mono muted" style={{ fontSize: 9.5 }}>
          {activeConvObj.fullLabel}
        </span>
      </div>

      {/* Peak Split Mode Toggle */}
      <div style={{ display: "flex", flexDirection: "column", gap: 4 }}>
        <span className="bs-spec-label">Peak Split Mode (Rider Integration)</span>
        <div className="segmented-choice" role="radiogroup" aria-label="Chiral peak split mode">
          {SPLIT_MODES.map((m) => (
            <button
              key={m.id}
              type="button"
              role="radio"
              aria-checked={splitMode === m.id}
              className={`choice-btn ${splitMode === m.id ? "is-active" : ""}`}
              style={{ fontSize: 9.5, padding: "3px 4px" }}
              onClick={() => {
                setSplitMode(m.id);
                if (chiralRes) void runChiral(convention, m.id);
              }}
            >
              {m.label}
            </button>
          ))}
        </div>
      </div>

      <button
        type="button"
        className="primary-btn wide"
        disabled={chiralBusy}
        onClick={() => void runChiral()}
      >
        {chiralBusy ? "Evaluating Chiral %ee…" : "Analyze Certified Chiral %ee"}
      </button>

      {chiralErr && (
        <span className="bs-spec-badge is-med" role="alert" style={{ whiteSpace: "normal" }}>
          {chiralErr}
        </span>
      )}

      {chiralRes && (
        <div style={{ display: "flex", flexDirection: "column", gap: 5 }}>
          <div className="bs-spec-row">
            <span className="mono" style={{ fontSize: 12, fontWeight: 700 }}>
              {chiralRes.ee_percent.toFixed(1)}% ee
            </span>
            <span className="mono" style={{ fontSize: 10.5 }}>
              er {chiralRes.er_major_percent.toFixed(1)} : {chiralRes.er_minor_percent.toFixed(1)}
            </span>
            <span
              className={`bs-spec-badge ${chiralRes.certified ? "is-high" : "is-med"}`}
              title={
                chiralRes.certified
                  ? "Paired racemate |%ee| <= 2.0% and baseline resolution Rs >= 1.5 verified"
                  : "Requires paired racemate |%ee| <= 2.0% and Rs >= 1.5 for certification"
              }
            >
              {chiralRes.certified ? "Certified (Racemate Verified)" : "Uncertified"}
            </span>
          </div>

          <div className="bs-spec-row" style={{ fontSize: 10 }}>
            <span className="muted">Resolution Rs</span>
            <span className="mono">
              {chiralRes.resolution_rs.toFixed(2)}
              {chiralRes.racemate_ee_percent !== null
                ? ` · Rac |ee| ${Math.abs(chiralRes.racemate_ee_percent).toFixed(2)}%`
                : ""}
            </span>
          </div>

          {chiralRes.rider_skim_recommended && (
            <div
              className="bs-spec-badge is-med"
              style={{ whiteSpace: "normal", lineHeight: 1.35 }}
              role="status"
            >
              Rider skim recommended on minor enantiomer (Skim {chiralRes.ee_percent.toFixed(1)}% vs
              Perp-Drop {chiralRes.perp_drop_ee_percent.toFixed(1)}% ee)
            </div>
          )}

          {!chiralRes.certified && chiralRes.warnings.length > 0 && (
            <div style={{ display: "flex", flexDirection: "column", gap: 3 }}>
              {chiralRes.warnings.map((w, idx) => (
                <span
                  key={idx}
                  className="bs-spec-badge is-med"
                  style={{ whiteSpace: "normal", lineHeight: 1.35 }}
                >
                  QC: {w}
                </span>
              ))}
            </div>
          )}
        </div>
      )}

      {/* 3D PDA Spectral Homogeneity (Chromophore Similarity) */}
      {pdaAvailable && (
        <div
          style={{
            borderTop: "1px solid var(--border-subtle)",
            paddingTop: 7,
            display: "flex",
            flexDirection: "column",
            gap: 5,
          }}
        >
          <span className="bs-spec-label">PDA Spectral Homogeneity (Chromophore Similarity)</span>
          <div className="bs-spec-grid-2">
            <label className="bs-spec-field">
              <span className="bs-spec-label">Window Start (min)</span>
              <input
                type="number"
                step="0.05"
                className="mono-input"
                value={winStart}
                onChange={(e) => setWinStart(e.target.value)}
              />
            </label>
            <label className="bs-spec-field">
              <span className="bs-spec-label">Window End (min)</span>
              <input
                type="number"
                step="0.05"
                className="mono-input"
                value={winEnd}
                onChange={(e) => setWinEnd(e.target.value)}
              />
            </label>
          </div>
          <button
            type="button"
            className="secondary-btn wide"
            disabled={pdaBusy}
            onClick={() => void runPda()}
          >
            {pdaBusy ? "Checking PDA Matrix…" : "Check PDA Spectral Homogeneity"}
          </button>

          {pdaErr && (
            <span className="bs-spec-badge is-med" role="alert" style={{ whiteSpace: "normal" }}>
              {pdaErr}
            </span>
          )}

          {pdaRes && (
            <div style={{ display: "flex", flexDirection: "column", gap: 4 }}>
              <div className="bs-spec-row">
                <span className="mono" style={{ fontSize: 10.5 }}>
                  min cos <strong>{pdaRes.min_similarity.toFixed(4)}</strong> · ∠{" "}
                  {pdaRes.max_spectral_angle_deg.toFixed(2)}°
                </span>
                <span
                  className={`bs-spec-badge ${
                    pdaRes.saturation_guard_triggered || pdaRes.coeluting_impurity_suspected
                      ? "is-med"
                      : pdaRes.homogeneous_pass
                        ? "is-high"
                        : "is-med"
                  }`}
                >
                  {pdaRes.saturation_guard_triggered
                    ? "Saturated (>1.2 AU)"
                    : pdaRes.coeluting_impurity_suspected
                      ? "Divergent Chromophore"
                      : pdaRes.homogeneous_pass
                        ? "Homogeneous"
                        : "Review"}
                </span>
              </div>

              <div className="bs-spec-row" style={{ fontSize: 10 }}>
                <span className="muted">Max Absorbance</span>
                <span className="mono">{pdaRes.max_absorbance_au.toFixed(3)} AU</span>
              </div>

              {pdaRes.saturation_guard_triggered && (
                <div
                  className="bs-spec-badge is-med"
                  role="alert"
                  style={{ whiteSpace: "normal", lineHeight: 1.35 }}
                >
                  Beer-Lambert saturation warning: max absorbance {pdaRes.max_absorbance_au.toFixed(2)}{" "}
                  AU exceeds 1.2 AU linear range — dilute sample before trusting PDA homogeneity.
                </div>
              )}

              <div className="muted" style={{ fontSize: 9.5, lineHeight: 1.4 }}>
                {pdaRes.permanent_caveat}
              </div>
            </div>
          )}
        </div>
      )}
    </div>
  );
};

export default ChiralPdaPanel;
