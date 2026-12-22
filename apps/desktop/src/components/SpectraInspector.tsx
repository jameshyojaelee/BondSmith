import React, { useState } from "react";
import type { SpectraState } from "../canvas/SpectraCanvas";
import {
  isProtonSpectrum,
  multipletDisplayLabel,
  multipletNormalizedH,
  type BrukerExperiment,
  type DevBmrbFixture,
  type ExperimentalStyle,
  type MultipletDto,
  type SpectraExportFigureRequest,
} from "../ipc/client";
import { useEphemeralIpcTiming } from "../state/ephemeral";
import {
  SpectraStackBar,
  type SpectraOverlayItem,
  type SpectraStackMode,
} from "./SpectraStackBar";

export interface SpectraInspectorProps {
  readonly state: SpectraState;
  readonly multiplets: readonly MultipletDto[];
  readonly devFixtures: readonly DevBmrbFixture[];
  readonly onUpdateState: (patch: Partial<SpectraState>) => void;
  readonly onToggleBaseline: (enabled: boolean) => void;
  readonly onAutoPhase: () => void;
  readonly onSolventLockRef: () => void;
  readonly onAnalyzeMultiplets: (expectedTotalH?: number | null) => void;
  readonly onDeleteMultiplet: (id: string) => void;
  readonly onCalibrateIntegral: (id: string, referenceH: number) => void;
  readonly onCopyExperimental: (style: ExperimentalStyle) => void;
  readonly onExportFigure: (req: SpectraExportFigureRequest) => void;
  readonly onLoadBrukerFolder: (folderPath: string) => void;
  readonly onPickBrukerFolder: () => void;
  readonly onPickBrukerFile: () => void;
  readonly experiments: readonly BrukerExperiment[];
  readonly onSelectExperiment: (exp: BrukerExperiment) => void;
  readonly stackMode?: SpectraStackMode;
  readonly onChangeStackMode?: (mode: SpectraStackMode) => void;
  readonly overlayItems?: readonly SpectraOverlayItem[];
  readonly onToggleOverlayVisible?: (id: string) => void;
  readonly onRemoveOverlay?: (id: string) => void;
  readonly onAddOverlaySpectrum?: () => void;
  readonly showPredictedShifts?: boolean;
  readonly onTogglePredictedShifts?: (show: boolean) => void;
  readonly predictedShiftCount?: number;
  readonly onOpenMultiVendorFile?: () => void;
  readonly stackSpacingPct?: number;
  readonly onStackSpacingChange?: (pct: number) => void;
  readonly onFocusMultipletRegion?: (ppmHigh: number, ppmLow: number) => void;
}

export const SpectraInspector: React.FC<SpectraInspectorProps> = React.memo(({
  state,
  multiplets,
  devFixtures,
  onToggleBaseline,
  onAutoPhase,
  onSolventLockRef,
  onAnalyzeMultiplets,
  onDeleteMultiplet,
  onCalibrateIntegral,
  onCopyExperimental,
  onExportFigure,
  onLoadBrukerFolder,
  onPickBrukerFolder,
  onPickBrukerFile,
  experiments,
  onSelectExperiment,
  stackMode,
  onChangeStackMode,
  overlayItems,
  onToggleOverlayVisible,
  onRemoveOverlay,
  onAddOverlaySpectrum,
  showPredictedShifts,
  onTogglePredictedShifts,
  predictedShiftCount,
  onOpenMultiVendorFile,
  stackSpacingPct,
  onStackSpacingChange,
  onFocusMultipletRegion,
}) => {
  const { rustIpcMs, spectraBytes } = useEphemeralIpcTiming();
  const isProton = isProtonSpectrum(state.nucleus);
  const [folderDraft, setFolderDraft] = useState<string>(
    state.loadedFolder ?? devFixtures[0]?.path ?? "tests/oracle/fixtures/bmrb/bmse000427_1H",
  );
  const [expectedH, setExpectedH] = useState<string>("");
  const [expStyle, setExpStyle] = useState<ExperimentalStyle>("acs");
  const [insetHigh, setInsetHigh] = useState<string>("");
  const [insetLow, setInsetLow] = useState<string>("");
  const [exportTransparent, setExportTransparent] = useState<boolean>(true);
  const [calId, setCalId] = useState<string | null>(null);
  const [calVal, setCalVal] = useState<string>("1.0");
  const [localStackSpacing, setLocalStackSpacing] = useState<number>(35);

  React.useEffect(() => {
    if (state.loadedFolder) {
      setFolderDraft(state.loadedFolder);
    }
  }, [state.loadedFolder]);

  const parsedInset = (): { insetPpmHigh: number | null; insetPpmLow: number | null } => {
    const hi = insetHigh.trim() ? Number(insetHigh) : NaN;
    const lo = insetLow.trim() ? Number(insetLow) : NaN;
    if (Number.isFinite(hi) && Number.isFinite(lo) && hi > lo) {
      return { insetPpmHigh: hi, insetPpmLow: lo };
    }
    return { insetPpmHigh: null, insetPpmLow: null };
  };

  return (
    <aside className="inspector" aria-label="1D NMR recipe stack inspector">
      <section className="inspector-section">
        <div className="panel-section-title">
          {onOpenMultiVendorFile ? "1D NMR Input" : "Bruker 1D FID Input"}
        </div>
        <button type="button" className="primary-btn wide" onClick={onPickBrukerFolder}>
          Open Bruker Folder…
        </button>
        <button type="button" className="secondary-btn wide" onClick={onPickBrukerFile}>
          Open ZIP / File…
        </button>
        {onOpenMultiVendorFile && (
          <button
            type="button"
            className="secondary-btn wide"
            onClick={onOpenMultiVendorFile}
            title="Open JCAMP-DX (.jdx / .dx / .jcamp), Varian (.fid), CSV/TSV, or Bruker spectrum"
          >
            Open JCAMP / Varian / CSV
          </button>
        )}
        <p className="panel-hint">
          {onOpenMultiVendorFile
            ? "Or drop a Bruker folder, .zip, .jdx/.dx, Varian .fid, .csv/.tsv, or 1r anywhere in the window."
            : "Or drop a folder, .zip, fid or 1r anywhere in the window."}
        </p>
        {experiments.length > 1 && (
          <div className="fixture-list" role="list" aria-label="Experiments found in this import">
            <div className="panel-subtitle">Experiments found ({experiments.length})</div>
            {experiments.map((exp) => {
              const active = state.loadedFolder === exp.path;
              return (
                <button
                  key={exp.path}
                  type="button"
                  role="listitem"
                  className={`fixture-btn ${active ? "is-active" : ""}`}
                  title={exp.path}
                  onClick={() => onSelectExperiment(exp)}
                >
                  {exp.label}
                </button>
              );
            })}
          </div>
        )}
        {devFixtures.length > 0 && (
          <label className="fixture-select-row">
            <span className="panel-subtitle">Built-in CC0 BMRB samples</span>
            <select
              className="solvent-select fixture-select"
              aria-label="Quick-load built-in BMRB sample"
              value=""
              onChange={(e) => {
                const path = e.target.value;
                if (!path) return;
                setFolderDraft(path);
                onLoadBrukerFolder(path);
              }}
            >
              <option value="">
                {devFixtures.find((fx) => fx.path === state.loadedFolder)?.label ?? "Choose a sample…"}
              </option>
              {devFixtures.map((fx) => (
                <option key={fx.id} value={fx.path}>
                  {fx.label}
                </option>
              ))}
            </select>
          </label>
        )}
        <form
          className="smiles-form"
          onSubmit={(e) => {
            e.preventDefault();
            if (folderDraft.trim()) {
              onLoadBrukerFolder(folderDraft.trim());
            }
          }}
        >
          <input
            type="text"
            className="mono-input"
            value={folderDraft}
            onChange={(e) => setFolderDraft(e.target.value)}
            placeholder="/path/to/bruker/expno"
            aria-label="Bruker 1D FID folder path"
          />
          <button type="submit" className="primary-btn">
            Load 1D FID
          </button>
        </form>
      </section>

      {onChangeStackMode && (
        <section className="inspector-section" aria-label="Spectrum stack and overlay">
          <div className="panel-section-title">Stack &amp; Overlay</div>
          <div className="inspector-stack-bar-wrap">
            <SpectraStackBar
              traces={overlayItems ?? []}
              mode={stackMode ?? "single"}
              onModeChange={onChangeStackMode}
              onToggleTrace={onToggleOverlayVisible ?? (() => {})}
              onRemoveTrace={onRemoveOverlay ?? (() => {})}
              onAddTrace={onAddOverlaySpectrum ?? onOpenMultiVendorFile ?? onPickBrukerFile}
              stackSpacingPct={stackSpacingPct ?? localStackSpacing}
              onStackSpacingChange={onStackSpacingChange ?? setLocalStackSpacing}
              showPredicted={showPredictedShifts ?? false}
              onTogglePredicted={onTogglePredictedShifts ?? (() => {})}
              predictedCount={predictedShiftCount}
              predictedDisabled={!onTogglePredictedShifts}
              className="inspector-stack-bar"
            />
          </div>
        </section>
      )}

      <section className="inspector-section">
        <div className="panel-section-title">Peaks &amp; Multiplets ({multiplets.length})</div>
        <div className="multiplet-action-row">
          {isProton && (
            <input
              type="number"
              min={1}
              step={1}
              className="mono-input tiny-h-input"
              value={expectedH}
              onChange={(e) => setExpectedH(e.target.value)}
              placeholder="Σ H"
              aria-label="Expected total proton count"
              title="Optional expected total H count for integral normalization"
            />
          )}
          <button
            type="button"
            className="primary-btn"
            style={{ flex: 1 }}
            onClick={() => {
              const n = isProton && expectedH.trim() ? Number(expectedH) : null;
              onAnalyzeMultiplets(n && Number.isFinite(n) && n > 0 ? n : null);
            }}
          >
            Auto-Pick Multiplets
          </button>
        </div>
        {multiplets.length > 0 && (
          <div className="multiplet-list" role="list" aria-label="Detected multiplets">
            {multiplets.map((m) => {
              const displayLabel = multipletDisplayLabel(m);
              const normH = multipletNormalizedH(m);
              const canFocus = Boolean(onFocusMultipletRegion);
              return (
              <div
                key={m.id}
                className="multiplet-row"
                role="listitem"
                style={canFocus ? { cursor: "pointer" } : undefined}
                title={canFocus ? "Click to zoom to multiplet" : undefined}
                onClick={
                  canFocus
                    ? () => onFocusMultipletRegion?.(m.ppm_high, m.ppm_low)
                    : undefined
                }
              >
                <div className="multiplet-main">
                  <span className="mono multiplet-id">{displayLabel}</span>
                  <span className="mono">
                    δ {m.ppm_center.toFixed(2)} ({m.multiplicity}
                    {m.j_hz.length > 0 ? `, J=${m.j_hz.map((j) => j.toFixed(1)).join(",")}` : ""})
                  </span>
                </div>
                <div className="multiplet-controls" onClick={(e) => e.stopPropagation()}>
                  {isProton &&
                    (calId === m.id ? (
                      <form
                        className="multiplet-cal-inline"
                        onSubmit={(e) => {
                          e.preventDefault();
                          const v = Number(calVal);
                          if (Number.isFinite(v) && v > 0) onCalibrateIntegral(m.id, v);
                          setCalId(null);
                        }}
                      >
                        <input
                          autoFocus
                          type="number"
                          step="0.5"
                          min="0.1"
                          className="mono-input"
                          style={{ width: 48, padding: "2px 4px" }}
                          value={calVal}
                          onChange={(e) => setCalVal(e.target.value)}
                          onKeyDown={(e) => {
                            e.stopPropagation();
                            if (e.key === "Escape") setCalId(null);
                          }}
                        />
                        <button type="submit" className="mini-link-btn">
                          OK
                        </button>
                      </form>
                    ) : (
                      <button
                        type="button"
                        className="mini-link-btn mono"
                        title="Click to calibrate integral H count"
                        onClick={() => {
                          setCalId(m.id);
                          setCalVal(normH != null ? normH.toFixed(1) : "1.0");
                        }}
                      >
                        {normH != null ? `${normH.toFixed(1)}H` : "—"}
                      </button>
                    ))}
                  <button
                    type="button"
                    className="compound-action danger"
                    aria-label={`Delete ${displayLabel}`}
                    title="Delete multiplet"
                    onClick={() => onDeleteMultiplet(m.id)}
                  >
                    ×
                  </button>
                </div>
              </div>
              );
            })}
          </div>
        )}
      </section>

      <section className="inspector-section">
        <div className="panel-section-title">Experimental &amp; Figure Export</div>
        <div className="segmented-choice" role="radiogroup" aria-label="Experimental journal style">
          {(
            [
              ["acs", "ACS"],
              ["nature", "Nature"],
              ["rsc", "RSC"],
            ] as const
          ).map(([id, lbl]) => (
            <button
              key={id}
              type="button"
              role="radio"
              aria-checked={expStyle === id}
              className={`choice-btn ${expStyle === id ? "is-active" : ""}`}
              onClick={() => setExpStyle(id)}
            >
              {lbl}
            </button>
          ))}
        </div>
        <button
          type="button"
          className="secondary-btn wide"
          style={{ marginTop: 6 }}
          onClick={() => onCopyExperimental(expStyle)}
        >
          Copy Experimental ({expStyle.toUpperCase()})
        </button>

        <div className="inset-row" style={{ marginTop: 8 }}>
          <span className="panel-subtitle">Zoom inset (optional ppm)</span>
          <div className="inset-inputs">
            <input
              type="number"
              step="0.1"
              className="mono-input"
              value={insetHigh}
              onChange={(e) => setInsetHigh(e.target.value)}
              placeholder="8.5"
              aria-label="Inset high ppm"
            />
            <span className="muted">–</span>
            <input
              type="number"
              step="0.1"
              className="mono-input"
              value={insetLow}
              onChange={(e) => setInsetLow(e.target.value)}
              placeholder="6.8"
              aria-label="Inset low ppm"
            />
          </div>
          <label className="inspector-checkbox">
            <input
              type="checkbox"
              checked={exportTransparent}
              onChange={(e) => setExportTransparent(e.target.checked)}
            />
            <span>Transparent background</span>
          </label>
        </div>
        <div className="inspector-row-actions" style={{ marginTop: 6 }}>
          <button
            type="button"
            className="secondary-btn"
            style={{ flex: 1 }}
            onClick={() =>
              onExportFigure({
                format: "svg",
                path: null,
                transparentBg: exportTransparent,
                ...parsedInset(),
              })
            }
          >
            Export SVG
          </button>
          <button
            type="button"
            className="secondary-btn"
            style={{ flex: 1 }}
            onClick={() =>
              onExportFigure({
                format: "pdf",
                path: null,
                transparentBg: exportTransparent,
                ...parsedInset(),
              })
            }
          >
            Export PDF
          </button>
        </div>
      </section>

      <section className="inspector-section">
        <div className="panel-section-title">Non-Destructive Recipe Stack</div>
        <ol className="recipe-stack">
          <li className="recipe-step">
            <div className="recipe-step-head">
              <strong>1. Digital Filter</strong>
              <span className="recipe-tag">DIGMOD={state.digmod}</span>
            </div>
            <div className="recipe-step-detail">
              {state.baseoptAlreadyShifted
                ? "baseopt guard: FID already shifted (0 double-shift)"
                : "Mode A convdta + baseopt impulse guard"}
            </div>
          </li>

          <li className="recipe-step">
            <div className="recipe-step-head">
              <strong>2. Apodization &amp; ZF</strong>
              <span className="recipe-tag">f64 rustfft</span>
            </div>
            <div className="recipe-step-detail">
              {state.pulprog} · EM {state.lbHz.toFixed(2)} Hz · {state.zfFactor}× ZF · BLAKE3 DAG
            </div>
          </li>

          <li className="recipe-step">
            <div className="recipe-step-head">
              <strong>3. Phase Correction</strong>
              <button type="button" className="mini-link-btn" onClick={onAutoPhase}>
                ⇧P Auto
              </button>
            </div>
            <div className="recipe-step-detail mono">
              {state.autoPhaseMethod} · PH0 {state.ph0Deg.toFixed(1)}° · PH1 {state.ph1Deg.toFixed(1)}°
            </div>
          </li>

          <li className="recipe-step">
            <div className="recipe-step-head">
              <strong>4. Baseline</strong>
              <label className="mini-toggle">
                <input
                  type="checkbox"
                  checked={state.arplsEnabled}
                  onChange={(e) => onToggleBaseline(e.target.checked)}
                />
                <span>arPLS</span>
              </label>
            </div>
            <div className="recipe-step-detail mono">
              {state.arplsEnabled
                ? `arPLS · λ = 10^${state.arplsLog10Lambda.toFixed(1)} (pentadiagonal)`
                : "Bypassed (raw baseline visible)"}
            </div>
          </li>

          <li className="recipe-step">
            <div className="recipe-step-head">
              <strong>5. Solvent Reference</strong>
              <button type="button" className="mini-link-btn" onClick={onSolventLockRef}>
                L Lock
              </button>
            </div>
            <div className="recipe-step-detail mono">
              {state.solventRefMatched && state.solventRefPpm != null
                ? `${state.solventName} → ${state.solventRefPpm.toFixed(2)} ppm (Fulmer 2010)`
                : `${state.solventName} · unreferenced`}
              {Math.abs(state.manualShiftDeltaPpm) > 1e-4 &&
                ` · Δ ${state.manualShiftDeltaPpm >= 0 ? "+" : ""}${state.manualShiftDeltaPpm.toFixed(3)} ppm`}
            </div>
          </li>
        </ol>
      </section>

      <section className="inspector-section">
        <div className="panel-section-title">Tier-2 Binary Stream</div>
        <dl className="prop-grid">
          <dt>Wire Format</dt>
          <dd className="mono">NMR1 (raw ArrayBuffer)</dd>
          <dt>Window</dt>
          <dd className="mono">
            {state.ppmLeft.toFixed(2)} → {state.ppmRight.toFixed(2)} ppm
          </dd>
          <dt>Frame Size</dt>
          <dd className="mono">{(spectraBytes / 1024).toFixed(1)} KB</dd>
          <dt>Rust Frame Time</dt>
          <dd className="mono">{rustIpcMs.toFixed(2)} ms</dd>
          {state.rawSha256 && (
            <>
              <dt>FID SHA-256</dt>
              <dd className="mono">{state.rawSha256.slice(0, 12)}…</dd>
            </>
          )}
        </dl>
      </section>
    </aside>
  );
});
