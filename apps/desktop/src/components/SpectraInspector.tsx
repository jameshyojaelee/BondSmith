import React, { useState } from "react";
import type { SpectraState } from "../canvas/SpectraCanvas";
import type { BrukerExperiment, DevBmrbFixture } from "../ipc/client";

export interface SpectraInspectorProps {
  readonly state: SpectraState;
  readonly devFixtures: readonly DevBmrbFixture[];
  readonly lastIpcMs: number;
  readonly lastPayloadBytes: number;
  readonly onUpdateState: (patch: Partial<SpectraState>) => void;
  readonly onToggleBaseline: (enabled: boolean) => void;
  readonly onAutoPhase: () => void;
  readonly onSolventLockRef: () => void;
  readonly onLoadBrukerFolder: (folderPath: string) => void;
  readonly onPickBrukerFolder: () => void;
  readonly onPickBrukerFile: () => void;
  /** Every experiment discovered by the last import (sample folder / zip with several expnos). */
  readonly experiments: readonly BrukerExperiment[];
  readonly onSelectExperiment: (exp: BrukerExperiment) => void;
}

export const SpectraInspector: React.FC<SpectraInspectorProps> = ({
  state,
  devFixtures,
  lastIpcMs,
  lastPayloadBytes,
  onToggleBaseline,
  onAutoPhase,
  onSolventLockRef,
  onLoadBrukerFolder,
  onPickBrukerFolder,
  onPickBrukerFile,
  experiments,
  onSelectExperiment,
}) => {
  const [folderDraft, setFolderDraft] = useState<string>(
    state.loadedFolder ?? devFixtures[0]?.path ?? "tests/oracle/fixtures/bmrb/bmse000427_1H",
  );

  React.useEffect(() => {
    if (state.loadedFolder) {
      setFolderDraft(state.loadedFolder);
    }
  }, [state.loadedFolder]);

  return (
    <aside className="inspector" aria-label="1D NMR recipe stack inspector">
      <section className="inspector-section">
        <div className="panel-section-title">Bruker 1D FID Input</div>
        <button type="button" className="primary-btn wide" onClick={onPickBrukerFolder}>
          Open Bruker Folder…
        </button>
        <button type="button" className="secondary-btn wide" onClick={onPickBrukerFile}>
          Open ZIP / File…
        </button>
        <p className="panel-hint">Or drop a folder, .zip, fid or 1r anywhere in the window.</p>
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
              {state.pulprog} · EM 0.30 Hz · 2× ZF · BLAKE3 DAG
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
                ? `${state.solventName} → ${state.solventRefPpm.toFixed(2)} ppm (from acqus · Fulmer 2010)`
                : `${state.solventName} · unreferenced`}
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
          <dd className="mono">{(lastPayloadBytes / 1024).toFixed(1)} KB</dd>
          <dt>Rust Frame Time</dt>
          <dd className="mono">{lastIpcMs.toFixed(2)} ms</dd>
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
};
