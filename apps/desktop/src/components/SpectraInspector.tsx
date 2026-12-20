import React, { useState } from "react";
import type { SpectraState } from "../canvas/SpectraCanvas";
import type { DevBmrbFixture } from "../ipc/client";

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
}

const FULMER_SOLVENTS: ReadonlyArray<{ readonly name: string; readonly ppm: number }> = [
  { name: "CDCl₃", ppm: 7.26 },
  { name: "DMSO-d₆", ppm: 2.5 },
  { name: "CD₃OD", ppm: 3.31 },
  { name: "D₂O", ppm: 4.79 },
  { name: "Acetone-d₆", ppm: 2.05 },
  { name: "C₆D₆", ppm: 7.16 },
];

export const SpectraInspector: React.FC<SpectraInspectorProps> = ({
  state,
  devFixtures,
  lastIpcMs,
  lastPayloadBytes,
  onUpdateState,
  onToggleBaseline,
  onAutoPhase,
  onSolventLockRef,
  onLoadBrukerFolder,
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
        {devFixtures.length > 0 && (
          <div className="solvent-row" style={{ marginBottom: 6 }}>
            <select
              className="solvent-select"
              aria-label="Quick-load CC0 BMRB Bruker 1D fixture"
              defaultValue=""
              onChange={(e) => {
                if (e.target.value) {
                  setFolderDraft(e.target.value);
                  onLoadBrukerFolder(e.target.value);
                }
              }}
            >
              <option value="" disabled>
                Quick-load CC0 BMRB fixture...
              </option>
              {devFixtures.map((fx) => (
                <option key={fx.id} value={fx.path}>
                  {fx.label}
                </option>
              ))}
            </select>
          </div>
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
        <p className="inspector-caption">
          Or drag any Bruker 1D folder (<code>fid</code> + <code>acqus</code> + <code>1r</code>) directly onto the viewport.
        </p>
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
            <div className="solvent-row">
              <select
                className="solvent-select"
                value={state.solventName}
                onChange={(e) => {
                  const found = FULMER_SOLVENTS.find((sv) => sv.name === e.target.value);
                  if (found) {
                    onUpdateState({ solventName: found.name, solventRefPpm: found.ppm });
                  }
                }}
              >
                {FULMER_SOLVENTS.map((sv) => (
                  <option key={sv.name} value={sv.name}>
                    {sv.name} ({sv.ppm.toFixed(2)} ppm)
                  </option>
                ))}
              </select>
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
