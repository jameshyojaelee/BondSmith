import React, { useEffect, useState } from "react";
import {
  appCheckUpdate,
  appDownloadAndOpenUpdate,
  appOpenReleasesPage,
  RELEASES_PAGE_URL,
  type UpdateInfo,
} from "../ipc/client";

export const AUTO_CHECK_UPDATES_KEY = "bondsmith:autoCheckUpdates";
export const LAST_UPDATE_CHECK_AT_KEY = "bondsmith:lastUpdateCheckAt";
export const UPDATE_CHECK_INTERVAL_MS = 24 * 60 * 60 * 1000;

/** `localStorage` flag (default on); never throws in private / restricted storage contexts. */
export function readAutoCheckUpdates(): boolean {
  try {
    return window.localStorage.getItem(AUTO_CHECK_UPDATES_KEY) !== "false";
  } catch {
    return true;
  }
}

/** Returns `true` when at least 24 hours have elapsed since the last recorded automatic check. */
export function shouldRunDailyAutoUpdateCheck(nowMs: number = Date.now()): boolean {
  try {
    const raw = window.localStorage.getItem(LAST_UPDATE_CHECK_AT_KEY);
    if (!raw) return true;
    const prev = Number(raw);
    if (!Number.isFinite(prev) || prev <= 0) return true;
    return nowMs - prev >= UPDATE_CHECK_INTERVAL_MS;
  } catch {
    return true;
  }
}

/** Persists the last update-check timestamp so startup checks run at most once per 24 hours. */
export function recordAutoUpdateCheck(nowMs: number = Date.now()): void {
  try {
    window.localStorage.setItem(LAST_UPDATE_CHECK_AT_KEY, String(nowMs));
  } catch {
    // Storage unavailable: skip persistence.
  }
}

function writeAutoCheckUpdates(on: boolean): void {
  try {
    window.localStorage.setItem(AUTO_CHECK_UPDATES_KEY, on ? "true" : "false");
  } catch {
    // Storage unavailable: the toggle simply does not persist.
  }
}

export interface UpdateModalProps {
  readonly open: boolean;
  readonly onClose: () => void;
  readonly currentVersion: string;
  readonly info: UpdateInfo | null;
  readonly onInfo: (info: UpdateInfo) => void;
  readonly onToast: (kind: "ok" | "info" | "error", text: string) => void;
}

function errorText(err: unknown): string {
  if (err instanceof Error) return err.message;
  return typeof err === "string" ? err : JSON.stringify(err);
}

export const UpdateModal: React.FC<UpdateModalProps> = ({ open, onClose, currentVersion, info, onInfo, onToast }) => {
  const [checking, setChecking] = useState(false);
  const [downloading, setDownloading] = useState(false);
  const [autoCheck, setAutoCheck] = useState<boolean>(readAutoCheckUpdates);
  const [result, setResult] = useState<string | null>(null);

  useEffect(() => {
    if (!open) return;
    const onKey = (e: KeyboardEvent): void => {
      if (e.key === "Escape") {
        e.preventDefault();
        e.stopPropagation();
        onClose();
      }
    };
    window.addEventListener("keydown", onKey, true);
    return () => window.removeEventListener("keydown", onKey, true);
  }, [open, onClose]);

  if (!open) return null;

  const latest = info?.latest_version ?? currentVersion;
  const releaseUrl = info?.release_url || RELEASES_PAGE_URL;
  const canDownload = !!(info?.update_available && info.download_url && info.sha256sums_url && info.asset_name);

  const statusLine = (() => {
    if (checking) return "Checking GitHub Releases…";
    if (!info) return "Not checked yet.";
    if (info.status === "offline_or_private") return "Could not reach GitHub Releases (offline, private, or no release yet).";
    if (info.update_available) return `Version ${info.latest_version} is available.`;
    return "You're on the latest version.";
  })();

  const checkAgain = async (): Promise<void> => {
    setChecking(true);
    setResult(null);
    try {
      recordAutoUpdateCheck();
      onInfo(await appCheckUpdate(currentVersion));
    } finally {
      setChecking(false);
    }
  };

  const download = async (): Promise<void> => {
    if (!info?.download_url || !info.sha256sums_url || !info.asset_name) return;
    setDownloading(true);
    setResult(null);
    try {
      const res = await appDownloadAndOpenUpdate({
        download_url: info.download_url,
        asset_name: info.asset_name,
        sha256sums_url: info.sha256sums_url,
      });
      const digest = typeof res.sha256 === "string" ? `${res.sha256.slice(0, 12)}…` : "ok";
      const msg = `SHA-256 verified (${digest}) · saved to ${res.path ?? "Downloads"}${res.opened ? " · installer opened" : ""}`;
      setResult(msg);
      onToast("ok", "Update downloaded and SHA-256 verified");
    } catch (err) {
      setResult(`Download refused: ${errorText(err)}`);
      onToast("error", `Update download failed: ${errorText(err)}`);
    } finally {
      setDownloading(false);
    }
  };

  return (
    <div className="palette-backdrop update-backdrop" onClick={onClose}>
      <div className="update-dialog" role="dialog" aria-label="Software Update" onClick={(e) => e.stopPropagation()}>
        <header className="update-head">
          <strong>Software Update</strong>
          <button type="button" className="chrome-icon-btn" onClick={onClose} aria-label="Close" title="Close (Esc)">
            ×
          </button>
        </header>

        <div className="update-versions">
          <div>
            <span className="update-label">Installed</span>
            <span className="update-version">v{currentVersion}</span>
          </div>
          <span className="update-arrow">→</span>
          <div>
            <span className="update-label">Latest</span>
            <span className={`update-version ${info?.update_available ? "is-new" : ""}`}>v{latest}</span>
          </div>
        </div>
        <p className="update-status">{statusLine}</p>

        {info?.update_available && info.release_notes.trim() && (
          <pre className="update-notes">{info.release_notes.trim()}</pre>
        )}
        {info?.update_available && !info.download_url && (
          <p className="ai-warn">No installer for this platform in the release; use the releases page.</p>
        )}
        {result && <p className="update-result">{result}</p>}

        <label className="update-auto">
          <input
            type="checkbox"
            checked={autoCheck}
            onChange={(e) => {
              setAutoCheck(e.target.checked);
              writeAutoCheckUpdates(e.target.checked);
            }}
          />
          Check for updates automatically at launch
        </label>

        <div className="update-actions">
          <button
            type="button"
            className="ai-link-btn"
            title={releaseUrl}
            onClick={() => {
              void appOpenReleasesPage().catch((err: unknown) => {
                void navigator.clipboard?.writeText(releaseUrl).catch(() => undefined);
                onToast("error", `Could not open the browser (${errorText(err)}); link copied`);
              });
            }}
          >
            Open Releases Page
          </button>
          <span className="update-spacer" />
          <button type="button" className="chrome-pill-btn" onClick={() => void checkAgain()} disabled={checking || downloading}>
            {checking ? "Checking…" : "Check Again"}
          </button>
          <button
            type="button"
            className="chrome-pill-btn is-primary"
            onClick={() => void download()}
            disabled={!canDownload || downloading || checking}
          >
            {downloading ? "Downloading…" : "Download & Verify SHA-256"}
          </button>
        </div>
      </div>
    </div>
  );
};
