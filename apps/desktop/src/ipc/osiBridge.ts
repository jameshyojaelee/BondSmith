/**
 * Typed client for the Open Science Infra iOS/iPadOS Host Context (`window.__OSI_HOST__`)
 * and the shared `plugin:osi-platform|*` native Swift/Rust bridge.
 *
 * Conforms 100% to OpenScienceInfra-iOS STUDIO_CONTRACT.md (v1) and
 * packages/osi-mobile-kit/src/bridge.ts.
 */

export interface SafeAreaInsets {
  top: number;
  right: number;
  bottom: number;
  left: number;
}

export interface OsiHostContext {
  readonly schemaVersion: 1;
  readonly hostVersion: string;
  readonly platform: "ios" | "ipados";
  /** `"pwa"` when the host is the web app in a browser; absent in the native iOS app. */
  readonly runtime?: "pwa";
  readonly studioSlug: string;
  readonly vaultRoot: string;
  readonly safeAreaInsets: SafeAreaInsets;
  readonly applePencilConnected: boolean;
  readonly pendingOpenFile?: string | null;
  readonly pendingHandoffId?: string | null;
  readonly returnToHub: () => void;
  readonly openStudio: (
    slug: string,
    options?: { handoffId?: string; filePath?: string },
  ) => Promise<void>;
}

export interface OsiSystemInfo {
  deviceClass: "iphone" | "ipad" | "desktop";
  osVersion: string;
  memoryTierMb: number;
  safeAreaInsets: SafeAreaInsets;
  vaultRoot: string;
  strictOffline: boolean;
  applePencilSupported: boolean;
}

export interface PickedFile {
  path: string;
  name: string;
  extension: string;
  sizeBytes: number;
}

export interface MultiUtiClipboardPayload {
  pdfBase64?: string;
  svgString?: string;
  pngBase64?: string;
  plainText?: string;
  customUti?: string;
  customDataBase64?: string;
}

export interface LabImageCaptureOptions {
  format?: "dng" | "tiff" | "png";
  lockExposure?: boolean;
  showAlignmentGrid?: boolean;
  label?: string;
}

export interface LabImageCaptureResult {
  path: string;
  name: string;
  width: number;
  height: number;
  bitDepth: number;
  format: string;
  sha256: string;
}

export interface VideoExportCapabilities {
  available: boolean;
  backend: "avassetwriter" | "unavailable";
  encoders: {
    h264: boolean;
    hevc: boolean;
    gif: boolean;
    webp: boolean;
  };
}

export interface VideoExportStartRequest {
  width: number;
  height: number;
  fps: number;
  format: "mp4" | "hevc" | "gif" | "webp";
  suggestedName: string;
  totalFrames?: number;
}

export interface HandoffPayload {
  handoffId: string;
  fromStudio: string;
  toStudio: string;
  mimeType: string;
  label: string;
  fileName: string;
  filePath: string;
  createdAtIso: string;
  metadata?: Record<string, unknown>;
}

export interface OsiOpenFileEvent {
  path: string;
  extension?: string;
  targetStudio?: string;
}

export interface OsiHandoffReceivedEvent {
  handoffId: string;
  fromStudio: string;
  toStudio: string;
  mimeType: string;
  filePath?: string;
  label?: string;
}

export type HapticStyle = "light" | "medium" | "heavy" | "selection" | "success" | "warning";

type RawInvoke = <T = unknown>(cmd: string, args?: Record<string, unknown>) => Promise<T>;
type RawListen = <T = unknown>(
  event: string,
  handler: (ev: { payload: T }) => void,
) => Promise<() => void>;

declare global {
  interface Window {
    __OSI_HOST__?: OsiHostContext;
    __TAURI__?: { core?: { invoke?: RawInvoke }; event?: { listen?: RawListen } };
    __TAURI_INTERNALS__?: { invoke?: RawInvoke };
  }
}

export function getOsiHost(): OsiHostContext | null {
  if (typeof window === "undefined") return null;
  return window.__OSI_HOST__ ?? null;
}

export function isOsiMobileHost(): boolean {
  return getOsiHost() !== null;
}

/**
 * Whether a native BondSmith (desktop app or iOS host) answers commands. The web app also defines
 * `window.__TAURI__`, but only for `plugin:osi-platform|*`.
 */
export function hasNativeBondSmithPlugin(): boolean {
  return typeof window !== "undefined" && "__TAURI_INTERNALS__" in window && getOsiHost()?.runtime !== "pwa";
}

function getRawInvoke(): RawInvoke | null {
  if (typeof window === "undefined") return null;
  return window.__TAURI__?.core?.invoke ?? window.__TAURI_INTERNALS__?.invoke ?? null;
}

/**
 * Invoke a studio-scoped command:
 * - On desktop standalone: `invoke(cmd, args)`
 * - Inside OpenScienceInfra-iOS: `invoke("plugin:<slug>|<cmd>", args)`
 */
export async function invokeStudio<T = unknown>(
  slug: string,
  cmd: string,
  args?: Record<string, unknown>,
): Promise<T> {
  const raw = getRawInvoke();
  if (!raw) {
    throw new Error(`Tauri IPC unavailable for ${slug}:${cmd}`);
  }
  const qualified =
    isOsiMobileHost() && !cmd.startsWith("plugin:") ? `plugin:${slug}|${cmd}` : cmd;
  return raw<T>(qualified, args);
}

/**
 * Invoke a shared native iOS platform command (`plugin:osi-platform|<cmd>`).
 */
export async function invokeOsiPlatform<T = unknown>(
  cmd: string,
  args?: Record<string, unknown>,
): Promise<T> {
  const raw = getRawInvoke();
  if (!raw) {
    throw new Error(`OSI platform IPC unavailable for ${cmd}`);
  }
  return raw<T>(`plugin:osi-platform|${cmd}`, args);
}

export const osiPlatform = {
  getSystemInfo: () => invokeOsiPlatform<OsiSystemInfo>("get_system_info"),
  setStrictOffline: (enabled: boolean) =>
    invokeOsiPlatform<boolean>("set_strict_offline", { enabled }),
  pickFiles: (extensions: string[], multiple = true) =>
    invokeOsiPlatform<PickedFile[]>("pick_files", { extensions, multiple }),
  pickFolder: (purpose?: string) =>
    invokeOsiPlatform<PickedFile | null>("pick_folder", { purpose: purpose ?? null }),
  saveOrShareFile: (
    suggestedName: string,
    bytesBase64: string,
    mimeType = "application/octet-stream",
    anchorRect?: { x: number; y: number; width: number; height: number },
  ) =>
    invokeOsiPlatform<{ path: string; shared: boolean }>("save_or_share_file", {
      suggestedName,
      bytesBase64,
      mimeType,
      anchorRect: anchorRect ?? null,
    }),
  vaultList: (studioSlug?: string) =>
    invokeOsiPlatform<PickedFile[]>("vault_list", { studioSlug: studioSlug ?? null }),
  vaultReadBytes: (path: string) =>
    invokeOsiPlatform<{ bytesBase64: string; sizeBytes: number }>("vault_read_bytes", { path }),
  vaultWriteBytes: (studioSlug: string, relativeName: string, bytesBase64: string) =>
    invokeOsiPlatform<PickedFile>("vault_write_bytes", {
      studioSlug,
      relativeName,
      bytesBase64,
    }),
  writeClipboardMultiUti: (payload: MultiUtiClipboardPayload) =>
    invokeOsiPlatform<{ ok: boolean }>("write_clipboard_multi_uti", { payload }),
  captureLabImage: (options: LabImageCaptureOptions = {}) =>
    invokeOsiPlatform<LabImageCaptureResult | null>("capture_lab_image", { options }),
  videoExportProbe: () =>
    invokeOsiPlatform<VideoExportCapabilities>("video_export_probe"),
  videoExportStart: (request: VideoExportStartRequest) =>
    invokeOsiPlatform<{ sessionId: string }>("video_export_start", { request }),
  videoExportPushFrame: (sessionId: string, frameIndex: number, rgbaBase64: string) =>
    invokeOsiPlatform<void>("video_export_push_frame", { sessionId, frameIndex, rgbaBase64 }),
  videoExportFinish: (sessionId: string) =>
    invokeOsiPlatform<{ path: string; sizeBytes: number; durationSec: number }>(
      "video_export_finish",
      { sessionId },
    ),
  videoExportCancel: (sessionId: string) =>
    invokeOsiPlatform<void>("video_export_cancel", { sessionId }),
  createHandoff: (input: {
    fromStudio: string;
    toStudio: string;
    mimeType: string;
    label: string;
    fileName: string;
    bytesBase64: string;
    metadata?: Record<string, unknown>;
  }) => invokeOsiPlatform<HandoffPayload>("create_handoff", { input }),
  consumeHandoff: (handoffId: string) =>
    invokeOsiPlatform<{ payload: HandoffPayload; bytesBase64: string }>("consume_handoff", {
      handoffId,
    }),
  listHandoffs: (toStudio?: string) =>
    invokeOsiPlatform<HandoffPayload[]>("list_handoffs", { toStudio: toStudio ?? null }),
  triggerHaptic: (style: HapticStyle = "light") =>
    invokeOsiPlatform<void>("trigger_haptic", { style }).catch(() => {}),
  ensureOdrPack: (tag: string) =>
    invokeOsiPlatform<{ tag: string; ready: boolean; mountPath: string | null }>(
      "ensure_odr_pack",
      { tag },
    ),
};

/**
 * Subscribe to host lifecycle events (`osi:memory-warning`, `osi:open-file`,
 * `osi:handoff-received`, `osi:pencil-double-tap`).
 */
export async function listenOsiEvent<T = unknown>(
  eventName: string,
  handler: (payload: T) => void,
): Promise<() => void> {
  if (typeof window === "undefined") return () => {};
  const listen = window.__TAURI__?.event?.listen;
  if (listen) {
    return listen<T>(eventName, (ev) => handler(ev.payload));
  }
  const domHandler = (ev: Event) => {
    handler((ev as CustomEvent<T>).detail);
  };
  window.addEventListener(eventName, domHandler);
  return () => window.removeEventListener(eventName, domHandler);
}

/**
 * Mark document root with `osi-mobile-host` class when running inside OpenScienceInfra-iOS.
 */
export function initOsiMobileDocument(slug?: string): OsiHostContext | null {
  const host = getOsiHost();
  if (host && typeof document !== "undefined") {
    document.documentElement.classList.add("osi-mobile-host");
    document.body.classList.add("osi-mobile-host");
    if (slug) {
      document.documentElement.dataset.osiStudio = slug;
    }
  }
  return host;
}
