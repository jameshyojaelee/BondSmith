/**
 * BondSmith's engine inside the page (`crates/bondsmith-wasm`), for browsers and the iOS Safari
 * web app, where the native `plugin:bondsmith|*` does not exist. Works offline once loaded.
 *
 * Same command names, arguments and replies as the native plugin. The one difference: a page has
 * no file system, so commands that open a `path` also get the file's contents.
 */
import { osiPlatform } from "./osiBridge";

type Engine = typeof import("@bondsmith/wasm-engine");

const BINARY_COMMANDS: ReadonlySet<string> = new Set(["draw_get_scene_binary", "drag_phase_frame"]);

const FILE_COMMANDS: ReadonlySet<string> = new Set([
  "draw_import_file",
  "spectra_import_path",
  "spectra_load_overlay_path",
  "study_open_path",
]);

/** The error of `drag_phase_frame` while no spectrum is open. */
export const NO_SPECTRUM_LOADED = "no spectrum loaded";

let engine: Promise<Engine> | null = null;

function loadEngine(): Promise<Engine> {
  engine ??= import("@bondsmith/wasm-engine")
    .then(async (module) => {
      await module.default();
      return module;
    })
    .catch((err: unknown) => {
      engine = null; // the next command tries again, e.g. once back online
      const reason = err instanceof Error ? err.message : String(err);
      throw new Error(`BondSmith's engine could not be loaded (${reason}). Check the connection and reload.`);
    });
  return engine;
}

/** Files of the last drop, by the path handed to the engine. */
const droppedFiles = new Map<string, string>();

/** Keeps dropped files readable and returns the paths to open them with. */
export async function registerDroppedFiles(files: readonly File[]): Promise<string[]> {
  const contents = await Promise.all(files.map(readBase64));
  droppedFiles.clear();
  return files.map((file, i) => {
    const path = `Dropped/${i}/${file.name}`;
    droppedFiles.set(path, contents[i]!);
    return path;
  });
}

function readBase64(file: File): Promise<string> {
  return new Promise((resolve, reject) => {
    const reader = new FileReader();
    reader.onload = () => {
      const url = String(reader.result);
      resolve(url.slice(url.indexOf(",") + 1));
    };
    // What a dropped folder ends up as, too.
    reader.onerror = () => reject(new Error(`Could not read ${file.name}. Compress a folder to a .zip first.`));
    reader.readAsDataURL(file);
  });
}

async function readFileBase64(path: string): Promise<string> {
  const dropped = droppedFiles.get(path);
  if (dropped !== undefined) return dropped;
  // Files sent by another studio are stored with their handoff, not in the vault.
  const handoffId = /^OSI-Vault\/Handoff\/([^/]+)\//.exec(path)?.[1];
  const file = handoffId ? await osiPlatform.consumeHandoff(handoffId) : await osiPlatform.vaultReadBytes(path);
  return file.bytesBase64;
}

/** Runs `cmd` in the browser engine. Rejects with an `Error` that carries the engine's message. */
export async function invokeWasmEngine<T>(cmd: string, args: Record<string, unknown> = {}): Promise<T> {
  const module = await loadEngine();
  const path = args.path;
  const withFile =
    FILE_COMMANDS.has(cmd) && typeof path === "string"
      ? { ...args, bytesBase64: await readFileBase64(path) }
      : args;
  const json = JSON.stringify(withFile);
  try {
    if (BINARY_COMMANDS.has(cmd)) return module.dispatch_binary(cmd, json).buffer as T;
    return JSON.parse(module.dispatch_json(cmd, json)) as T;
  } catch (err) {
    if (err instanceof WebAssembly.RuntimeError) {
      console.error(err);
      throw new Error("BondSmith's engine stopped unexpectedly. Reload the page to continue.");
    }
    throw err instanceof Error ? err : new Error(String(err));
  }
}
