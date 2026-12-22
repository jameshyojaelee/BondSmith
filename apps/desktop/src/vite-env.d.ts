/// <reference types="vite/client" />

interface ImportMetaEnv {
  /** "1" when building the Open Science Infra module (native iOS host and web app). */
  readonly VITE_OSI_MOBILE?: string;
}

/**
 * `crates/bondsmith-wasm`, built into `src/wasm/` by `npm run build:wasm`. `vite.config.ts` maps
 * the name to a stub in the desktop build, which runs the native engine.
 */
declare module "@bondsmith/wasm-engine" {
  /** Downloads and starts the module. */
  export default function init(): Promise<unknown>;
  export function dispatch_json(cmd: string, argsJson: string): string;
  export function dispatch_binary(cmd: string, argsJson: string): Uint8Array<ArrayBuffer>;
}
