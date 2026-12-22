import { defineConfig } from "vite";
import react from "@vitejs/plugin-react";
import path from "node:path";

const host = process.env.TAURI_DEV_HOST;
const isOsiMobile = process.env.VITE_OSI_MOBILE === "1";

export default defineConfig({
  base: "./",
  publicDir: isOsiMobile ? false : "public",
  plugins: [react()],
  clearScreen: false,
  resolve: {
    alias: {
      "@fonts": path.resolve(__dirname, "../../assets/fonts"),
      "@bondsmith/wasm-engine": path.resolve(
        __dirname,
        isOsiMobile ? "src/wasm/bondsmith_wasm.js" : "src/ipc/wasmEngineStub.ts",
      ),
    },
  },
  server: {
    port: 1420,
    strictPort: true,
    host: host || false,
    hmr: host
      ? {
          protocol: "ws",
          host,
          port: 1421,
        }
      : undefined,
    fs: {
      allow: [path.resolve(__dirname, "../..")],
    },
    watch: {
      ignored: ["**/src-tauri/**"],
    },
  },
  build: {
    outDir: isOsiMobile ? "dist-ios" : "dist",
    emptyOutDir: true,
    target: process.env.TAURI_ENV_PLATFORM === "windows" ? "chrome105" : "safari15",
    minify: !process.env.TAURI_ENV_DEBUG ? "esbuild" : false,
    sourcemap: !!process.env.TAURI_ENV_DEBUG,
  },
});
