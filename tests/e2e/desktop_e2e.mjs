#!/usr/bin/env node
/**
 * BondSmith desktop headless-Chromium interactive E2E suite.
 *
 *   node tests/e2e/desktop_e2e.mjs [path/to/apps/desktop/dist] [--headed] [--quick]
 *
 * Serves the compiled Vite `dist/` at `/`, injects a deterministic mock Tauri v2 IPC
 * bridge (tests/e2e/lib/tauri_mock.js) BEFORE the bundle runs, and drives the REAL
 * React + Canvas2D + rbush + DemandScheduler frontend over raw CDP with local Chrome.
 * No npm installs. Writes tests/e2e/out/desktop_e2e_report.{md,json} + screenshots.
 * Exit code 1 if any check FAILs.
 *
 * Does NOT build the app: run `pnpm --filter @bondsmith/desktop build` first if
 * you want to test fresh sources.
 */

import { createHash } from 'node:crypto';
import { existsSync, mkdirSync, readFileSync, readdirSync, writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { Page, Results, launchChrome, serveStatic, sleep } from './lib/cdp.mjs';

const HERE = dirname(fileURLToPath(import.meta.url));
const ROOT = resolve(HERE, '../..');
const argv = process.argv.slice(2);
const DIST = resolve(argv.find((a) => !a.startsWith('--')) || join(ROOT, 'apps/desktop/dist'));
const HEADED = argv.includes('--headed');
const QUICK = argv.includes('--quick'); // skips the per-button reload dead-button sweep
const ONLY_SWEEP = argv.includes('--only-sweep'); // runs only Phase 7 dead-button sweep
const WORKERS_ARG = argv.find((a) => a.startsWith('--workers='));
const SWEEP_WORKERS = Math.max(
  1,
  Math.min(12, Number(WORKERS_ARG ? WORKERS_ARG.split('=')[1] : process.env.BONDSMITH_E2E_WORKERS || 8) || 8),
);
const OUT = join(HERE, 'out');
mkdirSync(OUT, { recursive: true });

const { Meta, Shift, Alt } = Page.MOD;
const R = new Results('BondSmith Desktop E2E (headless Chromium + mock Tauri IPC)');

// ---- Build fingerprint --------------------------------------------------------
if (!existsSync(join(DIST, 'index.html'))) {
  console.error(`No dist at ${DIST}. Build first: pnpm --filter @bondsmith/desktop build`);
  process.exit(2);
}
const bundles = readdirSync(join(DIST, 'assets')).filter((f) => /^index-.*\.js$/.test(f));
const bundleSha = bundles
  .map((f) => `${f} sha256:${createHash('sha256').update(readFileSync(join(DIST, 'assets', f))).digest('hex').slice(0, 16)}`)
  .join(', ');
console.log(`dist: ${DIST}\nbundle: ${bundleSha}`);

const CAPABILITY = JSON.parse(readFileSync(join(ROOT, 'apps/desktop/src-tauri/capabilities/default.json'), 'utf8'));
const MOCK = `window.__grantedPermissions = ${JSON.stringify(CAPABILITY.permissions)};\n`
  + readFileSync(join(HERE, 'lib/tauri_mock.js'), 'utf8');
const HELPERS = `(() => {
  window.__e2e = {
    canvasStats(sel = '.viewport-canvas', region = null) {
      const c = document.querySelector(sel);
      if (!c || !c.width || !c.height) return null;
      let sx = 0, sy = 0, sw = c.width, sh = c.height;
      if (region) {
        const r = c.getBoundingClientRect(), k = c.width / r.width;
        sx = Math.max(0, Math.round((region.x - r.left) * k)); sy = Math.max(0, Math.round((region.y - r.top) * k));
        sw = Math.min(c.width - sx, Math.round(region.w * k)); sh = Math.min(c.height - sy, Math.round(region.h * k));
      }
      const d = c.getContext('2d').getImageData(sx, sy, sw, sh).data;
      let h = 2166136261 >>> 0, nonBg = 0, colored = 0, black = 0, white = 0;
      const br = d[0], bg = d[1], bb = d[2];
      for (let i = 0; i < d.length; i += 4) {
        const r = d[i], g = d[i + 1], b = d[i + 2];
        h = Math.imul(h ^ r ^ (g << 8) ^ (b << 16), 16777619) >>> 0;
        if (Math.abs(r - br) + Math.abs(g - bg) + Math.abs(b - bb) > 24) nonBg++;
        if (Math.max(r, g, b) - Math.min(r, g, b) > 40) colored++;
        if (r < 30 && g < 30 && b < 30) black++;
        if (r > 250 && g > 250 && b > 250) white++;
      }
      return { hash: h.toString(16), w: c.width, h: c.height, bg: [br, bg, bb], nonBg, colored, black, white,
               cursor: getComputedStyle(c).cursor, px: sw * sh };
    },
    pixel(sel, x, y) {
      const c = document.querySelector(sel);
      const dpr = c.width / c.getBoundingClientRect().width;
      return Array.from(c.getContext('2d').getImageData(Math.round(x * dpr), Math.round(y * dpr), 1, 1).data);
    },
    rect(sel) { const el = document.querySelector(sel); if (!el) return null; const r = el.getBoundingClientRect(); return { x: r.left, y: r.top, w: r.width, h: r.height }; },
    text(sel) { return Array.from(document.querySelectorAll(sel)).map((e) => e.textContent.trim()); },
  };
})();`;

// ---- Harness ------------------------------------------------------------------
const server = await serveStatic(DIST);
const chrome = await launchChrome({ headless: !HEADED });
console.log(`chrome: ${chrome.version.product}`);
const allErrors = [];
const allUnmocked = new Set();
// Commands that only read state; anything else logged during a canvas gesture counts as a mutation.
const READ_ONLY = /^(get_runtime_status|list_dev_bmrb_fixtures|study_state|draw_get_scene_binary|draw_get_scene_json|draw_preview_edit|draw_refresh_properties|draw_validate_structure|scheme_list_templates|drag_phase_frame|ai_detect_providers|ai_list_models|ai_update_selection|mcp_get_hub_info|app_check_update|document_is_dirty|app_consume_pending_open_paths|spectra_get_multiplets|assign_list_links|chem_structure_to_name|chem_compute_descriptors|chem_simulate_isotope|chem_compute_stoichiometry|chem_search_names|chem_resolve_name|chem_list_templates|chem_generate_conformer_3d|nmr_predict_shifts|nmr_auto_assign|plugin:event\|.*)$/;
let page;

async function createAppPage({ clearStorage = true, extraInit = '', isolated = false, settleMs = 150 } = {}) {
  const p = isolated ? await chrome.newIsolatedPage() : await chrome.newPage();
  await p.init({ viewport: { width: 1440, height: 900 }, deviceScaleFactor: 1 });
  await p.send('Emulation.setEmulatedMedia', { features: [{ name: 'prefers-color-scheme', value: 'light' }] });
  await p.addInitScript(MOCK);
  if (extraInit) {
    await p.addInitScript(extraInit);
  }
  await p.addInitScript(HELPERS);
  if (clearStorage) {
    await p.addInitScript(`try { if (!sessionStorage.getItem('e2e-clean')) { localStorage.clear(); sessionStorage.setItem('e2e-clean', '1'); } } catch {}`);
  }
  await p.goto(server.origin + '/');
  await p.waitFor(`document.querySelector('.titlebar') && window.__ipcLog.some(e => e.cmd === 'draw_get_scene_binary')`, 10000, 20);
  if (settleMs > 0) await sleep(settleMs);
  return p;
}

async function freshPage({ clearStorage = true, extraInit = '' } = {}) {
  if (page) {
    allErrors.push(...page.errors.map((e) => ({ ...e, phase: page.phase })));
    for (const c of await page.eval('window.__ipcUnmocked').catch(() => [])) allUnmocked.add(c);
    await page.close();
  }
  page = await createAppPage({ clearStorage, extraInit, isolated: false, settleMs: 180 });
  return page;
}
async function settle(ms = 180) {
  await sleep(ms);
}
const ipcLen = () => page.eval('window.__ipcLog.length');
const ipcSince = (n) => page.eval(`window.__ipcLog.slice(${n})`);
const stats = (sel = '.viewport-canvas', region = null) => page.eval(`window.__e2e.canvasStats(${JSON.stringify(sel)}, ${JSON.stringify(region)})`);
const statusMsg = () => page.eval(`document.querySelector('.status-bar .status-item')?.textContent || ''`);
const activeModeText = () => page.eval(`document.querySelector('.mode-tab.is-active')?.textContent.trim() || ''`);
const blur = () => page.eval(`document.activeElement && document.activeElement.blur && document.activeElement.blur(), true`);
async function parkMouse() {
  // Move pointer onto the titlebar so no canvas hover/crosshair keeps state dirty.
  const tb = await page.eval(`window.__e2e.rect('.study-breadcrumb') || window.__e2e.rect('.titlebar')`);
  await page.mouse('mouseMoved', tb.x + 4, tb.y + tb.h / 2);
}
async function pressAndCollect(key, modifiers = 0, waitMs = 200) {
  const n = await ipcLen();
  await page.key(key, { modifiers });
  await settle(waitMs);
  return ipcSince(n);
}
const fmtIpc = (log) => log.map((e) => `${e.cmd}${e.args && Object.keys(e.args).length ? ' ' + JSON.stringify(e.args) : ''}`).join(' | ').slice(0, 300);

// Draw-canvas screen<->world calibration via the status bar "(x, y) pt" readout.
async function calibrateDraw() {
  const r = await page.eval(`window.__e2e.rect('.viewport-stage')`);
  const read = async (x, y) => {
    await page.mouse('mouseMoved', x, y);
    await settle(60);
    const t = await page.eval(`Array.from(document.querySelectorAll('.status-bar .status-item')).map(e=>e.textContent).find(t=>/\\) pt$/.test(t)) || ''`);
    const m = t.match(/\(([-\d.]+), ([-\d.]+)\) pt/);
    return m ? [Number(m[1]), Number(m[2])] : null;
  };
  const s1 = [r.x + r.w * 0.3, r.y + r.h * 0.3];
  const s2 = [r.x + r.w * 0.7, r.y + r.h * 0.7];
  const w1 = await read(...s1);
  const w2 = await read(...s2);
  if (!w1 || !w2) return null;
  const kx = (s2[0] - s1[0]) / (w2[0] - w1[0]);
  const ky = (s2[1] - s1[1]) / (w2[1] - w1[1]);
  return {
    rect: r,
    toScreen: ([wx, wy]) => [s1[0] + (wx - w1[0]) * kx, s1[1] + (wy - w1[1]) * ky],
    pxPerPt: kx,
  };
}
async function hoverBadge(x, y) {
  await page.mouse('mouseMoved', x, y);
  await settle(70);
  return page.eval(`(() => {
    const el = document.querySelector('.status-bar .status-badge');
    if (!el) return '';
    const kind = el.getAttribute('data-hit-kind');
    const id = el.getAttribute('data-hit-id');
    return kind && id ? kind + ': ' + id + ' | ' + el.textContent.trim() : el.textContent.trim();
  })()`);
}

try {
  if (!ONLY_SWEEP) {
  // =============================================================================
  // 0. Boot
  // =============================================================================
  page = await freshPage();
  page.phase = 'boot';
  const bootLog = await ipcSince(0);
  const bootCmds = new Set(bootLog.map((e) => e.cmd));
  for (const c of ['get_runtime_status', 'list_dev_bmrb_fixtures', 'draw_get_scene_binary', 'plugin:event|listen']) {
    R.record('Boot', `IPC ${c} on startup`, bootCmds.has(c));
  }
  const boot = await stats();
  R.record('Boot', 'Draw canvas renders non-blank BSDS scene', boot && boot.nonBg > 200, boot && `${boot.nonBg} ink px of ${boot.px}`);
  const rafBoot = await page.eval('window.__raf');
  R.record('Boot', 'rAF runs in headless (harness sanity)', rafBoot.executed > 0, `executed=${rafBoot.executed}`);
  const bootErrs = page.errors.filter((e) => !/\/favicon\.ico/.test(e.text)); // headless-only request, never made by the Tauri webview
  R.record('Boot', '0 console/page errors on load', bootErrs.length === 0, bootErrs.map((e) => e.text).join(' ; ').slice(0, 300) || '0');
  await page.eval(`document.title`).then((t) => R.record('Boot', 'Document title', t === 'BondSmith', t));
  writeFileSync(join(OUT, 'desktop_draw_boot.png'), await page.screenshot());

  // =============================================================================
  // 1. Mode switching (⌘1 / ⌘2 / ⌘3, tab clicks, native menu events)
  // =============================================================================
  page.phase = 'modes';
  await parkMouse();
  for (const [k, label, sel] of [
    ['2', 'Spectra', '.spectra-pill-bar'],
    ['3', 'Assign', '.mode-tab.is-active'],
    ['1', 'Draw', '.tool-rail'],
  ]) {
    await page.key(k, { modifiers: Meta });
    await settle(220);
    const t = await activeModeText();
    const present = await page.eval(`!!document.querySelector(${JSON.stringify(sel)})`);
    R.record('Modes', `⌘${k} → ${label}`, t.includes(label) && present, `active tab="${t}"`);
  }
  for (const label of ['Spectra', 'Assign', 'Draw']) {
    const idx = ['Draw', 'Spectra', 'Assign'].indexOf(label);
    await page.clickSelector(`.mode-segmented .mode-tab:nth-child(${idx + 1})`);
    await settle(200);
    R.record('Modes', `Click tab → ${label}`, (await activeModeText()).includes(label));
  }
  for (const [payload, label] of [['view.mode_spectra', 'Spectra'], ['view.mode_assign', 'Assign'], ['view.mode_draw', 'Draw']]) {
    const n = await page.eval(`window.__mockEmit('bondsmith://menu-action', ${JSON.stringify(payload)})`);
    await settle(200);
    R.record('Modes', `Native menu event ${payload}`, n > 0 && (await activeModeText()).includes(label), `listeners=${n}`);
  }
  // Assign-mode workbench renders & routes back
  await page.key('3', { modifiers: Meta });
  await settle(250);
  const assignBtns = await page.eval(`Array.from(document.querySelectorAll('.assign-workbench button')).map(b=>b.textContent.trim())`);
  R.record('Modes', 'Assign workbench renders', assignBtns.length >= 4 && await page.eval(`!!document.querySelector('.assign-workbench')`), assignBtns.slice(0, 6).join(' / '));
  writeFileSync(join(OUT, 'desktop_assign.png'), await page.screenshot());
  await page.eval(`Array.from(document.querySelectorAll('.assign-workbench button')).find(b => /Draw/.test(b.textContent || ''))?.click()`);
  await settle(200);
  R.record('Modes', 'Assign → "⌘1 Draw" button', (await activeModeText()).includes('Draw'));

  // =============================================================================
  // 2. Theme: Light ↔ Dark ↔ ⇧⌘P Print Preview Lock
  // =============================================================================
  page.phase = 'theme';
  await parkMouse();
  await settle(150);
  const themeProbe = `(() => {
    const cs = (s, p) => { const el = document.querySelector(s); return el ? getComputedStyle(el)[p] : null; };
    return { body: cs('body', 'backgroundColor'), titlebar: cs('.titlebar', 'backgroundColor'), stage: cs('.viewport-stage', 'backgroundColor'),
             ink: cs('.status-bar', 'color'), chromeVar: getComputedStyle(document.documentElement).getPropertyValue('--bg-chrome').trim(),
             dataTheme: document.documentElement.getAttribute('data-theme') };
  })()`;
  const lum = (rgb) => {
    const m = (rgb || '').match(/\d+(\.\d+)?/g);
    if (!m) return null;
    const [r, g, b] = m.slice(0, 3).map(Number);
    return (0.2126 * r + 0.7152 * g + 0.0722 * b) / 255;
  };
  const light = await page.eval(themeProbe);
  R.record('Theme', 'Light mode chrome is light', lum(light.titlebar) > 0.8, `titlebar ${light.titlebar}, ink ${light.ink}`);
  const toggleSel = `(() => {
    const b = Array.from(document.querySelectorAll('button,[role=switch]')).find(el => /theme|dark|light|appearance/i.test((el.getAttribute('aria-label')||'') + ' ' + (el.title||'') + ' ' + el.textContent));
    if (!b) return null;
    b.id ||= 'e2e-theme-toggle';
    return { id: b.id, label: (b.getAttribute('aria-label') || b.title || b.textContent).trim() };
  })()`;
  const toggleBtn = await page.eval(toggleSel);
  R.record('Theme', 'In-app Light/Dark theme control exists', !!toggleBtn, toggleBtn ? toggleBtn.label : 'no button/switch labelled theme/dark/light/appearance');

  // OS prefers-color-scheme: dark
  await page.send('Emulation.setEmulatedMedia', { features: [{ name: 'prefers-color-scheme', value: 'dark' }] });
  await settle(250);
  const dark = await page.eval(themeProbe);
  const darkStats = await stats();
  const darkCanvasLum = darkStats ? (0.2126 * darkStats.bg[0] + 0.7152 * darkStats.bg[1] + 0.0722 * darkStats.bg[2]) / 255 : 1;
  R.record('Theme', 'Dark mode (prefers-color-scheme: dark) darkens chrome', lum(dark.titlebar) < 0.35 && lum(dark.body) < 0.35,
    `titlebar ${light.titlebar}→${dark.titlebar}, body ${light.body}→${dark.body}`);
  R.record('Theme', 'Dark mode darkens draw canvas paper', darkCanvasLum < 0.25, `canvas bg rgb(${darkStats?.bg})`);
  R.record('Theme', 'Dark mode changes ink color', dark.ink !== light.ink, `${light.ink}→${dark.ink}`);
  writeFileSync(join(OUT, 'desktop_dark.png'), await page.screenshot());
  await page.send('Emulation.setEmulatedMedia', { features: [{ name: 'prefers-color-scheme', value: 'light' }] });
  await settle(200);

  // Explicit theme toggle + localStorage persistence + ⇧⌘D / menu event
  if (toggleBtn) {
    await page.clickSelector(`#${toggleBtn.id}`);
    await settle(250);
    const toggled = await page.eval(themeProbe);
    const stored = await page.eval(`localStorage.getItem('bondsmith.theme')`);
    const toggledStats = await stats();
    const tLum = toggledStats ? (0.2126 * toggledStats.bg[0] + 0.7152 * toggledStats.bg[1] + 0.0722 * toggledStats.bg[2]) / 255 : 1;
    R.record('Theme', 'Clicking theme toggle activates Dark Mode + persists localStorage', toggled.dataTheme === 'dark' && stored === 'dark' && tLum < 0.25,
      `data-theme=${toggled.dataTheme} storage=${stored} canvasBg=${toggledStats?.bg}`);

    // Reload same tab (sessionStorage keeps localStorage intact)
    await page.goto(server.origin + '/');
    await page.waitFor(`document.querySelector('.titlebar') && window.__ipcLog.some(e => e.cmd === 'draw_get_scene_binary')`, 10000);
    await settle(250);
    const persisted = await page.eval(themeProbe);
    R.record('Theme', 'Explicit Dark Mode persists across reload', persisted.dataTheme === 'dark' && lum(persisted.titlebar) < 0.35,
      `data-theme=${persisted.dataTheme} titlebar=${persisted.titlebar}`);

    // Toggle back to Light via ⇧⌘D shortcut
    await page.key('D', { modifiers: Shift | Meta });
    await settle(250);
    const afterShortcut = await page.eval(themeProbe);
    R.record('Theme', '⇧⌘D toggles theme back to Light Mode', afterShortcut.dataTheme === 'light' && lum(afterShortcut.titlebar) > 0.8,
      `data-theme=${afterShortcut.dataTheme} titlebar=${afterShortcut.titlebar}`);

    // Native menu event view.toggle_theme flips dark then back to light
    await page.eval(`window.__mockEmit('bondsmith://menu-action', 'view.toggle_theme')`);
    await settle(200);
    const afterMenu = await page.eval(themeProbe);
    R.record('Theme', 'Native menu view.toggle_theme flips theme', afterMenu.dataTheme === 'dark', `data-theme=${afterMenu.dataTheme}`);
    await page.eval(`window.__mockEmit('bondsmith://menu-action', 'view.toggle_theme')`);
    await settle(200);
  } else {
    R.record('Theme', 'Explicit theme toggle + persistence', false, 'no in-app theme button found');
  }

  // Molecule ink region (excludes the intentionally colored 1-/2-column print rulers)
  const calT = await calibrateDraw();
  const gT = await page.eval('window.__mockState.lastGeom');
  let molRegion = null;
  if (calT) {
    const pts = Object.values(gT.atoms).map((w) => calT.toScreen(w));
    const xs = pts.map((p) => p[0]), ys = pts.map((p) => p[1]);
    molRegion = { x: Math.min(...xs) - 40, y: Math.min(...ys) - 40, w: Math.max(...xs) - Math.min(...xs) + 80, h: Math.max(...ys) - Math.min(...ys) + 80 };
  }
  await parkMouse();
  await settle(200);
  const preLock = await stats();
  const preMol = await stats('.viewport-canvas', molRegion);
  await page.key('P', { modifiers: Shift | Meta });
  await settle(250);
  const lock = await page.eval(themeProbe);
  const lockStats = await stats();
  const badge = await page.eval(`document.querySelector('.print-lock-badge')?.textContent || ''`);
  R.record('Theme', '⇧⌘P enables Print Preview Lock (badge)', badge.includes('Print Preview Lock'), badge);
  R.record('Theme', 'Print lock: stage background #FFFFFF', lock.stage === 'rgb(255, 255, 255)', `${light.stage}→${lock.stage}`);
  R.record('Theme', 'Print lock: canvas paper pixel #FFFFFF', lockStats.bg.join() === '255,255,255', `bg ${preLock.bg}→${lockStats.bg}`);
  const lockMol = await stats('.viewport-canvas', molRegion);
  R.record('Theme', 'Print lock: molecule ink forced to #000000 (0 colored px in molecule bbox)', preMol.colored > 0 && lockMol.colored === 0 && lockMol.black > 0,
    `molecule colored ${preMol.colored}→${lockMol.colored}, black ${preMol.black}→${lockMol.black}`);
  R.record('Theme', 'Print lock: journal column rulers drawn', lockStats.colored > 0, `${lockStats.colored} ruler px (teal/blue guides, intentional)`);
  writeFileSync(join(OUT, 'desktop_print_lock.png'), await page.screenshot());
  await page.send('Emulation.setEmulatedMedia', { features: [{ name: 'prefers-color-scheme', value: 'dark' }] });
  await settle(200);
  const lockDark = await stats('.viewport-canvas', molRegion);
  R.record('Theme', 'Print lock stays #FFFFFF/#000000 under Dark mode', lockDark.bg.join() === '255,255,255' && lockDark.colored === 0, `bg ${lockDark.bg} colored ${lockDark.colored}`);
  await page.send('Emulation.setEmulatedMedia', { features: [{ name: 'prefers-color-scheme', value: 'light' }] });
  await page.key('P', { modifiers: Shift | Meta });
  await settle(250);
  const unlock = await stats();
  R.record('Theme', '⇧⌘P again restores live palette', unlock.hash === preLock.hash && !(await page.eval(`!!document.querySelector('.print-lock-badge')`)),
    `hash ${preLock.hash} vs ${unlock.hash}`);
  // Title-bar Style popover Print Preview Lock toggle
  {
    const openedStyle = await page.clickSelector('.style-chip-btn');
    await settle(160);
    const clickedPrint = await page.eval(`(() => {
      const b = Array.from(document.querySelectorAll('.style-popover button')).find(el => /Print Preview Lock/i.test(el.textContent || ''));
      if (!b) return false;
      b.click();
      return true;
    })()`);
    await settle(200);
    const on = await page.eval(`!!document.querySelector('.print-lock-badge')`);
    await page.clickSelector('.style-chip-btn');
    await settle(140);
    await page.eval(`Array.from(document.querySelectorAll('.style-popover button')).find(el => /Print Preview Lock/i.test(el.textContent || ''))?.click()`);
    await settle(200);
    R.record('Theme', 'Title-bar Style popover "Print Preview Lock" toggles lock', openedStyle && clickedPrint && on);
  }

  // =============================================================================
  // 3. Draw left rail: every tool button + canvas dispatch
  // =============================================================================
  page.phase = 'draw-tools';
  page = await freshPage();
  page.phase = 'draw-tools';
  const cal = await calibrateDraw();
  R.record('Draw', 'Status bar world-coordinate readout (calibration)', !!cal, cal ? `${cal.pxPerPt.toFixed(2)} px/pt` : 'no "(x, y) pt" readout');
  const geom = await page.eval('window.__mockState.lastGeom');
  let atomXY = null;
  let bondXY = null;
  if (cal) {
    atomXY = cal.toScreen(geom.atoms.a_3);
    const b = await hoverBadge(...atomXY);
    R.record('Draw', 'rbush hit-test: hover atom a_3', /atom: a_3/.test(b), b || 'no badge');
    for (const id of ['b_2', 'b_4', 'b_11', 'b_1']) {
      const xy = cal.toScreen(geom.bonds[id]);
      const t = await hoverBadge(...xy);
      if (/^bond: b_/.test(t)) {
        bondXY = xy;
        R.record('Draw', `rbush hit-test: hover bond ${id}`, true, t);
        break;
      }
    }
    if (!bondXY) R.record('Draw', 'rbush hit-test: hover any bond', false, 'no bond badge at bond midpoints');
  }
  const rails = await page.eval(`Array.from(document.querySelectorAll('.tool-rail .rail-btn')).map(b => ({label: b.getAttribute('aria-label'), title: b.title}))`);
  R.record('Draw', 'Tool rail renders', rails.length > 0, rails.map((r) => r.label).join(' · '));

  const SPEC_TOOLS = [
    ['Select', /select|marquee/i],
    ['Bond', /^bond/i],
    ['Solid Wedge', /solid.*wedge|wedge.*solid/i],
    ['Hashed Wedge', /hash.*wedge|wedge.*hash/i],
    ['Benzene', /benzene/i],
    ['Cyclohexane', /cyclohexane/i],
    ['Chain', /chain/i],
    ['Text', /text|label/i],
    ['Reaction Arrow', /reaction arrow/i],
    ['Frame', /^frame/i],
    ['Chemistry Stamp', /chemistry stamp/i],
    ['Eraser', /eraser/i],
    ['Clean 2D', /clean/i],
  ];
  for (const [name, re] of SPEC_TOOLS) {
    const hit = rails.find((r) => re.test(r.label) || re.test(r.title));
    R.record('Draw rail', `Dedicated rail button: ${name}`, !!hit, hit ? hit.label : 'MISSING from .tool-rail');
  }

  const clickNth = async (selector, index) => {
    const box = await page.eval(`(() => {
      const el = document.querySelectorAll(${JSON.stringify(selector)})[${index}];
      if (!el) return null;
      el.scrollIntoView({ block: 'center', inline: 'center' });
      const r = el.getBoundingClientRect();
      if (r.width === 0 || r.height === 0) return null;
      return { x: r.left + r.width / 2, y: r.top + r.height / 2 };
    })()`);
    if (!box) return false;
    await page.click(box.x, box.y);
    return true;
  };
  const emptyXY = cal ? cal.toScreen([geom.atoms.a_9[0] - 40, geom.atoms.a_9[1] + 30]) : null;
  for (let i = 0; i < rails.length; i++) {
    const { label } = rails[i];
    const n0 = await ipcLen();
    await clickNth('.tool-rail .rail-btn', i);
    await settle(200);
    const pressed = await page.eval(`document.querySelectorAll('.tool-rail .rail-btn')[${i}]?.getAttribute('aria-pressed')`);
    const clickLog = await ipcSince(n0);
    if (/clean/i.test(label)) {
      const ok = clickLog.some((e) => e.cmd === 'draw_apply_action' && e.args.action === 'structure.cleanup_2d');
      R.record('Draw rail', `${label}: click dispatches structure.cleanup_2d`, ok, fmtIpc(clickLog));
      continue;
    }
    if (/tlc plate/i.test(label)) {
      const opened = await page.eval(`!!document.querySelector('.bs-tlc-dialog')`);
      if (opened) {
        await page.key('Escape');
        await settle(150);
      }
      R.record('Draw rail', `${label}: click opens TLC Plate modal`, opened, opened ? 'modal opened & dismissed' : 'modal did not open');
      continue;
    }
    if (/helm biopolymer/i.test(label)) {
      const opened = await page.eval(`!!document.querySelector('.bs-helm-dialog')`);
      if (opened) {
        await page.key('Escape');
        await settle(150);
      }
      R.record('Draw rail', `${label}: click opens HELM Biopolymer modal`, opened, opened ? 'modal opened & dismissed' : 'modal did not open');
      continue;
    }
    if (/mechanism check/i.test(label)) {
      const ok = clickLog.some((e) => e.cmd === 'chem_check_mechanism_step');
      R.record('Draw rail', `${label}: click dispatches chem_check_mechanism_step`, ok, fmtIpc(clickLog));
      continue;
    }
    R.record('Draw rail', `${label}: click → active (aria-pressed)`, pressed === 'true', `aria-pressed=${pressed}`);
    if (!cal) continue;
    if (/text|label/i.test(label)) {
      // Text tool opens an inline label <input> on click (mutation happens on Enter, tested below).
      // Look up current a_3 position because earlier Select-drag moved the molecule.
      const gCur = await page.eval('window.__mockState.lastGeom');
      const liveAtomXY = gCur?.atoms?.a_3 ? cal.toScreen(gCur.atoms.a_3) : atomXY;
      await page.click(...liveAtomXY);
      await settle(150);
      const opened = await page.eval(`!!document.querySelector('.viewport-stage input, .inline-label-input, input[data-inline-label]')`);
      if (opened) {
        await page.key('Escape');
        await settle(100);
      }
      R.record('Draw rail', `${label}: click on atom opens inline label input`, opened, opened ? 'inline input opened' : 'no inline input');
      await parkMouse();
      continue;
    }
    // Canvas interaction with the tool: click empty space, click an atom, drag from an atom.
    const n1 = await ipcLen();
    await page.click(...emptyXY);
    await settle(120);
    await page.click(...atomXY);
    await settle(120);
    const from = cal.toScreen(geom.atoms.a_13);
    await page.drag(from[0], from[1], from[0] + 70, from[1] - 40, 10);
    await settle(250);
    const log = (await ipcSince(n1)).filter((e) => !READ_ONLY.test(e.cmd));
    R.record('Draw rail', `${label}: canvas click/drag dispatches IPC mutation`, log.length > 0, log.length ? fmtIpc(log) : 'no mutating IPC from click/click-atom/drag');
    await parkMouse();
  }

  // Fresh clean canvas for isolated structured DrawOp + hover-key + shortcut tests
  // (avoids atoms/rings placed during the generic rail sweep sitting on target coords).
  page = await freshPage();
  page.phase = 'draw-ops';
  const cal2 = await calibrateDraw();
  const geom2 = await page.eval('window.__mockState.lastGeom');
  const atomXY2 = cal2 ? cal2.toScreen(geom2.atoms.a_3) : null;
  const bondXY2 = cal2 ? cal2.toScreen(geom2.bonds.b_2) : null;
  const emptyXY2 = cal2 ? cal2.toScreen([geom2.atoms.a_5[0] - 45, geom2.atoms.a_5[1] + 55]) : null;
  const rails2 = await page.eval(`Array.from(document.querySelectorAll('.tool-rail .rail-btn')).map(b => ({label: b.getAttribute('aria-label'), title: b.title}))`);

  // Bond tool: ghost-bond sprout angle parity (dragging up-right dy < 0 must NOT invert to positive display angle).
  if (cal2) {
    await page.clickSelector('.tool-rail .rail-btn[aria-label^="Bond"]');
    await settle(150);
    const before = await stats();
    const from = cal2.toScreen(geom2.atoms.a_13);
    const n = await ipcLen();
    await page.drag(from[0], from[1], from[0] + 60, from[1] - 35, 12);
    await settle(350);
    const log = await ipcSince(n);
    const sprout = log.find((e) => (e.cmd === 'draw_apply_action' && /^bond\.(sprout|merge)/.test(e.args.action)) || (e.cmd === 'draw_apply_edit' && e.args.op?.op === 'bond_from_atom'));
    const refetch = log.some((e) => e.cmd === 'draw_get_scene_binary');
    await parkMouse();
    await settle(150);
    const after = await stats();
    R.record('Draw', 'Bond drag from atom → bond_from_atom / bond.sprout IPC with atom targetId', !!sprout && /"?a_\d+/.test(JSON.stringify(sprout.args)), sprout ? JSON.stringify(sprout.args) : fmtIpc(log));
    if (sprout?.cmd === 'draw_apply_edit' && typeof sprout.args.op?.angle_deg === 'number') {
      const ang = sprout.args.op.angle_deg;
      R.record('Draw', 'Bond drag angle parity (up-right drag → negative display-space angle ~ -30°)', ang < 0 && ang >= -60, `angle_deg=${ang.toFixed(1)}`);
    }
    R.record('Draw', 'Scene re-fetched & canvas re-rendered after mutation', refetch && after.hash !== before.hash, `ink ${before.nonBg}→${after.nonBg}`);
  }

  // Structured DrawOp checks: ring stamp, ring fuse, chain, inline text, select-drag, eraser
  if (cal2 && emptyXY2 && atomXY2 && bondXY2) {
    const clickRailMatching = async (re) => {
      const idx = rails2.findIndex((r) => re.test(r.label) || re.test(r.title));
      if (idx < 0) return false;
      const clicked = await clickNth('.tool-rail .rail-btn', idx);
      await settle(120);
      return clicked;
    };

    // Ring stamp on empty space (far left-bottom corner, well clear of Aspirin)
    if (await clickRailMatching(/benzene/i)) {
      const n = await ipcLen();
      await page.click(...emptyXY2);
      await settle(250);
      const log = await ipcSince(n);
      const hit = log.find((e) => (e.cmd === 'draw_apply_edit' && e.args.op?.op === 'stamp_ring') || (e.cmd === 'draw_apply_action' && /ring|benzene/i.test(e.args.action)));
      R.record('Draw ops', 'Benzene click on empty canvas → stamp_ring IPC', !!hit, hit ? JSON.stringify(hit.args) : fmtIpc(log));

      // Ring fuse on bond b_2 (re-calibrate in case scene bounds changed after stamp_ring)
      const calFuse = (await calibrateDraw()) || cal2;
      const gFuse = await page.eval('window.__mockState.lastGeom');
      let fuseXY = null;
      for (const bid of ['b_2', 'b_5', 'b_1', 'b_4']) {
        if (!gFuse?.bonds?.[bid]) continue;
        const pt = calFuse.toScreen(gFuse.bonds[bid]);
        const badge = await hoverBadge(...pt);
        if (/^bond: b_/.test(badge)) {
          fuseXY = pt;
          break;
        }
      }
      const n2 = await ipcLen();
      if (fuseXY) await page.click(...fuseXY);
      await settle(250);
      const log2 = await ipcSince(n2);
      const fuse = log2.find((e) => (e.cmd === 'draw_apply_edit' && e.args.op?.op === 'fuse_ring') || (e.cmd === 'draw_apply_action' && /fuse_ring/i.test(e.args.action)));
      R.record('Draw ops', 'Benzene click on bond → fuse_ring IPC', !!fuse, fuse ? JSON.stringify(fuse.args) : fmtIpc(log2));
    }

    // Chain drag (>= 3 bonds: drag 185 px across clean upper-left space)
    if (await clickRailMatching(/chain/i)) {
      const chainStart = cal2.toScreen([geom2.atoms.a_5[0] - 55, geom2.atoms.a_4[1] - 35]);
      const n = await ipcLen();
      await page.drag(chainStart[0], chainStart[1], chainStart[0] + 185, chainStart[1], 12);
      await settle(250);
      const log = await ipcSince(n);
      const hit = log.find((e) => e.cmd === 'draw_apply_edit' && e.args.op?.op === 'chain');
      R.record('Draw ops', 'Chain drag → chain DrawOp (bonds >= 2)', !!hit && (hit.args.op?.bonds ?? 0) >= 2, hit ? JSON.stringify(hit.args) : fmtIpc(log));
    }

    // Inline Text tool on atom a_3
    if (await clickRailMatching(/text|label/i)) {
      const n = await ipcLen();
      await page.click(...atomXY2);
      await settle(200);
      const inputPresent = await page.eval(`(() => {
        const inp = document.querySelector('.viewport-stage input, .inline-label-input, input[data-inline-label]');
        if (!inp) return false;
        inp.focus();
        const set = Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set;
        set.call(inp, 'Ph');
        inp.dispatchEvent(new Event('input', { bubbles: true }));
        return true;
      })()`);
      if (inputPresent) {
        await page.key('Enter');
        await settle(250);
      }
      const log = await ipcSince(n);
      const hit = log.find((e) => (e.cmd === 'draw_apply_edit' && e.args.op?.op === 'set_label') || (e.cmd === 'draw_apply_action' && /label|superatom/i.test(e.args.action)));
      R.record('Draw ops', 'Text tool click + type "Ph" + Enter → set_label IPC', inputPresent && !!hit, hit ? JSON.stringify(hit.args) : `inputPresent=${inputPresent} · ${fmtIpc(log)}`);
    }

    // Select-drag move
    if (await clickRailMatching(/select|marquee/i)) {
      const n = await ipcLen();
      await page.drag(atomXY2[0], atomXY2[1], atomXY2[0] + 40, atomXY2[1] + 24, 8);
      await settle(250);
      const log = await ipcSince(n);
      const hit = log.find((e) => e.cmd === 'draw_apply_edit' && e.args.op?.op === 'move_atoms');
      R.record('Draw ops', 'Select-drag on atom → move_atoms IPC', !!hit, hit ? JSON.stringify(hit.args) : fmtIpc(log));
    }

    // Eraser click on atom a_4
    if (await clickRailMatching(/eraser/i)) {
      const gCur = await page.eval('window.__mockState.lastGeom');
      const targetPt = gCur?.atoms?.a_4 ? cal2.toScreen(gCur.atoms.a_4) : atomXY2;
      const n = await ipcLen();
      await page.click(...targetPt);
      await settle(250);
      const log = await ipcSince(n);
      const hit = log.find((e) => (e.cmd === 'draw_apply_edit' && /^erase_(atom|bond)$/.test(e.args.op?.op || '')) || (e.cmd === 'draw_apply_action' && /^(atom|bond)\.delete$/.test(e.args.action || '')));
      R.record('Draw ops', 'Eraser click on atom → erase_atom IPC', !!hit, hit ? JSON.stringify(hit.args) : fmtIpc(log));
    }
  }

  // Fresh page for clean hover-key & keyboard tool shortcuts + Study/Dialogs/Styles/Copy
  page = await freshPage();
  page.phase = 'draw-keys';
  const cal3 = await calibrateDraw();
  const geom3 = await page.eval('window.__mockState.lastGeom');
  const freshAtomXY = cal3 ? cal3.toScreen(geom3.atoms.a_3) : null;
  const freshBondXY = cal3 ? cal3.toScreen(geom3.bonds.b_2) : null;
  const freshEmptyXY = cal3 ? cal3.toScreen([geom3.atoms.a_5[0] - 45, geom3.atoms.a_5[1] + 55]) : null;
  if (freshBondXY) {
    for (const [k, action] of [['w', 'bond.set_style.solid_wedge'], ['h', 'bond.set_style.hashed_wedge']]) {
      await hoverBadge(...freshBondXY);
      const log = await pressAndCollect(k);
      const hit = log.find((e) => e.cmd === 'draw_apply_action' && e.args.action === action);
      R.record('Draw', `Hover bond + "${k}" → ${action}`, !!hit && /^b_/.test(hit.args.targetId || ''), hit ? JSON.stringify(hit.args) : fmtIpc(log));
    }
  }
  if (freshAtomXY) {
    await hoverBadge(...freshAtomXY);
    const log = await pressAndCollect('n');
    const hit = log.find((e) => e.cmd === 'draw_apply_action' && e.args.action === 'atom.set_element.N');
    R.record('Draw', 'Hover atom + "n" → atom.set_element.N', !!hit && hit.args.targetId === 'a_3', hit ? JSON.stringify(hit.args) : fmtIpc(log));
  }

  // Keyboard tool shortcuts (open space, aligned with apps/desktop/src/data/keymaps.ts)
  await parkMouse();
  if (freshEmptyXY) await page.mouse('mouseMoved', ...freshEmptyXY);
  await blur();
  const toolKeys = [
    ['x', 0, /^Bond/], ['X', Shift, /Chain/], ['t', 0, /Text/],
    ['w', 0, /Solid.*Wedge|Wedge/i], ['W', Shift, /Hash.*Wedge/i],
    ['j', 0, /Benzene|Ring/], ['J', Shift, /Cyclohexane/],
    ['e', 0, /Reaction Arrow/i], ['T', Shift, /^Frame/i], ['E', Shift, /Chemistry Stamp/i],
    ['g', 0, /Eraser/], [' ', 0, /Select/],
  ];
  for (const [k, mods, re] of toolKeys) {
    await page.key(k, { modifiers: mods });
    await settle(140);
    const active = await page.eval(`document.querySelector('.tool-rail .rail-btn[aria-pressed="true"]')?.getAttribute('aria-label') || ''`);
    const label = `${mods & Shift ? '⇧' : ''}${k === ' ' ? 'Space' : k.toUpperCase()}`;
    R.record('Draw keys', `${label} → ${re.source.replace(/[\^\\]/g, '')} tool`, re.test(active), `active="${active}"`);
  }
  {
    const log = await pressAndCollect('K', Shift | Meta);
    const cleaned = log.some((e) => e.args?.action === 'structure.cleanup_2d' || (e.cmd === 'draw_apply_edit' && e.args.op?.op === 'cleanup_2d'));
    R.record('Draw keys', '⇧⌘K → structure.cleanup_2d IPC', cleaned, fmtIpc(log));
  }
  {
    const nAiI = await ipcLen();
    await page.key('I', { modifiers: Shift | Meta });
    await settle(250);
    const aiOpened = await page.eval(`!!document.querySelector('.ai-drawer')`);
    const aiLogI = await ipcSince(nAiI);
    await page.key('Escape');
    await settle(200);
    const aiClosed = !(await page.eval(`!!document.querySelector('.ai-drawer')`));
    R.record('Draw keys', '⇧⌘I → toggles AI & MCP Drawer (Esc closes)', aiOpened && aiClosed, `opened=${aiOpened} closed=${aiClosed} · ${fmtIpc(aiLogI)}`);
  }
  {
    const log = await pressAndCollect('H', Shift | Meta);
    const flipped = log.some((e) => (e.cmd === 'draw_apply_edit' && e.args.op?.op === 'flip') || e.args?.action === 'structure.flip_horizontal');
    R.record('Draw keys', '⇧⌘H → flip horizontal IPC', flipped, fmtIpc(log));
  }

  // =============================================================================
  // 4b. Multi-compound Study management + Native File/Export Dialogs
  // =============================================================================
  page.phase = 'study-dialogs';
  {
    // New Compound via native menu event (file.new_compound) -> compound_new
    const nNew = await ipcLen();
    await page.eval(`window.__mockEmit('bondsmith://menu-action', 'file.new_compound')`);
    await settle(300);
    const logNew = await ipcSince(nNew);
    const created = logNew.some((e) => e.cmd === 'compound_new');
    R.record('Study', 'file.new_compound → compound_new + scene refetch', created && logNew.some((e) => e.cmd === 'draw_get_scene_binary'), fmtIpc(logNew));

    // Select Compound 1 back via Study Tree click
    const nSel = await ipcLen();
    const clickedCmpd = await page.eval(`(() => {
      const btn = Array.from(document.querySelectorAll('.study-tree button, [aria-label*="tudy"] button')).find(b => /Acetylsalicylic|1a/i.test(b.textContent || ''));
      if (!btn) return false;
      btn.click();
      return true;
    })()`);
    await settle(300);
    const logSel = await ipcSince(nSel);
    R.record('Study', 'Click compound 1 in Study Tree → compound_select(cmpd_001)', clickedCmpd && logSel.some((e) => e.cmd === 'compound_select' && e.args.id === 'cmpd_001'), fmtIpc(logSel));

    // Delete compound 2 (NOT compound 1!) via inline confirmation bar so Aspirin stays active
    const nDel = await ipcLen();
    const deleteBtnFound = await page.eval(`(() => {
      const dels = Array.from(document.querySelectorAll('.study-tree button, [aria-label*="tudy"] button')).filter(b => /delete|remove|×/i.test((b.getAttribute('aria-label')||'') + ' ' + (b.title||'')));
      const del = dels.find(b => /Compound 2/i.test((b.getAttribute('aria-label')||'') + ' ' + (b.title||''))) || dels[dels.length - 1];
      if (!del) return false;
      del.click();
      return true;
    })()`);
    if (deleteBtnFound) {
      await settle(200);
      const beforeConfirmLog = await ipcSince(nDel);
      const confirmBarOpen = await page.eval(`!!document.querySelector('.study-tree .st-confirm-bar')`);
      const noImmediateDelete = !beforeConfirmLog.some((e) => e.cmd === 'compound_delete');
      if (confirmBarOpen) {
        await page.clickSelector('.study-tree .st-confirm-bar .st-confirm-btn.is-danger');
        await settle(250);
      }
      const delLog = await ipcSince(nDel);
      R.record('Study', 'Study Tree delete requires inline confirmation then dispatches compound_delete(cmpd_002)', confirmBarOpen && noImmediateDelete && delLog.some((e) => e.cmd === 'compound_delete' && e.args.id === 'cmpd_002'), `confirmBar=${confirmBarOpen} noImmediate=${noImmediateDelete} · ${fmtIpc(delLog.filter((e) => e.cmd === 'compound_delete'))}`);
    }

    // Clear canvas via file.new menu event -> clear_canvas / structure.clear (then undo so Copy tests have a molecule)
    const nClr = await ipcLen();
    await page.eval(`window.__mockEmit('bondsmith://menu-action', 'file.new')`);
    await settle(250);
    const logClr = await ipcSince(nClr);
    const cleared = logClr.some((e) => (e.cmd === 'draw_apply_edit' && e.args.op?.op === 'clear_canvas') || e.args?.action === 'structure.clear');
    R.record('Study', 'file.new → clear_canvas IPC', cleared, fmtIpc(logClr));
    await page.key('z', { modifiers: Meta });
    await settle(250);

    // Native dialogs via menu actions
    for (const [menuId, expectCmd, checkArgs] of [
      ['file.save', 'study_save_dialog', (a) => a.saveAs === false],
      ['file.save_as', 'study_save_dialog', (a) => a.saveAs === true],
      ['file.open', 'study_open_dialog', () => true],
      ['file.export_pdf', 'export_structure_dialog', (a) => a.format === 'pdf'],
      ['file.export_svg', 'export_structure_dialog', (a) => a.format === 'svg'],
      ['file.export_png', 'export_structure_dialog', (a) => a.format === 'png'],
      ['file.import_bruker', 'spectra_pick_bruker_folder', () => true],
    ]) {
      const nD = await ipcLen();
      await page.eval(`window.__mockEmit('bondsmith://menu-action', ${JSON.stringify(menuId)})`);
      await settle(250);
      const logD = await ipcSince(nD);
      const hit = logD.find((e) => e.cmd === expectCmd && checkArgs(e.args || {}));
      R.record('Dialogs', `Menu ${menuId} → ${expectCmd}`, !!hit, hit ? JSON.stringify(hit.args) : fmtIpc(logD));
    }
    // Return to Draw mode in case file.import_bruker switched to Spectra
    await page.key('1', { modifiers: Meta });
    await settle(200);
  }

  // =============================================================================
  // 4b-2. Unsaved work survives every route that replaces or closes the study
  // =============================================================================
  {
    const G = 'Unsaved guard';
    const OPEN_CMDS = ['study_open_dialog', 'document_open'];
    const prompt = () => page.eval(`(() => {
      const d = document.querySelector('.close-confirm-dialog');
      return d ? { text: d.querySelector('.close-confirm-body')?.textContent || '', focus: document.activeElement?.textContent || '',
        inside: d.contains(document.activeElement) } : null;
    })()`);
    const press = async (label) => {
      await page.eval(`Array.from(document.querySelectorAll('.close-confirm-dialog button')).find(b => b.textContent.trim() === ${JSON.stringify(label)})?.click(), true`);
      await settle(300);
    };
    const opened = (log) => log.filter((e) => OPEN_CMDS.includes(e.cmd));
    const destroyed = () => page.eval('window.__mockState.windowDestroyed === true');
    // A frame dragged on the canvas: generic drawing, saved nowhere yet.
    const drawFrame = async () => {
      page = await freshPage();
      page.phase = 'unsaved-guard';
      await blur();
      await page.key('T', { modifiers: Shift });
      await settle(150);
      const r = await page.eval(`window.__e2e.rect('.viewport-stage')`);
      await page.drag(r.x + r.w * 0.65, r.y + r.h * 0.2, r.x + r.w * 0.65 + 140, r.y + r.h * 0.2 + 90, 10);
      await settle(280);
      return page.eval(`!!document.querySelector('.dirty-indicator')`);
    };
    const routes = [
      ['File > Open', `window.__mockEmit('bondsmith://menu-action', 'file.open')`, 'study_open_dialog'],
      ['Finder open', `window.__mockEmit('bondsmith://open-files', ['/tmp/mock-studies/Other.chemz'])`, 'document_open'],
      ['File drop', `window.__mockEmit('tauri://drag-drop', { paths: ['/tmp/mock-studies/Other.chemz'], position: { x: 400, y: 300 } })`, 'document_open'],
    ];
    for (const [route, trigger, cmd] of routes) {
      const dirty = await drawFrame();
      let n = await ipcLen();
      await page.eval(trigger);
      await settle(300);
      const asked = await prompt();
      R.record(G, `${route} with unsaved work asks before replacing it`,
        dirty && !!asked && asked.inside && opened(await ipcSince(n)).length === 0,
        `dirty=${dirty} prompt=${JSON.stringify(asked)} · ${fmtIpc(opened(await ipcSince(n)))}`);

      await page.key('Escape');
      await settle(200);
      R.record(G, `${route} → Esc keeps the drawing and its unsaved state`,
        !(await prompt()) && opened(await ipcSince(n)).length === 0 && (await page.eval(`!!document.querySelector('.dirty-indicator')`)));

      n = await ipcLen();
      await page.eval(trigger);
      await settle(300);
      await page.eval('window.__mockState.nextDialogCancel = true, true');
      await press('Save & Open');
      const cancelled = await ipcSince(n);
      R.record(G, `${route} → Save & Open with the Save panel cancelled opens nothing`,
        cancelled.some((e) => e.cmd === 'study_save_dialog') && opened(cancelled).length === 0 && !!(await prompt()), fmtIpc(cancelled));

      n = await ipcLen();
      await press('Save & Open');
      const order = (await ipcSince(n)).map((e) => e.cmd).filter((c) => c === 'study_save_dialog' || OPEN_CMDS.includes(c));
      R.record(G, `${route} → Save & Open saves first, then opens`,
        order.join() === `study_save_dialog,${cmd}` && !(await prompt()), order.join(' → '));

      n = await ipcLen();
      await page.eval(trigger);
      await settle(300);
      R.record(G, `${route} with nothing unsaved opens without a prompt`, !(await prompt()) && opened(await ipcSince(n)).length === 1);
    }

    await drawFrame();
    let n = await ipcLen();
    await page.eval(routes[0][1]);
    await settle(300);
    await press('Discard & Open');
    const discarded = (await ipcSince(n)).map((e) => e.cmd);
    R.record(G, 'Discard & Open opens without saving', discarded.includes('study_open_dialog') && !discarded.includes('study_save_dialog'));

    // Canvas shortcuts stay off while the prompt is up; Space still presses the focused button.
    await drawFrame();
    await page.eval(routes[0][1]);
    await settle(300);
    n = await ipcLen();
    await page.key('Delete');
    await settle(200);
    const leaked = (await ipcSince(n)).filter((e) => !READ_ONLY.test(e.cmd));
    await page.key(' ');
    await settle(300);
    const spaced = (await ipcSince(n)).map((e) => e.cmd);
    R.record(G, 'Prompt blocks canvas Delete, and Space activates its focused button',
      leaked.length === 0 && spaced.includes('study_save_dialog') && spaced.includes('study_open_dialog'), `leaked=${fmtIpc(leaked)}`);

    page = await freshPage();
    page.phase = 'unsaved-guard';
    await page.eval(`window.__mockEmit('tauri://close-requested', null)`);
    await settle(300);
    R.record(G, 'Closing a clean window destroys it (capability grants destroy)', await destroyed());

    await drawFrame();
    await page.eval(`window.__mockEmit('tauri://close-requested', null)`);
    await settle(300);
    const closeAsked = !!(await prompt()) && !(await destroyed());
    await press('Discard & Quit');
    R.record(G, 'Close with unsaved work asks, then Discard & Quit destroys the window', closeAsked && (await destroyed()), `asked=${closeAsked}`);

    await drawFrame();
    n = await ipcLen();
    await page.eval(`window.__mockEmit('tauri://close-requested', null)`);
    await settle(300);
    await press('Save & Close');
    R.record(G, 'Save & Close saves, then destroys the window',
      (await ipcSince(n)).some((e) => e.cmd === 'study_save_dialog') && (await destroyed()));
  }

  // =============================================================================
  // 4b-3. Text still being typed counts as unsaved work
  // =============================================================================
  {
    const G = 'Text drafts';
    const CLOSE = `window.__mockEmit('tauri://close-requested', null)`;
    const OPEN = `window.__mockEmit('bondsmith://menu-action', 'file.open')`;
    const SAVE = `window.__mockEmit('bondsmith://menu-action', 'file.save')`;
    const fire = async (expr, ms = 350) => {
      await page.eval(`${expr}, true`);
      await settle(ms);
    };
    const asked = () => page.eval(`!!document.querySelector('.close-confirm-dialog')`);
    const destroyed = () => page.eval('window.__mockState.windowDestroyed === true');
    const dirtyDot = () => page.eval(`!!document.querySelector('.dirty-indicator')`);
    const press = (label) => fire(`Array.from(document.querySelectorAll('.close-confirm-dialog button')).find(b => b.textContent.trim() === ${JSON.stringify(label)})?.click()`);
    const type = async (text) => {
      await page.send('Input.insertText', { text });
      await settle(80);
    };
    // Order of the calls that matter: text edits, saves, opens and the window closing.
    const steps = async (n) => (await ipcSince(n)).flatMap((e) => {
      if (e.cmd === 'draw_apply_edit') return [JSON.stringify(e.args.op.markup ?? e.args.op.patch ?? e.args.op.op)];
      if (e.cmd === 'study_save_dialog') return ['save'];
      if (e.cmd === 'study_open_dialog') return ['open'];
      return e.cmd === 'plugin:window|destroy' ? ['destroy'] : [];
    }).join(' → ');
    const begin = async () => {
      page = await freshPage();
      page.phase = 'text-drafts';
      await blur();
      return page.eval(`window.__e2e.rect('.viewport-stage')`);
    };
    const openCaption = async () => {
      const r = await begin();
      await page.key('t');
      await settle(120);
      await page.click(r.x + r.w * 0.75, r.y + r.h * 0.2);
      await settle(200);
      return page.eval(`document.activeElement?.getAttribute('aria-label') === 'Rich caption text'`);
    };
    // An arrow that is already saved, so only the text typed next is at risk.
    const savedArrow = async () => {
      const r = await begin();
      await page.key('e');
      await settle(120);
      const x = r.x + r.w * 0.22, y = r.y + r.h * 0.2;
      await page.drag(x, y, x + 120, y, 10);
      await settle(300);
      await fire(SAVE);
      return [x + 60, y];
    };
    const openArrowText = async () => {
      const [x, y] = await savedArrow();
      await page.key('t');
      await settle(120);
      await page.click(x, y);
      await settle(200);
      return page.eval(`document.activeElement?.getAttribute('aria-label') === 'Text above the arrow'`);
    };
    const focusBelow = () => page.eval(`document.querySelector('[aria-label="Text below the arrow"]').focus(), true`);
    const CAPTION = '"Draft caption"';
    const ARROW = '{"above":"step one","below":"step two"}';

    for (const [kind, open, fill, op] of [
      ['Caption', openCaption, () => type('Draft caption'), CAPTION],
      ['Arrow text', openArrowText, async () => { await type('step one'); await focusBelow(); await type('step two'); }, ARROW],
    ]) {
      let ready = await open();
      await fill();
      const cleanBefore = !(await dirtyDot());
      let n = await ipcLen();
      await fire(CLOSE);
      R.record(G, `${kind} being typed: close asks instead of dropping it`, ready && cleanBefore && (await asked()) && !(await destroyed()),
        `editor=${ready} clean=${cleanBefore} asked=${await asked()} destroyed=${await destroyed()}`);
      await press('Save & Close');
      R.record(G, `${kind} being typed: Save & Close saves the text, then closes`, (await steps(n)) === `${op} → save → destroy`, await steps(n));

      ready = await open();
      await fill();
      n = await ipcLen();
      await fire(OPEN);
      const openAsked = await asked();
      await press('Save & Open');
      R.record(G, `${kind} being typed: Save & Open saves the text, then opens`, ready && openAsked && (await steps(n)) === `${op} → save → open`,
        `asked=${openAsked} · ${await steps(n)}`);

      ready = await open();
      await fill();
      n = await ipcLen();
      await fire(CLOSE);
      await page.key('Escape');
      await settle(200);
      R.record(G, `${kind} being typed: cancelling the prompt keeps the text on the drawing`,
        ready && !(await asked()) && !(await destroyed()) && (await dirtyDot()) && (await steps(n)) === op, await steps(n));

      ready = await open();
      await fill();
      n = await ipcLen();
      await fire(SAVE);
      R.record(G, `${kind} being typed: Save includes the text`, ready && (await steps(n)) === `${op} → save` && !(await dirtyDot()), await steps(n));
    }

    // The inspector's own arrow fields commit on blur, which a window close never triggers.
    await savedArrow();
    const field = await page.eval(`(() => { const t = document.querySelector('.inspector .style-panel textarea'); t?.focus(); return !!t && document.activeElement === t; })()`);
    await type('side panel');
    let n = await ipcLen();
    await fire(CLOSE);
    const fieldAsked = await asked();
    await press('Save & Close');
    R.record(G, 'Inspector arrow text being typed: close asks, then Save & Close saves it',
      field && fieldAsked && (await steps(n)) === '{"above":"side panel"} → save → destroy', `field=${field} asked=${fieldAsked} · ${await steps(n)}`);

    // Nothing typed means nothing to ask about.
    const untouched = await openArrowText();
    n = await ipcLen();
    await fire(CLOSE);
    R.record(G, 'Arrow editor opened but unchanged: close neither edits nor asks', untouched && (await steps(n)) === 'destroy', await steps(n));

    await openCaption();
    await type('Dropped');
    await page.key('Escape');
    await settle(150);
    n = await ipcLen();
    await fire(CLOSE);
    R.record(G, 'Caption cancelled with Esc: close neither edits nor asks', (await steps(n)) === 'destroy', await steps(n));

    // Two close requests in a row must not add the caption twice.
    await openCaption();
    await type('Draft caption');
    n = await ipcLen();
    await fire(`(${CLOSE}, ${CLOSE})`);
    R.record(G, 'Two close requests at once add the caption once', (await asked()) && (await steps(n)) === CAPTION, await steps(n));

    // If the engine refuses the text, stay put with the text still in the editor.
    const hook = (body) => page.eval(`(() => { const t = window.__TAURI_INTERNALS__, real = t.invoke; t.invoke = (cmd, args, opts) => { ${body} return real(cmd, args, opts); }; return true; })()`);
    await openCaption();
    await type('Refused text');
    await hook(`if (cmd === 'draw_apply_edit') return Promise.reject('refused');`);
    n = await ipcLen();
    await fire(CLOSE);
    const kept = await page.eval(`document.querySelector('[aria-label="Rich caption text"]')?.value || ''`);
    const refusedStayed = !(await destroyed());
    await fire(SAVE);
    const notSaved = !(await steps(n)).includes('save');
    await page.key('Escape');
    await settle(150);
    await fire(CLOSE);
    R.record(G, 'Refused text stays in the editor, blocks close and save, and Esc releases it',
      kept === 'Refused text' && refusedStayed && notSaved && (await destroyed()), `kept="${kept}" stayed=${refusedStayed} notSaved=${notSaved}`);

    // The engine can be dirty before the page hears about it.
    await begin();
    await page.eval('window.__mockState.dirty = true, true');
    const pageClean = !(await dirtyDot());
    await fire(CLOSE);
    R.record(G, 'Close asks when only the engine knows about unsaved work', pageClean && (await asked()) && !(await destroyed()));

    // An edit that lands just after the file is written is not in the file, so it must stay unsaved.
    await openCaption();
    await type('First');
    await page.key('Enter');
    await settle(300);
    await hook(`if (cmd === 'study_save_dialog') return real(cmd, args, opts).then((r) => { window.__mockState.dirty = true; return r; });`);
    await fire(SAVE);
    const lateDirty = (await page.eval('window.__mockState.dirty')) && (await dirtyDot());
    await fire(CLOSE);
    R.record(G, 'An edit landing right after a save is still unsaved', lateDirty && (await asked()) && !(await destroyed()), `dirty=${lateDirty}`);
    await press('Save & Close');
    R.record(G, 'Save & Close keeps asking when an edit lands during the save', (await asked()) && !(await destroyed()));

    // A dirty check that fails proves nothing, so it must never let work go.
    const failChecks = () => hook(`if (cmd === 'document_is_dirty' && !window.__checksWork) return Promise.reject('unavailable');`);
    for (const [name, leave] of [['close', CLOSE], ['open', OPEN]]) {
      await begin();
      await page.eval('window.__mockState.dirty = true, true');
      await failChecks();
      const unaware = !(await dirtyDot());
      n = await ipcLen();
      await fire(leave);
      R.record(G, `Unsaved check fails: ${name} asks first`, unaware && (await asked()) && (await steps(n)) === '', `clean=${unaware} asked=${await asked()} · ${await steps(n)}`);
    }

    await openCaption();
    await type('Draft caption');
    await failChecks();
    n = await ipcLen();
    await fire(CLOSE);
    await press('Save & Close');
    const told = await page.eval(`(document.querySelector('.close-confirm-dialog [role="alert"]')?.textContent || '').includes('Could not confirm that every change was saved')`);
    R.record(G, 'Unsaved check fails after Save & Close: stays open and says why',
      (await steps(n)) === `${CAPTION} → save` && (await asked()) && !(await destroyed()) && told, `told=${told} · ${await steps(n)}`);
    await page.eval('window.__checksWork = true');
    await press('Save & Close');
    R.record(G, 'Save & Close works again once the check does', await destroyed(), await steps(n));

    // The plain browser demo has no engine to ask, so it must not start out unsaved.
    const demo = await chrome.newPage();
    await demo.init({ viewport: { width: 1440, height: 900 }, deviceScaleFactor: 1 });
    await demo.goto(server.origin + '/');
    await demo.waitFor(`!!document.querySelector('.titlebar')`, 10000);
    await settle(400);
    const demoState = await demo.eval(`({ tauri: '__TAURI_INTERNALS__' in window, dirty: !!document.querySelector('.dirty-indicator') })`);
    await demo.close();
    R.record(G, 'Browser demo starts without unsaved changes', !demoState.tauri && !demoState.dirty, JSON.stringify(demoState));
  }

  // =============================================================================
  // 4b-4. PR #1 Hardening regressions: in-flight Save lock, focus trap + z-index 70,
  //       ⌘N draft flush, and Lab Example unsaved guard
  // =============================================================================
  {
    const G = 'PR #1 Hardening';
    const dirtyCanvas = async () => {
      page = await freshPage();
      page.phase = 'pr1-hardening';
      await blur();
      await page.key('T', { modifiers: Shift });
      await settle(140);
      const r = await page.eval(`window.__e2e.rect('.viewport-stage')`);
      await page.drag(r.x + r.w * 0.65, r.y + r.h * 0.2, r.x + r.w * 0.65 + 140, r.y + r.h * 0.2 + 90, 10);
      await settle(280);
      return page.eval(`!!document.querySelector('.dirty-indicator')`);
    };
    const sendTab = async (shift = false) => {
      const modifiers = shift ? Shift : 0;
      await page.send('Input.dispatchKeyEvent', {
        type: 'rawKeyDown',
        key: 'Tab',
        code: 'Tab',
        windowsVirtualKeyCode: 9,
        nativeVirtualKeyCode: 9,
        modifiers,
      });
      await page.send('Input.dispatchKeyEvent', {
        type: 'keyUp',
        key: 'Tab',
        code: 'Tab',
        windowsVirtualKeyCode: 9,
        nativeVirtualKeyCode: 9,
        modifiers,
      });
      await settle(50);
    };

    // 1. In-flight Save lock: double-click Save & Open + mid-save Esc/Cancel/re-entry blocked
    {
      const dirty = await dirtyCanvas();
      await page.eval(`window.__mockEmit('bondsmith://menu-action', 'file.open'), true`);
      await settle(280);
      // Delay study_save_dialog deterministically via invoke hook
      await page.eval(`(() => {
        const t = window.__TAURI_INTERNALS__, real = t.invoke;
        window.__saveResolvers = [];
        t.invoke = (cmd, args, opts) => {
          if (cmd === 'study_save_dialog') {
            return new Promise((resolve, reject) => {
              window.__saveResolvers.push(() => real(cmd, args, opts).then(resolve, reject));
            });
          }
          return real(cmd, args, opts);
        };
        return true;
      })()`);
      const n0 = await ipcLen();
      // Rapid double-click on "Save & Open"
      await page.eval(`(() => {
        const btn = Array.from(document.querySelectorAll('.close-confirm-dialog button')).find(b => b.textContent.trim() === 'Save & Open');
        if (!btn) return false;
        btn.click();
        btn.click();
        return true;
      })()`);
      await settle(140);
      const midState = await page.eval(`(() => {
        const d = document.querySelector('.close-confirm-dialog');
        if (!d) return null;
        const btns = Array.from(d.querySelectorAll('button'));
        return {
          open: true,
          allAriaDisabled: btns.length >= 4 && btns.every(b => b.getAttribute('aria-disabled') === 'true'),
          savingText: btns.some(b => /Saving…/.test(b.textContent || '')),
          queuedSaves: window.__saveResolvers.length,
        };
      })()`);
      // Try cancelling or re-entering mid-save via Esc, Cancel click, backdrop click, Discard click, and Saving click
      await page.key('Escape');
      await settle(80);
      await page.eval(`(() => {
        Array.from(document.querySelectorAll('.close-confirm-dialog button')).forEach(b => b.click());
        document.querySelector('.leave-confirm-backdrop')?.click();
        return true;
      })()`);
      await settle(120);
      const midLog = await ipcSince(n0);
      const stillOpenMid = await page.eval(`!!document.querySelector('.close-confirm-dialog')`);
      const midSaves = midLog.filter((e) => e.cmd === 'study_save_dialog').length;
      const midOpens = midLog.filter((e) => e.cmd === 'study_open_dialog').length;

      // Release the single delayed save
      await page.eval(`window.__saveResolvers.forEach(fn => fn()), true`);
      await settle(360);
      const finalLog = await ipcSince(n0);
      const closedAfter = !(await page.eval(`!!document.querySelector('.close-confirm-dialog')`));
      const totalSaves = finalLog.filter((e) => e.cmd === 'study_save_dialog').length;
      const totalOpens = finalLog.filter((e) => e.cmd === 'study_open_dialog').length;
      R.record(
        G,
        'In-flight Save lock: double-click runs save once & open once; Esc/Cancel blocked mid-save with aria-disabled="true"',
        dirty &&
          !!midState?.allAriaDisabled &&
          midState.savingText &&
          midState.queuedSaves === 1 &&
          stillOpenMid &&
          midSaves === 0 && // queued promise invokes real() on release, so __ipcLog records on real() or before
          midOpens === 0 &&
          closedAfter &&
          totalSaves === 1 &&
          totalOpens === 1,
        `mid=${JSON.stringify(midState)} stillOpenMid=${stillOpenMid} totalSaves=${totalSaves} totalOpens=${totalOpens}`,
      );
    }

    // 2. Focus trap & z-index >= 70 on .leave-confirm-backdrop / .close-confirm-dialog
    {
      await dirtyCanvas();
      await page.eval(`window.__mockEmit('bondsmith://menu-action', 'file.open'), true`);
      await settle(260);
      const zIndex = await page.eval(`Number(getComputedStyle(document.querySelector('.leave-confirm-backdrop')).zIndex)`);
      const visited = new Set();
      let allInside = true;
      for (let i = 0; i < 6; i++) {
        await sendTab(false);
        const st = await page.eval(`(() => {
          const d = document.querySelector('.close-confirm-dialog');
          const a = document.activeElement;
          return { inside: !!d && d.contains(a), label: (a?.getAttribute('aria-label') || a?.textContent || '').trim() };
        })()`);
        if (!st.inside) allInside = false;
        if (st.label) visited.add(st.label);
      }
      for (let i = 0; i < 2; i++) {
        await sendTab(true);
        const st = await page.eval(`(() => {
          const d = document.querySelector('.close-confirm-dialog');
          const a = document.activeElement;
          return { inside: !!d && d.contains(a), label: (a?.getAttribute('aria-label') || a?.textContent || '').trim() };
        })()`);
        if (!st.inside) allInside = false;
        if (st.label) visited.add(st.label);
      }
      await page.key('Escape');
      await settle(160);
      R.record(
        G,
        'Focus trap cycles Tab/⇧Tab inside .close-confirm-dialog & backdrop z-index >= 70',
        zIndex >= 70 && allInside && visited.size >= 3,
        `zIndex=${zIndex} allInside=${allInside} visited=[${[...visited].join(', ')}]`,
      );
    }

    // 3. ⌘N while typing inline caption flushes draft via settleDrafts() before compound_new
    {
      page = await freshPage();
      page.phase = 'pr1-hardening';
      await blur();
      const r = await page.eval(`window.__e2e.rect('.viewport-stage')`);
      await page.key('t');
      await settle(120);
      await page.click(r.x + r.w * 0.75, r.y + r.h * 0.22);
      await settle(200);
      const editorFocused = await page.eval(`document.activeElement?.getAttribute('aria-label') === 'Rich caption text'`);
      await page.send('Input.insertText', { text: 'Caption before CmdN' });
      await settle(80);
      const n = await ipcLen();
      // In Tauri macOS, ⌘N is the native File > New Compound menu accelerator (file.new_compound),
      // matching how file.save (⌘S) and file.open (⌘O) are delivered while editing inline captions.
      await page.eval(`window.__mockEmit('bondsmith://menu-action', 'file.new_compound'), true`);
      await settle(380);
      const log = await ipcSince(n);
      const editIdx = log.findIndex((e) => e.cmd === 'draw_apply_edit' && e.args?.op?.markup === 'Caption before CmdN');
      const newIdx = log.findIndex((e) => e.cmd === 'compound_new');
      R.record(
        G,
        '⌘N while typing inline caption flushes draft via settleDrafts() before compound_new',
        editorFocused && editIdx !== -1 && newIdx !== -1 && editIdx < newIdx,
        `editor=${editorFocused} editIdx=${editIdx} newIdx=${newIdx} · ${fmtIpc(log.filter((e) => e.cmd === 'draw_apply_edit' || e.cmd === 'compound_new'))}`,
      );
    }

    // 4. Lab Example unsaved guard: dirty document -> click Lab Example -> unsaved prompt before replacing
    {
      const dirty = await dirtyCanvas();
      await page.clickSelector('button[aria-label="Examples"]');
      await settle(220);
      const n0 = await ipcLen();
      const clickedEx = await page.eval(`(() => {
        const b = Array.from(document.querySelectorAll('.bs-eg-dialog .bs-eg-cta')).find(el => /Open Suzuki Scheme/i.test(el.textContent || ''));
        if (!b) return false;
        b.click();
        return true;
      })()`);
      await settle(300);
      const promptInfo = await page.eval(`(() => {
        const d = document.querySelector('.close-confirm-dialog');
        return d ? { open: true, body: d.querySelector('.close-confirm-body')?.textContent || '' } : null;
      })()`);
      const logBeforeConfirm = await ipcSince(n0);
      const noEarlyReplace = !logBeforeConfirm.some((e) => e.cmd === 'study_open_lab_example');

      // Esc keeps current dirty document AND keeps ExamplesGalleryModal open (P1-1 focus/place preservation)
      await page.key('Escape');
      await settle(200);
      const keptDirty = !(await page.eval(`!!document.querySelector('.close-confirm-dialog')`)) &&
        (await page.eval(`!!document.querySelector('.dirty-indicator')`));
      const keptGalleryOpen = await page.eval(`!!document.querySelector('.bs-eg-dialog')`);

      // Trigger again (gallery stays open!) and confirm Save & Open -> saves first, then opens example
      if (!keptGalleryOpen) {
        await page.clickSelector('button[aria-label="Examples"]');
        await settle(220);
      }
      const n1 = await ipcLen();
      await page.eval(`Array.from(document.querySelectorAll('.bs-eg-dialog .bs-eg-cta')).find(el => /Open Suzuki Scheme/i.test(el.textContent || ''))?.click(), true`);
      await settle(280);
      await page.eval(`Array.from(document.querySelectorAll('.close-confirm-dialog button')).find(b => b.textContent.trim() === 'Save & Open')?.click(), true`);
      await settle(380);
      const order = (await ipcSince(n1))
        .map((e) => e.cmd)
        .filter((c) => c === 'study_save_dialog' || c === 'study_open_lab_example');
      R.record(
        G,
        'Lab Example with unsaved work prompts before replacing study (Esc keeps dirty; Save & Open saves then opens)',
        dirty &&
          clickedEx &&
          !!promptInfo?.open &&
          /Suzuki/i.test(promptInfo.body) &&
          noEarlyReplace &&
          keptDirty &&
          order.join(',') === 'study_save_dialog,study_open_lab_example',
        `body="${(promptInfo?.body || '').slice(0, 90)}" noEarly=${noEarlyReplace} keptDirty=${keptDirty} order=${order.join(' → ')}`,
      );
    }
  }

  // =============================================================================
  // 4c. v0.2 Scheme tools, templates, styles, badges, ring fills, align & dark mode
  // =============================================================================
  {
    page = await freshPage();
    page.phase = 'v0.2-scheme';
    const calS = await calibrateDraw();
    const geomS = await page.eval('window.__mockState.lastGeom');
    const stageRect = calS?.rect || (await page.eval(`window.__e2e.rect('.viewport-stage')`));

    // 1. Reaction Arrow tool (`e`) drag -> add_arrow
    await parkMouse();
    await blur();
    await page.key('e');
    await settle(150);
    const arrowActive = await page.eval(`document.querySelector('.tool-rail .rail-btn[aria-pressed="true"]')?.getAttribute('aria-label') || ''`);
    const beforeArrow = await stats();
    const nArrow = await ipcLen();
    const aStart = [stageRect.x + stageRect.w * 0.22, stageRect.y + stageRect.h * 0.24];
    await page.drag(aStart[0], aStart[1], aStart[0] + 120, aStart[1], 10);
    await settle(280);
    const arrowLog = await ipcSince(nArrow);
    const arrowOp = arrowLog.find((e) => e.cmd === 'draw_apply_edit' && e.args.op?.op === 'add_arrow');
    await parkMouse();
    await settle(150);
    const afterArrow = await stats();
    R.record('v0.2 Scheme', 'Arrow tool (e) drag → add_arrow IPC + canvas render',
      /Reaction Arrow/i.test(arrowActive) && !!arrowOp && afterArrow.hash !== beforeArrow.hash,
      arrowOp ? JSON.stringify(arrowOp.args.op) : `active="${arrowActive}" · ${fmtIpc(arrowLog)}`);

    // 2. Frame tool (`⇧T`) drag -> add_shape + colored backdrop
    await page.key('T', { modifiers: Shift });
    await settle(150);
    const nFrame = await ipcLen();
    const fStart = [stageRect.x + stageRect.w * 0.65, stageRect.y + stageRect.h * 0.2];
    await page.drag(fStart[0], fStart[1], fStart[0] + 140, fStart[1] + 90, 10);
    await settle(280);
    const frameLog = await ipcSince(nFrame);
    const frameOp = frameLog.find((e) => e.cmd === 'draw_apply_edit' && e.args.op?.op === 'add_shape');
    await parkMouse();
    await settle(150);
    const afterFrame = await stats();
    R.record('v0.2 Scheme', 'Frame tool (⇧T) drag → add_shape IPC + backdrop pixels',
      !!frameOp && afterFrame.colored > 0,
      frameOp ? `${JSON.stringify(frameOp.args.op)} · colored=${afterFrame.colored}` : fmtIpc(frameLog));

    // 3. Chemistry Stamp tool (`⇧E`) click -> add_stamp
    await page.key('E', { modifiers: Shift });
    await settle(150);
    const nStamp = await ipcLen();
    await page.click(stageRect.x + stageRect.w * 0.3, stageRect.y + stageRect.h * 0.78);
    await settle(280);
    const stampLog = await ipcSince(nStamp);
    const stampOp = stampLog.find((e) => e.cmd === 'draw_apply_edit' && e.args.op?.op === 'add_stamp');
    R.record('v0.2 Scheme', 'Stamp tool (⇧E) click → add_stamp IPC',
      !!stampOp, stampOp ? JSON.stringify(stampOp.args.op) : fmtIpc(stampLog));

    // 4. Insert Publication Scheme template ("Photoredox C–H") from StudyTree
    const tplCount = await page.eval(`document.querySelectorAll('.study-tree .scheme-chip').length`);
    R.record('v0.2 Scheme', 'Insert Publication Scheme lists 3 templates in StudyTree', tplCount >= 3, `${tplCount} templates`);
    const nTpl = await ipcLen();
    const clickedTpl = await page.eval(`(() => {
      const btn = Array.from(document.querySelectorAll('.study-tree .scheme-chip'))
        .find((b) => /Photoredox/i.test(b.textContent || ''));
      if (!btn) return false;
      btn.click();
      return true;
    })()`);
    await settle(350);
    const tplLog = await ipcSince(nTpl);
    const tplHit = tplLog.find((e) => e.cmd === 'scheme_insert_template');
    const tplStats = await stats();
    R.record('v0.2 Scheme', 'Insert "Photoredox C–H" → scheme_insert_template + BSDS v2 colored scene',
      clickedTpl && !!tplHit && tplLog.some((e) => e.cmd === 'draw_get_scene_binary') && tplStats.colored > 200,
      `cmd=${tplHit?.args?.templateId} colored=${tplStats.colored} nonBg=${tplStats.nonBg}`);
    writeFileSync(join(OUT, 'desktop_v02_scheme_light.png'), await page.screenshot());

    // 5. Dark Mode color preservation on scheme backdrops + crisp Dark Mode figure with Style Panel
    await page.send('Emulation.setEmulatedMedia', { features: [{ name: 'prefers-color-scheme', value: 'dark' }] });
    await settle(280);
    const darkSchemeStats = await stats();
    const darkBgLum = darkSchemeStats
      ? (0.2126 * darkSchemeStats.bg[0] + 0.7152 * darkSchemeStats.bg[1] + 0.0722 * darkSchemeStats.bg[2]) / 255
      : 1;
    R.record('v0.2 Scheme', 'Dark mode preserves scheme backdrop/accent colors on dark paper',
      darkBgLum < 0.25 && darkSchemeStats.colored > 200,
      `bg=rgb(${darkSchemeStats?.bg}) lum=${darkBgLum.toFixed(2)} colored=${darkSchemeStats?.colored}`);
    // Select All in Dark Mode so the captured figure shows the Photoredox C–H scheme + Scheme Style Panel
    await parkMouse();
    await blur();
    await page.key('a', { modifiers: Meta });
    await settle(260);
    writeFileSync(join(OUT, 'desktop_v02_scheme_dark.png'), await page.screenshot());
    await page.send('Emulation.setEmulatedMedia', { features: [{ name: 'prefers-color-scheme', value: 'light' }] });
    await settle(220);

    // 6. Context Style Panel (already selected via ⌘A): Color swatch, Circle Badge, Ring Fill, Align Center Y
    const panelVisible = await page.eval(`!!document.querySelector('.inspector .style-panel')`);
    R.record('v0.2 Scheme', '⌘A Select All reveals Context Style Panel', panelVisible);
    if (panelVisible) {
      // Color swatch: Crimson (#c81e32)
      const nCol = await ipcLen();
      const clickedSwatch = await page.clickSelector('.style-panel .swatch[aria-label="Crimson"]');
      await settle(260);
      const colLog = await ipcSince(nCol);
      const colHit = colLog.find((e) => e.cmd === 'draw_apply_edit' && e.args.op?.op === 'set_style' && e.args.op?.patch?.color === '#c81e32');
      R.record('v0.2 Scheme', 'Style swatch Crimson → set_style(color:#c81e32)',
        clickedSwatch && !!colHit, colHit ? JSON.stringify(colHit.args.op) : fmtIpc(colLog));

      // Circle badge: Mint Sphere
      const nBadge = await ipcLen();
      const clickedBadge = await page.eval(`(() => {
        const b = Array.from(document.querySelectorAll('.style-panel button')).find((el) => /Mint Sphere/i.test(el.textContent || ''));
        if (!b) return false;
        b.click();
        return true;
      })()`);
      await settle(260);
      const badgeLog = await ipcSince(nBadge);
      const badgeHit = badgeLog.find((e) => e.cmd === 'draw_apply_edit' && e.args.op?.op === 'set_style' && !!e.args.op?.patch?.badge);
      R.record('v0.2 Scheme', 'Circle badge "Mint Sphere" → set_style(badge)',
        clickedBadge && !!badgeHit, badgeHit ? JSON.stringify(badgeHit.args.op.patch.badge) : fmtIpc(badgeLog));

      // Ring fill: Shade ring Lilac (#ede9fe)
      const nRing = await ipcLen();
      const clickedRing = await page.clickSelector('.style-panel button[aria-label="Shade ring Lilac"]');
      await settle(260);
      const ringLog = await ipcSince(nRing);
      const ringHit = ringLog.find((e) => e.cmd === 'draw_apply_edit' && e.args.op?.op === 'shade_ring');
      R.record('v0.2 Scheme', 'Ring fill "Shade ring Lilac" → shade_ring IPC',
        clickedRing && !!ringHit, ringHit ? JSON.stringify(ringHit.args.op) : fmtIpc(ringLog));

      // Align Center Y
      const nAlign = await ipcLen();
      const clickedAlign = await page.eval(`(() => {
        const b = Array.from(document.querySelectorAll('.style-panel button')).find((el) => /Align Center Y/i.test(el.textContent || ''));
        if (!b || b.disabled) return false;
        b.click();
        return true;
      })()`);
      await settle(260);
      const alignLog = await ipcSince(nAlign);
      const alignHit = alignLog.find(
        (e) =>
          (e.cmd === 'scheme_align' && e.args?.mode === 'center_y') ||
          (e.cmd === 'draw_apply_edit' && e.args.op?.op === 'align_selection' && e.args.op?.mode === 'center_y'),
      );
      R.record('v0.2 Scheme', 'Align Center Y → scheme_align(center_y)',
        clickedAlign && !!alignHit, alignHit ? JSON.stringify(alignHit.args) : fmtIpc(alignLog));
    }

    // Restore a fresh clean page for the Styles / Copy / Spectra suites below
    page = await freshPage();
    page.phase = 'styles';
    void geomS;
  }

  // =============================================================================
  // 4. Journal style switching (5 canonical styles in TitleBar Style popover)
  // =============================================================================
  page.phase = 'styles';
  await parkMouse();
  await page.clickSelector('.style-chip-btn');
  await settle(160);
  const styleNames = await page.eval(`window.__e2e.text('.style-popover .style-option .style-option-name')`);
  R.record('Styles', '5 canonical styles listed in TitleBar Style popover', styleNames.length === 5, styleNames.join(' · '));
  await page.key('Escape');
  await settle(100);
  const wantStyles = [
    ['rsc_journal_12_2pt', /RSC/i],
    ['wiley_angewandte', /Wiley|Angew/i],
    ['nature_research', /Nature/i],
    ['slide_16_9_hd', /Slide/i],
    ['acs_journal_14_4pt', /ACS/i],
  ];
  let prevHash = (await stats()).hash;
  for (const [id, re] of wantStyles) {
    const idx = styleNames.findIndex((s) => re.test(s));
    if (idx < 0) {
      R.record('Styles', `Style ${id}`, false, 'button not found');
      continue;
    }
    await page.clickSelector('.style-chip-btn');
    await settle(120);
    const n = await ipcLen();
    await page.clickSelector(`.style-popover .style-option:nth-child(${idx + 1})`);
    await settle(300);
    const log = await ipcSince(n);
    const set = log.find((e) => e.cmd === 'draw_set_style');
    const fetched = log.find((e) => e.cmd === 'draw_get_scene_binary');
    const chipText = await page.eval(`document.querySelector('.style-chip-btn')?.textContent || ''`);
    const s = await stats();
    R.record('Styles', `${styleNames[idx]} → draw_set_style(${id}) + scene refetch + chip`, set?.args.styleId === id && fetched?.args.styleId === id && chipText.includes('Style:'),
      `set=${set?.args.styleId} fetch=${fetched?.args.styleId} chip="${chipText.trim()}"`);
    R.record('Styles', `${styleNames[idx]} → canvas re-rendered`, s.hash !== prevHash, `hash ${prevHash}→${s.hash}`);
    prevHash = s.hash;
  }

  // =============================================================================
  // 5. Copy profiles
  // =============================================================================
  page.phase = 'copy';
  await parkMouse();
  await blur();
  for (const [k, mods, code, label, profile] of [
    ['c', Meta, 'KeyC', '⌘C', 'universal_mac_pdf14'],
    ['C', Shift | Alt | Meta, 'KeyC', '⇧⌥⌘C', 'ms_office_svg_first'],
    ['Ç', Shift | Alt | Meta, 'KeyC', '⇧⌥⌘C (macOS Option dead-key Ç, e.code=KeyC)', 'ms_office_svg_first'],
    ['c', Alt | Meta, 'KeyC', '⌥⌘C', 'canonical_smiles'],
    ['ç', Alt | Meta, 'KeyC', '⌥⌘C (macOS Option dead-key ç, e.code=KeyC)', 'canonical_smiles'],
    ['C', Shift | Meta, 'KeyC', '⇧⌘C (InChIKey text)', 'inchikey_text'],
  ]) {
    const n = await ipcLen();
    await page.key(k, { modifiers: mods, code });
    await settle(250);
    const log = await ipcSince(n);
    const hit = log.find((e) => e.cmd === 'clipboard_copy');
    R.record('Copy', `${label} → clipboard_copy(${profile})`, hit?.args.profile === profile, fmtIpc(log) || 'no IPC');
  }
  const copyBtns = await page.eval(`Array.from(document.querySelectorAll('.inspector .copy-btn')).map((b, i) => { b.id ||= 'e2e-copy-btn-' + i; return { id: b.id, text: b.textContent.trim() }; })`);
  for (const cb of copyBtns) {
    const n = await ipcLen();
    await page.clickSelector(`#${cb.id}`);
    await settle(200);
    const log = await ipcSince(n);
    R.record('Copy', `Inspector button "${cb.text.slice(0, 40)}"`, log.some((e) => e.cmd === 'clipboard_copy'), fmtIpc(log));
  }
  // ⌘C inside an input must NOT be hijacked
  {
    await page.clickSelector('.smiles-form .mono-input');
    const log = await pressAndCollect('c', Meta);
    R.record('Copy', '⌘C inside SMILES input left to native copy', !log.some((e) => e.cmd === 'clipboard_copy'), fmtIpc(log) || 'no IPC (correct)');
    await blur();
  }
  // SMILES submit: default inserts (draw_insert_smiles), Replace checkbox calls draw_load_smiles
  {
    const nIns = await ipcLen();
    await page.eval(`(() => { const i = document.querySelector('.smiles-form .mono-input'); const set = Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set; set.call(i, 'c1ccccc1'); i.dispatchEvent(new Event('input', {bubbles: true})); })()`);
    await page.clickSelector('.smiles-form button[type=submit]');
    await settle(300);
    const logIns = await ipcSince(nIns);
    R.record('Draw', 'SMILES submit (default) → draw_insert_smiles + scene refetch', logIns.some((e) => e.cmd === 'draw_insert_smiles') && logIns.some((e) => e.cmd === 'draw_get_scene_binary'), fmtIpc(logIns));

    await page.clickSelector('.smiles-form input[type=checkbox]');
    await settle(100);
    const n = await ipcLen();
    await page.eval(`(() => { const i = document.querySelector('.smiles-form .mono-input'); const set = Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set; set.call(i, 'CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O'); i.dispatchEvent(new Event('input', {bubbles: true})); })()`);
    await page.clickSelector('.smiles-form button[type=submit]');
    await settle(300);
    const log = await ipcSince(n);
    R.record('Draw', 'SMILES submit (Replace checked) → draw_load_smiles + scene refetch', log.some((e) => e.cmd === 'draw_load_smiles') && log.some((e) => e.cmd === 'draw_get_scene_binary'), fmtIpc(log));
  }
  // Panels + palette
  for (const [k, mods, label, sel] of [['\\', Meta, '⌘\\ inspector', '.inspector'], ['B', Shift | Meta, '⇧⌘B study tree', '.study-tree, [aria-label*="tudy"]']]) {
    const before = await page.eval(`!!document.querySelector(${JSON.stringify(sel)})`);
    await page.key(k, { modifiers: mods, code: k === '\\' ? 'Backslash' : undefined });
    await settle(200);
    const after = await page.eval(`!!document.querySelector(${JSON.stringify(sel)})`);
    await page.key(k, { modifiers: mods, code: k === '\\' ? 'Backslash' : undefined });
    await settle(200);
    const restored = await page.eval(`!!document.querySelector(${JSON.stringify(sel)})`);
    R.record('Panels', `${label} toggles`, before && !after && restored, `${before}→${after}→${restored}`);
  }
  await page.key('k', { modifiers: Meta });
  await settle(200);
  const palOpen = await page.eval(`!!document.querySelector('.palette-input')`);
  await page.key('Escape');
  await settle(200);
  const palClosed = !(await page.eval(`!!document.querySelector('.palette-input')`));
  R.record('Panels', '⌘K command palette opens / Esc closes', palOpen && palClosed, `open=${palOpen} closed=${palClosed}`);

  // Idle 0 Hz in Draw
  async function idleCheck(mode) {
    await parkMouse();
    await settle(1200); // > 450 ms scheduler idle-decay timer
    await page.eval('window.__rafReset()');
    await sleep(1500);
    const r = await page.eval('window.__raf');
    const hz = await page.eval(`document.querySelector('.hz-telemetry')?.textContent.trim() || ''`);
    R.record('Idle', `${mode}: 0 rAF requested/executed over 1.5 s idle`, r.requested === 0 && r.executed === 0, `requested=${r.requested} executed=${r.executed}`);
    R.record('Idle', `${mode}: Hz telemetry shows "0 Hz idle"`, /0 Hz idle/.test(hz), hz);
  }
  await idleCheck('Draw');

  // =============================================================================
  // 6. Spectra
  // =============================================================================
  page.phase = 'spectra';
  await page.key('2', { modifiers: Meta });
  await page.waitFor(`window.__ipcLog.some(e => e.cmd === 'drag_phase_frame')`, 5000);
  await settle(300);
  let sp = await stats();
  R.record('Spectra', 'Initial NMR1 envelope renders non-blank Canvas2D', sp && sp.nonBg > 300, sp && `${sp.nonBg} ink px`);
  // Load sample spectrum via the quick-load fixture <select>
  {
    const n = await ipcLen();
    const ok = await page.eval(`(() => { const s = document.querySelector('select[aria-label^="Quick-load"]'); if (!s || s.options.length < 2) return false;
      const set = Object.getOwnPropertyDescriptor(HTMLSelectElement.prototype, 'value').set; set.call(s, s.options[1].value);
      s.dispatchEvent(new Event('change', {bubbles: true})); return s.options[1].value; })()`);
    await settle(400);
    const log = await ipcSince(n);
    const open = log.find((e) => e.cmd === 'open_bruker_1d');
    const msg = await statusMsg();
    R.record('Spectra', 'Quick-load BMRB fixture → open_bruker_1d', !!open && open.args.folderPath === ok, `${fmtIpc(log)} · status="${msg}"`);
    R.record('Spectra', 'Loaded spectrum → frame refetch + status message', log.some((e) => e.cmd === 'drag_phase_frame') && /^Loaded /.test(msg), msg);
  }
  sp = await stats();
  R.record('Spectra', 'Loaded spectrum renders non-blank pixels', sp.nonBg > 300, `${sp.nonBg} ink px`);
  writeFileSync(join(OUT, 'desktop_spectra.png'), await page.screenshot());

  const spectraRect = await page.eval(`window.__e2e.rect('.viewport-canvas')`);
  const spCenter = [spectraRect.x + spectraRect.w / 2, spectraRect.y + spectraRect.h / 2];
  await parkMouse();
  await blur();
  // P — Phase HUD
  await page.key('p');
  await settle(200);
  const hud = await page.eval(`window.__e2e.text('.spectra-floating-hud .hud-header')`);
  const cursorP = (await stats()).cursor;
  R.record('Spectra', 'P → Phase HUD opens', hud.some((t) => /phase/i.test(t)), hud.join(' | ').slice(0, 120));
  R.record('Spectra', 'Phase HUD: canvas cursor ns-resize', cursorP === 'ns-resize', cursorP);
  {
    const before = await stats();
    const n = await ipcLen();
    await page.drag(spCenter[0], spCenter[1], spCenter[0] + 10, spCenter[1] - 80, 10);
    await settle(400);
    const log = await ipcSince(n);
    const dragging = log.some((e) => e.cmd === 'drag_phase_frame' && e.args.req?.dragging_phase === true);
    const commit = log.find((e) => e.cmd === 'spectra_update_recipe');
    await parkMouse();
    await settle(200);
    const after = await stats();
    R.record('Spectra', 'Phase drag streams drag_phase_frame(dragging_phase=true)', dragging, `${log.filter((e) => e.cmd === 'drag_phase_frame').length} frames`);
    R.record('Spectra', 'Phase drag release commits spectra_update_recipe(ph0)', !!commit && typeof commit.args.req?.ph0_deg === 'number' && commit.args.req.ph0_deg !== 0, commit ? JSON.stringify(commit.args.req) : 'none');
    R.record('Spectra', 'Phase drag changes rendered pixels', after.hash !== before.hash);
  }
  await page.key('p');
  await settle(200);
  R.record('Spectra', 'P again closes Phase HUD', (await page.eval(`document.querySelectorAll('.spectra-floating-hud').length`)) === 0);
  // ⇧P Auto-phase
  {
    const before = await stats();
    const log = await pressAndCollect('P', Shift, 400);
    const after = await stats();
    R.record('Spectra', '⇧P → spectra_auto_phase IPC', log.some((e) => e.cmd === 'spectra_auto_phase'), fmtIpc(log));
    R.record('Spectra', 'Auto-phase result re-requests frame with new PH0', log.some((e) => e.cmd === 'drag_phase_frame' && Math.abs(e.args.req.ph0_deg - 23.5) < 1e-6), (await statusMsg()).slice(0, 120));
    R.record('Spectra', 'Auto-phase changes rendered pixels', after.hash !== before.hash);
  }
  // B — Baseline HUD + bi-directional sync with Inspector arPLS toggle
  await page.key('b');
  await settle(200);
  const bhud = await page.eval(`window.__e2e.text('.spectra-floating-hud .hud-header')`);
  R.record('Spectra', 'B → Baseline (arPLS) HUD opens', bhud.some((t) => /baseline|arpls/i.test(t)), bhud.join(' | ').slice(0, 120));
  {
    const before = await stats();
    const n = await ipcLen();
    const clicked = await page.clickSelector('.spectra-floating-hud .hud-toggle input');
    await settle(350);
    const log = await ipcSince(n);
    const after = await stats();
    const upd = log.find((e) => e.cmd === 'spectra_update_recipe' && 'arpls_enabled' in (e.args.req || {}));
    const synced = await page.eval(`({ hud: document.querySelector('.spectra-floating-hud .hud-toggle input')?.checked, insp: document.querySelector('.inspector .mini-toggle input')?.checked })`);
    R.record('Spectra', 'Baseline HUD toggle → spectra_update_recipe(arpls_enabled)', clicked && !!upd, upd ? JSON.stringify(upd.args.req) : fmtIpc(log));
    R.record('Spectra', 'Baseline HUD ↔ Inspector arPLS checkbox stays in sync (off)', synced.hud === false && synced.insp === false, JSON.stringify(synced));
    R.record('Spectra', 'Baseline toggle changes rendered pixels', after.hash !== before.hash);
  }
  {
    // Toggle back ON in Inspector while Baseline HUD is STILL open and confirm HUD checkbox syncs!
    const n = await ipcLen();
    const clicked = await page.clickSelector('.inspector .mini-toggle input');
    await settle(350);
    const log = await ipcSince(n);
    const upd = log.find((e) => e.cmd === 'spectra_update_recipe' && 'arpls_enabled' in (e.args.req || {}));
    const synced = await page.eval(`({ hud: document.querySelector('.spectra-floating-hud .hud-toggle input')?.checked, insp: document.querySelector('.inspector .mini-toggle input')?.checked })`);
    R.record('Spectra', 'Inspector arPLS toggle → spectra_update_recipe(arpls_enabled)', clicked && !!upd, upd ? JSON.stringify(upd.args.req) : fmtIpc(log));
    R.record('Spectra', 'Inspector ↔ Baseline HUD arPLS checkbox stays in sync (on)', synced.hud === true && synced.insp === true, JSON.stringify(synced));
  }
  await page.key('b');
  await settle(150);
  // L — Solvent Lock-Ref
  {
    await blur();
    const log = await pressAndCollect('l', 0, 350);
    const upd = log.find((e) => e.cmd === 'spectra_update_recipe' && e.args.req?.auto_reference === true);
    R.record('Spectra', 'L → spectra_update_recipe(auto_reference)', !!upd, fmtIpc(log));
    R.record('Spectra', 'L → Lock-Ref status message', /Lock-Ref/i.test(await statusMsg()), await statusMsg());
  }
  // Z — box zoom; drag a box; F — full
  {
    await page.key('z');
    await settle(200);
    const st = await stats();
    const pill = await page.eval(`window.__e2e.text('.pill-action.is-active').join('|')`);
    R.record('Spectra', 'Z → Box Zoom armed (pill active, crosshair cursor)', /Box Zoom/.test(pill) && st.cursor === 'crosshair', `pill="${pill}" cursor=${st.cursor}`);
    const n = await ipcLen();
    await page.drag(spectraRect.x + spectraRect.w * 0.35, spCenter[1], spectraRect.x + spectraRect.w * 0.55, spCenter[1], 8);
    await settle(400);
    const log = (await ipcSince(n)).filter((e) => e.cmd === 'drag_phase_frame');
    const last = log.at(-1)?.args.req;
    const span = last ? last.ppm_left - last.ppm_right : null;
    R.record('Spectra', 'Box-zoom drag narrows ppm window', span !== null && span < 6, last ? `${last.ppm_left.toFixed(2)}→${last.ppm_right.toFixed(2)} ppm` : 'no refetch');
    await parkMouse();
    const n2 = await ipcLen();
    await page.key('f');
    await settle(350);
    const log2 = (await ipcSince(n2)).filter((e) => e.cmd === 'drag_phase_frame');
    const full = log2.at(-1)?.args.req;
    R.record('Spectra', 'F → full spectrum window restored', !!full && full.ppm_left - full.ppm_right > 10 && /full/i.test(await statusMsg()),
      full ? `${full.ppm_left.toFixed(2)}→${full.ppm_right.toFixed(2)} ppm · "${await statusMsg()}"` : 'no refetch');
  }
  // Pill bar buttons (click path)
  const pills = await page.eval(`window.__e2e.text('.spectra-pill-bar .pill-action')`);
  for (let i = 0; i < pills.length; i++) {
    const before = await page.eval(`({ ipc: window.__ipcLog.length, html: document.querySelector('.viewport-column').innerHTML.length, cls: document.querySelector('.spectra-pill-bar').innerHTML, status: document.querySelector('.status-bar .status-item').textContent, canvas: window.__e2e.canvasStats().hash })`);
    await page.clickSelector(`.spectra-pill-bar .pill-action:nth-child(${i + 1})`);
    await settle(350);
    const after = await page.eval(`({ ipc: window.__ipcLog.length, html: document.querySelector('.viewport-column').innerHTML.length, cls: document.querySelector('.spectra-pill-bar').innerHTML, status: document.querySelector('.status-bar .status-item').textContent, canvas: window.__e2e.canvasStats().hash })`);
    const changed = Object.keys(before).filter((k) => before[k] !== after[k]);
    R.record('Spectra pills', `Pill "${pills[i]}" has observable effect`, changed.length > 0, changed.join(',') || 'nothing changed');
    // close any HUD the pill opened
    await page.eval(`document.querySelectorAll('.spectra-pill-bar .pill-action.is-active').forEach(b => b.click())`);
    await settle(150);
  }
  await page.key('Escape');
  await idleCheck('Spectra');

  // Assign idle
  await page.key('3', { modifiers: Meta });
  await settle(200);
  await idleCheck('Assign');
  await page.key('1', { modifiers: Meta });
  await settle(200);

  // =============================================================================
  // 6b. AI & MCP Drawer + In-App Update Modal
  // =============================================================================
  {
    page = await freshPage();
    page.phase = 'ai-mcp-drawer';

    // Load Photoredox C–H template so the artboard behind the AI Drawer screenshot is rich
    await page.eval(`(() => {
      const btn = Array.from(document.querySelectorAll('.study-tree .scheme-chip'))
        .find((b) => /Photoredox/i.test(b.textContent || ''));
      if (btn) btn.click();
    })()`);
    await settle(300);
    await parkMouse();
    await blur();

    // 1. ⌘K still opens Command Palette (distinct from ⇧⌘I AI drawer & ⇧⌘K Clean Up 2D)
    await page.key('k', { modifiers: Meta });
    await settle(200);
    const palOpen2 = await page.eval(`!!document.querySelector('.palette-input')`);
    await page.key('Escape');
    await settle(180);
    R.record('v0.2 AI/MCP', '⌘K opens Command Palette (distinct from ⇧⌘I AI drawer & ⇧⌘K Clean Up 2D)', palOpen2);

    // 2. ⇧⌘I opens AI & MCP Drawer & fires ai_detect_providers
    const nOpen = await ipcLen();
    await page.key('I', { modifiers: Shift | Meta });
    await settle(300);
    const openLog = await ipcSince(nOpen);
    const drawerVisible = await page.eval(`!!document.querySelector('.ai-drawer')`);
    R.record('v0.2 AI/MCP', '⇧⌘I opens AI & MCP Drawer + calls ai_detect_providers',
      drawerVisible && openLog.some((e) => e.cmd === 'ai_detect_providers'),
      fmtIpc(openLog));

    // 3. Assistant tab: click Quick Action chip -> ai_chat_stream IPC + streaming tool pill + canvas refresh
    const nChat = await ipcLen();
    const clickedChip = await page.clickSelector('.ai-quick-actions .ai-chip');
    await settle(480);
    const chatLog = await ipcSince(nChat);
    const chatHit = chatLog.find((e) => e.cmd === 'ai_chat_stream');
    const toolPill = await page.eval(`document.querySelector('.ai-tool-pill')?.textContent?.trim() || ''`);
    const refreshed = chatLog.some((e) => e.cmd === 'draw_get_scene_binary');
    R.record('v0.2 AI/MCP', 'Assistant quick action chip → ai_chat_stream + tool pill + canvas refresh',
      clickedChip && !!chatHit && /build_reaction_scheme/.test(toolPill) && refreshed,
      `pill="${toolPill}" · ${fmtIpc(chatLog)}`);

    // Capture crisp 1440×900 Dark Mode screenshot of the AI & MCP Drawer over the artboard
    await page.send('Emulation.setEmulatedMedia', { features: [{ name: 'prefers-color-scheme', value: 'dark' }] });
    await settle(3400); // let transient toasts auto-dismiss so the AI drawer tabs stay unobstructed
    writeFileSync(join(OUT, 'desktop_v02_ai_mcp_drawer.png'), await page.screenshot());
    await page.send('Emulation.setEmulatedMedia', { features: [{ name: 'prefers-color-scheme', value: 'light' }] });
    await settle(200);

    // 4. Providers tab: all 7 providers render & saving settings invokes ai_save_settings
    await page.eval(`(() => {
      const t = Array.from(document.querySelectorAll('.ai-tabs .ai-tab')).find((b) => /Providers/i.test(b.textContent || ''));
      if (t) t.click();
    })()`);
    await settle(240);
    const provCount = await page.eval(`document.querySelectorAll('.ai-provider-card').length`);
    R.record('v0.2 AI/MCP', 'Providers tab renders all 7 BYO providers', provCount === 7, `${provCount} providers`);
    const nSave = await ipcLen();
    const selectedOllama = await page.eval(`(() => {
      const h = Array.from(document.querySelectorAll('.ai-provider-card-head')).find((b) => /Ollama/i.test(b.textContent || ''));
      if (!h) return false;
      h.click();
      return true;
    })()`);
    await settle(200);
    const clickedSave = await page.eval(`(() => {
      const b = Array.from(document.querySelectorAll('.ai-provider-form button')).find((el) => /Save & Use/i.test(el.textContent || ''));
      if (!b) return false;
      b.click();
      return true;
    })()`);
    await settle(260);
    const saveLog = await ipcSince(nSave);
    const saveHit = saveLog.find((e) => e.cmd === 'ai_save_settings' && e.args?.req?.provider === 'ollama_local');
    R.record('v0.2 AI/MCP', 'Save provider settings → ai_save_settings({ req: { provider: ollama_local } })',
      selectedOllama && clickedSave && !!saveHit, saveHit ? JSON.stringify(saveHit.args) : fmtIpc(saveLog));

    // 5. MCP Hub tab: all 6 client snippets, Live Bridge toggle + port indicator, One-Click Install
    const nHub = await ipcLen();
    await page.eval(`(() => {
      const t = Array.from(document.querySelectorAll('.ai-tabs .ai-tab')).find((b) => /MCP Hub/i.test(b.textContent || ''));
      if (t) t.click();
    })()`);
    await settle(280);
    const hubLog = await ipcSince(nHub);
    const clientCount = await page.eval(`document.querySelectorAll('.ai-client-tab').length`);
    R.record('v0.2 AI/MCP', 'MCP Hub tab loads mcp_get_hub_info + renders all 7 client tabs',
      hubLog.some((e) => e.cmd === 'mcp_get_hub_info') && clientCount === 7,
      `${clientCount} clients · ${fmtIpc(hubLog)}`);

    const nBridge = await ipcLen();
    const clickedBridge = await page.clickSelector('.ai-switch[role="switch"]');
    await settle(260);
    const bridgeLog = await ipcSince(nBridge);
    const bridgeHit = bridgeLog.find((e) => e.cmd === 'mcp_toggle_live_bridge' && e.args?.req?.enabled === true);
    const bridgeStatus = await page.eval(`document.querySelector('.ai-bridge-status')?.textContent?.trim() || ''`);
    R.record('v0.2 AI/MCP', 'Toggle Live Canvas Bridge → mcp_toggle_live_bridge + port indicator',
      clickedBridge && !!bridgeHit && /127\.0\.0\.1:48291/.test(bridgeStatus),
      `status="${bridgeStatus}" · ${fmtIpc(bridgeLog)}`);

    const nInst = await ipcLen();
    const clickedInstall = await page.eval(`(() => {
      const b = Array.from(document.querySelectorAll('.ai-snippet button')).find((el) => /One-Click Install/i.test(el.textContent || ''));
      if (!b) return false;
      b.click();
      return true;
    })()`);
    await settle(260);
    const instLog = await ipcSince(nInst);
    const instHit = instLog.find((e) => e.cmd === 'mcp_install_client_config' && e.args?.req?.client_id === 'claude_desktop');
    R.record('v0.2 AI/MCP', 'One-Click Install → mcp_install_client_config(claude_desktop)',
      clickedInstall && !!instHit, instHit ? JSON.stringify(instHit.args) : fmtIpc(instLog));

    // Close AI drawer
    await page.key('Escape');
    await settle(180);

    // 6. Native menu event bondsmith://menu-check-updates opens Update modal + calls app_check_update
    const nUpd = await ipcLen();
    const updListeners = await page.eval(`window.__mockEmit('bondsmith://menu-check-updates', null)`);
    await settle(300);
    const updLog = await ipcSince(nUpd);
    const updModalOpen = await page.eval(`!!document.querySelector('.update-dialog')`);
    R.record('v0.2 Updates', 'Menu bondsmith://menu-check-updates → Update modal + app_check_update',
      updListeners > 0 && updModalOpen && updLog.some((e) => e.cmd === 'app_check_update'),
      `listeners=${updListeners} open=${updModalOpen} · ${fmtIpc(updLog)}`);
    await page.key('Escape');
    await settle(180);
  }

  // =============================================================================
  // 6c. Responsive layout & overlay regressions (960×640 & 1440×900)
  // =============================================================================
  {
    page = await freshPage();
    page.phase = 'layout-regressions';
    const setViewport = async (width, height) => {
      await page.send('Emulation.setDeviceMetricsOverride', { width, height, deviceScaleFactor: 1, mobile: false });
      await settle(220);
    };
    const rectsDisjoint = (a, b) =>
      a.bottom <= b.top + 1 || a.top >= b.bottom - 1 || a.right <= b.left + 1 || a.left >= b.right - 1;

    // 1. Spectra bottom .spectra-pill-bar & .spectra-hud-dock clearance at 1440×900 and 960×640
    const checkSpectraDockClearance = async () =>
      page.eval(`(() => {
        const stage = document.querySelector('.viewport-stage')?.getBoundingClientRect();
        const dock = document.querySelector('.spectra-hud-dock')?.getBoundingClientRect();
        const bar = document.querySelector('.spectra-pill-bar')?.getBoundingClientRect();
        const canvas = document.querySelector('.viewport-canvas');
        if (!stage || !dock || !bar || !canvas) return null;
        const axisY = Number(canvas.dataset.axisY);
        const labelBottomY = Number(canvas.dataset.labelBottomY);
        // Verify rendered canvas pixel row at axisY actually draws the horizontal ppm axis
        const dpr = canvas.width / stage.width;
        const rowPx = Math.max(0, Math.min(canvas.height - 1, Math.round(axisY * dpr)));
        const ctx = canvas.getContext('2d');
        const bg = ctx.getImageData(0, 0, 1, 1).data;
        const x0 = Math.round(24 * dpr);
        const x1 = Math.max(x0 + 1, Math.round((stage.width - 24) * dpr));
        const row = ctx.getImageData(x0, rowPx, x1 - x0, 1).data;
        let nonBg = 0;
        for (let i = 0; i < row.length; i += 4) {
          if (Math.abs(row[i] - bg[0]) + Math.abs(row[i + 1] - bg[1]) + Math.abs(row[i + 2] - bg[2]) > 8) nonBg++;
        }
        const axisCoverage = nonBg / Math.max(1, x1 - x0);
        const dockTopLocal = dock.top - stage.top;
        const barContained = bar.left >= stage.left - 1 && bar.right <= stage.right + 1 && bar.top >= stage.top - 1 && bar.bottom <= stage.bottom + 1;
        const dockContained = dock.left >= stage.left - 1 && dock.right <= stage.right + 1 && dock.top >= stage.top - 1 && dock.bottom <= stage.bottom + 1;
        return {
          barContained,
          dockContained,
          barHeight: Math.round(bar.height),
          dockHeight: Math.round(dock.height),
          axisY: Math.round(axisY),
          labelBottomY: Math.round(labelBottomY),
          dockTopLocal: Math.round(dockTopLocal),
          clearancePx: Math.round(dockTopLocal - labelBottomY),
          axisCoverage: Number(axisCoverage.toFixed(2)),
          bar: { l: Math.round(bar.left), r: Math.round(bar.right), t: Math.round(bar.top), b: Math.round(bar.bottom) },
          stage: { l: Math.round(stage.left), r: Math.round(stage.right), t: Math.round(stage.top), b: Math.round(stage.bottom) },
        };
      })()`);

    // 1440×900: single-row pill bar (<= 42px) and top sits cleanly below δ (ppm) label
    await setViewport(1440, 900);
    await parkMouse();
    await blur();
    await page.key('2', { modifiers: Meta });
    await settle(340);
    const sp1440 = await checkSpectraDockClearance();
    R.record('Layout', '1440×900: Spectra .spectra-pill-bar single row (<=42px) & clear of δ (ppm) axis',
      !!sp1440 && sp1440.barContained && sp1440.dockContained && sp1440.barHeight <= 42 && sp1440.axisCoverage >= 0.7 && sp1440.dockTopLocal >= sp1440.labelBottomY,
      sp1440 ? `barH=${sp1440.barHeight}px axisY=${sp1440.axisY} labelBottom=${sp1440.labelBottomY} dockTop=${sp1440.dockTopLocal} clearance=${sp1440.clearancePx}px cov=${sp1440.axisCoverage}` : 'missing elements');

    // 960×640 checks
    await setViewport(960, 640);
    await parkMouse();
    await blur();
    await settle(260);
    const sp960 = await checkSpectraDockClearance();
    R.record('Layout', '960×640: Spectra .spectra-hud-dock fits inside .viewport-stage & stays clear of δ (ppm) axis',
      !!sp960 && sp960.barContained && sp960.dockContained && sp960.axisCoverage >= 0.7 && sp960.dockTopLocal >= sp960.labelBottomY,
      sp960 ? `barH=${sp960.barHeight}px dockH=${sp960.dockHeight}px axisY=${sp960.axisY} labelBottom=${sp960.labelBottomY} dockTop=${sp960.dockTopLocal} clearance=${sp960.clearancePx}px cov=${sp960.axisCoverage}` : 'missing elements');

    // 960×640 with Phase HUD open: axis dynamically shifts up so HUD still clears δ (ppm) label
    await page.key('p');
    await settle(260);
    const sp960Hud = await checkSpectraDockClearance();
    R.record('Layout', '960×640 (Phase HUD open): .spectra-hud-dock fits & stays clear of δ (ppm) axis',
      !!sp960Hud && sp960Hud.dockContained && sp960Hud.axisCoverage >= 0.7 && sp960Hud.dockTopLocal >= sp960Hud.labelBottomY,
      sp960Hud ? `dockH=${sp960Hud.dockHeight}px axisY=${sp960Hud.axisY} labelBottom=${sp960Hud.labelBottomY} dockTop=${sp960Hud.dockTopLocal} clearance=${sp960Hud.clearancePx}px cov=${sp960Hud.axisCoverage}` : 'missing elements');
    await page.key('p');
    await settle(180);

    // 2. Draw Arrow .tool-options fits inside .viewport-column and "Byproduct" is reachable (overflow-x: auto, not hidden)
    await page.key('1', { modifiers: Meta });
    await settle(260);
    await parkMouse();
    await blur();
    await page.key('e');
    await settle(220);
    const bypPrep = await page.eval(`(() => {
      const barEl = document.querySelector('.tool-options');
      const btnEl = Array.from(document.querySelectorAll('.tool-options button')).find((b) => /Byproduct/i.test(b.textContent || ''));
      if (!barEl || !btnEl) return false;
      btnEl.scrollIntoView({ inline: 'end', block: 'nearest' });
      btnEl.click();
      return true;
    })()`);
    await settle(150);
    const bypFit = bypPrep && (await page.eval(`(() => {
      const barEl = document.querySelector('.tool-options');
      const colEl = document.querySelector('.viewport-column');
      const btnEl = Array.from(document.querySelectorAll('.tool-options button')).find((b) => /Byproduct/i.test(b.textContent || ''));
      if (!barEl || !colEl || !btnEl) return null;
      const overflowX = getComputedStyle(barEl).overflowX;
      const bar = barEl.getBoundingClientRect();
      const col = colEl.getBoundingClientRect();
      const btn = btnEl.getBoundingClientRect();
      const pressed = btnEl.getAttribute('aria-pressed');
      return {
        ok:
          bar.left >= col.left - 1 &&
          bar.right <= col.right + 1 &&
          overflowX !== 'hidden' &&
          btn.width > 0 &&
          btn.left >= bar.left - 1 &&
          btn.right <= bar.right + 1 &&
          pressed === 'true',
        overflowX,
        pressed,
        btn: { l: Math.round(btn.left), r: Math.round(btn.right) },
        bar: { l: Math.round(bar.left), r: Math.round(bar.right) },
        colR: Math.round(col.right),
      };
    })()`));
    R.record('Layout', '960×640: Draw Arrow .tool-options "Byproduct" reachable & clickable (not clipped)',
      !!bypFit?.ok, bypFit ? JSON.stringify(bypFit) : 'missing .tool-options or Byproduct button');

    // 3. .print-lock-badge does NOT overlap .tool-options (960×640 and 1440×900)
    await page.key('P', { modifiers: Shift | Meta });
    await settle(240);
    const overlap960 = await page.eval(`(() => {
      const badge = document.querySelector('.print-lock-badge')?.getBoundingClientRect();
      const opts = document.querySelector('.tool-options')?.getBoundingClientRect();
      if (!badge || !opts) return null;
      return {
        badge: { left: badge.left, right: badge.right, top: badge.top, bottom: badge.bottom },
        opts: { left: opts.left, right: opts.right, top: opts.top, bottom: opts.bottom },
      };
    })()`);
    R.record('Layout', '960×640: .print-lock-badge does not overlap .tool-options',
      !!overlap960 && rectsDisjoint(overlap960.badge, overlap960.opts),
      overlap960 ? `badge.top=${Math.round(overlap960.badge.top)} opts.bottom=${Math.round(overlap960.opts.bottom)}` : 'missing badge/opts');

    await setViewport(1440, 900);
    const overlap1440 = await page.eval(`(() => {
      const badge = document.querySelector('.print-lock-badge')?.getBoundingClientRect();
      const opts = document.querySelector('.tool-options')?.getBoundingClientRect();
      if (!badge || !opts) return null;
      return {
        badge: { left: badge.left, right: badge.right, top: badge.top, bottom: badge.bottom },
        opts: { left: opts.left, right: opts.right, top: opts.top, bottom: opts.bottom },
      };
    })()`);
    R.record('Layout', '1440×900: .print-lock-badge does not overlap .tool-options',
      !!overlap1440 && rectsDisjoint(overlap1440.badge, overlap1440.opts),
      overlap1440 ? `badge.top=${Math.round(overlap1440.badge.top)} opts.bottom=${Math.round(overlap1440.opts.bottom)}` : 'missing badge/opts');
    await page.key('P', { modifiers: Shift | Meta });
    await settle(200);

    // 4. .palette-input in Dark Mode has transparent rgba(0, 0, 0, 0) bg (not #3b3b3b gray)
    await page.send('Emulation.setEmulatedMedia', { features: [{ name: 'prefers-color-scheme', value: 'dark' }] });
    await settle(220);
    await page.key('k', { modifiers: Meta });
    await settle(200);
    const palBg = await page.eval(`(() => {
      const el = document.querySelector('.palette-input');
      return el ? getComputedStyle(el).backgroundColor : null;
    })()`);
    R.record('Layout', 'Dark mode: .palette-input background is transparent rgba(0, 0, 0, 0)',
      palBg === 'rgba(0, 0, 0, 0)', `backgroundColor=${palBg}`);
    await page.key('Escape');
    await settle(150);
    await page.send('Emulation.setEmulatedMedia', { features: [{ name: 'prefers-color-scheme', value: 'light' }] });
    await settle(180);
  }

  // =============================================================================
  // 6d. v0.3 Features: Zoom HUD, Palette nav, Context Menu, Mini-Toolbar, Fishhook/Minus/Textarea,
  //     Export Options Modal, Spectra Multiplets/Ref/Experimental, Real Assign Split View,
  //     AI Streaming/Cancel/Test/Models, Offline Guide Book Modal
  // =============================================================================
  {
    page = await freshPage();
    page.phase = 'v0.3-features';

    // 1. Zoom HUD + real fitCamera() rescaling + ⌘0 / ⌥⌘0
    const z0 = await page.eval(`document.querySelector('.zoom-hud-pct')?.textContent?.trim() || ''`);
    await page.clickSelector('.zoom-hud button[aria-label="Zoom in"]');
    await settle(160);
    const zIn = await page.eval(`document.querySelector('.zoom-hud-pct')?.textContent?.trim() || ''`);
    await page.clickSelector('.zoom-hud-pct');
    await settle(120);
    const presetClicked = await page.eval(`(() => {
      const b = Array.from(document.querySelectorAll('.zoom-hud-popover button')).find(el => /200%/.test(el.textContent || ''));
      if (!b) return false; b.click(); return true;
    })()`);
    await settle(160);
    const z200 = await page.eval(`document.querySelector('.zoom-hud-pct')?.textContent?.trim() || ''`);
    await page.clickSelector('.zoom-hud-fit');
    await settle(200);
    const zFit = await page.eval(`document.querySelector('.zoom-hud-pct')?.textContent?.trim() || ''`);
    R.record('v0.3 Zoom', 'Zoom HUD (+, 200% preset, Fit) rescales camera',
      z0 === '100%' && zIn !== z0 && presetClicked && z200 === '200%' && zFit !== '200%',
      `start=${z0} in=${zIn} preset=${z200} fit=${zFit}`);

    // 2. Command Palette: no self-referential top entry, native symbols, ↑/↓ keyboard nav, hover-action search
    await parkMouse();
    await blur();
    await page.key('k', { modifiers: Meta });
    await settle(180);
    const palInit = await page.eval(`({
      firstText: document.querySelector('.palette-row')?.textContent || '',
      hasSelf: Array.from(document.querySelectorAll('.palette-row')).some(r => /Open Command Palette/i.test(r.textContent || '')),
      hasSymbol: Array.from(document.querySelectorAll('.palette-row kbd')).some(k => /[⌘⇧⌥]/.test(k.textContent || '')),
    })`);
    await page.key('ArrowDown');
    await settle(80);
    const secondActive = await page.eval(`document.querySelectorAll('.palette-row')[1]?.classList.contains('is-active') === true`);
    await page.eval(`(() => {
      const i = document.querySelector('.palette-input');
      const set = Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set;
      set.call(i, 'nitrogen');
      i.dispatchEvent(new Event('input', { bubbles: true }));
    })()`);
    await settle(120);
    const nitrogenMatch = await page.eval(`document.querySelector('.palette-row')?.textContent || ''`);
    await page.key('Escape');
    await settle(140);
    R.record('v0.3 Palette', 'Command palette omits self-entry, uses native ⌘/⇧ symbols, supports ↑/↓ & hover-action search',
      !palInit.hasSelf && palInit.hasSymbol && secondActive && /Nitrogen/i.test(nitrogenMatch),
      `hasSelf=${palInit.hasSelf} symbol=${palInit.hasSymbol} downActive=${secondActive} query="${nitrogenMatch.slice(0, 50)}"`);

    // 3. Human-readable hover badge (no raw "atom: a_3") + Right-click Context Menu on atom + Floating Mini-Toolbar
    const calV3 = await calibrateDraw();
    const geomV3 = await page.eval('window.__mockState.lastGeom');
    if (calV3 && geomV3?.atoms?.a_3) {
      const pt = calV3.toScreen(geomV3.atoms.a_3);
      await page.mouse('mouseMoved', pt[0], pt[1]);
      await settle(100);
      const rawText = await page.eval(`document.querySelector('.status-bar .status-badge')?.textContent?.trim() || ''`);
      R.record('v0.3 Hover', 'StatusBar shows human-readable atom hint (never raw "atom: a_3")',
        rawText.length > 0 && !/atom:\s*a_/i.test(rawText), rawText);

      // Right-click context menu on atom a_3 -> click "N"
      const nCtx = await ipcLen();
      await page.send('Input.dispatchMouseEvent', { type: 'mousePressed', x: pt[0], y: pt[1], button: 'right', clickCount: 1 });
      await page.send('Input.dispatchMouseEvent', { type: 'mouseReleased', x: pt[0], y: pt[1], button: 'right', clickCount: 1 });
      await settle(180);
      const ctxOpen = await page.eval(`!!document.querySelector('.canvas-context-menu')`);
      const clickedN = await page.eval(`(() => {
        const b = Array.from(document.querySelectorAll('.canvas-context-menu .ctx-chip-btn')).find(el => /^N/.test(el.textContent?.trim() || ''));
        if (!b) return false; b.click(); return true;
      })()`);
      await settle(240);
      const ctxLog = await ipcSince(nCtx);
      R.record('v0.3 ContextMenu', 'Right-click atom opens context menu & clicking N dispatches atom.set_element.N',
        ctxOpen && clickedN && ctxLog.some((e) => e.cmd === 'draw_apply_action' && e.args?.action === 'atom.set_element.N'),
        `open=${ctxOpen} clickedN=${clickedN} · ${fmtIpc(ctxLog)}`);
    }

    // Floating Mini-Toolbar on selection (⌘A) + Flip Selection
    await parkMouse();
    await blur();
    await page.key('a', { modifiers: Meta });
    await settle(220);
    const miniVisible = await page.eval(`!!document.querySelector('.selection-mini-toolbar')`);
    const delText = await page.eval(`Array.from(document.querySelectorAll('.inspector button')).find(b => /Delete selection/.test(b.textContent || ''))?.textContent?.trim() || ''`);
    const nFlip = await ipcLen();
    const clickedFlip = await page.eval(`(() => {
      const b = Array.from(document.querySelectorAll('.selection-mini-toolbar button')).find(el => el.textContent?.trim() === 'Flip');
      if (!b) return false; b.click(); return true;
    })()`);
    await settle(240);
    const flipLog = await ipcSince(nFlip);
    R.record('v0.3 Selection', 'Selection reveals Floating Mini-Toolbar, atom-only Delete count & Flip dispatches flip_selection',
      miniVisible && /atoms\)/.test(delText) && clickedFlip && flipLog.some((e) => e.cmd === 'draw_apply_edit' && e.args?.op?.op === 'flip_selection'),
      `mini=${miniVisible} del="${delText}" · ${fmtIpc(flipLog)}`);
    await page.key('Escape');
    await settle(120);

    // 4. Fishhook arrow, Resonance arrow, Minus stamp, and multi-line condition <textarea>
    await page.key('e');
    await settle(140);
    const arrowOpts = await page.eval(`window.__e2e.text('.tool-options button')`);
    const hasFishRes = arrowOpts.includes('Fishhook') && arrowOpts.includes('Resonance');
    await page.eval(`Array.from(document.querySelectorAll('.tool-options button')).find(b => b.textContent?.trim() === 'Fishhook')?.click()`);
    await settle(120);
    const stageR = await page.eval(`window.__e2e.rect('.viewport-stage')`);
    const nFish = await ipcLen();
    await page.drag(stageR.x + 120, stageR.y + 120, stageR.x + 240, stageR.y + 120, 8);
    await settle(260);
    const fishLog = await ipcSince(nFish);
    const fishOp = fishLog.find((e) => e.cmd === 'draw_apply_edit' && e.args?.op?.op === 'add_arrow' && e.args?.op?.kind === 'curved_fishhook');
    const styleHasTextarea = await page.eval(`document.querySelectorAll('.inspector .style-panel textarea').length >= 2`);
    await page.key('E', { modifiers: Shift });
    await settle(140);
    const stampOpts = await page.eval(`window.__e2e.text('.tool-options button')`);
    R.record('v0.3 SchemeTools', 'Fishhook & Resonance arrows, Minus stamp, and multi-line condition <textarea>',
      hasFishRes && !!fishOp && styleHasTextarea && stampOpts.includes('−'),
      `arrows=${arrowOpts.join(',')} fish=${!!fishOp} textarea=${styleHasTextarea} stamps=${stampOpts.join(',')}`);

    // 5. Export Options Modal (⇧⌘E) + export_structure_with_options + FigSmith handoff
    await parkMouse();
    await blur();
    await page.key('E', { modifiers: Shift | Meta });
    await settle(220);
    const expOpen = await page.eval(`!!document.querySelector('.export-dialog')`);
    const nExp = await ipcLen();
    await page.eval(`Array.from(document.querySelectorAll('.export-dialog button')).find(b => /Export Editable SVG/.test(b.textContent || ''))?.click()`);
    await settle(240);
    const expLog = await ipcSince(nExp);
    R.record('v0.3 Export', '⇧⌘E opens Export Options modal & dispatches export_structure_with_options',
      expOpen && expLog.some((e) => e.cmd === 'export_structure_with_options'),
      `open=${expOpen} · ${fmtIpc(expLog)}`);

    // 6. Spectra: Auto-Pick multiplets, real active EM/ZF display, Manual Ref, Copy Experimental
    await page.key('2', { modifiers: Meta });
    await settle(380);
    const emText = await page.eval(`Array.from(document.querySelectorAll('.inspector .recipe-step-detail')).map(e => e.textContent).join(' | ')`);
    const nMult = await ipcLen();
    await page.eval(`Array.from(document.querySelectorAll('.spectra-pill-bar button')).find(b => /Auto-Pick/.test(b.textContent || ''))?.click()`);
    await settle(280);
    const multLog = await ipcSince(nMult);
    const multCall = multLog.find((e) => e.cmd === 'spectra_analyze_multiplets');
    const multRows = await page.eval(`document.querySelectorAll('.inspector .multiplet-row').length`);
    const nExpDraft = await ipcLen();
    await page.eval(`Array.from(document.querySelectorAll('.inspector button')).find(b => /Copy Experimental/.test(b.textContent || ''))?.click()`);
    await settle(240);
    const expDraftLog = await ipcSince(nExpDraft);
    const expDraftCall = expDraftLog.find((e) => e.cmd === 'spectra_draft_experimental');
    // Manual Reference popover
    await page.eval(`Array.from(document.querySelectorAll('.spectra-pill-bar button')).find(b => /^R\\s*Ref$/.test(b.textContent?.trim() || ''))?.click()`);
    await settle(140);
    const spR = await page.eval(`window.__e2e.rect('.viewport-canvas')`);
    await page.click(spR.x + spR.w * 0.42, spR.y + spR.h * 0.5);
    await settle(160);
    const refPopState = await page.eval(`(() => {
      const pop = document.querySelector('.spectra-inline-popover');
      if (!pop) return null;
      const title = pop.querySelector('.popover-section-title');
      const inp = pop.querySelector('input');
      return {
        open: true,
        textTransform: title ? getComputedStyle(title).textTransform : '',
        titleText: title?.textContent?.trim() || '',
        draftVal: inp?.value || '',
      };
    })()`);
    const nRef = await ipcLen();
    await page.eval(`document.querySelector('.spectra-inline-popover button[type="submit"]')?.click()`);
    await settle(240);
    const refLog = await ipcSince(nRef);
    R.record('v0.3 Spectra', 'Auto-Pick multiplets (expectedTotalH + assign refresh), real EM (0.35 Hz), Manual Ref (δ lowercase) & native Copy Experimental',
      /0\.35 Hz/.test(emText) &&
      !!multCall &&
      multCall.args?.expectedTotalH === 8 &&
      multLog.some((e) => e.cmd === 'assign_list_links') &&
      multRows >= 5 &&
      !!expDraftCall &&
      expDraftCall.args?.copyToClipboard === true &&
      !!refPopState?.open &&
      refPopState.textTransform === 'none' &&
      /Reference δ/.test(refPopState.titleText) &&
      refLog.some((e) => e.cmd === 'spectra_update_recipe' && typeof e.args?.req?.manual_shift_delta_ppm === 'number') &&
      refLog.some((e) => e.cmd === 'spectra_get_multiplets'),
      `rows=${multRows} expectedH=${multCall?.args?.expectedTotalH} copyNative=${expDraftCall?.args?.copyToClipboard} refTx=${refPopState?.textTransform}`);

    // 7. Real ⌘3 Assign split view: arm multiplet + click atom -> assign_create_link + table row
    await page.key('3', { modifiers: Meta });
    await settle(340);
    const assignSplit = await page.eval(`({
      canvases: document.querySelectorAll('.assign-workbench canvas').length,
      hBadge: document.querySelector('.assign-h-badge')?.textContent?.trim() || '',
      chips: document.querySelectorAll('.assign-m-chip').length,
    })`);
    // Arm M2 chip
    await page.eval(`document.querySelector('.assign-m-chip')?.click()`);
    await settle(160);
    // Click an atom on the left Assign DrawCanvas
    const leftRect = await page.eval(`window.__e2e.rect('.assign-pane-left .viewport-canvas')`);
    const nLink = await ipcLen();
    let linked = false;
    for (const [fx, fy] of [[0.5, 0.5], [0.45, 0.45], [0.55, 0.5], [0.48, 0.52], [0.52, 0.42]]) {
      await page.click(leftRect.x + leftRect.w * fx, leftRect.y + leftRect.h * fy);
      await settle(160);
      const curLog = await ipcSince(nLink);
      if (curLog.some((e) => e.cmd === 'assign_create_link')) {
        linked = true;
        break;
      }
    }
    const assignRows = await page.eval(`document.querySelectorAll('.assign-table tbody tr').length`);
    R.record('v0.3 Assign', 'Real ⌘3 Assign split view creates & displays atom↔multiplet link',
      assignSplit.canvases === 2 && /Σ n_H/.test(assignSplit.hBadge) && assignSplit.chips >= 5 && linked && assignRows >= 1,
      `canvases=${assignSplit.canvases} badge="${assignSplit.hBadge}" linked=${linked} rows=${assignRows}`);

    // 8. AI Streaming + Stop/Cancel (preserves assistant bubble, not red error) + Test Connection + Live Model Picker
    await page.key('1', { modifiers: Meta });
    await settle(200);
    await page.key('I', { modifiers: Shift | Meta });
    await settle(260);
    // Click Quick Action then immediately click Stop to test ai_chat_cancel
    const nCancel = await ipcLen();
    await page.clickSelector('.ai-quick-actions .ai-chip');
    await settle(35);
    const stopClicked = await page.eval(`(() => {
      const b = document.querySelector('.ai-stop-btn');
      if (!b) return false; b.click(); return true;
    })()`);
    await settle(220);
    const cancelLog = await ipcSince(nCancel);
    const cancelUi = await page.eval(`({
      errorCount: document.querySelectorAll('.ai-msg-error').length,
      lastAssist: Array.from(document.querySelectorAll('.ai-msg-assistant .ai-msg-body')).at(-1)?.textContent?.trim() || '',
    })`);
    // Switch to Providers tab -> Test Connection & Live Model Picker
    await page.eval(`Array.from(document.querySelectorAll('.ai-tabs .ai-tab')).find(b => /Providers/i.test(b.textContent || ''))?.click()`);
    await settle(220);
    const nConn = await ipcLen();
    await page.eval(`Array.from(document.querySelectorAll('.ai-providers button')).find(b => /Test Connection/i.test(b.textContent || ''))?.click()`);
    await settle(220);
    const connLog = await ipcSince(nConn);
    const connOk = await page.eval(`!!document.querySelector('.ai-conn-pill.is-ok')`);
    const modelOpts = await page.eval(`document.querySelectorAll('select[aria-label="Live AI model picker"] option').length`);
    await page.key('Escape');
    await settle(160);
    R.record('v0.3 AI', 'AI stream cancel (Stop preserves assistant text with stopped suffix, 0 error bubbles), Test Connection pill & Live Model Picker',
      stopClicked &&
      cancelLog.some((e) => e.cmd === 'ai_chat_cancel') &&
      cancelUi.errorCount === 0 &&
      /\(stopped\)/.test(cancelUi.lastAssist) &&
      connLog.some((e) => e.cmd === 'ai_test_connection') &&
      connOk &&
      modelOpts >= 4,
      `stop=${stopClicked} errs=${cancelUi.errorCount} last="${cancelUi.lastAssist}" connOk=${connOk} models=${modelOpts - 1}`);

    // 8b. P4 Polish checks: 13C hides proton integral controls, Assign Esc disarm + Full button + preserves mode on compound switch, Export PDF disables text toggle
    await page.key('2', { modifiers: Meta });
    await settle(260);
    await page.eval(`(() => {
      const s = document.querySelector('select[aria-label^="Quick-load"]');
      if (!s) return false;
      const opt = Array.from(s.options).find(o => /13C/.test(o.value));
      if (!opt) return false;
      const set = Object.getOwnPropertyDescriptor(HTMLSelectElement.prototype, 'value').set;
      set.call(s, opt.value);
      s.dispatchEvent(new Event('change', { bubbles: true }));
      return true;
    })()`);
    await settle(300);
    const c13SpectraUi = await page.eval(`({
      hasSigmaHInput: !!document.querySelector('.inspector .tiny-h-input'),
      hasHCalBtn: Array.from(document.querySelectorAll('.inspector .multiplet-controls .mini-link-btn')).some(b => /H|—/.test(b.textContent || '')),
    })`);
    await page.key('3', { modifiers: Meta });
    await settle(260);
    const c13AssignUi = await page.eval(`({
      badge: document.querySelector('.assign-h-badge')?.textContent?.trim() || '',
      hasFullBtn: Array.from(document.querySelectorAll('.assign-pane-right .mini-link-btn')).some(b => b.textContent?.trim() === 'Full'),
    })`);
    // Arm chip, press Esc -> disarms
    await page.eval(`document.querySelector('.assign-m-chip')?.click()`);
    await settle(120);
    const armedBeforeEsc = await page.eval(`!!document.querySelector('.assign-armed-pill')`);
    await page.key('Escape');
    await settle(120);
    const armedAfterEsc = await page.eval(`!!document.querySelector('.assign-armed-pill')`);
    // Create a second compound via mock, then switch compounds while in Assign mode -> stays in Assign mode
    await page.eval(`window.__TAURI_INTERNALS__.invoke('compound_new', {})`);
    await page.key('3', { modifiers: Meta });
    await settle(200);
    await page.eval(`(() => {
      const btn = Array.from(document.querySelectorAll('.study-tree button')).find(b => /Acetylsalicylic|1a/i.test(b.textContent || ''));
      if (btn) btn.click();
    })()`);
    await settle(240);
    const modeAfterSwitch = await activeModeText();
    // ExportOptionsModal disables text mode toggle when PDF is selected
    await page.key('E', { modifiers: Shift | Meta });
    await settle(180);
    await page.eval(`Array.from(document.querySelectorAll('.export-dialog [role="radio"]')).find(b => /PDF/.test(b.textContent || ''))?.click()`);
    await settle(120);
    const pdfTextDisabled = await page.eval(`(() => {
      const btns = Array.from(document.querySelectorAll('.export-dialog [aria-label="Text rendering mode"] button'));
      return btns.length === 2 && btns.every(b => b.disabled);
    })()`);
    await page.key('Escape');
    await settle(140);
    R.record('v0.3 P4', '13C hides proton integral UI, Assign Esc disarm/Full/mode-preservation, PDF disables text toggle',
      !c13SpectraUi.hasSigmaHInput &&
      !c13SpectraUi.hasHCalBtn &&
      /13C · \d+ signal/.test(c13AssignUi.badge) &&
      c13AssignUi.hasFullBtn &&
      armedBeforeEsc &&
      !armedAfterEsc &&
      /Assign/.test(modeAfterSwitch) &&
      pdfTextDisabled,
      `13C_H_in=${c13SpectraUi.hasSigmaHInput} badge="${c13AssignUi.badge}" full=${c13AssignUi.hasFullBtn} esc=${armedBeforeEsc}->${armedAfterEsc} mode="${modeAfterSwitch}" pdfDis=${pdfTextDisabled}`);

    // 9. Offline Guide Book modal opens on `?`, syncs theme, and closes on Esc even when iframe is focused
    await parkMouse();
    await blur();
    await page.key('?', { modifiers: Shift });
    await settle(320);
    const guideOpen = await page.eval(`document.querySelector('.guide-dialog iframe')?.getAttribute('src') || ''`);
    const iframeFocused = await page.eval(`(() => {
      const f = document.querySelector('.guide-dialog iframe');
      if (!f || !f.contentWindow) return false;
      f.focus();
      f.contentWindow.focus();
      const inp = f.contentDocument?.getElementById('guide-search');
      if (inp) inp.focus();
      return document.activeElement === f;
    })()`);
    await settle(100);
    await page.key('Escape');
    await settle(180);
    const guideClosed = !(await page.eval(`!!document.querySelector('.guide-dialog')`));
    R.record('v0.3 Guide', '? opens offline Guide Book modal (/guide/index.html) & Esc closes when iframe focused',
      (guideOpen === './guide/index.html' || guideOpen === '/guide/index.html') && iframeFocused && guideClosed,
      `src="${guideOpen}" iframeFocused=${iframeFocused} closed=${guideClosed}`);

    // 10. R4-UI visual/layout assertions: Mini-toolbar vs rotation knob, 960×640 bounds, Context Menu clamp, Assign auto-fit
    await page.key('1', { modifiers: Meta });
    await settle(200);
    await page.send('Emulation.setDeviceMetricsOverride', { width: 960, height: 640, deviceScaleFactor: 1, mobile: false });
    await settle(260);

    // 10a. Floating Mini-Toolbar does NOT cover rotation knob & stays inside canvas bounds at 960×640
    await parkMouse();
    await blur();
    await page.key('a', { modifiers: Meta });
    await settle(260);
    const miniGeom960 = await page.eval(`(() => {
      const stage = document.querySelector('.viewport-stage')?.getBoundingClientRect();
      const bar = document.querySelector('.selection-mini-toolbar')?.getBoundingClientRect();
      const canvas = document.querySelector('.viewport-canvas');
      if (!stage || !bar || !canvas) return null;
      const rotTopLocal = Number(canvas.dataset.rotKnobTop);
      const barTopLocal = bar.top - stage.top;
      const barBottomLocal = bar.bottom - stage.top;
      const clearsKnob = !Number.isFinite(rotTopLocal) || barBottomLocal <= rotTopLocal - 1 || barTopLocal >= rotTopLocal + 24;
      const insideBounds =
        bar.left >= stage.left - 1 &&
        bar.right <= stage.right + 1 &&
        bar.top >= stage.top - 1 &&
        bar.bottom <= stage.bottom + 1;
      return {
        clearsKnob,
        insideBounds,
        rotTopLocal: Math.round(rotTopLocal),
        barTopLocal: Math.round(barTopLocal),
        barBottomLocal: Math.round(barBottomLocal),
        barW: Math.round(bar.width),
        stageW: Math.round(stage.width),
      };
    })()`);
    R.record('v0.3 R4-UI', '960×640: Floating Mini-Toolbar clears rotation knob & stays inside canvas bounds',
      !!miniGeom960 && miniGeom960.clearsKnob && miniGeom960.insideBounds,
      miniGeom960 ? JSON.stringify(miniGeom960) : 'missing mini-toolbar or stage');
    await page.key('Escape');
    await settle(120);

    // 10b. Right-click atom context menu stays inside stage bounds at 960×640
    const cal960 = await calibrateDraw();
    const geom960 = await page.eval('window.__mockState.lastGeom');
    if (cal960 && geom960?.atoms?.a_3) {
      const pt960 = cal960.toScreen(geom960.atoms.a_3);
      await page.send('Input.dispatchMouseEvent', { type: 'mousePressed', x: pt960[0], y: pt960[1], button: 'right', clickCount: 1 });
      await page.send('Input.dispatchMouseEvent', { type: 'mouseReleased', x: pt960[0], y: pt960[1], button: 'right', clickCount: 1 });
      await settle(220);
      const ctxBounds = await page.eval(`(() => {
        const stage = document.querySelector('.viewport-stage')?.getBoundingClientRect();
        const menu = document.querySelector('.canvas-context-menu')?.getBoundingClientRect();
        if (!stage || !menu) return null;
        return {
          inside:
            menu.left >= stage.left - 1 &&
            menu.right <= stage.right + 1 &&
            menu.top >= stage.top - 1 &&
            menu.bottom <= stage.bottom + 1,
          menu: { l: Math.round(menu.left - stage.left), r: Math.round(menu.right - stage.left), t: Math.round(menu.top - stage.top), b: Math.round(menu.bottom - stage.top) },
          stage: { w: Math.round(stage.width), h: Math.round(stage.height) },
        };
      })()`);
      R.record('v0.3 R4-UI', '960×640: Right-click atom context menu clamped inside stage bounds',
        !!ctxBounds?.inside, ctxBounds ? JSON.stringify(ctxBounds) : 'missing context menu');
      await page.click(cal960.rect.x + 12, cal960.rect.y + 12);
      await settle(120);
    } else {
      R.record('v0.3 R4-UI', '960×640: Right-click atom context menu clamped inside stage bounds', false, 'could not calibrate 960×640 Draw canvas');
    }

    // 10c. Spectra header bar clearance at 960×640 (padTop clears wrapped badge bar)
    await page.key('2', { modifiers: Meta });
    await settle(300);
    const spHeader960 = await page.eval(`(() => {
      const stage = document.querySelector('.viewport-stage')?.getBoundingClientRect();
      const bar = document.querySelector('.spectra-badge-bar')?.getBoundingClientRect();
      const canvas = document.querySelector('.viewport-canvas');
      if (!stage || !bar || !canvas) return null;
      const padTop = Number(canvas.dataset.padTop);
      const barBottomLocal = bar.bottom - stage.top;
      return {
        ok: Number.isFinite(padTop) && padTop >= barBottomLocal,
        padTop: Math.round(padTop),
        barBottomLocal: Math.round(barBottomLocal),
      };
    })()`);
    R.record('v0.3 R4-UI', '960×640: Spectra padTop dynamically clears wrapped header badge bar',
      !!spHeader960?.ok, spHeader960 ? JSON.stringify(spHeader960) : 'missing spectra elements');

    // 10d. AssignWorkbench renders cleanly without clipping at 960×640
    await page.key('3', { modifiers: Meta });
    await settle(320);
    const assign960 = await page.eval(`(() => {
      const wb = document.querySelector('.assign-workbench')?.getBoundingClientRect();
      const leftPane = document.querySelector('.assign-pane-left .viewport-stage')?.getBoundingClientRect();
      const leftCanvas = document.querySelector('.assign-pane-left .viewport-canvas');
      const rightPane = document.querySelector('.assign-pane-right .viewport-stage')?.getBoundingClientRect();
      if (!wb || !leftPane || !leftCanvas || !rightPane) return null;
      const minX = Number(leftCanvas.dataset.sceneMinX);
      const minY = Number(leftCanvas.dataset.sceneMinY);
      const maxX = Number(leftCanvas.dataset.sceneMaxX);
      const maxY = Number(leftCanvas.dataset.sceneMaxY);
      const fitsLeft =
        Number.isFinite(minX) &&
        minX >= -2 &&
        minY >= -2 &&
        maxX <= leftPane.width + 2 &&
        maxY <= leftPane.height + 2;
      const fitsViewport = wb.right <= 961 && wb.bottom <= 641 && leftPane.width > 120 && rightPane.width > 120;
      return {
        ok: fitsLeft && fitsViewport,
        fitsLeft,
        fitsViewport,
        scene: { minX, minY, maxX, maxY },
        leftPane: { w: Math.round(leftPane.width), h: Math.round(leftPane.height) },
      };
    })()`);
    R.record('v0.3 R4-UI', '960×640: AssignWorkbench auto-fits structure & renders without clipping',
      !!assign960?.ok, assign960 ? JSON.stringify(assign960) : 'missing assign elements');

    // Restore 1440×900 viewport
    await page.send('Emulation.setDeviceMetricsOverride', { width: 1440, height: 900, deviceScaleFactor: 1, mobile: false });
    await settle(160);

    // =========================================================================
    // [v0.3 Lint] Live Structure Check, On-Canvas Halos, Print Lock, 1-Click Fix & Ask My AI
    // =========================================================================
    page = await freshPage();
    page.phase = 'v0.3-lint';
    await parkMouse();
    await settle(220);

    // 1. Default Aspirin shows "✓ Valid" in StatusBar and 0 warnings in Inspector
    const lintInit = await page.eval(`({
      pill: document.querySelector('.status-lint-pill')?.textContent?.trim() || '',
      pillCount: Number(document.querySelector('.status-lint-pill')?.getAttribute('data-warning-count') ?? -1),
      inspCount: Number(document.querySelector('.structure-check-section')?.getAttribute('data-warning-count') ?? -1),
      inspText: document.querySelector('.structure-check-section')?.textContent?.trim() || '',
    })`);
    R.record('v0.3 Lint', 'Default Aspirin shows ✓ Valid in StatusBar and 0 warnings in Inspector',
      lintInit.pill === '✓ Valid' && lintInit.pillCount === 0 && lintInit.inspCount === 0 && /No valence or stereo issues/.test(lintInit.inspText),
      `pill="${lintInit.pill}" inspCount=${lintInit.inspCount}`);

    // 2. Hover double bond b_8 and press 'w' (wedge on double/sp² bond) -> live warning + Inspector card + visible halo
    const calLint = await calibrateDraw();
    const geomLint = await page.eval('window.__mockState.lastGeom');
    await parkMouse();
    await settle(140);
    const preLintCanvas = await stats();
    let molBoxLint = null;
    if (calLint && geomLint?.atoms) {
      const pts = Object.values(geomLint.atoms).map((w) => calLint.toScreen(w));
      const xs = pts.map((p) => p[0]), ys = pts.map((p) => p[1]);
      molBoxLint = { x: Math.min(...xs) - 44, y: Math.min(...ys) - 44, w: Math.max(...xs) - Math.min(...xs) + 88, h: Math.max(...ys) - Math.min(...ys) + 88 };
    }
    if (calLint && geomLint?.bonds?.b_8) {
      const bPt = calLint.toScreen(geomLint.bonds.b_8);
      await page.mouse('mouseMoved', bPt[0], bPt[1]);
      await settle(100);
      await page.key('w');
      await settle(260);
    }
    await parkMouse();
    await settle(160);
    const afterBadCanvas = await stats();
    const lintFlagged = await page.eval(`({
      pill: document.querySelector('.status-lint-pill')?.textContent?.trim() || '',
      pillCount: Number(document.querySelector('.status-lint-pill')?.getAttribute('data-warning-count') ?? 0),
      cards: document.querySelectorAll('.structure-check-section .lint-card').length,
      cardTitle: document.querySelector('.structure-check-section .lint-card-title')?.textContent?.trim() || '',
      hasFixBtn: !!document.querySelector('.structure-check-section .lint-fix-btn'),
      hasAiBtn: !!document.querySelector('.structure-check-section .lint-ai-btn'),
    })`);
    R.record('v0.3 Lint', 'Bad stereo wedge on double bond triggers live StatusBar count, Inspector card & canvas halo',
      lintFlagged.pillCount >= 1 &&
      /warning|error/i.test(lintFlagged.pill) &&
      lintFlagged.cards >= 1 &&
      /Wedge on double/i.test(lintFlagged.cardTitle) &&
      lintFlagged.hasFixBtn &&
      lintFlagged.hasAiBtn &&
      afterBadCanvas.hash !== preLintCanvas.hash,
      `pill="${lintFlagged.pill}" cards=${lintFlagged.cards} title="${lintFlagged.cardTitle}" canvasChanged=${afterBadCanvas.hash !== preLintCanvas.hash}`);

    // 3. Print Preview Lock hides warning overlays cleanly (0 colored pixels in molecule bbox!)
    await blur();
    await page.key('P', { modifiers: Shift | Meta });
    await settle(260);
    const printLockLintMol = await stats('.viewport-canvas', molBoxLint);
    R.record('v0.3 Lint', 'Print Preview Lock hides warning overlays cleanly (0 colored px in molecule bbox)',
      !!printLockLintMol && printLockLintMol.colored === 0 && printLockLintMol.black > 0,
      printLockLintMol ? `colored=${printLockLintMol.colored} black=${printLockLintMol.black}` : 'missing molBox');
    await page.key('P', { modifiers: Shift | Meta });
    await settle(220);

    // 4. Clicking "Ask My AI" opens AI Drawer (⇧⌘I) and sends grounded structure-review prompt
    const nAskAi = await ipcLen();
    await page.clickSelector('.structure-check-section .lint-ai-btn');
    await settle(340);
    const askAiLog = await ipcSince(nAskAi);
    const aiStreamCall = askAiLog.find((e) => e.cmd === 'ai_chat_stream');
    const sentPrompt = aiStreamCall?.args?.messages?.[aiStreamCall.args.messages.length - 1]?.content || '';
    const drawerVisible = await page.eval(`!!document.querySelector('.ai-drawer')`);
    R.record('v0.3 Lint', 'Clicking "Ask My AI" opens AI Drawer & sends grounded SMILES + warning prompt',
      drawerVisible &&
      !!aiStreamCall &&
      /CC\(=O\)Oc1ccccc1C\(=O\)O/.test(sentPrompt) &&
      /WEDGE_ON_SP2/.test(sentPrompt),
      `drawer=${drawerVisible} streamed=${!!aiStreamCall} promptLen=${sentPrompt.length}`);
    await page.key('Escape');
    await settle(180);

    // 5. Clicking 1-click "Fix" dispatches draw_apply_lint_fix and clears the warning
    const nFix = await ipcLen();
    await page.clickSelector('.structure-check-section .lint-fix-btn');
    await settle(280);
    const fixLog = await ipcSince(nFix);
    const afterFix = await page.eval(`({
      pill: document.querySelector('.status-lint-pill')?.textContent?.trim() || '',
      pillCount: Number(document.querySelector('.status-lint-pill')?.getAttribute('data-warning-count') ?? -1),
      inspCount: Number(document.querySelector('.structure-check-section')?.getAttribute('data-warning-count') ?? -1),
      cards: document.querySelectorAll('.structure-check-section .lint-card').length,
    })`);
    R.record('v0.3 Lint', '1-click "Fix" dispatches draw_apply_lint_fix and restores ✓ Valid (0 warnings)',
      fixLog.some((e) => e.cmd === 'draw_apply_lint_fix') &&
      afterFix.pill === '✓ Valid' &&
      afterFix.pillCount === 0 &&
      afterFix.inspCount === 0 &&
      afterFix.cards === 0,
      `pill="${afterFix.pill}" cards=${afterFix.cards} · ${fmtIpc(fixLog)}`);
  }

  // =============================================================================
  // 6e. BondSmith v0.4.0 Superpowers
  // =============================================================================
  {
    const G = 'v0.4 Superpowers';
    page = await freshPage();
    page.phase = 'v0.4-superpowers';
    await parkMouse();
    await blur();

    // 1. Export Options Modal v0.4.0: Publication Presets (SVG/PDF/PNG) + 6 Chemical Interchange + 3 Clipboard Copy
    {
      await page.key('E', { modifiers: Shift | Meta });
      await settle(220);
      const modalReady = await page.eval(`({
        open: !!document.querySelector('.export-dialog'),
        presets: Array.from(document.querySelectorAll('.bs-exp-preset-card .bs-exp-preset-name')).map(e => e.textContent.trim()),
        chemExts: Array.from(document.querySelectorAll('.bs-exp-chem-btn')).map(b => b.textContent.trim().replace(/\\s+/g, ' ')),
        clipLabels: Array.from(document.querySelectorAll('.bs-exp-clip-btn')).map(b => b.textContent.trim().replace(/\\s+/g, ' ')),
      })`);

      // Test all 6 Chemical Interchange buttons (.cdx, .cdxml, CTfile V2000, CTfile V3000, .sdf, .xyz)
      const chemFormats = [
        ['Binary CDX', 'cdx'],
        ['CDXML', 'cdxml'],
        ['CTfile V2000', 'mol_v2000'],
        ['CTfile V3000', 'mol_v3000'],
        ['Multi-record SDF', 'sdf'],
        ['3D XYZ Coordinates', 'xyz'],
      ];
      const chemDispatched = [];
      for (const [title, expectedFmt] of chemFormats) {
        const n = await ipcLen();
        await page.eval(`(() => {
          const b = Array.from(document.querySelectorAll('.bs-exp-chem-btn')).find(el => (el.textContent || '').includes(${JSON.stringify(title)}));
          if (b) b.click();
        })()`);
        await settle(160);
        const hit = (await ipcSince(n)).find((e) => e.cmd === 'chem_export_format_dialog' && e.args?.format === expectedFmt);
        if (hit) chemDispatched.push(expectedFmt);
      }

      // Test all 3 Quick Clipboard Copy buttons (Copy SMILES, Copy MOL V2000, Copy CDXML)
      const clipFormats = [
        ['Copy SMILES', 'smiles'],
        ['Copy MOL V2000', 'mol_v2000'],
        ['Copy CDXML', 'cdxml'],
      ];
      const clipDispatched = [];
      for (const [label, expectedFmt] of clipFormats) {
        const n = await ipcLen();
        await page.eval(`(() => {
          const b = Array.from(document.querySelectorAll('.bs-exp-clip-btn')).find(el => (el.textContent || '').includes(${JSON.stringify(label)}));
          if (b) b.click();
        })()`);
        await settle(160);
        const hit = (await ipcSince(n)).find((e) => e.cmd === 'chem_copy_format_text' && e.args?.format === expectedFmt);
        if (hit) clipDispatched.push(expectedFmt);
      }

      // Test Publication Figure primary export buttons: Strict PDF 1.4, 600-DPI PNG, Editable Semantic SVG
      const pubResults = [];
      for (const [presetName, btnRe, expectedFmt] of [
        ['Strict PDF 1.4', /Export PDF 1\.4/, 'pdf'],
        ['600-DPI PNG', /Export 600-DPI PNG/, 'png'],
        ['Editable Semantic SVG', /Export Editable SVG/, 'svg'],
      ]) {
        if (!(await page.eval(`!!document.querySelector('.export-dialog')`))) {
          await page.key('E', { modifiers: Shift | Meta });
          await settle(200);
        }
        await page.eval(`(() => {
          const card = Array.from(document.querySelectorAll('.bs-exp-preset-card')).find(el => (el.textContent || '').includes(${JSON.stringify(presetName)}));
          if (card) card.click();
        })()`);
        await settle(100);
        const btnText = await page.eval(`document.querySelector('.export-dialog .primary-btn')?.textContent?.trim() || ''`);
        const n = await ipcLen();
        await page.eval(`document.querySelector('.export-dialog .primary-btn')?.click(), true`);
        await settle(220);
        const hit = (await ipcSince(n)).find((e) => e.cmd === 'export_structure_with_options' && e.args?.format === expectedFmt);
        if (btnRe.test(btnText) && hit) pubResults.push(expectedFmt);
      }

      R.record(
        G,
        'Export modal: SVG/PDF/PNG presets + 6 Chemical Interchange formats + 3 Clipboard Copy formats',
        modalReady.open &&
          modalReady.presets.length === 4 &&
          pubResults.join(',') === 'pdf,png,svg' &&
          chemDispatched.length === 6 &&
          clipDispatched.length === 3,
        `pub=[${pubResults.join(',')}] chem=[${chemDispatched.join(',')}] clip=[${clipDispatched.join(',')}]`,
      );
    }

    // 2. Quick-Insert Omnibar (⇧⌘N & TitleBar Insert): search "aspirin" & "50-78-2", Templates tab, Insert
    {
      await parkMouse();
      await blur();
      const nOpen = await ipcLen();
      await page.key('N', { modifiers: Shift | Meta, code: 'KeyN' });
      await settle(220);
      const openedByShortcut = await page.eval(`!!document.querySelector('.bs-qi-dialog')`);
      await page.key('Escape');
      await settle(160);
      const closedByEsc = !(await page.eval(`!!document.querySelector('.bs-qi-dialog')`));

      const clickedInsertBtn = await page.clickSelector('button[aria-label="Quick Insert"]');
      await settle(240);
      const openedByBtn = await page.eval(`!!document.querySelector('.bs-qi-dialog')`);

      // Search "aspirin"
      const nAsp = await ipcLen();
      await page.eval(`(() => {
        const inp = document.querySelector('.bs-qi-input');
        if (!inp) return false;
        const set = Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set;
        set.call(inp, 'aspirin');
        inp.dispatchEvent(new Event('input', { bubbles: true }));
        return true;
      })()`);
      await settle(340);
      const aspLog = await ipcSince(nAsp);
      const aspRows = await page.eval(`Array.from(document.querySelectorAll('.bs-qi-row')).map(r => r.textContent.trim())`);
      const aspMatched = aspLog.some((e) => e.cmd === 'chem_search_names' && /aspirin/i.test(e.args?.query || '')) &&
        aspRows.some((t) => /Aspirin/i.test(t) && /50-78-2/.test(t));

      // Search CAS "50-78-2"
      const nCas = await ipcLen();
      await page.eval(`(() => {
        const inp = document.querySelector('.bs-qi-input');
        if (!inp) return false;
        const set = Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set;
        set.call(inp, '50-78-2');
        inp.dispatchEvent(new Event('input', { bubbles: true }));
        return true;
      })()`);
      await settle(340);
      const casLog = await ipcSince(nCas);
      const casRows = await page.eval(`Array.from(document.querySelectorAll('.bs-qi-row')).map(r => r.textContent.trim())`);
      const casMatched = casLog.some((e) => e.cmd === 'chem_search_names' && e.args?.query === '50-78-2') &&
        casRows.some((t) => /Aspirin/i.test(t) && /50-78-2/.test(t));

      // Switch to Templates tab
      await page.eval(`(() => {
        const tab = Array.from(document.querySelectorAll('.bs-qi-tab')).find(b => /Templates/i.test(b.textContent || ''));
        if (tab) tab.click();
      })()`);
      await settle(220);
      const tplInfo = await page.eval(`({
        count: document.querySelectorAll('.bs-qi-tpl-card').length,
        hasBoc: Array.from(document.querySelectorAll('.bs-qi-tpl-abbr')).some(e => e.textContent.trim() === 'Boc'),
        hasBinap: Array.from(document.querySelectorAll('.bs-qi-tpl-abbr')).some(e => e.textContent.trim() === 'BINAP'),
      })`);
      const listedTemplates = (await ipcSince(nOpen)).some((e) => e.cmd === 'chem_list_templates');

      // Click a template card to insert -> fires chem_insert_quick & closes modal cleanly
      const nIns = await ipcLen();
      await page.eval(`document.querySelector('.bs-qi-tpl-card')?.click(), true`);
      await settle(320);
      const insLog = await ipcSince(nIns);
      const insHit = insLog.find((e) => e.cmd === 'chem_insert_quick');
      const modalClosed = !(await page.eval(`!!document.querySelector('.bs-qi-dialog')`));

      R.record(
        G,
        'Quick-Insert Omnibar (⇧⌘N & TitleBar): search "aspirin" & "50-78-2", Templates tab, insert fires chem_insert_quick & closes',
        openedByShortcut &&
          closedByEsc &&
          clickedInsertBtn &&
          openedByBtn &&
          aspMatched &&
          casMatched &&
          listedTemplates &&
          tplInfo.count >= 10 &&
          tplInfo.hasBoc &&
          tplInfo.hasBinap &&
          !!insHit &&
          modalClosed,
        `shortcut=${openedByShortcut} asp=${aspMatched} cas=${casMatched} templates=${tplInfo.count} inserted=${!!insHit} closed=${modalClosed}`,
      );
    }

    // 3. Lab Examples Gallery: all 4 real lab examples + open Suzuki scheme refreshes canvas
    {
      page = await freshPage();
      page.phase = 'v0.4-superpowers';
      await parkMouse();
      await blur();
      const clickedExBtn = await page.clickSelector('button[aria-label="Examples"]');
      await settle(240);
      const exTitles = await page.eval(`Array.from(document.querySelectorAll('.bs-eg-card .bs-eg-card-title')).map(e => e.textContent.trim())`);
      const allFourPresent =
        exTitles.length === 4 &&
        exTitles.some((t) => /Suzuki–Miyaura/.test(t)) &&
        exTitles.some((t) => /Paclitaxel/.test(t)) &&
        exTitles.some((t) => /Phenylacetaldehyde/.test(t)) &&
        exTitles.some((t) => /\(S\)-Ibuprofen/.test(t));

      const beforeExCanvas = await stats();
      const nEx = await ipcLen();
      await page.eval(`Array.from(document.querySelectorAll('.bs-eg-dialog .bs-eg-cta')).find(b => /Open Suzuki Scheme/i.test(b.textContent || ''))?.click(), true`);
      await settle(420);
      const exLog = await ipcSince(nEx);
      const exClosed = !(await page.eval(`!!document.querySelector('.bs-eg-dialog')`));
      const afterExCanvas = await stats();
      const exHit = exLog.find((e) => e.cmd === 'study_open_lab_example' && e.args?.exampleId === 'suzuki_scheme');
      const exRefreshed = exLog.some((e) => e.cmd === 'draw_get_scene_binary');
      R.record(
        G,
        'Lab Examples Gallery lists all 4 lab examples & opens Suzuki–Miyaura scheme',
        clickedExBtn && allFourPresent && !!exHit && exRefreshed && exClosed && afterExCanvas.hash !== beforeExCanvas.hash,
        `cards=[${exTitles.map((t) => t.split(' ')[0]).join(', ')}] hit=${!!exHit} refreshed=${exRefreshed} closed=${exClosed}`,
      );
    }

    // 4. Draw Inspector: Structure-to-Name, Med-Chem Scorecard, High-Res Isotope Sparkline (M+H -> M+Na) & Stoichiometry modal
    {
      await settle(320); // allow 180ms debounced med-chem / isotope / stoichiometry fetch
      // Suzuki–Miyaura auto-opens the Stoichiometry modal (res.open_stoichiometry); close it first before inspecting DrawInspector
      if (await page.eval(`!!document.querySelector('.bs-st-dialog')`)) {
        await page.clickSelector('button[aria-label="Close stoichiometry table"]');
        await settle(180);
      }
      const structNameText = await page.eval(`document.querySelector('.prop-name-dd')?.textContent?.trim() || ''`);
      // Expand Med-Chem & Isotope section
      const expandedMed = await page.clickSelector('section[aria-label="Med-Chem scorecard and ESI isotope pattern"] .inspector-collapse-toggle');
      await settle(240);
      const medInfo = await page.eval(`(() => {
        const root = document.querySelector('.bs-iso-root');
        if (!root) return null;
        const text = root.textContent || '';
        const svg = root.querySelector('svg.bs-iso-svg');
        const svgRect = svg?.getBoundingClientRect();
        return {
          hasRo5: /Ro5/.test(text),
          hasQed: /QED/.test(text),
          hasClogp: /cLogP/.test(text),
          hasTpsa: /TPSA/.test(text),
          iupac: root.querySelector('.bs-iso-iupac-text')?.textContent?.trim() || '',
          svgRendered: !!svg && svgRect.width > 50 && svgRect.height > 20 && svg.querySelectorAll('line, path').length >= 4,
        };
      })()`);

      // Toggle ESI adduct M+H -> M+Na
      const nAdd = await ipcLen();
      const clickedMNa = await page.eval(`(() => {
        const b = Array.from(document.querySelectorAll('.bs-iso-adduct-btn')).find(el => /M\\+Na/.test(el.textContent || ''));
        if (!b) return false;
        b.click();
        return true;
      })()`);
      await settle(260);
      const addLog = await ipcSince(nAdd);
      const mNaCall = addLog.find((e) => e.cmd === 'chem_simulate_isotope' && e.args?.adduct === 'M+Na');
      const mNaChecked = await page.eval(`Array.from(document.querySelectorAll('.bs-iso-adduct-btn')).find(el => /M\\+Na/.test(el.textContent || ''))?.getAttribute('aria-checked') === 'true'`);

      R.record(
        G,
        'Draw Inspector Med-Chem Scorecard (Lipinski/QED/cLogP/TPSA), Structure-to-Name & Isotope Sparkline (M+H → M+Na)',
        expandedMed &&
          structNameText.length > 0 &&
          !!medInfo?.hasRo5 &&
          medInfo.hasQed &&
          medInfo.hasClogp &&
          medInfo.hasTpsa &&
          medInfo.iupac.length > 0 &&
          medInfo.svgRendered &&
          clickedMNa &&
          !!mNaCall &&
          mNaChecked,
        `name="${structNameText}" svg=${medInfo?.svgRendered} M+Na=${!!mNaCall}`,
      );

      // Stoichiometry section & modal + Copy Markdown & Copy CSV
      const stoichSection = await page.eval(`(() => {
        const sec = document.querySelector('section[aria-label="Reaction stoichiometry"]');
        if (!sec) return null;
        return {
          miniRows: sec.querySelectorAll('.stoich-mini-row').length,
          hasTableBtn: Array.from(sec.querySelectorAll('button')).some(b => /Table/.test(b.textContent || '')),
        };
      })()`);
      await page.eval(`(() => {
        const sec = document.querySelector('section[aria-label="Reaction stoichiometry"]');
        const b = Array.from(sec?.querySelectorAll('button') || []).find(el => /Open Stoichiometry Table|Table/.test(el.textContent || ''));
        if (b) b.click();
      })()`);
      await settle(240);
      const stoichModalRows = await page.eval(`document.querySelectorAll('.bs-st-dialog .bs-st-table tbody tr').length`);
      await page.eval(`Array.from(document.querySelectorAll('.bs-st-dialog .bs-st-copy-btn')).find(b => /Copy Markdown/.test(b.textContent || ''))?.click(), true`);
      await settle(160);
      const copiedMd = await page.eval(`Array.from(document.querySelectorAll('.bs-st-dialog .bs-st-copy-btn')).some(b => /Copied MD/.test(b.textContent || ''))`);
      await page.eval(`Array.from(document.querySelectorAll('.bs-st-dialog .bs-st-copy-btn')).find(b => /Copy CSV/.test(b.textContent || ''))?.click(), true`);
      await settle(160);
      const copiedCsv = await page.eval(`Array.from(document.querySelectorAll('.bs-st-dialog .bs-st-copy-btn')).some(b => /Copied CSV/.test(b.textContent || ''))`);
      await page.clickSelector('button[aria-label="Close stoichiometry table"]');
      await settle(180);
      const stoichClosed = !(await page.eval(`!!document.querySelector('.bs-st-dialog')`));

      R.record(
        G,
        'Stoichiometry section & modal open with reaction rows and copy Markdown/CSV cleanly',
        !!stoichSection && stoichSection.miniRows >= 4 && stoichModalRows >= 4 && copiedMd && copiedCsv && stoichClosed,
        `miniRows=${stoichSection?.miniRows} modalRows=${stoichModalRows} md=${copiedMd} csv=${copiedCsv} closed=${stoichClosed}`,
      );
    }

    // 5. Instant 3D Conformer Modal: open, canvas render, switch 3 styles, toggle H, export .xyz, close
    {
      const n3d = await ipcLen();
      const clicked3d = await page.clickSelector('button[aria-label="3D Conformer Viewer"]');
      await settle(340);
      const log3d = await ipcSince(n3d);
      const modal3dSel = '[role="dialog"][aria-label^="3D Conformer Viewer"]';
      const c3d0 = await stats(`${modal3dSel} canvas`);

      // Switch styles: Stick -> Space-Fill -> Ball & Stick
      const styleHashes = new Set([c3d0?.hash]);
      const stylesChecked = [];
      for (const label of ['Stick', 'Space-Fill', 'Ball & Stick']) {
        await page.eval(`(() => {
          const b = Array.from(document.querySelectorAll('${modal3dSel} [role="radiogroup"] [role="radio"]'))
            .find(el => el.textContent.trim() === ${JSON.stringify(label)});
          if (b) b.click();
        })()`);
        await settle(180);
        const checked = await page.eval(`Array.from(document.querySelectorAll('${modal3dSel} [role="radiogroup"] [role="radio"]')).find(el => el.textContent.trim() === ${JSON.stringify(label)})?.getAttribute('aria-checked') === 'true'`);
        const st = await stats(`${modal3dSel} canvas`);
        if (checked && st?.nonBg > 100) {
          stylesChecked.push(label);
          styleHashes.add(st.hash);
        }
      }

      // Toggle Hydrogens -> chem_generate_conformer_3d(includeHydrogens: false)
      const nH = await ipcLen();
      await page.eval(`Array.from(document.querySelectorAll('${modal3dSel} button[role="switch"]')).find(b => /Show H/.test(b.textContent || ''))?.click(), true`);
      await settle(280);
      const hLog = await ipcSince(nH);
      const hToggled = hLog.some((e) => e.cmd === 'chem_generate_conformer_3d' && e.args?.includeHydrogens === false);

      // Click Export / Copy .XYZ -> chem_export_xyz_dialog
      const nXyz = await ipcLen();
      await page.eval(`document.querySelector('${modal3dSel} .primary-btn')?.click(), true`);
      await settle(240);
      const xyzLog = await ipcSince(nXyz);
      const xyzExported = xyzLog.some((e) => e.cmd === 'chem_export_xyz_dialog');

      // Close modal
      await page.clickSelector('button[aria-label="Close 3D conformer viewer"]');
      await settle(180);
      const closed3d = !(await page.eval(`!!document.querySelector('${modal3dSel}')`));

      R.record(
        G,
        'Instant 3D Conformer Modal: <canvas> renders, Ball & Stick/Stick/Space-Fill switch, Show H & .xyz export fire IPC',
        clicked3d &&
          log3d.some((e) => e.cmd === 'chem_generate_conformer_3d') &&
          !!c3d0 &&
          c3d0.nonBg > 200 &&
          stylesChecked.length === 3 &&
          styleHashes.size >= 2 &&
          hToggled &&
          xyzExported &&
          closed3d,
        `ink=${c3d0?.nonBg} styles=[${stylesChecked.join('/')}] hashes=${styleHashes.size} hToggled=${hToggled} xyz=${xyzExported} closed=${closed3d}`,
      );
    }

    // 6. Spectra Multi-Vendor & Overlay/Stack Bar + Predicted Shifts
    {
      await page.key('2', { modifiers: Meta });
      await settle(380);
      const nMv = await ipcLen();
      const clickedMv = await page.eval(`(() => {
        const b = Array.from(document.querySelectorAll('.inspector button')).find(el => (el.textContent || '').includes('Open JCAMP / Varian / CSV'));
        if (!b) return false;
        b.click();
        return true;
      })()`);
      await settle(340);
      const mvLog = await ipcSince(nMv);
      const mvHit = mvLog.some((e) => e.cmd === 'spectra_open_multi_vendor_dialog');

      // Add an overlay trace
      const nOv = await ipcLen();
      await page.eval(`(() => {
        const b = Array.from(document.querySelectorAll('[aria-label="Multi-spectrum stack and overlay controls"] button')).find(el => /Add Trace/.test(el.textContent || ''));
        if (b) b.click();
      })()`);
      await settle(260);
      const ovHit = (await ipcSince(nOv)).some((e) => e.cmd === 'spectra_load_overlay_dialog');

      // Toggle Overlay & Stacked modes
      await page.eval(`Array.from(document.querySelectorAll('[aria-label="Spectrum display mode"] [role="radio"]')).find(b => b.textContent.trim() === 'Overlay')?.click(), true`);
      await settle(160);
      const overlayChecked = await page.eval(`Array.from(document.querySelectorAll('[aria-label="Spectrum display mode"] [role="radio"]')).find(b => b.textContent.trim() === 'Overlay')?.getAttribute('aria-checked') === 'true'`);

      await page.eval(`Array.from(document.querySelectorAll('[aria-label="Spectrum display mode"] [role="radio"]')).find(b => b.textContent.trim() === 'Stacked')?.click(), true`);
      await settle(160);
      const stackedChecked = await page.eval(`Array.from(document.querySelectorAll('[aria-label="Spectrum display mode"] [role="radio"]')).find(b => b.textContent.trim() === 'Stacked')?.getAttribute('aria-checked') === 'true'`);
      const hasOffsetSlider = await page.eval(`!!document.querySelector('input[aria-label="Stacked vertical spacing"]')`);

      // Toggle Predicted Shifts switch -> nmr_predict_shifts
      const nPred = await ipcLen();
      await page.eval(`document.querySelector('[aria-label="Multi-spectrum stack and overlay controls"] [role="switch"]')?.click(), true`);
      await settle(340);
      const predLog = await ipcSince(nPred);
      const predHit = predLog.some((e) => e.cmd === 'nmr_predict_shifts');
      const predChecked = await page.eval(`document.querySelector('[aria-label="Multi-spectrum stack and overlay controls"] [role="switch"]')?.getAttribute('aria-checked') === 'true'`);

      R.record(
        G,
        'Spectra Multi-Vendor (JCAMP/Varian/CSV), Overlay/Stacked bar & Predicted Shifts overlay',
        clickedMv && mvHit && ovHit && overlayChecked && stackedChecked && hasOffsetSlider && predHit && predChecked,
        `mv=${mvHit} overlayTrace=${ovHit} overlay=${overlayChecked} stacked=${stackedChecked} slider=${hasOffsetSlider} pred=${predHit}`,
      );
    }

    // 7. Assign Workbench: Predicted δ toggle + 1-Click Hungarian Auto-Assign + Accept All
    {
      await page.key('3', { modifiers: Meta });
      await settle(380);
      // Toggle Predicted δ off and back on to verify Assign's own toggle button & predicted strip
      const predBtnSel = '.assign-workbench .bs-aa-toggle-btn';
      const wasPressed = await page.eval(`document.querySelector('${predBtnSel}')?.getAttribute('aria-pressed') === 'true'`);
      if (wasPressed) {
        await page.clickSelector(predBtnSel);
        await settle(140);
      }
      const nPredAssign = await ipcLen();
      await page.clickSelector(predBtnSel);
      await settle(320);
      const predAssignOn = await page.eval(`document.querySelector('${predBtnSel}')?.getAttribute('aria-pressed') === 'true'`);
      const predChips = await page.eval(`document.querySelectorAll('.assign-workbench .bs-aa-pred-chip').length`);
      const predAssignFired = (await ipcSince(nPredAssign)).some((e) => e.cmd === 'nmr_predict_shifts');

      // Auto-pick multiplets so Assign has experimental multiplets ready
      if ((await page.eval(`document.querySelectorAll('.assign-m-chip').length`)) === 0) {
        await page.eval(`Array.from(document.querySelectorAll('.assign-toolbar button')).find(b => /Auto-Pick Multiplets/.test(b.textContent || ''))?.click(), true`);
        await settle(280);
      }

      // Run 1-Click Hungarian Auto-Assign
      const nAuto = await ipcLen();
      await page.eval(`document.querySelector('.assign-workbench .bs-aa-run-btn')?.click(), true`);
      await settle(380);
      const autoLog = await ipcSince(nAuto);
      const autoFired = autoLog.some((e) => e.cmd === 'nmr_auto_assign');
      const reviewInfo = await page.eval(`(() => {
        const rows = Array.from(document.querySelectorAll('.bs-aa-review .bs-aa-row'));
        const deltas = rows.filter(r => /Δδ/.test(r.querySelector('.bs-aa-delta')?.textContent || '')).length;
        const pills = rows.filter(r => /^(High|Good|Check)$/.test(r.querySelector('.bs-aa-pill')?.textContent?.trim() || '')).length;
        return { count: rows.length, deltas, pills };
      })()`);

      // Click Accept All -> assign_create_link fires and links appear in table
      const nAcc = await ipcLen();
      await page.eval(`document.querySelector('.bs-aa-review-head .primary-btn')?.click(), true`);
      await settle(400);
      const accLog = await ipcSince(nAcc);
      const createdLinks = accLog.filter((e) => e.cmd === 'assign_create_link').length;
      const tableLinks = await page.eval(`document.querySelectorAll('.assign-table tbody button[aria-label^="Delete assignment"]').length`);
      const linkedTags = await page.eval(`document.querySelectorAll('.bs-aa-review .bs-aa-linked-tag').length`);

      R.record(
        G,
        'Assign Workbench: Predicted δ + 1-Click Hungarian Auto-Assign (Δδ & confidence pills) + Accept All creates links',
        predAssignOn &&
          predAssignFired &&
          predChips >= 1 &&
          autoFired &&
          reviewInfo.count >= 1 &&
          reviewInfo.deltas === reviewInfo.count &&
          reviewInfo.pills === reviewInfo.count &&
          createdLinks >= 1 &&
          tableLinks >= 1 &&
          linkedTags === reviewInfo.count,
        `predChips=${predChips} auto=${autoFired} matches=${reviewInfo.count} created=${createdLinks} tableLinks=${tableLinks} linkedTags=${linkedTags}`,
      );
    }

    // 8. Responsive 0px horizontal overflow across Draw, Spectra & Assign at 1440×900 and 960×640
    {
      const overflowFailures = [];
      for (const [w, h] of [[1440, 900], [960, 640]]) {
        await page.send('Emulation.setDeviceMetricsOverride', { width: w, height: h, deviceScaleFactor: 1, mobile: false });
        await settle(200);
        for (const [k, name] of [['1', 'Draw'], ['2', 'Spectra'], ['3', 'Assign']]) {
          await page.key(k, { modifiers: Meta });
          await settle(240);
          const ov = await page.eval(`({ sw: document.documentElement.scrollWidth, cw: document.documentElement.clientWidth })`);
          if (ov.sw > ov.cw) {
            overflowFailures.push(`${w}x${h} ${name}: ${ov.sw - ov.cw}px (${ov.sw}>${ov.cw})`);
          }
        }
      }
      await page.send('Emulation.setDeviceMetricsOverride', { width: 1440, height: 900, deviceScaleFactor: 1, mobile: false });
      await settle(160);
      R.record(
        G,
        '0px horizontal overflow across Draw, Spectra & Assign at 1440×900 and 960×640',
        overflowFailures.length === 0,
        overflowFailures.length ? overflowFailures.join(' ; ') : '0px overflow across all 6 viewport/mode combinations',
      );
    }

    // 9. Launch-Eve Fix-6 regressions: ExportOptionsModal cancel receipt, CommandPalette Tab+Esc, UpdateModal over AiAssistantDrawer Esc
    {
      page = await freshPage();
      page.phase = 'fix6-regressions';
      await parkMouse();
      await blur();

      // (a) ExportOptionsModal cancel does NOT show "Saved ✓", keeps modal open, and emits no error toast
      await page.key('E', { modifiers: Shift | Meta });
      await settle(200);
      const expOpenBefore = await page.eval(`!!document.querySelector('.export-dialog')`);
      await page.eval(`window.__mockState.nextDialogCancel = true, true`);
      await page.eval(`document.querySelector('.bs-exp-chem-btn')?.click(), true`);
      await settle(220);
      const cancelState = await page.eval(`({
        stillOpen: !!document.querySelector('.export-dialog'),
        hasSavedDone: !!document.querySelector('.bs-exp-chem-btn.is-done') || (document.querySelector('.export-dialog')?.textContent || '').includes('Saved ✓'),
        hasErrorToast: !!document.querySelector('.toast-error'),
      })`);
      await page.key('Escape');
      await settle(160);
      R.record(
        G,
        'ExportOptionsModal cancel keeps modal open and does NOT show "Saved ✓" or error toast',
        expOpenBefore && cancelState.stillOpen && !cancelState.hasSavedDone && !cancelState.hasErrorToast,
        JSON.stringify(cancelState),
      );

      // (b) CommandPalette Tab onto .palette-row + Escape closes cleanly
      await page.key('k', { modifiers: Meta });
      await settle(180);
      const palOpen = await page.eval(`!!document.querySelector('.palette-dialog')`);
      await page.key('Tab');
      await settle(120);
      const rowFocused = await page.eval(`!!document.activeElement?.classList?.contains('palette-row')`);
      await page.key('Escape');
      await settle(160);
      const palClosed = !(await page.eval(`!!document.querySelector('.palette-dialog')`));
      R.record(
        G,
        'CommandPalette Tab onto .palette-row + Escape closes cleanly',
        palOpen && rowFocused && palClosed,
        `open=${palOpen} rowFocused=${rowFocused} closed=${palClosed}`,
      );

      // (c) UpdateModal over AiAssistantDrawer: Escape closes UpdateModal first while keeping AI Drawer open
      await page.clickSelector('.ai-toggle-btn');
      await settle(240);
      await page.eval(`window.__mockEmit('bondsmith://menu-check-updates')`);
      await settle(240);
      const bothOpen = await page.eval(`({
        ai: !!document.querySelector('.ai-drawer'),
        upd: !!document.querySelector('.update-dialog'),
      })`);
      await page.key('Escape');
      await settle(180);
      const afterFirstEsc = await page.eval(`({
        ai: !!document.querySelector('.ai-drawer'),
        upd: !!document.querySelector('.update-dialog'),
      })`);
      await page.key('Escape');
      await settle(180);
      const afterSecondEsc = await page.eval(`({
        ai: !!document.querySelector('.ai-drawer'),
        upd: !!document.querySelector('.update-dialog'),
      })`);
      R.record(
        G,
        'UpdateModal over AiAssistantDrawer: Escape closes UpdateModal first and keeps AI Drawer open',
        bothOpen.ai && bothOpen.upd && !afterFirstEsc.upd && afterFirstEsc.ai && !afterSecondEsc.ai,
        `both=${JSON.stringify(bothOpen)} esc1=${JSON.stringify(afterFirstEsc)} esc2=${JSON.stringify(afterSecondEsc)}`,
      );
    }
  }

  // =============================================================================
  // 6f. BondSmith v0.5-v1.0 Workflows: 2D NMR, 1D NMR Upgrades, New Modals &
  //     Publishing, StudyTree & DrawToolRail, 3D ETKDG & AI CASE, CommandPalette
  // =============================================================================
  {
    // -------------------------------------------------------------------------
    // 6f-1. 2D NMR Workspace (NMR2 contours, threshold scale, cross-peaks, Joint 1D+2D Auto-Assign)
    // -------------------------------------------------------------------------
    {
      const G = 'v0.5-v1.0 2D NMR';
      page = await freshPage();
      page.phase = 'v1-2d-nmr';
      await parkMouse();
      await blur();

      await page.key('2', { modifiers: Meta });
      await settle(340);

      // Load 2D NMR spectrum via workspace toolbar button
      const nLoad2d = await ipcLen();
      const clickedLoad2d = await page.eval(`(() => {
        const b = Array.from(document.querySelectorAll('.tool-options button')).find(el => el.textContent?.trim() === 'Load 2D NMR');
        if (!b) return false;
        b.click();
        return true;
      })()`);
      await settle(420);
      const load2dLog = await ipcSince(nLoad2d);
      const canvas2dStats = await stats('[aria-label="BondSmith 2D NMR Contour Canvas"] .viewport-canvas');
      const ui2d = await page.eval(`({
        stageMounted: !!document.querySelector('[aria-label="BondSmith 2D NMR Contour Canvas"]'),
        badges: Array.from(document.querySelectorAll('.spectra-badge-bar .spectra-pill-badge')).map(e => e.textContent.trim()),
        inspector2d: !!document.querySelector('[aria-label="2D contour and cross-peak controls"]'),
        crossPeakRows: document.querySelectorAll('[aria-label="2D cross-peaks"] [role="listitem"]').length,
      })`);
      R.record(
        G,
        'Load 2D NMR mounts Spectra2DCanvas with decoded NMR2 positive/negative contours & cross-peaks',
        clickedLoad2d &&
          load2dLog.some((e) => e.cmd === 'nmr_load_2d_spectrum') &&
          load2dLog.some((e) => e.cmd === 'nmr_render_2d_frame_nmr2') &&
          load2dLog.some((e) => e.cmd === 'nmr_pick_2d_peaks') &&
          ui2d.stageMounted &&
          ui2d.inspector2d &&
          ui2d.crossPeakRows >= 5 &&
          ui2d.badges.some((b) => /HSQC/.test(b)) &&
          ui2d.badges.some((b) => /CH₂/.test(b)) &&
          !!canvas2dStats &&
          canvas2dStats.nonBg > 400 &&
          canvas2dStats.colored > 100,
        `peaks=${ui2d.crossPeakRows} ink=${canvas2dStats?.nonBg} colored=${canvas2dStats?.colored} badges="${ui2d.badges.join(' | ')}"`,
      );

      // Contour threshold scale (x1.25 / /1.25 in Inspector + toolbar +/- + polarity)
      const thBefore = await page.eval(`document.querySelector('[aria-label="2D contour and cross-peak controls"] strong.mono')?.textContent?.trim() || ''`);
      const nUp = await ipcLen();
      const clickedMul = await page.eval(`(() => {
        const b = Array.from(document.querySelectorAll('[aria-label="2D contour and cross-peak controls"] button')).find(el => el.textContent?.trim() === '×1.25');
        if (!b) return false;
        b.click();
        return true;
      })()`);
      await settle(300);
      const upLog = await ipcSince(nUp);
      const upReq = upLog.find((e) => e.cmd === 'nmr_render_2d_frame_nmr2')?.args?.req;
      const thAfterUp = await page.eval(`document.querySelector('[aria-label="2D contour and cross-peak controls"] strong.mono')?.textContent?.trim() || ''`);
      const statsAfterUp = await stats('[aria-label="BondSmith 2D NMR Contour Canvas"] .viewport-canvas');

      const nDown = await ipcLen();
      const clickedDiv = await page.eval(`(() => {
        const b = Array.from(document.querySelectorAll('[aria-label="2D contour and cross-peak controls"] button')).find(el => el.textContent?.trim() === '÷1.25');
        if (!b) return false;
        b.click();
        return true;
      })()`);
      await settle(300);
      const downLog = await ipcSince(nDown);
      const downReq = downLog.find((e) => e.cmd === 'nmr_render_2d_frame_nmr2')?.args?.req;
      const thAfterDown = await page.eval(`document.querySelector('[aria-label="2D contour and cross-peak controls"] strong.mono')?.textContent?.trim() || ''`);

      // Also exercise Spectra2DCanvas toolbar +/- and polarity toggle
      await page.clickSelector('[aria-label="2D NMR quick actions"] button[aria-label="Raise contour threshold"]');
      await settle(240);
      await page.clickSelector('[aria-label="2D NMR quick actions"] button[aria-label="Reset contour threshold"]');
      await settle(240);
      const nPol = await ipcLen();
      await page.eval(`Array.from(document.querySelectorAll('[aria-label="2D contour polarity"] [role="radio"]')).find(b => b.textContent?.trim() === '-')?.click(), true`);
      await settle(240);
      await page.eval(`Array.from(document.querySelectorAll('[aria-label="2D contour polarity"] [role="radio"]')).find(b => b.textContent?.trim() === '±')?.click(), true`);
      await settle(240);
      const polLog = await ipcSince(nPol);

      R.record(
        G,
        '2D contour threshold scale (×1.25 / ÷1.25), toolbar +/- & polarity re-render NMR2 frame',
        clickedMul &&
          clickedDiv &&
          thBefore === '1.00×' &&
          thAfterUp === '1.25×' &&
          thAfterDown === '1.00×' &&
          typeof upReq?.base_level === 'number' &&
          typeof downReq?.base_level === 'number' &&
          upReq.base_level > downReq.base_level &&
          statsAfterUp?.hash !== canvas2dStats?.hash &&
          polLog.filter((e) => e.cmd === 'nmr_render_2d_frame_nmr2').length >= 2,
        `threshold=${thBefore}->${thAfterUp}->${thAfterDown} baseLevel=${upReq?.base_level?.toFixed(3)}->${downReq?.base_level?.toFixed(3)}`,
      );

      // Cross-peak selection + 2D Assign split view correlation arcs
      const clickedPeak = await page.eval(`(() => {
        const row = document.querySelector('[aria-label="2D cross-peaks"] [role="listitem"]');
        if (!row) return false;
        row.click();
        return true;
      })()`);
      await settle(240);
      const peakStatus = await statusMsg();
      await page.key('3', { modifiers: Meta });
      await settle(340);
      const assign2dState = await page.eval(`({
        toolbar: !!document.querySelector('[aria-label="2D assignment controls"]'),
        stage2d: !!document.querySelector('.assign-workbench [aria-label="BondSmith 2D NMR Contour Canvas"]'),
        canvases: document.querySelectorAll('.assign-workbench canvas').length,
        hint: document.querySelector('[aria-label="2D assignment controls"] .tool-options-hint')?.textContent?.trim() || '',
      })`);
      R.record(
        G,
        'Cross-peak selection updates status & populates correlation arcs in 2D Assign split view',
        clickedPeak &&
          /HSQC cross-peak/i.test(peakStatus) &&
          assign2dState.toolbar &&
          assign2dState.stage2d &&
          assign2dState.canvases >= 2 &&
          /[1-9]\d* correlation arc/.test(assign2dState.hint),
        `status="${peakStatus.slice(0, 60)}" hint="${assign2dState.hint}"`,
      );

      // Joint 1D+2D Auto-Assign + Export 2D SVG
      await page.key('2', { modifiers: Meta });
      await settle(280);
      const nJoint = await ipcLen();
      const clickedJoint = await page.eval(`(() => {
        const b = Array.from(document.querySelectorAll('[aria-label="2D contour and cross-peak controls"] button')).find(el => (el.textContent || '').includes('Joint 1D+2D Auto-Assign'));
        if (!b) return false;
        b.click();
        return true;
      })()`);
      await settle(340);
      const jointLog = await ipcSince(nJoint);
      const assignedBadges = await page.eval(`Array.from(document.querySelectorAll('[aria-label="2D cross-peaks"] .bs-spec-badge')).filter(e => e.textContent?.trim() === 'Assigned').length`);

      const nExp2d = await ipcLen();
      const clickedExp2d = await page.eval(`(() => {
        const b = Array.from(document.querySelectorAll('.tool-options button')).find(el => el.textContent?.trim() === 'Export 2D SVG');
        if (!b) return false;
        b.click();
        return true;
      })()`);
      await settle(260);
      const exp2dLog = await ipcSince(nExp2d);

      R.record(
        G,
        'Joint 1D+2D Auto-Assign dispatches nmr_auto_assign_2d, marks cross-peaks Assigned & Export 2D SVG works',
        clickedJoint &&
          jointLog.some((e) => e.cmd === 'nmr_auto_assign_2d') &&
          assignedBadges >= 5 &&
          clickedExp2d &&
          exp2dLog.some((e) => e.cmd === 'nmr_export_2d_figure' && e.args?.req?.format === 'svg'),
        `assignedBadges=${assignedBadges} export2d=${exp2dLog.some((e) => e.cmd === 'nmr_export_2d_figure')}`,
      );
    }

    // -------------------------------------------------------------------------
    // 6f-2. 1D NMR Upgrades (Processing EM/GM/SINE/QSINE/TRAF/LB/ZF, Fulmer, Voigt, qNMR, Manual Peaks/Multiplets)
    // -------------------------------------------------------------------------
    {
      const G = 'v0.5-v1.0 1D NMR';
      page = await freshPage();
      page.phase = 'v1-1d-nmr';
      await parkMouse();
      await blur();
      await page.key('2', { modifiers: Meta });
      await settle(340);

      // Load BMRB 1H fixture so backend spectra state is active
      await page.eval(`(() => {
        const s = document.querySelector('select[aria-label^="Quick-load"]');
        if (!s || s.options.length < 2) return false;
        const set = Object.getOwnPropertyDescriptor(HTMLSelectElement.prototype, 'value').set;
        set.call(s, s.options[1].value);
        s.dispatchEvent(new Event('change', { bubbles: true }));
        return true;
      })()`);
      await settle(380);

      // 1. Apodization windows (EM, GM, SINE, QSINE, TRAF), LB, ZF, Spline Knots
      const winChecked = [];
      let gmSliderShown = false;
      let sineSliderShown = false;
      const nProc = await ipcLen();
      for (const win of ['GM', 'SINE', 'QSINE', 'TRAF', 'EM']) {
        await page.eval(`Array.from(document.querySelectorAll('[aria-label="Apodization window"] [role="radio"]')).find(b => b.textContent?.trim() === ${JSON.stringify(win)})?.click(), true`);
        await settle(160);
        const st = await page.eval(`({
          checked: Array.from(document.querySelectorAll('[aria-label="Apodization window"] [role="radio"]')).find(b => b.textContent?.trim() === ${JSON.stringify(win)})?.getAttribute('aria-checked') === 'true',
          hasGb: !!document.querySelector('input[aria-label="Gaussian broadening fraction"]'),
          hasSsb: !!document.querySelector('input[aria-label="Sine-bell shift SSB"]'),
        })`);
        if (st.checked) winChecked.push(win);
        if (win === 'GM' && st.hasGb) gmSliderShown = true;
        if (win === 'SINE' && st.hasSsb) sineSliderShown = true;
      }

      // Update LB (Hz) to 1.2 and ZF to 4x
      await page.eval(`(() => {
        const inp = document.querySelector('input[aria-label="Line broadening in Hz"]');
        if (!inp) return false;
        const set = Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set;
        set.call(inp, '1.2');
        inp.dispatchEvent(new Event('input', { bubbles: true }));
        inp.dispatchEvent(new Event('change', { bubbles: true }));
        return true;
      })()`);
      await settle(180);
      await page.eval(`Array.from(document.querySelectorAll('[aria-label="Zero-fill factor"] [role="radio"]')).find(b => b.textContent?.trim() === '4x')?.click(), true`);
      await settle(200);
      // Spline knots mode
      await page.eval(`Array.from(document.querySelectorAll('[aria-label="Baseline correction mode"] [role="radio"]')).find(b => /Spline Knots/.test(b.textContent || ''))?.click(), true`);
      await settle(150);
      await page.eval(`Array.from(document.querySelectorAll('section[aria-label="Processing and apodization"] button')).find(b => (b.textContent || '').includes('+ Add Knot'))?.click(), true`);
      await settle(180);
      const knotChips = await page.eval(`document.querySelectorAll('.bs-spec-knot-chips .bs-spec-badge').length`);
      await page.eval(`Array.from(document.querySelectorAll('[aria-label="Baseline correction mode"] [role="radio"]')).find(b => b.textContent?.trim() === 'Auto')?.click(), true`);
      await settle(160);

      const procLog = await ipcSince(nProc);
      const procCalls = procLog.filter((e) => e.cmd === 'nmr_update_processing_params');
      const recipeText = await page.eval(`Array.from(document.querySelectorAll('.inspector .recipe-step-detail')).map(e => e.textContent).join(' | ')`);
      R.record(
        G,
        'SpectraInspector processing controls (EM/GM/SINE/QSINE/TRAF, LB, ZF, Spline Knots) fire nmr_update_processing_params',
        winChecked.length === 5 &&
          gmSliderShown &&
          sineSliderShown &&
          procCalls.some((e) => e.args?.req?.lb_hz === 1.2) &&
          procCalls.some((e) => e.args?.req?.zf_factor === 4) &&
          procCalls.some((e) => e.args?.req?.baseline_method === 'spline') &&
          knotChips >= 1 &&
          /1\.20 Hz/.test(recipeText) &&
          /4× ZF/.test(recipeText),
        `wins=[${winChecked.join(',')}] gm=${gmSliderShown} ssb=${sineSliderShown} knots=${knotChips} calls=${procCalls.length}`,
      );

      // 2. Fulmer trace impurity detection & badge toggle
      const fulmerSec = 'section[aria-label="Trace impurities Fulmer"]';
      await page.clickSelector(`${fulmerSec} .bs-spec-accordion-btn`);
      await settle(160);
      const nImp = await ipcLen();
      const clickedScan = await page.eval(`(() => {
        const b = Array.from(document.querySelectorAll('${fulmerSec} button')).find(el => /^Scan /.test(el.textContent?.trim() || ''));
        if (!b) return false;
        b.click();
        return true;
      })()`);
      await settle(300);
      const impLog = await ipcSince(nImp);
      const impItems = await page.eval(`Array.from(document.querySelectorAll('[aria-label="Detected trace impurities"] [role="listitem"]')).map(e => e.textContent.trim())`);
      const hashBadgesOn = (await stats()).hash;
      const clickedBadgeOff = await page.clickSelector(`${fulmerSec} button[role="switch"]`);
      await settle(240);
      const badgeOffChecked = await page.eval(`document.querySelector('${fulmerSec} button[role="switch"]')?.getAttribute('aria-checked')`);
      const hashBadgesOff = (await stats()).hash;
      await page.clickSelector(`${fulmerSec} button[role="switch"]`);
      await settle(200);
      R.record(
        G,
        'Fulmer trace impurity scan detects EtOAc/H2O & badge toggle updates canvas markers',
        clickedScan &&
          impLog.some((e) => e.cmd === 'nmr_detect_impurities') &&
          impItems.some((t) => /EtOAc/.test(t) && /3\/3/.test(t)) &&
          impItems.some((t) => /H2O/.test(t)) &&
          clickedBadgeOff &&
          badgeOffChecked === 'false' &&
          hashBadgesOn !== hashBadgesOff,
        `found=${impItems.length} badgesToggle=${badgeOffChecked} canvasChanged=${hashBadgesOn !== hashBadgesOff}`,
      );

      // 3. Voigt deconvolution run
      const deconvSec = 'section[aria-label="Line-shape deconvolution"]';
      await page.clickSelector(`${deconvSec} .bs-spec-accordion-btn`);
      await settle(160);
      const deconvModels = await page.eval(`Array.from(document.querySelectorAll('[aria-label="Deconvolution line shape model"] [role="radio"]')).map(b => b.textContent.trim())`);
      const nDec = await ipcLen();
      const clickedDec = await page.eval(`(() => {
        const b = Array.from(document.querySelectorAll('${deconvSec} button')).find(el => /Deconvolve Visible Region/.test(el.textContent || ''));
        if (!b) return false;
        b.click();
        return true;
      })()`);
      await settle(320);
      const decLog = await ipcSince(nDec);
      const decUi = await page.eval(`({
        text: document.querySelector('${deconvSec}')?.textContent || '',
        rows: document.querySelectorAll('[aria-label="Deconvolved components"] [role="listitem"]').length,
      })`);
      R.record(
        G,
        'Voigt line-shape deconvolution dispatches nmr_deconvolve_region & displays R2 + fitted components',
        deconvModels.length === 3 &&
          clickedDec &&
          decLog.some((e) => e.cmd === 'nmr_deconvolve_region' && e.args?.req?.model === 'pseudo_voigt') &&
          /0\.9991/.test(decUi.text) &&
          /Converged/.test(decUi.text) &&
          decUi.rows >= 2,
        `models=[${deconvModels.join(',')}] rows=${decUi.rows}`,
      );

      // 4. qNMR purity tab
      const qnmrSec = 'section[aria-label="qNMR purity calculator"]';
      await page.clickSelector(`${qnmrSec} .bs-spec-accordion-btn`);
      await settle(160);
      await page.eval(`(() => {
        const s = document.querySelector('select[aria-label="qNMR internal standard preset"]');
        if (!s) return false;
        const set = Object.getOwnPropertyDescriptor(HTMLSelectElement.prototype, 'value').set;
        set.call(s, 'maleic');
        s.dispatchEvent(new Event('change', { bubbles: true }));
        return true;
      })()`);
      await settle(140);
      const nQnmr = await ipcLen();
      const clickedQnmr = await page.eval(`(() => {
        const b = Array.from(document.querySelectorAll('${qnmrSec} button')).find(el => /Compute qNMR Purity/.test(el.textContent || ''));
        if (!b) return false;
        b.click();
        return true;
      })()`);
      await settle(260);
      const qnmrLog = await ipcSince(nQnmr);
      const qnmrPct = await page.eval(`document.querySelector('${qnmrSec} .bs-spec-qnmr-pct')?.textContent?.trim() || ''`);
      R.record(
        G,
        'qNMR purity accordion selects standard preset, dispatches nmr_compute_qnmr & displays purity %',
        clickedQnmr &&
          qnmrLog.some((e) => e.cmd === 'nmr_compute_qnmr') &&
          /^\d+\.\d{2}%$/.test(qnmrPct),
        `purity=${qnmrPct}`,
      );

      // 5. Manual peak mode + multiplet edit / merge / split controls
      const nMan = await ipcLen();
      const toggledMan = await page.eval(`(() => {
        const b = Array.from(document.querySelectorAll('.inspector button[role="switch"]')).find(el => /Manual Peak/.test(el.textContent || ''));
        if (!b) return false;
        b.click();
        return true;
      })()`);
      await settle(160);
      const manOn = await page.eval(`Array.from(document.querySelectorAll('.inspector button[role="switch"]')).find(el => /Manual Peak/.test(el.textContent || ''))?.getAttribute('aria-checked') === 'true'`);
      const spRect1d = await page.eval(`window.__e2e.rect('.viewport-canvas')`);
      if (spRect1d) {
        await page.click(spRect1d.x + spRect1d.w * 0.48, spRect1d.y + spRect1d.h * 0.48);
        await settle(240);
      }
      const manAdded = (await ipcSince(nMan)).some((e) => e.cmd === 'nmr_add_manual_peak');
      // Turn manual peak mode off
      await page.eval(`Array.from(document.querySelectorAll('.inspector button[role="switch"]')).find(el => /Manual Peak/.test(el.textContent || ''))?.click(), true`);
      await settle(140);

      // Auto-pick multiplets, then Edit, Merge, and Split
      await page.eval(`Array.from(document.querySelectorAll('.inspector button')).find(el => el.textContent?.trim() === 'Auto-Pick Multiplets')?.click(), true`);
      await settle(280);
      const nEdit = await ipcLen();
      await page.eval(`document.querySelector('.inspector button[aria-label^="Edit "]')?.click(), true`);
      await settle(140);
      await page.eval(`(() => {
        const multInp = document.querySelector('input[aria-label="Multiplet multiplicity"]');
        if (multInp) {
          const set = Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set;
          set.call(multInp, 'dd');
          multInp.dispatchEvent(new Event('input', { bubbles: true }));
        }
        const jInp = document.querySelector('input[aria-label="Multiplet J couplings in Hz"]');
        if (jInp) {
          const set = Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set;
          set.call(jInp, '8.2, 1.5');
          jInp.dispatchEvent(new Event('input', { bubbles: true }));
        }
      })()`);
      await page.eval(`document.querySelector('.bs-spec-multiplet-edit button[type="submit"]')?.click(), true`);
      await settle(240);
      const editHit = (await ipcSince(nEdit)).some((e) => e.cmd === 'nmr_edit_multiplet');

      // Merge first two multiplets
      const nMerge = await ipcLen();
      await page.eval(`(() => {
        const cbs = Array.from(document.querySelectorAll('.multiplet-list input[type="checkbox"]'));
        if (cbs[0]) cbs[0].click();
        if (cbs[1]) cbs[1].click();
      })()`);
      await settle(140);
      await page.eval(`Array.from(document.querySelectorAll('.inspector button')).find(b => (b.textContent || '').includes('Merge Selected (2)'))?.click(), true`);
      await settle(240);
      const mergeHit = (await ipcSince(nMerge)).some((e) => e.cmd === 'nmr_merge_multiplets');

      // Split first multiplet
      const nSplit = await ipcLen();
      await page.eval(`document.querySelector('.inspector button[aria-label^="Split "]')?.click(), true`);
      await settle(240);
      const splitHit = (await ipcSince(nSplit)).some((e) => e.cmd === 'nmr_split_multiplet');

      R.record(
        G,
        'Manual peak click & multiplet Edit / Merge / Split controls dispatch dedicated NMR IPC commands',
        toggledMan && manOn && manAdded && editHit && mergeHit && splitHit,
        `manualPeak=${manAdded} edit=${editHit} merge=${mergeHit} split=${splitHit}`,
      );
    }

    // -------------------------------------------------------------------------
    // 6f-3. New Draw & Publishing Modals (TLC, HELM, Export Manuscript/Archives, SI Compiler, Batch NMR)
    // -------------------------------------------------------------------------
    {
      const G = 'v0.5-v1.0 Modals';
      page = await freshPage();
      page.phase = 'v1-modals';
      await parkMouse();
      await blur();

      // 1. TlcPlateModal: open, switch stain, add spot, insert onto canvas, reopen & dismiss
      await page.clickSelector('.tool-rail button[aria-label="TLC Plate"]');
      await settle(220);
      const tlcOpen = await page.eval(`({
        open: !!document.querySelector('.bs-tlc-dialog'),
        hasSvg: !!document.querySelector('.bs-tlc-svg'),
        spotsBefore: document.querySelectorAll('.bs-tlc-spot-tabs [role="tab"]').length,
      })`);
      await page.eval(`Array.from(document.querySelectorAll('[aria-label="Stain preset"] [role="radio"]')).find(b => /KMnO/.test(b.textContent || ''))?.click(), true`);
      await page.eval(`Array.from(document.querySelectorAll('.bs-tlc-dialog button')).find(b => (b.textContent || '').includes('+ Add Spot'))?.click(), true`);
      await settle(160);
      const spotsAfter = await page.eval(`document.querySelectorAll('.bs-tlc-spot-tabs [role="tab"]').length`);
      const nTlc = await ipcLen();
      await page.eval(`Array.from(document.querySelectorAll('.bs-tlc-footer button')).find(b => /Insert onto Canvas/.test(b.textContent || ''))?.click(), true`);
      await settle(280);
      const tlcLog = await ipcSince(nTlc);
      const tlcClosedAfterInsert = !(await page.eval(`!!document.querySelector('.bs-tlc-dialog')`));
      // Re-open and dismiss with Escape
      await page.clickSelector('.tool-rail button[aria-label="TLC Plate"]');
      await settle(180);
      await page.key('Escape');
      await settle(160);
      const tlcClosedEsc = !(await page.eval(`!!document.querySelector('.bs-tlc-dialog')`));
      R.record(
        G,
        'TlcPlateModal renders SVG plate, switches stain/adds spot, inserts via chem_render_tlc_svg & dismisses cleanly',
        tlcOpen.open &&
          tlcOpen.hasSvg &&
          spotsAfter === tlcOpen.spotsBefore + 1 &&
          tlcLog.some((e) => e.cmd === 'chem_render_tlc_svg') &&
          tlcClosedAfterInsert &&
          tlcClosedEsc,
        `spots=${tlcOpen.spotsBefore}->${spotsAfter} closedInsert=${tlcClosedAfterInsert} closedEsc=${tlcClosedEsc}`,
      );

      // 2. HelmBuilderModal: build oligo & cyclic peptide, verify HELM + ESI table, insert onto canvas
      await page.clickSelector('.tool-rail button[aria-label="HELM Biopolymer"]');
      await settle(220);
      const helmOpen = await page.eval(`!!document.querySelector('.bs-helm-dialog')`);
      await page.eval(`Array.from(document.querySelectorAll('.bs-helm-preset-chip')).find(b => /siRNA 6-mer/.test(b.textContent || ''))?.click(), true`);
      await settle(160);
      const oligoState = await page.eval(`({
        helm: document.querySelector('.bs-helm-string-code')?.textContent?.trim() || '',
        esiRows: document.querySelectorAll('.bs-helm-esi-table tbody tr').length,
      })`);
      await page.eval(`Array.from(document.querySelectorAll('.bs-helm-preset-chip')).find(b => (b.textContent || '').includes('Cyclo(RGDfV)'))?.click(), true`);
      await settle(160);
      const pepState = await page.eval(`({
        helm: document.querySelector('.bs-helm-string-code')?.textContent?.trim() || '',
        cyclic: document.querySelector('.bs-helm-cyclic-btn')?.getAttribute('aria-checked') === 'true',
      })`);
      const nHelm = await ipcLen();
      await page.eval(`Array.from(document.querySelectorAll('.bs-helm-footer button')).find(b => /Insert on Canvas/.test(b.textContent || ''))?.click(), true`);
      await settle(420);
      const helmLog = await ipcSince(nHelm);
      const helmClosed = !(await page.eval(`!!document.querySelector('.bs-helm-dialog')`));
      R.record(
        G,
        'HelmBuilderModal builds oligo (RNA1) & cyclic peptide (PEPTIDE1), displays ESI m/z & inserts via chem_build_helm_biopolymer',
        helmOpen &&
          /^RNA1\{/.test(oligoState.helm) &&
          oligoState.esiRows === 6 &&
          /^PEPTIDE1\{/.test(pepState.helm) &&
          pepState.cyclic &&
          helmLog.some((e) => e.cmd === 'chem_build_helm_biopolymer') &&
          helmLog.some((e) => e.cmd === 'draw_get_scene_binary') &&
          helmClosed,
        `oligo="${oligoState.helm.slice(0, 28)}" pep="${pepState.helm.slice(0, 28)}" esi=${oligoState.esiRows} closed=${helmClosed}`,
      );

      // 3. ExportOptionsModal v0.5-v1.0 Manuscript & Archives + SupportingInfoModal + preserved Editable SVG
      await parkMouse();
      await blur();
      await page.key('E', { modifiers: Shift | Meta });
      await settle(220);
      const archSec = 'section[aria-label="Manuscript and Archives"]';
      const archCards = await page.eval(`Array.from(document.querySelectorAll('${archSec} .bs-exp-chem-title')).map(e => e.textContent.trim())`);

      const nArch = await ipcLen();
      for (const title of ['LaTeX chemfig (.tex)', 'Standalone TikZ (.tex)', 'NMReData v2.0 (.sdf)', 'Experimental (.docx)']) {
        await page.eval(`Array.from(document.querySelectorAll('${archSec} .bs-exp-chem-btn')).find(b => (b.textContent || '').includes(${JSON.stringify(title)}))?.click(), true`);
        await settle(200);
      }
      const archLog = await ipcSince(nArch);
      const archOk =
        archLog.some((e) => e.cmd === 'chem_export_chemfig' && e.args?.req?.format === 'chemfig') &&
        archLog.some((e) => e.cmd === 'chem_export_chemfig' && e.args?.req?.format === 'tikz') &&
        archLog.some((e) => e.cmd === 'chem_export_nmredata') &&
        archLog.some((e) => e.cmd === 'chem_export_si_docx');

      // Click Supporting Info PDF card -> closes Export modal & opens SupportingInfoModal
      await page.eval(`Array.from(document.querySelectorAll('${archSec} .bs-exp-chem-btn')).find(b => (b.textContent || '').includes('Supporting Info PDF'))?.click(), true`);
      await settle(240);
      const siOpenedFromExport = await page.eval(`({
        exportClosed: !document.querySelector('.export-dialog'),
        siOpen: !!document.querySelector('.bs-si-dialog'),
        styles: document.querySelectorAll('[aria-label="Supporting Information journal style"] [role="radio"]').length,
        rows: document.querySelectorAll('.bs-si-compound-row').length,
      })`);

      // Compile SI PDF & Export Experimental .docx inside SupportingInfoModal
      const nSi = await ipcLen();
      await page.eval(`Array.from(document.querySelectorAll('.bs-si-footer button')).find(b => /Compile SI PDF/.test(b.textContent || ''))?.click(), true`);
      await settle(320);
      const siPdfReceipt = await page.eval(`({
        text: document.querySelector('.bs-si-receipt')?.textContent?.trim() || '',
        artifacts: Array.from(document.querySelectorAll('.bs-si-artifact-chip')).map(e => e.textContent.trim()),
      })`);
      await page.eval(`Array.from(document.querySelectorAll('.bs-si-footer button')).find(b => (b.textContent || '').includes('Export Experimental .docx'))?.click(), true`);
      await settle(280);
      const siLog = await ipcSince(nSi);
      await page.key('Escape');
      await settle(180);
      const siClosed = !(await page.eval(`!!document.querySelector('.bs-si-dialog')`));

      // Re-open ExportOptionsModal and verify preserved Export Editable SVG
      await page.key('E', { modifiers: Shift | Meta });
      await settle(200);
      const nSvg = await ipcLen();
      await page.eval(`Array.from(document.querySelectorAll('.export-dialog button')).find(b => /Export Editable SVG/.test(b.textContent || ''))?.click(), true`);
      await settle(240);
      const svgPreserved = (await ipcSince(nSvg)).some((e) => e.cmd === 'export_structure_with_options' && e.args?.format === 'svg' && e.args?.outlineText === false);

      R.record(
        G,
        'ExportOptionsModal Manuscript & Archives (chemfig, TikZ, NMReData v2.0, .docx, SI PDF) + preserved Editable SVG',
        archCards.length === 5 &&
          archOk &&
          siOpenedFromExport.exportClosed &&
          siOpenedFromExport.siOpen &&
          svgPreserved,
        `cards=${archCards.length} archOk=${archOk} openedSI=${siOpenedFromExport.siOpen} editableSvg=${svgPreserved}`,
      );
      R.record(
        G,
        'SupportingInfoModal compiles SI PDF + companion .docx/NMReData & exports Experimental .docx cleanly',
        siOpenedFromExport.styles === 5 &&
          siOpenedFromExport.rows >= 1 &&
          siLog.some((e) => e.cmd === 'chem_compile_si_pdf') &&
          siLog.some((e) => e.cmd === 'chem_export_si_docx') &&
          siPdfReceipt.artifacts.some((a) => /\.docx$/i.test(a)) &&
          siPdfReceipt.artifacts.some((a) => /\.sdf$/i.test(a)) &&
          siClosed,
        `styles=${siOpenedFromExport.styles} artifacts=[${siPdfReceipt.artifacts.join(', ')}] closed=${siClosed}`,
      );

      // 4. BatchNmrModal: open from Spectra bar, load demo batch, import & auto-match
      await page.key('2', { modifiers: Meta });
      await settle(280);
      await page.eval(`Array.from(document.querySelectorAll('.tool-options button')).find(b => /Batch NMR/.test(b.textContent || ''))?.click(), true`);
      await settle(220);
      const batchOpen = await page.eval(`!!document.querySelector('.bs-bnmr-dialog')`);
      await page.eval(`Array.from(document.querySelectorAll('.bs-bnmr-dialog button')).find(b => /Load Demo Batch/.test(b.textContent || ''))?.click(), true`);
      await settle(180);
      const batchLoaded = await page.eval(`({
        rows: document.querySelectorAll('.bs-bnmr-table tbody tr').length,
        expChips: document.querySelectorAll('.bs-bnmr-exp-chip').length,
        impBadges: document.querySelectorAll('.bs-bnmr-imp-badge').length,
      })`);
      const nBatch = await ipcLen();
      await page.eval(`Array.from(document.querySelectorAll('.bs-bnmr-footer button')).find(b => /Import & Auto-Match/.test(b.textContent || ''))?.click(), true`);
      await settle(340);
      const batchLog = await ipcSince(nBatch);
      const batchDone = await page.eval(`({
        receipt: document.querySelector('.bs-bnmr-receipt')?.textContent?.trim() || '',
        importedCount: Array.from(document.querySelectorAll('.bs-bnmr-status')).filter(e => /Imported/.test(e.textContent || '')).length,
      })`);
      await page.key('Escape');
      await settle(180);
      const batchClosed = !(await page.eval(`!!document.querySelector('.bs-bnmr-dialog')`));
      R.record(
        G,
        'BatchNmrModal loads grouped multi-nucleus batch, runs nmr_batch_process_folder & marks rows Imported',
        batchOpen &&
          batchLoaded.rows === 3 &&
          batchLoaded.expChips >= 10 &&
          batchLoaded.impBadges >= 4 &&
          batchLog.some((e) => e.cmd === 'nmr_batch_process_folder') &&
          batchDone.importedCount === 3 &&
          batchClosed,
        `rows=${batchLoaded.rows} exps=${batchLoaded.expChips} imps=${batchLoaded.impBadges} imported=${batchDone.importedCount} closed=${batchClosed}`,
      );
    }

    // -------------------------------------------------------------------------
    // 6f-4. StudyTree & DrawToolRail Upgrades
    // -------------------------------------------------------------------------
    {
      const G = 'v0.5-v1.0 Study & Rail';
      page = await freshPage();
      page.phase = 'v1-study-rail';
      await parkMouse();
      await blur();

      // Add second compound so search + reorder + delete confirmation become active
      await page.clickSelector('.study-tree .tree-add-btn');
      await settle(320);

      // Compound search filter
      const searchVisible = await page.eval(`!!document.querySelector('.study-tree .st-search-input')`);
      await page.eval(`(() => {
        const inp = document.querySelector('.study-tree .st-search-input');
        if (!inp) return false;
        const set = Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set;
        set.call(inp, 'Acetyl');
        inp.dispatchEvent(new Event('input', { bubbles: true }));
        return true;
      })()`);
      await settle(140);
      const filteredRows = await page.eval(`document.querySelectorAll('.study-tree .st-compound-card').length`);
      await page.clickSelector('.study-tree .st-search-clear');
      await settle(140);
      const unfilteredRows = await page.eval(`document.querySelectorAll('.study-tree .st-compound-card').length`);

      // Multi-spectrum chips in StudyTree -> click HSQC chip opens 2D view
      const specChips = await page.eval(`Array.from(document.querySelectorAll('.study-tree .st-spectrum-chip')).map(b => b.textContent.trim())`);
      const nSpecChip = await ipcLen();
      const clickedHsqc = await page.eval(`(() => {
        const b = Array.from(document.querySelectorAll('.study-tree .st-spectrum-chip')).find(el => /HSQC/i.test(el.textContent || ''));
        if (!b) return false;
        b.click();
        return true;
      })()`);
      await settle(380);
      const specChipLog = await ipcSince(nSpecChip);
      const switchedTo2d = await page.eval(`!!document.querySelector('[aria-label="BondSmith 2D NMR Contour Canvas"]')`);
      await page.key('1', { modifiers: Meta });
      await settle(220);

      // Inline delete confirmation bar: click trash -> NO immediate delete -> Cancel keeps compound -> Confirm deletes
      const nDelGuard = await ipcLen();
      await page.clickSelector('.study-tree button[aria-label="Delete Compound 2"]');
      await settle(160);
      const confirmShown = await page.eval(`(document.querySelector('.study-tree .st-confirm-bar .st-confirm-text')?.textContent || '').includes('Delete Compound 2?')`);
      const notDeletedYet = !(await ipcSince(nDelGuard)).some((e) => e.cmd === 'compound_delete');
      await page.eval(`Array.from(document.querySelectorAll('.study-tree .st-confirm-bar button')).find(b => b.textContent?.trim() === 'Cancel')?.click(), true`);
      await settle(160);
      const stillTwoAfterCancel = (await page.eval(`document.querySelectorAll('.study-tree .st-compound-card').length`)) === 2;
      const notDeletedAfterCancel = !(await ipcSince(nDelGuard)).some((e) => e.cmd === 'compound_delete');

      await page.clickSelector('.study-tree button[aria-label="Delete Compound 2"]');
      await settle(160);
      await page.clickSelector('.study-tree .st-confirm-bar .st-confirm-btn.is-danger');
      await settle(280);
      const deletedAfterConfirm = (await ipcSince(nDelGuard)).some((e) => e.cmd === 'compound_delete' && e.args?.id === 'cmpd_002');
      const oneLeft = (await page.eval(`document.querySelectorAll('.study-tree .st-compound-card').length`)) === 1;

      R.record(
        G,
        'StudyTree compound search, multi-spectrum chips (HSQC -> 2D view) & safe inline delete confirmation',
        searchVisible &&
          filteredRows === 1 &&
          unfilteredRows === 2 &&
          specChips.some((c) => /HSQC/i.test(c)) &&
          clickedHsqc &&
          specChipLog.some((e) => e.cmd === 'select_compound_spectrum') &&
          switchedTo2d &&
          confirmShown &&
          notDeletedYet &&
          stillTwoAfterCancel &&
          notDeletedAfterCancel &&
          deletedAfterConfirm &&
          oneLeft,
        `search=${filteredRows}/${unfilteredRows} chips=[${specChips.slice(0, 4).join(',')}] hsqc2d=${switchedTo2d} cancelKept=${stillTwoAfterCancel} confirmedDel=${deletedAfterConfirm}`,
      );

      // DrawToolRail CIP (R/S) & Atom # toggles
      await parkMouse();
      await settle(160);
      const baseHash = (await stats()).hash;
      const nCip = await ipcLen();
      const clickedCip = await page.clickSelector('.tool-rail button[aria-label="Toggle CIP (R/S) labels"]');
      await settle(280);
      const cipLog = await ipcSince(nCip);
      const cipPressed = await page.eval(`document.querySelector('.tool-rail button[aria-label="Toggle CIP (R/S) labels"]')?.getAttribute('aria-pressed') === 'true'`);
      const cipHash = (await stats()).hash;

      const nNum = await ipcLen();
      const clickedNum = await page.clickSelector('.tool-rail button[aria-label="Toggle Atom # numbering"]');
      await settle(280);
      const numLog = await ipcSince(nNum);
      const numPressed = await page.eval(`document.querySelector('.tool-rail button[aria-label="Toggle Atom # numbering"]')?.getAttribute('aria-pressed') === 'true'`);
      const numHash = (await stats()).hash;

      // Toggle both back off
      await page.clickSelector('.tool-rail button[aria-label="Toggle CIP (R/S) labels"]');
      await settle(180);
      await page.clickSelector('.tool-rail button[aria-label="Toggle Atom # numbering"]');
      await settle(180);
      const bothOff = await page.eval(`document.querySelector('.tool-rail button[aria-label="Toggle CIP (R/S) labels"]')?.getAttribute('aria-pressed') === 'false' && document.querySelector('.tool-rail button[aria-label="Toggle Atom # numbering"]')?.getAttribute('aria-pressed') === 'false'`);

      R.record(
        G,
        'DrawToolRail CIP (R/S) & Atom # toggles fire set_layout_annotation_options & re-render canvas',
        clickedCip &&
          cipPressed &&
          cipLog.some((e) => e.cmd === 'set_layout_annotation_options' && (e.args?.showCipLabels ?? e.args?.opts?.showCipLabels) === true) &&
          cipHash !== baseHash &&
          clickedNum &&
          numPressed &&
          numLog.some((e) => e.cmd === 'set_layout_annotation_options' && (e.args?.showAtomNumbers ?? e.args?.opts?.showAtomNumbers) === true) &&
          numHash !== cipHash &&
          bothOff,
        `cip=${cipPressed} num=${numPressed} hashes=${baseHash}->${cipHash}->${numHash} bothOff=${bothOff}`,
      );
    }

    // -------------------------------------------------------------------------
    // 6f-5. Conformer3DModal (ETKDGv3 Ensemble + NOE + Measure) & AiAssistantDrawer (MarkdownChem + CASE)
    // -------------------------------------------------------------------------
    {
      const G = 'v0.5-v1.0 3D & AI';
      page = await freshPage();
      page.phase = 'v1-3d-ai';
      await parkMouse();
      await blur();

      // 1. Conformer3DModal ETKDGv3 ensemble bar, Boltzmann NOE distances & Measure mode
      await page.clickSelector('button[aria-label="3D Conformer Viewer"]');
      await settle(340);
      const modal3dSel = '[role="dialog"][aria-label^="3D Conformer Viewer"]';
      const hasEnsBar = await page.eval(`!!document.querySelector('${modal3dSel} [aria-label="Conformer ensemble selector"]')`);
      const nEns = await ipcLen();
      await page.eval(`Array.from(document.querySelectorAll('${modal3dSel} [aria-label="Conformer ensemble selector"] button')).find(b => /Generate Ensemble/.test(b.textContent || ''))?.click(), true`);
      await settle(360);
      const ensLog = await ipcSince(nEns);
      const ensTabs = await page.eval(`Array.from(document.querySelectorAll('${modal3dSel} [aria-label="Boltzmann-weighted conformers"] [role="tab"]')).map(b => b.textContent.trim())`);
      const cBeforeSwitch = (await stats(`${modal3dSel} canvas`))?.hash;
      await page.eval(`document.querySelectorAll('${modal3dSel} [aria-label="Boltzmann-weighted conformers"] [role="tab"]')[1]?.click(), true`);
      await settle(220);
      const tab2Selected = await page.eval(`document.querySelectorAll('${modal3dSel} [aria-label="Boltzmann-weighted conformers"] [role="tab"]')[1]?.getAttribute('aria-selected') === 'true'`);
      const cAfterSwitch = (await stats(`${modal3dSel} canvas`))?.hash;

      // Expand Boltzmann NOE table
      await page.clickSelector(`${modal3dSel} section[aria-label="Boltzmann NOE distances"] button`);
      await settle(160);
      const noeRows = await page.eval(`document.querySelectorAll('${modal3dSel} section[aria-label="Boltzmann NOE distances"] tbody tr').length`);

      // Toggle Measure mode
      await page.eval(`Array.from(document.querySelectorAll('${modal3dSel} button[role="switch"]')).find(b => /Measure/.test(b.textContent || ''))?.click(), true`);
      await settle(180);
      const measureState = await page.eval(`({
        checked: Array.from(document.querySelectorAll('${modal3dSel} button[role="switch"]')).find(b => /Measure/.test(b.textContent || ''))?.getAttribute('aria-checked') === 'true',
        hud: !!document.querySelector('${modal3dSel} [aria-label="3D geometry measurement"]'),
        cursor: getComputedStyle(document.querySelector('${modal3dSel} canvas')).cursor,
      })`);
      await page.key('Escape');
      await settle(180);
      const closed3d = !(await page.eval(`!!document.querySelector('${modal3dSel}')`));

      R.record(
        G,
        'Conformer3DModal ETKDGv3 ensemble bar, conformer switching, Boltzmann NOE table & Measure mode',
        hasEnsBar &&
          ensLog.some((e) => e.cmd === 'chem_generate_etkdg_ensemble') &&
          ensTabs.length >= 3 &&
          ensTabs.every((t) => /ΔE/.test(t) && /%/.test(t)) &&
          tab2Selected &&
          cBeforeSwitch !== cAfterSwitch &&
          noeRows >= 1 &&
          measureState.checked &&
          measureState.hud &&
          measureState.cursor === 'crosshair' &&
          closed3d,
        `confs=${ensTabs.length} tab2=${tab2Selected} noe=${noeRows} measure=${JSON.stringify(measureState)}`,
      );

      // 2. AiAssistantDrawer: Rank Isomers (CASE) chip & MarkdownChem rendering
      await page.key('I', { modifiers: Shift | Meta });
      await settle(280);
      const nCase = await ipcLen();
      const clickedCase = await page.eval(`(() => {
        const b = Array.from(document.querySelectorAll('.ai-quick-actions .ai-chip')).find(el => el.textContent?.trim() === 'Rank Isomers (CASE)');
        if (!b) return false;
        b.click();
        return true;
      })()`);
      await settle(340);
      const caseLog = await ipcSince(nCase);
      const caseStatus = await statusMsg();

      // Trigger assistant reply and verify MarkdownChem (.bs-md-root) mounts cleanly
      await page.eval(`Array.from(document.querySelectorAll('.ai-quick-actions .ai-chip')).find(el => /Draft Reaction Scheme/.test(el.textContent || ''))?.click(), true`);
      await settle(520);
      const mdState = await page.eval(`({
        hasMdRoot: !!document.querySelector('.ai-msg-assistant .bs-md-root'),
        innerText: (document.querySelector('.ai-msg-assistant .bs-md-root')?.innerText || '').trim(),
        errors: document.querySelectorAll('.ai-msg-error').length,
      })`);
      await page.key('Escape');
      await settle(180);

      R.record(
        G,
        'AiAssistantDrawer "Rank Isomers (CASE)" chip dispatches ai_rank_regioisomers_case & MarkdownChem renders replies',
        clickedCase &&
          caseLog.some((e) => e.cmd === 'ai_rank_regioisomers_case') &&
          /CASE/i.test(caseStatus) &&
          mdState.hasMdRoot &&
          mdState.innerText.length > 10 &&
          mdState.errors === 0,
        `caseStatus="${caseStatus.slice(0, 60)}" mdRoot=${mdState.hasMdRoot} errs=${mdState.errors}`,
      );
    }

    // -------------------------------------------------------------------------
    // 6f-6. CommandPalette v0.5-v1.0 commands discovery & execution
    // -------------------------------------------------------------------------
    {
      const G = 'v0.5-v1.0 Palette';
      page = await freshPage();
      page.phase = 'v1-palette';
      await parkMouse();
      await blur();

      const runPaletteCmd = async (query, expectTitleRe) => {
        await parkMouse();
        await blur();
        await page.key('k', { modifiers: Meta });
        await settle(160);
        await page.eval(`(() => {
          const inp = document.querySelector('.palette-input');
          if (!inp) return false;
          const set = Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set;
          set.call(inp, ${JSON.stringify(query)});
          inp.dispatchEvent(new Event('input', { bubbles: true }));
          return true;
        })()`);
        await settle(140);
        const topText = await page.eval(`document.querySelector('.palette-row')?.textContent?.trim() || ''`);
        const matched = expectTitleRe.test(topText);
        const n = await ipcLen();
        await page.key('Enter');
        await settle(320);
        const log = await ipcSince(n);
        return { matched, topText, log };
      };

      const cmdChecks = [
        ['Open 2D NMR', /Open 2D NMR Spectrum/i, async (r) => r.log.some((e) => e.cmd === 'nmr_load_2d_spectrum') && await page.eval(`!!document.querySelector('[aria-label="BondSmith 2D NMR Contour Canvas"]')`), null],
        ['TLC Plate Builder', /TLC Plate Builder/i, async () => await page.eval(`!!document.querySelector('.bs-tlc-dialog')`), '.bs-tlc-dialog'],
        ['HELM Biopolymer', /HELM Biopolymer Builder/i, async () => await page.eval(`!!document.querySelector('.bs-helm-dialog')`), '.bs-helm-dialog'],
        ['Supporting Information', /Supporting Information Compiler/i, async () => await page.eval(`!!document.querySelector('.bs-si-dialog')`), '.bs-si-dialog'],
        ['Batch NMR', /Batch NMR Folder Processor/i, async () => await page.eval(`!!document.querySelector('.bs-bnmr-dialog')`), '.bs-bnmr-dialog'],
        ['Detect Trace Impurities', /Detect Trace Impurities/i, async (r) => r.log.some((e) => e.cmd === 'nmr_detect_impurities'), null],
        ['Deconvolve Visible', /Deconvolve Visible NMR Region/i, async (r) => r.log.some((e) => e.cmd === 'nmr_deconvolve_region'), null],
        ['Toggle CIP', /Toggle CIP/i, async (r) => r.log.some((e) => e.cmd === 'set_layout_annotation_options'), null],
        ['Toggle Atom Numbers', /Toggle Atom Numbers/i, async (r) => r.log.some((e) => e.cmd === 'set_layout_annotation_options'), null],
        ['Export LaTeX chemfig', /Export LaTeX chemfig/i, async (r) => r.log.some((e) => e.cmd === 'chem_export_chemfig'), null],
        ['Export NMReData', /Export NMReData v2\.0/i, async (r) => r.log.some((e) => e.cmd === 'chem_export_nmredata'), null],
        ['Rank Regioisomers', /Rank Regioisomers \(CASE\)/i, async (r) => r.log.some((e) => e.cmd === 'ai_rank_regioisomers_case'), null],
      ];

      const passedCmds = [];
      const failedCmds = [];
      for (const [query, re, verifyFn, modalSel] of cmdChecks) {
        const res = await runPaletteCmd(query, re);
        const ok = res.matched && (await verifyFn(res));
        if (ok) passedCmds.push(query);
        else failedCmds.push(`${query} (top="${res.topText.slice(0, 32)}")`);
        if (modalSel) {
          await page.key('Escape');
          await settle(160);
        }
      }
      R.record(
        G,
        `CommandPalette discovers & executes all ${cmdChecks.length} new v0.5-v1.0 commands cleanly`,
        failedCmds.length === 0,
        failedCmds.length ? `failed: ${failedCmds.join(' ; ')}` : `${passedCmds.length}/${cmdChecks.length} executed`,
      );
    }

    // -------------------------------------------------------------------------
    // 6f-6. W4-FIX-9 Red-Team Regression Checks (RED-05 / RED-18 / RED-19 / RED-20)
    // -------------------------------------------------------------------------
    {
      const G = 'W4-FIX-9 Regressions';
      page = await freshPage();
      page.phase = 'w4-fix-9-regressions';
      await parkMouse();
      await blur();

      // 1. RED-18 P0-3 / RED-19 P1-1: TlcPlateModal Escape works when an <input> inside the dialog has focus
      await page.clickSelector('.tool-rail button[aria-label="TLC Plate"]');
      await settle(180);
      const tlcFocusedInput = await page.eval(`(() => {
        const inp = document.querySelector('.bs-tlc-dialog input');
        if (!inp) return false;
        inp.focus();
        return document.activeElement === inp;
      })()`);
      await page.key('Escape');
      await settle(160);
      const tlcClosedFromInput = !(await page.eval(`!!document.querySelector('.bs-tlc-dialog')`));
      R.record(
        G,
        'TlcPlateModal Escape closes modal even when focus is inside a dialog input',
        tlcFocusedInput && tlcClosedFromInput,
        `focusedInput=${tlcFocusedInput} closed=${tlcClosedFromInput}`,
      );

      // 2. RED-18 P1-2 / RED-19 P1-2: HelmBuilderModal cyclic toggle on default Ac-RGD-NH2, single H, D-Phe-Gly, RGDdFV
      await page.clickSelector('.tool-rail button[aria-label="HELM Biopolymer"]');
      await settle(180);
      const setHelmSeq = async (val) => {
        await page.eval(`(() => {
          const inp = document.querySelector('.bs-helm-input');
          if (!inp) return;
          const set = Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set;
          set.call(inp, ${JSON.stringify(val)});
          inp.dispatchEvent(new Event('input', { bubbles: true }));
        })()`);
        await settle(120);
      };
      // Single-letter "H" -> Histidine (1 monomer, valid)
      await setHelmSeq('H');
      const helmH = await page.eval(`({
        err: !!document.querySelector('.bs-helm-error'),
        helm: document.querySelector('.bs-helm-string-code')?.textContent?.trim() || '',
      })`);
      // D-Phe-Gly -> 2-mer [dF].G
      await setHelmSeq('D-Phe-Gly');
      const helmDPhe = await page.eval(`({
        err: !!document.querySelector('.bs-helm-error'),
        helm: document.querySelector('.bs-helm-string-code')?.textContent?.trim() || '',
      })`);
      // RGDdFV -> 5-mer R.G.D.[dF].V
      await setHelmSeq('RGDdFV');
      const helmCompactD = await page.eval(`({
        err: !!document.querySelector('.bs-helm-error'),
        helm: document.querySelector('.bs-helm-string-code')?.textContent?.trim() || '',
      })`);
      // Default Ac-RGD-NH2 + toggle Cyclic ON -> strips caps & inserts cleanly in mock Rust
      await setHelmSeq('Ac-RGD-NH2');
      await page.clickSelector('.bs-helm-cyclic-btn');
      await settle(140);
      const nHelmCyc = await ipcLen();
      await page.eval(`Array.from(document.querySelectorAll('.bs-helm-footer button')).find(b => /Insert on Canvas/.test(b.textContent || ''))?.click(), true`);
      await settle(280);
      const helmCycClosed = !(await page.eval(`!!document.querySelector('.bs-helm-dialog')`));
      const helmCycLog = await ipcSince(nHelmCyc);
      R.record(
        G,
        'HelmBuilderModal matches helm.rs on H, D-Phe-Gly, RGDdFV & default Ac-RGD-NH2 Cyclic toggle insert',
        !helmH.err &&
          helmH.helm === 'PEPTIDE1{H}$$$$' &&
          !helmDPhe.err &&
          helmDPhe.helm === 'PEPTIDE1{[dF].G}$$$$' &&
          !helmCompactD.err &&
          helmCompactD.helm === 'PEPTIDE1{R.G.D.[dF].V}$$$$' &&
          helmCycClosed &&
          helmCycLog.some((e) => e.cmd === 'chem_build_helm_biopolymer'),
        `H="${helmH.helm}" DPhe="${helmDPhe.helm}" RGDdFV="${helmCompactD.helm}" cycClosed=${helmCycClosed}`,
      );

      // 3. RED-18 P1-6: SupportingInfoModal native Save cancel does NOT show a green completion receipt
      await page.key('k', { modifiers: Meta });
      await settle(140);
      await page.eval(`(() => {
        const inp = document.querySelector('.palette-input');
        const set = Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set;
        set.call(inp, 'Supporting Information');
        inp.dispatchEvent(new Event('input', { bubbles: true }));
      })()`);
      await settle(120);
      await page.key('Enter');
      await settle(180);
      await page.eval(`window.__mockState.nextDialogCancel = true;`);
      await page.eval(`Array.from(document.querySelectorAll('.bs-si-footer button')).find(b => /Compile SI PDF/.test(b.textContent || ''))?.click(), true`);
      await settle(260);
      const siCancelReceipt = await page.eval(`!!document.querySelector('.bs-si-receipt')`);
      await page.key('Escape');
      await settle(150);
      R.record(
        G,
        'SupportingInfoModal Save dialog cancel resets cleanly with no green completion receipt',
        !siCancelReceipt,
        `receiptShown=${siCancelReceipt}`,
      );

      // 4. RED-20 P1-7 & RED-18 P0-2: 2D SpectraInspector Export 2D SVG routes to nmr_export_2d_figure & hides 1D-only sections;
      //    baseline spline knot drag commits ONE IPC on pointerup (not 60Hz on pointermove)
      await page.key('2', { modifiers: Meta });
      await settle(260);
      // Load 1D fixture first and add a baseline spline knot, then switch Auto -> Spline Knots
      await page.eval(`(() => {
        const s = document.querySelector('select[aria-label^="Quick-load"]');
        if (!s || s.options.length < 2) return;
        const set = Object.getOwnPropertyDescriptor(HTMLSelectElement.prototype, 'value').set;
        set.call(s, s.options[1].value);
        s.dispatchEvent(new Event('change', { bubbles: true }));
      })()`);
      await settle(300);
      await page.eval(`Array.from(document.querySelectorAll('[aria-label="Baseline correction mode"] [role="radio"]')).find(b => /Spline/i.test(b.textContent || ''))?.click(), true`);
      await settle(140);
      await page.eval(`Array.from(document.querySelectorAll('[aria-label="Processing and apodization"] button')).find(b => (b.textContent || '').includes('+ Add Knot'))?.click(), true`);
      await settle(180);
      // RED-18 P0-2: dragging a spline knot across multiple pointermove events commits <= 1 IPC on pointerup
      const spRectKnot = await page.eval(`window.__e2e.rect('.viewport-canvas')`);
      let knotMoveIpcs = 0;
      if (spRectKnot) {
        const nDrag = await ipcLen();
        const startX = spRectKnot.x + spRectKnot.w * 0.42;
        const startY = spRectKnot.y + spRectKnot.h * 0.72;
        await page.mouse('mousePressed', startX, startY, { button: 'left', clickCount: 1 });
        for (let step = 1; step <= 8; step++) {
          await page.mouse('mouseMoved', startX + step * 6, startY);
          await sleep(16);
        }
        await page.mouse('mouseReleased', startX + 48, startY, { button: 'left' });
        await settle(180);
        knotMoveIpcs = (await ipcSince(nDrag)).filter((e) => e.cmd === 'nmr_update_processing_params').length;
      }
      // Switch Auto -> Spline Knots and verify knots are re-sent to Rust
      await page.eval(`Array.from(document.querySelectorAll('[aria-label="Baseline correction mode"] [role="radio"]')).find(b => /Auto/i.test(b.textContent || ''))?.click(), true`);
      await settle(160);
      const nResync = await ipcLen();
      await page.eval(`Array.from(document.querySelectorAll('[aria-label="Baseline correction mode"] [role="radio"]')).find(b => /Spline/i.test(b.textContent || ''))?.click(), true`);
      await settle(220);
      const resyncLog = await ipcSince(nResync);
      const splineResentKnots = resyncLog.some(
        (e) =>
          e.cmd === 'nmr_update_processing_params' &&
          Array.isArray(e.args?.req?.manual_baseline_knots_ppm) &&
          e.args.req.manual_baseline_knots_ppm.length >= 1,
      );

      // Now switch into 2D mode and verify SpectraInspector hides 1D Processing & routes Export 2D SVG to nmr_export_2d_figure
      await page.eval(`Array.from(document.querySelectorAll('.tool-options button')).find(el => el.textContent?.trim() === 'Load 2D NMR')?.click(), true`);
      await settle(340);
      const has1dProcIn2d = await page.eval(`!!document.querySelector('[aria-label="Processing and apodization"]')`);
      const nInsp2dExp = await ipcLen();
      const clickedInsp2dSvg = await page.eval(`(() => {
        const b = Array.from(document.querySelectorAll('.inspector button')).find(el => el.textContent?.trim() === 'Export 2D SVG');
        if (!b) return false;
        b.click();
        return true;
      })()`);
      await settle(240);
      const insp2dLog = await ipcSince(nInsp2dExp);
      R.record(
        G,
        'Baseline knot drag avoids 60Hz IPC storm, Auto->Spline resyncs knots & 2D SpectraInspector hides 1D controls and routes Export SVG to 2D',
        knotMoveIpcs <= 1 &&
          splineResentKnots &&
          !has1dProcIn2d &&
          clickedInsp2dSvg &&
          insp2dLog.some((e) => e.cmd === 'nmr_export_2d_figure') &&
          !insp2dLog.some((e) => e.cmd === 'spectra_export_figure'),
        `knotMoveIpcs=${knotMoveIpcs} splineResent=${splineResentKnots} procHiddenIn2d=${!has1dProcIn2d} exp2d=${insp2dLog.some((e) => e.cmd === 'nmr_export_2d_figure')}`,
      );

      // 5. RED-20 P1-2: RichTextToolbar .bs-rtt-popover z-index stays <= 20 (below AI drawer and modals)
      const rttZOk = await page.eval(`(() => {
        const probe = document.createElement('div');
        probe.className = 'bs-rtt-popover';
        document.body.appendChild(probe);
        const z = Number(getComputedStyle(probe).zIndex);
        probe.remove();
        return Number.isFinite(z) && z <= 20;
      })()`);
      R.record(
        G,
        'RichTextToolbar .bs-rtt-popover z-index stays <= 20 (below AI drawer and modals)',
        rttZOk,
        `rttZOk=${rttZOk}`,
      );

      // 6. RED-18 P0-1: Pending crash recovery banner prevents debounced write_autosave_snapshot clobber
      page = await freshPage({
        extraInit: `window.__mockState.autosaveRecovery = {
          has_recovery: true,
          recovery_path: '/tmp/mock-autosave/crashed.chemz',
          document_name: 'CrashedStudy.chemz',
          saved_at_iso: new Date().toISOString(),
          compound_count: 2,
          byte_size: 8192,
        };`,
      });
      page.phase = 'w4-fix-9-autosave-guard';
      const bannerVisible = await page.eval(`!!document.querySelector('.recovery-banner')`);
      const nAuto = await ipcLen();
      await page.clickSelector('.study-tree .tree-add-btn');
      await sleep(2750);
      const autoLog = await ipcSince(nAuto);
      const clobbered = autoLog.some((e) => e.cmd === 'write_autosave_snapshot');
      R.record(
        G,
        'Pending crash-recovery banner blocks debounced write_autosave_snapshot even after edits',
        bannerVisible && !clobbered,
        `bannerVisible=${bannerVisible} writeAutosaveFired=${clobbered}`,
      );

      // 7. W5-CLEAN-6: HelmBuilderModal 100% helm.rs parity (cyclo(H-G-A), H-ALA-OH, PEPTIDE1{H.G.A}, ASp, c(1)YIQNC(1), H-RGD-NH2, Cyclic toggle on H-A-G)
      page = await freshPage();
      page.phase = 'w5-clean-6-helm-tlc-ai';
      await parkMouse();
      await page.clickSelector('.tool-rail button[aria-label="HELM Biopolymer"]');
      await settle(180);
      const setHelmSeqW5 = async (val) => {
        await page.eval(`(() => {
          const inp = document.querySelector('.bs-helm-input');
          if (!inp) return;
          const set = Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set;
          set.call(inp, ${JSON.stringify(val)});
          inp.dispatchEvent(new Event('input', { bubbles: true }));
        })()`);
        await settle(100);
      };
      const readHelmW5 = async () =>
        await page.eval(`({
          val: document.querySelector('.bs-helm-input')?.value || '',
          err: !!document.querySelector('.bs-helm-error'),
          helm: document.querySelector('.bs-helm-string-code')?.textContent?.trim() || '',
          beads: document.querySelectorAll('.bs-helm-bead').length,
          cyclic: document.querySelector('.bs-helm-cyclic-btn')?.getAttribute('aria-checked') === 'true',
        })`);

      await setHelmSeqW5('cyclo(H-G-A)');
      const w5CycloHGA = await readHelmW5();
      await setHelmSeqW5('H-ALA-OH');
      const w5HAlaOh = await readHelmW5();
      await setHelmSeqW5('H-D-ALA-OH');
      const w5HDAlaOh = await readHelmW5();
      await setHelmSeqW5('PEPTIDE1{H.G.A}$$$$');
      const w5HelmHGA = await readHelmW5();
      await setHelmSeqW5('PEPTIDE1{H}$$$$');
      const w5HelmH = await readHelmW5();
      await setHelmSeqW5('ASp');
      const w5ASp = await readHelmW5();
      await setHelmSeqW5('c(1)YIQNC(1)');
      const w5Disulf = await readHelmW5();
      await setHelmSeqW5('H-RGD-NH2');
      const w5HRgd = await readHelmW5();
      await setHelmSeqW5('AC-NH2');
      const w5AcNh2 = await readHelmW5();
      await setHelmSeqW5('H-NH2');
      const w5HNh2 = await readHelmW5();
      await setHelmSeqW5('H-A-G');
      await page.clickSelector('.bs-helm-cyclic-btn');
      await settle(120);
      const w5CycHAG = await readHelmW5();
      await page.key('Escape');
      await settle(150);

      R.record(
        G,
        'HelmBuilderModal matches helm.rs on cyclo(H-G-A), H-ALA-OH, PEPTIDE1{H.G.A}, ASp, c(1)YIQNC(1), H-RGD-NH2 & H-A-G Cyclic toggle',
        !w5CycloHGA.err &&
          w5CycloHGA.helm === 'PEPTIDE1{H.G.A}$PEPTIDE1,PEPTIDE1,1:R1-3:R2$$$' &&
          w5CycloHGA.beads === 3 &&
          !w5HAlaOh.err &&
          w5HAlaOh.helm === 'PEPTIDE1{A}$$$$' &&
          w5HAlaOh.beads === 1 &&
          !w5HDAlaOh.err &&
          w5HDAlaOh.helm === 'PEPTIDE1{[dA]}$$$$' &&
          !w5HelmHGA.err &&
          w5HelmHGA.helm === 'PEPTIDE1{H.G.A}$$$$' &&
          !w5HelmH.err &&
          w5HelmH.helm === 'PEPTIDE1{H}$$$$' &&
          !w5ASp.err &&
          w5ASp.helm === 'PEPTIDE1{A.S.[dP]}$$$$' &&
          w5ASp.beads === 3 &&
          !w5Disulf.err &&
          !w5Disulf.cyclic &&
          w5Disulf.helm === 'PEPTIDE1{[dC].Y.I.Q.N.C}$PEPTIDE1,PEPTIDE1,1:R3-6:R3$$$' &&
          w5HRgd.err &&
          !w5AcNh2.err &&
          w5AcNh2.helm === 'PEPTIDE1{A.C.[am]}$$$$' &&
          !w5HNh2.err &&
          w5HNh2.helm === 'PEPTIDE1{H.[am]}$$$$' &&
          !w5CycHAG.err &&
          w5CycHAG.val === 'H-A-G' &&
          w5CycHAG.helm === 'PEPTIDE1{H.A.G}$PEPTIDE1,PEPTIDE1,1:R1-3:R2$$$',
        `cycloHGA="${w5CycloHGA.helm}" H-ALA-OH="${w5HAlaOh.helm}" ASp="${w5ASp.helm}" disulfCyc=${w5Disulf.cyclic} H-RGD-err=${w5HRgd.err} cycHAG="${w5CycHAG.val}"`,
      );

      // 8. W5-CLEAN-6: TlcPlateModal desktop Export SVG uses native save dialog, handles cancel honestly & passes output_path
      await page.clickSelector('.tool-rail button[aria-label="TLC Plate"]');
      await settle(180);
      await page.eval(`window.__mockState.nextDialogCancel = true;`);
      const nTlcExpCancel = await ipcLen();
      await page.eval(`Array.from(document.querySelectorAll('.bs-tlc-footer button')).find(b => /Export SVG/.test(b.textContent || ''))?.click(), true`);
      await settle(200);
      const tlcCancelLog = await ipcSince(nTlcExpCancel);
      const tlcCancelToast = await page.eval(`(document.querySelector('.bs-tlc-toast')?.textContent || '').trim()`);
      const nTlcExpOk = await ipcLen();
      await page.eval(`Array.from(document.querySelectorAll('.bs-tlc-footer button')).find(b => /Export SVG/.test(b.textContent || ''))?.click(), true`);
      await settle(220);
      const tlcOkLog = await ipcSince(nTlcExpOk);
      const tlcOkRenderCall = tlcOkLog.find((e) => e.cmd === 'chem_render_tlc_svg');
      const tlcOkStatus = await statusMsg();
      await page.key('Escape');
      await settle(150);
      R.record(
        G,
        'TlcPlateModal Export SVG uses native save dialog, cancels cleanly without toast & passes output_path',
        tlcCancelLog.some((e) => e.cmd === 'export_pick_save_path_dialog') &&
          !tlcCancelLog.some((e) => e.cmd === 'chem_render_tlc_svg') &&
          tlcCancelToast === '' &&
          Boolean(tlcOkRenderCall?.args?.plate?.output_path) &&
          /Saved TLC plate SVG to \/tmp\/mock-exports\/tlc_plate\.svg/.test(tlcOkStatus),
        `cancelRender=${tlcCancelLog.some((e) => e.cmd === 'chem_render_tlc_svg')} outPath="${tlcOkRenderCall?.args?.plate?.output_path || ''}" status="${tlcOkStatus}"`,
      );

      // 9. W5-CLEAN-6: AiAssistantDrawer open-from-untitled isolation (Study A chat does NOT bleed into Study B; Save migrates cleanly)
      page = await freshPage();
      page.phase = 'w5-clean-6-ai-isolation';
      await page.eval(`(() => {
        for (const k of Object.keys(localStorage)) {
          if (k.startsWith('bondsmith:ai-chat:v1:')) localStorage.removeItem(k);
        }
      })()`);
      await page.key('I', { modifiers: Shift | Meta });
      await settle(260);
      await page.eval(`Array.from(document.querySelectorAll('.ai-quick-actions .ai-chip')).find(el => el.textContent?.trim() === 'Rank Isomers (CASE)')?.click(), true`);
      await settle(340);
      const aiCountStudyA = await page.eval(`document.querySelectorAll('.ai-msg-assistant').length`);
      // Open Study B (Opened.chemz) via Cmd+O from untitled Study A (session:*)
      await page.key('o', { modifiers: Meta });
      await settle(360);
      const aiCountStudyB = await page.eval(`document.querySelectorAll('.ai-msg-assistant').length`);
      const aiStorageKeysAfterOpen = await page.eval(`Object.keys(localStorage).filter(k => k.startsWith('bondsmith:ai-chat:v1:')).length`);

      // Now verify genuine Save (Cmd+S) on untitled Study C migrates chat without wiping it
      page = await freshPage();
      page.phase = 'w5-clean-6-ai-save-migrate';
      await page.eval(`(() => {
        for (const k of Object.keys(localStorage)) {
          if (k.startsWith('bondsmith:ai-chat:v1:')) localStorage.removeItem(k);
        }
      })()`);
      await page.key('I', { modifiers: Shift | Meta });
      await settle(260);
      await page.eval(`Array.from(document.querySelectorAll('.ai-quick-actions .ai-chip')).find(el => el.textContent?.trim() === 'Rank Isomers (CASE)')?.click(), true`);
      await settle(340);
      const aiCountBeforeSave = await page.eval(`document.querySelectorAll('.ai-msg-assistant').length`);
      await page.key('s', { modifiers: Meta });
      await settle(340);
      const aiCountAfterSave = await page.eval(`document.querySelectorAll('.ai-msg-assistant').length`);
      const aiBadgeOpacity = await page.eval(`(() => {
        const b = document.querySelector('.study-tree .st-complete-badge');
        return b ? getComputedStyle(b).opacity : '';
      })()`);
      R.record(
        G,
        'AiAssistantDrawer isolates untitled Study A chat on Cmd+O Open, migrates on Cmd+S Save & StudyTree badges have opacity 1',
        aiCountStudyA >= 1 &&
          aiCountStudyB === 0 &&
          aiStorageKeysAfterOpen === 1 &&
          aiCountBeforeSave >= 1 &&
          aiCountAfterSave === aiCountBeforeSave &&
          aiBadgeOpacity === '1',
        `studyA=${aiCountStudyA} studyB=${aiCountStudyB} storageKeys=${aiStorageKeysAfterOpen} save=${aiCountBeforeSave}->${aiCountAfterSave} badgeOpacity=${aiBadgeOpacity}`,
      );
    }

    // -------------------------------------------------------------------------
    // 6g. BondSmith v1.1 Workflows: DFT-GIAO Boltzmann + DP4+, LC-HRMS/MS
    //     Adductomics (.mzML) & 25-Gate RDKit CASE Verification (zero skips)
    // -------------------------------------------------------------------------
    {
      const G = 'v1.1 Workbenches';
      page = await freshPage();
      page.phase = 'v1.1-dft-giao';
      await parkMouse();
      await blur();

      // 1. DftGiaoModal: open via Spectra toolbar trigger, generate ORCA 6 deck,
      //    save deck file, parse Boltzmann shifts, run DP4+ scoring & close cleanly
      await page.key('2', { modifiers: Meta });
      await settle(260);
      const hasDftBtn = await page.eval(`!!document.querySelector('[data-testid="open-dft-giao-btn"]')`);
      await page.clickSelector('[data-testid="open-dft-giao-btn"]');
      await settle(220);
      const dftOpen = await page.eval(`!!document.querySelector('.bs-giao-dialog')`);

      // Generate ORCA 6 input deck
      const nDeck = await ipcLen();
      await page.eval(`Array.from(document.querySelectorAll('.bs-giao-dialog button')).find(b => /Generate Deck from Active Structure/.test(b.textContent || ''))?.click(), true`);
      await settle(260);
      const deckLog = await ipcSince(nDeck);
      const deckText = await page.eval(`document.querySelector('.bs-giao-deck-pre')?.textContent || ''`);

      // Save generated deck file via native save path dialog + nmr_save_dft_deck_file
      const nSaveDeck = await ipcLen();
      await page.eval(`Array.from(document.querySelectorAll('.bs-giao-dialog button')).find(b => /^Save Deck/.test(b.textContent?.trim() || ''))?.click(), true`);
      await settle(240);
      const saveDeckLog = await ipcSince(nSaveDeck);

      // Switch to Tab 2: Parse & Boltzmann Overlay (with realistic ORCA 6 output + shortcut isolation check)
      await page.eval(`Array.from(document.querySelectorAll('.bs-giao-dialog [role="tab"]')).find(t => /Parse & Boltzmann/.test(t.textContent || ''))?.click(), true`);
      await settle(180);
      const realisticOrcaOut = [
        '                                 *****************',
        '                                 * O   R   C   A *',
        '                                 *****************',
        'Program Version 6.0.0',
        '',
        'FINAL SINGLE POINT ENERGY      -656.812450123456',
        'Final Gibbs free energy         ...   -656.76210012 Eh',
        '',
        'CHEMICAL SHIELDING SUMMARY (ppm)',
        '',
        '  Nucleus  Element    Isotropic     Anisotropy',
        '  -------  -------  ------------   ------------',
        '      0       C           12.640         98.200',
        '      1       C           45.820         72.100',
        '      2       H           24.480          4.100',
        '      3       H           28.050          3.500',
        '',
        '                             ****ORCA TERMINATED NORMALLY****',
      ].join('\n');
      await page.eval(`(() => {
        const ta = document.querySelector('.bs-giao-textarea');
        if (!ta) return false;
        ta.focus();
        const set = Object.getOwnPropertyDescriptor(HTMLTextAreaElement.prototype, 'value').set;
        set.call(ta, ${JSON.stringify(realisticOrcaOut)});
        ta.dispatchEvent(new Event('input', { bubbles: true }));
        return true;
      })()`);
      await settle(140);
      // Verify typing Delete / c / n inside modal textarea does NOT leak canvas shortcuts
      const nKeyIsoDft = await ipcLen();
      await page.key('c');
      await page.key('n');
      await page.key('Delete');
      await settle(120);
      const keyIsoDftLog = await ipcSince(nKeyIsoDft);
      const dftShortcutIsolated = !keyIsoDftLog.some(
        (e) => e.cmd === 'draw_apply_action' || e.cmd === 'draw_apply_edit',
      );
      // Re-apply clean realistic ORCA text after keystroke isolation probe
      await page.eval(`(() => {
        const ta = document.querySelector('.bs-giao-textarea');
        if (!ta) return false;
        const set = Object.getOwnPropertyDescriptor(HTMLTextAreaElement.prototype, 'value').set;
        set.call(ta, ${JSON.stringify(realisticOrcaOut)});
        ta.dispatchEvent(new Event('input', { bubbles: true }));
        return true;
      })()`);
      await settle(100);
      const nParse = await ipcLen();
      await page.eval(`Array.from(document.querySelectorAll('.bs-giao-dialog button')).find(b => /Parse & Boltzmann Average/.test(b.textContent || ''))?.click(), true`);
      await settle(280);
      const parseLog = await ipcSince(nParse);
      const boltzState = await page.eval(`({
        weights: document.querySelectorAll('.bs-giao-weight-row').length,
        shiftRows: document.querySelectorAll('.bs-giao-table tbody tr').length,
      })`);

      // Switch to Tab 3: DP4+ Diastereomer Referee, import raw shieldings, fill candidate 2 & score
      await page.eval(`Array.from(document.querySelectorAll('.bs-giao-dialog [role="tab"]')).find(t => /DP4\\+/.test(t.textContent || ''))?.click(), true`);
      await settle(180);
      await page.eval(`Array.from(document.querySelectorAll('.bs-giao-dialog button')).find(b => /Import Raw Shieldings/.test(b.textContent || ''))?.click(), true`);
      await settle(140);
      await page.eval(`(() => {
        const inputs = Array.from(document.querySelectorAll('.bs-giao-dialog .bs-giao-conf-item input.mono'));
        const set = Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set;
        if (inputs.length >= 4) {
          set.call(inputs[2], '24.9200, 24.9800, 28.4500, 29.8100');
          inputs[2].dispatchEvent(new Event('input', { bubbles: true }));
          set.call(inputs[3], '16.5000, 49.4000, 145.1000');
          inputs[3].dispatchEvent(new Event('input', { bubbles: true }));
        }
      })()`);
      await settle(140);
      const nDp4 = await ipcLen();
      await page.eval(`Array.from(document.querySelectorAll('.bs-giao-dialog button')).find(b => /Run DP4\\+ Probability Analysis/.test(b.textContent || ''))?.click(), true`);
      await settle(280);
      const dp4Log = await ipcSince(nDp4);
      const dp4State = await page.eval(`({
        winnerText: (document.querySelector('.bs-giao-dp4-winner')?.textContent || '').trim(),
        cards: document.querySelectorAll('.bs-giao-dp4-card').length,
        hasPct: /\\d+\\.\\d+%/.test(document.querySelector('.bs-giao-dp4-winner')?.textContent || ''),
      })`);

      // Switch back to Tab 2: verify 13C-on-1H mismatch is blocked (P1-2 guard), then switch to 1H & overlay cleanly
      await page.eval(`Array.from(document.querySelectorAll('.bs-giao-dialog [role="tab"]')).find(t => /Parse & Boltzmann/.test(t.textContent || ''))?.click(), true`);
      await settle(160);
      await page.eval(`Array.from(document.querySelectorAll('.bs-giao-dialog button')).find(b => /Overlay Simulated 1D Spectrum/.test(b.textContent || ''))?.click(), true`);
      await settle(180);
      const mismatchBlocked = await page.eval(`!!document.querySelector('.bs-giao-dialog')`);
      await page.eval(`(() => {
        const sel = document.querySelector('.bs-giao-dialog select[aria-label="Nucleus for simulated 1D overlay"]');
        if (!sel) return false;
        const set = Object.getOwnPropertyDescriptor(HTMLSelectElement.prototype, 'value').set;
        set.call(sel, '1H');
        sel.dispatchEvent(new Event('change', { bubbles: true }));
        return true;
      })()`);
      await settle(120);
      await page.eval(`Array.from(document.querySelectorAll('.bs-giao-dialog button')).find(b => /Overlay Simulated 1D Spectrum/.test(b.textContent || ''))?.click(), true`);
      await settle(260);
      const dftOverlayState = await page.eval(`({
        closed: !document.querySelector('.bs-giao-dialog'),
        hasEmptyCard: !!document.querySelector('.spectra-empty-card'),
        statusText: (document.querySelector('.statusbar-msg')?.textContent || document.querySelector('.status-bar')?.textContent || ''),
      })`);
      if (!dftOverlayState.closed) {
        await page.key('Escape');
        await settle(160);
      }

      R.record(
        G,
        'DftGiaoModal generates ORCA 6 deck, saves file, parses Boltzmann shifts, runs DP4+, guards 13C/1H mismatch, overlays 1D spectrum & isolates shortcuts',
        hasDftBtn &&
          dftOpen &&
          dftShortcutIsolated &&
          deckLog.some((e) => e.cmd === 'nmr_generate_dft_deck') &&
          /mPW1PW91/.test(deckText) &&
          /%eprnmr/.test(deckText) &&
          saveDeckLog.some((e) => e.cmd === 'export_pick_save_path_dialog') &&
          saveDeckLog.some((e) => e.cmd === 'nmr_save_dft_deck_file') &&
          parseLog.some((e) => e.cmd === 'nmr_parse_dft_boltzmann') &&
          boltzState.weights >= 1 &&
          boltzState.shiftRows >= 4 &&
          dp4Log.some((e) => e.cmd === 'nmr_score_dp4_plus') &&
          dp4State.cards >= 2 &&
          dp4State.hasPct &&
          mismatchBlocked &&
          dftOverlayState.closed &&
          !dftOverlayState.hasEmptyCard &&
          /DFT-GIAO/.test(dftOverlayState.statusText),
        `deckLen=${deckText.length} weights=${boltzState.weights} shifts=${boltzState.shiftRows} dp4="${dp4State.winnerText.slice(0, 48)}" mismatchBlocked=${mismatchBlocked} overlayClosed=${dftOverlayState.closed} emptyCard=${dftOverlayState.hasEmptyCard} iso=${dftShortcutIsolated}`,
      );

      // 2. AdductomicsModal: load .mzML, select dG-N7 + Cisplatin (verify C10H17N7O4Pt & 495.106),
      //    Insert on Canvas callback, screen .mzML panel & Plot EIC into rendered chromatogram panel
      page.phase = 'v1.1-adductomics';
      const nMzml = await ipcLen();
      await page.eval(`window.__mockEmit('bondsmith://open-files', ['/tmp/mock-hrms/cisplatin_dg_adducts.mzML'])`);
      await settle(260);
      const mzmlLog = await ipcSince(nMzml);

      const hasLoadMzmlBtn = await page.eval(`!!document.querySelector('[data-testid="load-mzml-btn"]')`);
      const hasAddBtn = await page.eval(`!!document.querySelector('[data-testid="open-adductomics-btn"]')`);
      await page.clickSelector('[data-testid="open-adductomics-btn"]');
      await settle(240);
      const addOpen = await page.eval(`!!document.querySelector('.bs-add-dialog')`);

      const nBuild = await ipcLen();
      await page.eval(`Array.from(document.querySelectorAll('.bs-add-dialog [aria-label="DNA and RNA nucleophiles"] button')).find(b => b.textContent?.trim() === 'dG-N7')?.click(), true`);
      await settle(120);
      await page.eval(`Array.from(document.querySelectorAll('.bs-add-dialog [aria-label="Probe and crosslinker electrophiles"] button')).find(b => /Cisplatin/.test(b.textContent || ''))?.click(), true`);
      await settle(280);
      const buildLog = await ipcSince(nBuild);
      const cisState = await page.eval(`(() => {
        const raw = document.querySelector('.bs-add-dialog')?.textContent || '';
        const norm = raw.replace(/[₀-₉]/g, (ch) => String(ch.charCodeAt(0) - 0x2080));
        return {
          hasFormula: /C10H17N7O4Pt/.test(norm),
          hasMz: /495\\.106/.test(norm),
        };
      })()`);

      // Test Insert on Canvas callback from Tab 1
      const nInsertAdduct = await ipcLen();
      await page.eval(`Array.from(document.querySelectorAll('.bs-add-dialog button')).find(b => b.textContent?.trim() === 'Insert on Canvas')?.click(), true`);
      await settle(260);
      const insertAdductLog = await ipcSince(nInsertAdduct);
      const insertAdductClosed = !(await page.eval(`!!document.querySelector('.bs-add-dialog')`));

      // Return to Spectra mode, reopen AdductomicsModal, screen .mzML & click Plot EIC
      await page.key('2', { modifiers: Meta });
      await settle(240);
      await page.clickSelector('[data-testid="open-adductomics-btn"]');
      await settle(220);
      await page.eval(`Array.from(document.querySelectorAll('.bs-add-dialog [role="tab"]')).find(t => /Screen \\.mzML/.test(t.textContent || ''))?.click(), true`);
      await settle(180);
      const mzmlLoadedBadge = await page.eval(`/\\.mzML Loaded/.test(document.querySelector('.bs-add-mzml-bar')?.textContent || '')`);
      const nScreen = await ipcLen();
      await page.eval(`Array.from(document.querySelectorAll('.bs-add-dialog button')).find(b => b.textContent?.trim() === 'Screen Active .mzML')?.click(), true`);
      await settle(300);
      const screenLog = await ipcSince(nScreen);
      const screenState = await page.eval(`({
        hitRows: document.querySelectorAll('.bs-add-dialog .bs-add-table tbody tr').length,
        hasTier1: /Tier 1 Confirmed/.test(document.querySelector('.bs-add-dialog .bs-add-table')?.textContent || ''),
      })`);

      const nEic = await ipcLen();
      await page.eval(`Array.from(document.querySelectorAll('.bs-add-dialog .bs-add-table button')).find(b => b.textContent?.trim() === 'Plot EIC')?.click(), true`);
      await settle(280);
      const eicLog = await ipcSince(nEic);
      const eicPanelState = await page.eval(`(() => {
        const panel = document.querySelector('[data-testid="eic-chromatogram-panel"]');
        const poly = panel?.querySelector('polyline.bs-eic-trace');
        const txt = panel?.textContent || '';
        return {
          closed: !document.querySelector('.bs-add-dialog'),
          hasPanel: !!panel,
          hasTracePoints: Boolean(poly && (poly.getAttribute('points') || '').trim().split(/\\s+/).length >= 5),
          hasApexAndArea: /Apex RT/.test(txt) && /Area/.test(txt),
        };
      })()`);
      await page.eval(`document.querySelector('[data-testid="eic-chromatogram-panel"] button[aria-label="Close EIC chromatogram"]')?.click(), true`);
      await settle(140);
      const eicClosed = !(await page.eval(`!!document.querySelector('[data-testid="eic-chromatogram-panel"]')`));

      R.record(
        G,
        'AdductomicsModal computes Cisplatin + dG-N7, inserts on canvas, screens .mzML & plots EIC chromatogram panel',
        mzmlLog.some((e) => e.cmd === 'ms_load_mzml') &&
          hasLoadMzmlBtn &&
          hasAddBtn &&
          addOpen &&
          buildLog.some((e) => e.cmd === 'ms_build_covalent_adduct') &&
          cisState.hasFormula &&
          cisState.hasMz &&
          insertAdductLog.some((e) => e.cmd === 'draw_apply_edit') &&
          insertAdductClosed &&
          mzmlLoadedBadge &&
          screenLog.some((e) => e.cmd === 'ms_screen_mzml_adducts') &&
          screenState.hitRows >= 2 &&
          screenState.hasTier1 &&
          eicLog.some((e) => e.cmd === 'ms_extract_eic') &&
          eicPanelState.closed &&
          eicPanelState.hasPanel &&
          eicPanelState.hasTracePoints &&
          eicPanelState.hasApexAndArea &&
          eicClosed,
        `formula=${cisState.hasFormula} insert=${insertAdductClosed} hits=${screenState.hitRows} eicPanel=${eicPanelState.hasPanel} trace=${eicPanelState.hasTracePoints} eicClosed=${eicClosed}`,
      );

      // 3. CaseVerificationModal: verify shortcut isolation, no canvas esi_m_plus_h injection,
      //    Cmd+S save persistence, Go to ppm, Highlight atom & Load onto Canvas callbacks
      page.phase = 'v1.1-case-25-gates';
      const hasCaseBtn = await page.eval(`!!document.querySelector('[data-testid="open-case-verify-btn"]')`);
      await page.clickSelector('[data-testid="open-case-verify-btn"]');
      await settle(240);
      const caseOpen = await page.eval(`!!document.querySelector('.bs-cv-dialog')`);

      await page.eval(`Array.from(document.querySelectorAll('.bs-cv-dialog button')).find(b => b.textContent?.trim() === 'Add candidate')?.click(), true`);
      await settle(140);
      // Verify typing c / n / Delete inside candidate name input does not fire canvas edits
      await page.eval(`document.querySelector('.bs-cv-dialog input[aria-label="Name of candidate 2"]')?.focus(), true`);
      const nKeyIsoCase = await ipcLen();
      await page.key('c');
      await page.key('n');
      await page.key('Delete');
      await settle(120);
      const keyIsoCaseLog = await ipcSince(nKeyIsoCase);
      const caseShortcutIsolated = !keyIsoCaseLog.some(
        (e) => e.cmd === 'draw_apply_action' || e.cmd === 'draw_apply_edit',
      );

      await page.eval(`(() => {
        const set = Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set;
        const nameInp = document.querySelector('.bs-cv-dialog input[aria-label="Name of candidate 2"]');
        const smiInp = document.querySelector('.bs-cv-dialog input[aria-label="SMILES of candidate 2"]');
        if (nameInp) {
          set.call(nameInp, 'Meta-Acetoxy Isomer');
          nameInp.dispatchEvent(new Event('input', { bubbles: true }));
        }
        if (smiInp) {
          set.call(smiInp, 'CC(=O)Oc1cccc(c1)C(=O)O');
          smiInp.dispatchEvent(new Event('input', { bubbles: true }));
        }
      })()`);
      await settle(140);

      const nVerify = await ipcLen();
      await page.eval(`Array.from(document.querySelectorAll('.bs-cv-dialog button')).find(b => /Run 25-Gate Verification/.test(b.textContent || ''))?.click(), true`);
      await settle(320);
      const verifyLog = await ipcSince(nVerify);
      const verifyEntry = verifyLog.find((e) => e.cmd === 'ai_verify_structure_25_gates');
      const noInjectedCanvasHrms = verifyEntry?.args?.req?.observed?.observed_hrms_mh === null;
      const cvRanked = await page.eval(`(() => {
        const cards = document.querySelectorAll('.bs-cv-dialog .bs-cv-card');
        const gates = document.querySelectorAll('.bs-cv-dialog .bs-cv-matrix .bs-cv-gate');
        const scoreCells = Array.from(document.querySelectorAll('.bs-cv-dialog .bs-cv-card .bs-cv-scores > div')).map(d => ({
          dt: d.querySelector('dt')?.textContent?.trim() || '',
          dd: d.querySelector('dd')?.textContent?.trim() || '',
        }));
        const hrmsCell = scoreCells.find(c => c.dt === 'HRMS');
        return {
          cardCount: cards.length,
          gateCount: gates.length,
          hasPassText: /25\\/25 gates passed/.test(cards[0]?.textContent || ''),
          hrmsDd: hrmsCell?.dd || '',
          hrmsScored: Boolean(hrmsCell && /^\\d+\\.\\d{2}/.test(hrmsCell.dd) && /ppm/i.test(hrmsCell.dd)),
        };
      })()`);

      // Verify Cmd+S Save preserves CaseVerificationModal candidates & results
      await page.key('Escape');
      await settle(160);
      await page.key('s', { modifiers: Meta });
      await settle(280);
      await page.clickSelector('[data-testid="open-case-verify-btn"]');
      await settle(220);
      const preservedAfterSave = await page.eval(`document.querySelectorAll('.bs-cv-dialog .bs-cv-card').length`);

      // Switch to Evidence & Audit tab, verify citations & test Go to ppm callback
      await page.eval(`Array.from(document.querySelectorAll('.bs-cv-dialog [role="tab"]')).find(t => /Evidence & Audit/.test(t.textContent || ''))?.click(), true`);
      await settle(180);
      const cvEvidence = await page.eval(`({
        citations: document.querySelectorAll('.bs-cv-dialog .bs-cv-citation').length,
        hasHrmsCit: /HRMS/.test(document.querySelector('.bs-cv-dialog .bs-cv-panel')?.textContent || ''),
      })`);
      await page.eval(`Array.from(document.querySelectorAll('.bs-cv-dialog .bs-cv-jump')).find(b => /^Go to 7\\.22 ppm$/.test(b.textContent?.trim() || ''))?.click(), true`);
      await settle(200);
      const goToPpmClosed = !(await page.eval(`!!document.querySelector('.bs-cv-dialog')`));

      // Reopen CaseVerificationModal -> Evidence tab -> Highlight a_1 on active candidate
      await page.clickSelector('[data-testid="open-case-verify-btn"]');
      await settle(200);
      await page.eval(`Array.from(document.querySelectorAll('.bs-cv-dialog [role="tab"]')).find(t => /Evidence & Audit/.test(t.textContent || ''))?.click(), true`);
      await settle(160);
      await page.eval(`Array.from(document.querySelectorAll('.bs-cv-dialog .bs-cv-jump')).find(b => b.textContent?.trim() === 'Highlight a_1')?.click(), true`);
      await settle(220);
      const highlightAtomClosed = !(await page.eval(`!!document.querySelector('.bs-cv-dialog')`));

      // Reopen CaseVerificationModal via Spectra/Assign -> Ranked Candidates -> Load onto Canvas on candidate 2
      await page.key('2', { modifiers: Meta });
      await settle(220);
      await page.clickSelector('[data-testid="open-case-verify-btn"]');
      await settle(200);
      await page.eval(`Array.from(document.querySelectorAll('.bs-cv-dialog [role="tab"]')).find(t => /Ranked Candidates/.test(t.textContent || ''))?.click(), true`);
      await settle(160);
      const nLoadCand = await ipcLen();
      await page.eval(`Array.from(document.querySelectorAll('.bs-cv-dialog button')).filter(b => b.textContent?.trim() === 'Load onto Canvas')[1]?.click(), true`);
      await settle(260);
      const loadCandLog = await ipcSince(nLoadCand);
      const loadCandClosed = !(await page.eval(`!!document.querySelector('.bs-cv-dialog')`));

      R.record(
        G,
        'CaseVerificationModal avoids HRMS injection, persists across Cmd+S, supports Go to ppm, Highlight atom, Load onto Canvas & isolates shortcuts',
        hasCaseBtn &&
          caseOpen &&
          caseShortcutIsolated &&
          noInjectedCanvasHrms &&
          cvRanked.cardCount >= 2 &&
          cvRanked.gateCount === 25 &&
          cvRanked.hasPassText &&
          cvRanked.hrmsScored &&
          preservedAfterSave >= 2 &&
          cvEvidence.citations >= 2 &&
          cvEvidence.hasHrmsCit &&
          goToPpmClosed &&
          highlightAtomClosed &&
          loadCandLog.some((e) => e.cmd === 'draw_load_smiles') &&
          loadCandClosed,
        `cards=${cvRanked.cardCount} gates=${cvRanked.gateCount} noInject=${noInjectedCanvasHrms} afterSave=${preservedAfterSave} ppm=${goToPpmClosed} atom=${highlightAtomClosed} load=${loadCandClosed} iso=${caseShortcutIsolated}`,
      );

      // 4. 1D Assign Mode: verify .bs-v11-assign-bar stacks strictly ABOVE .assign-workbench
      //    with zero horizontal crushing and zero floating .tool-options click interception even when 2D spectrum is loaded
      page.phase = 'v1.1-assign-bar-layout';
      await page.key('3', { modifiers: Meta });
      await settle(280);
      const assignGeom = await page.eval(`(() => {
        const bar = document.querySelector('.bs-v11-assign-bar')?.getBoundingClientRect();
        const wb = document.querySelector('.assign-workbench')?.getBoundingClientRect();
        const floating = document.querySelector('.viewport-column > .tool-options');
        return {
          hasBar: !!bar,
          hasWb: !!wb,
          barW: bar ? Math.round(bar.width) : 0,
          barH: bar ? Math.round(bar.height) : 0,
          barBottom: bar ? Math.round(bar.bottom) : 0,
          wbTop: wb ? Math.round(wb.top) : 0,
          wbW: wb ? Math.round(wb.width) : 0,
          hasFloating: !!floating,
        };
      })()`);

      // Load a 2D spectrum in Spectra mode, then return to 1D Assign mode and confirm merged 1D/2D bar with zero overlap
      await page.key('2', { modifiers: Meta });
      await settle(220);
      await page.eval(`Array.from(document.querySelectorAll('.tool-options .tool-option')).find(b => b.textContent?.trim() === 'Load 2D NMR')?.click(), true`);
      await settle(280);
      await page.key('3', { modifiers: Meta });
      await settle(240);
      await page.eval(`Array.from(document.querySelectorAll('.tool-options .tool-option')).find(b => b.textContent?.trim() === '1D Assign')?.click(), true`);
      await settle(240);
      const assignWith2D = await page.eval(`(() => {
        const bar = document.querySelector('.bs-v11-assign-bar')?.getBoundingClientRect();
        const wb = document.querySelector('.assign-workbench')?.getBoundingClientRect();
        const floating = document.querySelector('.viewport-column > .tool-options');
        const hasMerged2D = Array.from(document.querySelectorAll('.bs-v11-assign-bar button')).some(b => /2D Assign/.test(b.textContent || ''));
        return {
          barW: bar ? Math.round(bar.width) : 0,
          barH: bar ? Math.round(bar.height) : 0,
          barBottom: bar ? Math.round(bar.bottom) : 0,
          wbTop: wb ? Math.round(wb.top) : 0,
          hasFloating: !!floating,
          hasMerged2D,
        };
      })()`);
      // Real pointer click on 25-Gate CASE inside .bs-v11-assign-bar proves zero toolbar click interception
      await page.clickSelector('.bs-v11-assign-bar [data-testid="open-case-verify-btn"]');
      await settle(220);
      const openedFromAssignBar = await page.eval(`!!document.querySelector('.bs-cv-dialog')`);
      if (openedFromAssignBar) {
        await page.key('Escape');
        await settle(160);
      }

      R.record(
        G,
        '1D Assign mode .bs-v11-assign-bar stacks horizontally above AssignWorkbench with zero crushing or toolbar interception',
        assignGeom.hasBar &&
          assignGeom.hasWb &&
          assignGeom.barW > 500 &&
          assignGeom.barH >= 24 &&
          assignGeom.barH < 80 &&
          assignGeom.barBottom <= assignGeom.wbTop + 2 &&
          assignGeom.wbW > 500 &&
          !assignGeom.hasFloating &&
          assignWith2D.barW > 500 &&
          assignWith2D.barH < 80 &&
          assignWith2D.barBottom <= assignWith2D.wbTop + 2 &&
          !assignWith2D.hasFloating &&
          assignWith2D.hasMerged2D &&
          openedFromAssignBar,
        `bar=${assignGeom.barW}x${assignGeom.barH} bottom=${assignGeom.barBottom}<=top=${assignGeom.wbTop} wbW=${assignGeom.wbW} with2D=${assignWith2D.barW}x${assignWith2D.barH} merged2D=${assignWith2D.hasMerged2D} float=${assignWith2D.hasFloating} clickOpen=${openedFromAssignBar}`,
      );

      // 5. CommandPalette discovers & launches all 3 new v1.1 modals cleanly
      page.phase = 'v1.1-palette';
      const openFromPalette = async (query, modalSel) => {
        await parkMouse();
        await blur();
        await page.key('k', { modifiers: Meta });
        await settle(150);
        await page.eval(`(() => {
          const inp = document.querySelector('.palette-input');
          if (!inp) return;
          const set = Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set;
          set.call(inp, ${JSON.stringify(query)});
          inp.dispatchEvent(new Event('input', { bubbles: true }));
        })()`);
        await settle(140);
        const topText = await page.eval(`document.querySelector('.palette-row')?.textContent?.trim() || ''`);
        await page.key('Enter');
        await settle(220);
        const opened = await page.eval(`!!document.querySelector(${JSON.stringify(modalSel)})`);
        if (opened) {
          await page.key('Escape');
          await settle(160);
        }
        return { topText, opened };
      };
      const palDft = await openFromPalette('DFT-GIAO', '.bs-giao-dialog');
      const palAdd = await openFromPalette('Adductomics', '.bs-add-dialog');
      const palCase = await openFromPalette('25-Gate RDKit CASE', '.bs-cv-dialog');
      R.record(
        G,
        'CommandPalette discovers & opens DFT-GIAO, Adductomics, and 25-Gate CASE modals cleanly',
        palDft.opened &&
          /DFT-GIAO Boltzmann NMR & DP4\+/.test(palDft.topText) &&
          palAdd.opened &&
          /LC-HRMS\/MS Adductomics/.test(palAdd.topText) &&
          palCase.opened &&
          /25-Gate RDKit CASE Verification/.test(palCase.topText),
        `dft=${palDft.opened} add=${palAdd.opened} case=${palCase.opened}`,
      );
    }
  }

  } // end if (!ONLY_SWEEP)

  // =============================================================================
  // 7. Dead-button sweep (each visible button on a fresh isolated page, parallelized)
  // =============================================================================
  if (!QUICK) {
    const modeTabMatchers = { draw: 'Draw', spectra: 'Spectra', assign: 'Assign' };
    const collectButtonMeta = `(() => Array.from(document.querySelectorAll('button')).filter(b => {
      const r = b.getBoundingClientRect();
      return r.width > 0 && r.height > 0;
    }).map((b, i) => {
      const label = (b.getAttribute('aria-label') || b.title || b.textContent || '').trim().replace(/\\s+/g, ' ').slice(0, 48);
      const skip = b.matches('.mode-tab.is-active, .rail-btn.is-active, .style-option.is-active, .choice-btn.is-active, [aria-pressed="true"], [aria-checked="true"]') ||
        (b.closest('.inspector-stack-bar') && b.nextElementSibling?.matches('button[aria-label^="Hide "][aria-pressed="true"]') && !b.parentElement?.querySelector(':scope > button[aria-label^="Remove "]')) ||
        (b.disabled && b.matches('.study-tree .compound-action.danger'));
      return { index: i, label, skip: Boolean(skip) };
    }))()`;

    async function waitForModeAndPark(p, modeKey, modeName) {
      await p.key(modeKey, { modifiers: Meta });
      await p.waitFor(`(document.querySelector('.mode-tab.is-active')?.textContent || '').includes(${JSON.stringify(modeName)})`, 5000, 15);
      await p.eval(`new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r)))`);
      const tb = await p.eval(`window.__e2e.rect('.study-breadcrumb') || window.__e2e.rect('.titlebar')`);
      if (tb) await p.mouse('mouseMoved', tb.x + 4, tb.y + tb.h / 2);
      await sleep(120);
    }

    for (const mode of ['draw', 'spectra', 'assign']) {
      const modeKey = { draw: '1', spectra: '2', assign: '3' }[mode];
      const modeName = modeTabMatchers[mode];
      page = await freshPage();
      page.phase = `sweep-${mode}`;
      await waitForModeAndPark(page, modeKey, modeName);
      const buttonMeta = await page.eval(collectButtonMeta);
      const dead = [];
      const idempotent = buttonMeta.filter((b) => b.skip).map((b) => b.label);
      const queue = buttonMeta.filter((b) => !b.skip);
      let cursor = 0;

      const workerCount = Math.min(SWEEP_WORKERS, Math.max(1, queue.length));
      await Promise.all(
        Array.from({ length: workerCount }, async () => {
          const wp = await chrome.newIsolatedPage();
          await wp.init({ viewport: { width: 1440, height: 900 }, deviceScaleFactor: 1 });
          await wp.send('Emulation.setEmulatedMedia', { features: [{ name: 'prefers-color-scheme', value: 'light' }] });
          await wp.addInitScript(MOCK);
          await wp.addInitScript(HELPERS);
          await wp.addInitScript(`try { localStorage.clear(); sessionStorage.clear(); } catch {}`);
          wp.phase = `sweep-${mode}`;
          try {
            while (true) {
              const idx = cursor++;
              if (idx >= queue.length) break;
              const item = queue[idx];
              await wp.goto(server.origin + '/');
              await wp.waitFor(`document.querySelector('.titlebar') && window.__ipcLog.some(e => e.cmd === 'draw_get_scene_binary')`, 10000, 15);
              await waitForModeAndPark(wp, modeKey, modeName);
              const target = await wp.eval(`(() => {
                const bs = Array.from(document.querySelectorAll('button')).filter(b => { const r = b.getBoundingClientRect(); return r.width > 0 && r.height > 0; });
                const b = bs[${item.index}];
                if (!b) return null;
                if (b.matches('.mode-tab.is-active, .rail-btn.is-active, .style-option.is-active, .choice-btn.is-active, [aria-pressed="true"], [aria-checked="true"]') ||
                    (b.closest('.inspector-stack-bar') && b.nextElementSibling?.matches('button[aria-label^="Hide "][aria-pressed="true"]') && !b.parentElement?.querySelector(':scope > button[aria-label^="Remove "]')) ||
                    (b.disabled && b.matches('.study-tree .compound-action.danger'))) {
                  return { skip: (b.getAttribute('aria-label') || b.title || b.textContent || '').trim().replace(/\\s+/g, ' ').slice(0, 48) };
                }
                b.id ||= 'e2e-btn-${item.index}';
                window.__mut = 0;
                new MutationObserver(m => { window.__mut += m.filter(x => !(x.target.closest && x.target.closest('.hz-telemetry'))).length; })
                  .observe(document.body, {subtree: true, childList: true, attributes: true, characterData: true});
                window.__ipc0 = window.__ipcLog.length;
                window.__cv0 = window.__e2e.canvasStats()?.hash;
                return { label: (b.getAttribute('aria-label') || b.title || b.textContent || '').trim().replace(/\\s+/g, ' ').slice(0, 48), btnId: b.id };
              })()`);
              if (target === null) continue;
              if (target.skip) {
                idempotent.push(target.skip);
                continue;
              }
              await wp.clickSelector(`#${target.btnId}`);
              // Poll every 20ms up to 400ms so alive buttons finish immediately while dead buttons still get the full 400ms grace window.
              const alive = await wp.waitFor(
                `(window.__mut > 0 || (window.__ipcLog.length - window.__ipc0) > 0 || window.__e2e.canvasStats()?.hash !== window.__cv0)`,
                400,
                20,
              );
              if (!alive) dead.push(target.label);
              for (const c of await wp.eval('window.__ipcUnmocked').catch(() => [])) allUnmocked.add(c);
            }
          } finally {
            allErrors.push(...wp.errors.map((e) => ({ ...e, phase: wp.phase })));
            await wp.close();
          }
        }),
      );
      R.record(
        'Dead buttons',
        `${mode}: ${buttonMeta.length} visible buttons each produce DOM/IPC/canvas effect`,
        dead.length === 0,
        (dead.length ? `dead: ${dead.join(' ; ')}` : `${buttonMeta.length - idempotent.length} alive`)
          + (idempotent.length ? ` · already-active (skipped): ${idempotent.join(' ; ')}` : ''),
      );
    }
  } else {
    R.record('Dead buttons', 'Per-button reload sweep', null, 'skipped (--quick)');
  }
} catch (err) {
  R.record('Harness', 'Uncaught harness error', false, err.stack || String(err));
} finally {
  if (page) allErrors.push(...page.errors.map((e) => ({ ...e, phase: page.phase })));
  // Headless Chrome auto-requests /favicon.ico; the Tauri webview never does. Not an app defect.
  const isFavicon = (t) => /\/favicon\.ico/.test(t);
  for (let i = allErrors.length - 1; i >= 0; i--) if (isFavicon(allErrors[i].text)) allErrors.splice(i, 1);
  for (let i = server.misses.length - 1; i >= 0; i--) if (isFavicon(server.misses[i])) server.misses.splice(i, 1);
  if (page) for (const c of await page.eval('window.__ipcUnmocked').catch(() => [])) allUnmocked.add(c);
  const unmocked = [...allUnmocked];
  R.record('Errors', '0 console errors + 0 uncaught page errors across run', allErrors.length === 0,
    allErrors.length ? [...new Set(allErrors.map((e) => `[${e.phase}] ${e.source}: ${e.text}`))].slice(0, 8).join(' ; ') : '0');
  R.record('Errors', '0 asset 404s from dist server', server.misses.length === 0, server.misses.join(', ') || '0');
  R.record('Errors', 'No IPC command outside the mock surface (all pages)', unmocked.length === 0, unmocked.join(', ') || '0');
  await chrome.close();
  await server.close();
  const meta = { Dist: DIST, Bundle: bundleSha, Chrome: chrome.version.product, Run: new Date().toISOString() };
  writeFileSync(join(OUT, 'desktop_e2e_report.md'), R.toMarkdown(meta));
  writeFileSync(join(OUT, 'desktop_e2e_report.json'), JSON.stringify({ meta, rows: R.rows, errors: allErrors }, null, 2));
  const c = R.summary();
  console.log(`\n${c.PASS} pass · ${c.FAIL} fail · ${c.SKIP} skip  →  ${join(OUT, 'desktop_e2e_report.md')}`);
  process.exit(c.FAIL ? 1 : 0);
}
