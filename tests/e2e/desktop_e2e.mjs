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

const MOCK = readFileSync(join(HERE, 'lib/tauri_mock.js'), 'utf8');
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
const READ_ONLY = /^(get_runtime_status|list_dev_bmrb_fixtures|study_state|draw_get_scene_binary|draw_get_scene_json|draw_preview_edit|draw_refresh_properties|scheme_list_templates|drag_phase_frame|ai_detect_providers|mcp_get_hub_info|app_check_update|plugin:event\|.*)$/;
let page;

async function freshPage({ clearStorage = true } = {}) {
  if (page) {
    allErrors.push(...page.errors.map((e) => ({ ...e, phase: page.phase })));
    for (const c of await page.eval('window.__ipcUnmocked').catch(() => [])) allUnmocked.add(c);
    await page.close();
  }
  page = await chrome.newPage();
  await page.init({ viewport: { width: 1440, height: 900 }, deviceScaleFactor: 1 });
  await page.send('Emulation.setEmulatedMedia', { features: [{ name: 'prefers-color-scheme', value: 'light' }] });
  await page.addInitScript(MOCK);
  await page.addInitScript(HELPERS);
  if (clearStorage) {
    await page.addInitScript(`try { if (!sessionStorage.getItem('e2e-clean')) { localStorage.clear(); sessionStorage.setItem('e2e-clean', '1'); } } catch {}`);
  }
  await page.goto(server.origin + '/');
  await page.waitFor(`document.querySelector('.titlebar') && window.__ipcLog.some(e => e.cmd === 'draw_get_scene_binary')`, 10000);
  await settle(250);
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
  return page.eval(`document.querySelector('.status-bar .status-badge')?.textContent.trim() || ''`);
}

try {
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
  // Assign-mode buttons route back
  await page.key('3', { modifiers: Meta });
  await settle(200);
  const assignBtns = await page.eval(`Array.from(document.querySelectorAll('.secondary-btn')).map(b=>b.textContent.trim())`);
  R.record('Modes', 'Assign preview renders', assignBtns.length >= 2, assignBtns.join(' / '));
  writeFileSync(join(OUT, 'desktop_assign.png'), await page.screenshot());
  await page.clickSelector('.secondary-btn');
  await settle(200);
  R.record('Modes', 'Assign → "switch to Draw" button', (await activeModeText()).includes('Draw'));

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
  // Title-bar Print pill (find dynamically by text/aria-label so adding a Theme pill does not shift indices)
  const printPillSel = await page.eval(`(() => {
    const b = Array.from(document.querySelectorAll('.titlebar-right button')).find(el => /print/i.test((el.getAttribute('aria-label')||'') + ' ' + (el.title||'') + ' ' + el.textContent));
    if (!b) return null;
    b.id ||= 'e2e-print-pill';
    return '#' + b.id;
  })()`);
  if (printPillSel) {
    await page.clickSelector(printPillSel);
    await settle(200);
    R.record('Theme', 'Title-bar "Print" pill toggles lock', await page.eval(`!!document.querySelector('.print-lock-badge')`));
    await page.clickSelector(printPillSel);
    await settle(200);
  } else {
    R.record('Theme', 'Title-bar "Print" pill toggles lock', false, 'Print pill not found in .titlebar-right');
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

  const emptyXY = cal ? cal.toScreen([geom.atoms.a_9[0] - 40, geom.atoms.a_9[1] + 30]) : null;
  for (let i = 0; i < rails.length; i++) {
    const { label } = rails[i];
    const n0 = await ipcLen();
    await page.clickSelector(`.tool-rail .rail-btn:nth-child(${i + 1})`);
    await settle(200);
    const pressed = await page.eval(`document.querySelector('.tool-rail .rail-btn:nth-child(${i + 1})').getAttribute('aria-pressed')`);
    const clickLog = await ipcSince(n0);
    if (/clean/i.test(label)) {
      const ok = clickLog.some((e) => e.cmd === 'draw_apply_action' && e.args.action === 'structure.cleanup_2d');
      R.record('Draw rail', `${label}: click dispatches structure.cleanup_2d`, ok, fmtIpc(clickLog));
      continue;
    }
    R.record('Draw rail', `${label}: click → active (aria-pressed)`, pressed === 'true', `aria-pressed=${pressed}`);
    if (!cal) continue;
    if (/text|label/i.test(label)) {
      // Text tool opens an inline label <input> on click (mutation happens on Enter, tested below).
      await page.click(...atomXY);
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
      await page.clickSelector(`.tool-rail .rail-btn:nth-child(${idx + 1})`);
      await settle(120);
      return true;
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

    // Delete compound 2 (NOT compound 1!) so Aspirin stays active for Styles and Copy tests
    const nDel = await ipcLen();
    const deleteBtnFound = await page.eval(`(() => {
      const dels = Array.from(document.querySelectorAll('.study-tree button, [aria-label*="tudy"] button')).filter(b => /delete|remove|×/i.test((b.getAttribute('aria-label')||'') + ' ' + (b.title||'')));
      const del = dels.find(b => /Compound 2/i.test((b.getAttribute('aria-label')||'') + ' ' + (b.title||''))) || dels[dels.length - 1];
      if (!del) return false;
      del.click();
      return true;
    })()`);
    if (deleteBtnFound) {
      await settle(250);
      const delLog = await ipcSince(nDel);
      R.record('Study', 'Study Tree delete button → compound_delete(cmpd_002)', delLog.some((e) => e.cmd === 'compound_delete' && e.args.id === 'cmpd_002'), fmtIpc(delLog.filter((e) => e.cmd === 'compound_delete')));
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

    // 4. Insert Publication Scheme template ("Photoredox C–H")
    const tplCount = await page.eval(`document.querySelectorAll('.template-list .template-option').length`);
    R.record('v0.2 Scheme', 'Insert Publication Scheme lists 3 templates', tplCount >= 3, `${tplCount} templates`);
    const nTpl = await ipcLen();
    const clickedTpl = await page.eval(`(() => {
      const btn = Array.from(document.querySelectorAll('.template-list .template-option'))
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
  // 4. Journal style switching (5 canonical styles)
  // =============================================================================
  page.phase = 'styles';
  await parkMouse();
  const styleNames = await page.eval(`window.__e2e.text('.style-option .style-option-name')`);
  R.record('Styles', '5 canonical styles listed', styleNames.length === 5, styleNames.join(' · '));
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
    const n = await ipcLen();
    await page.clickSelector(`.style-list .style-option:nth-child(${idx + 1})`);
    await settle(300);
    const log = await ipcSince(n);
    const set = log.find((e) => e.cmd === 'draw_set_style');
    const fetched = log.find((e) => e.cmd === 'draw_get_scene_binary');
    const active = await page.eval(`document.querySelector('.style-option.is-active .style-option-name')?.textContent || ''`);
    const s = await stats();
    R.record('Styles', `${styleNames[idx]} → draw_set_style(${id}) + scene refetch + active`, set?.args.styleId === id && fetched?.args.styleId === id && re.test(active),
      `set=${set?.args.styleId} fetch=${fetched?.args.styleId} active="${active}"`);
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
  // SMILES submit + study tree
  {
    const n = await ipcLen();
    await page.eval(`(() => { const i = document.querySelector('.smiles-form .mono-input'); const set = Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set; set.call(i, 'CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O'); i.dispatchEvent(new Event('input', {bubbles: true})); })()`);
    await page.clickSelector('.smiles-form button[type=submit]');
    await settle(300);
    const log = await ipcSince(n);
    R.record('Draw', 'SMILES submit → draw_load_smiles + scene refetch', log.some((e) => e.cmd === 'draw_load_smiles') && log.some((e) => e.cmd === 'draw_get_scene_binary'), fmtIpc(log));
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
      const btn = Array.from(document.querySelectorAll('.template-list .template-option'))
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

    // 3. Assistant tab: click Quick Action chip -> ai_chat IPC + tool pill + canvas refresh
    const nChat = await ipcLen();
    const clickedChip = await page.clickSelector('.ai-quick-actions .ai-chip');
    await settle(380);
    const chatLog = await ipcSince(nChat);
    const chatHit = chatLog.find((e) => e.cmd === 'ai_chat');
    const toolPill = await page.eval(`document.querySelector('.ai-tool-pill')?.textContent?.trim() || ''`);
    const refreshed = chatLog.some((e) => e.cmd === 'draw_get_scene_binary');
    R.record('v0.2 AI/MCP', 'Assistant quick action chip → ai_chat + tool pill + canvas refresh',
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
  // 7. Dead-button sweep (each visible button on a fresh page)
  // =============================================================================
  if (!QUICK) {
    for (const mode of ['draw', 'spectra', 'assign']) {
      page = await freshPage();
      page.phase = `sweep-${mode}`;
      const modeKey = { draw: '1', spectra: '2', assign: '3' }[mode];
      await page.key(modeKey, { modifiers: Meta });
      await settle(400);
      const buttons = await page.eval(`Array.from(document.querySelectorAll('button')).filter(b => { const r = b.getBoundingClientRect(); return r.width > 0 && r.height > 0; })
        .map((b, i) => (b.getAttribute('aria-label') || b.title || b.textContent || '').trim().replace(/\\s+/g, ' ').slice(0, 48))`);
      const dead = [];
      const idempotent = []; // already-active selectors (re-selecting is a correct no-op)
      for (let i = 0; i < buttons.length; i++) {
        page = await freshPage();
        page.phase = `sweep-${mode}`;
        await page.key(modeKey, { modifiers: Meta });
        await settle(350);
        await parkMouse();
        await settle(600);
        const target = await page.eval(`(() => { const bs = Array.from(document.querySelectorAll('button')).filter(b => { const r = b.getBoundingClientRect(); return r.width > 0 && r.height > 0; });
          const b = bs[${i}]; if (!b) return null;
          if (b.matches('.mode-tab.is-active, .rail-btn.is-active, .style-option.is-active, [aria-pressed="true"]')) return { skip: (b.getAttribute('aria-label') || b.title || b.textContent || '').trim().replace(/\\s+/g, ' ').slice(0, 48) };
          b.id ||= 'e2e-btn-${i}';
          window.__mut = 0; new MutationObserver(m => { window.__mut += m.filter(x => !(x.target.closest && x.target.closest('.hz-telemetry'))).length; }).observe(document.body, {subtree: true, childList: true, attributes: true, characterData: true});
          window.__ipc0 = window.__ipcLog.length; window.__cv0 = window.__e2e.canvasStats()?.hash;
          return (b.getAttribute('aria-label') || b.title || b.textContent || '').trim().replace(/\\s+/g, ' ').slice(0, 48); })()`);
        if (target === null) continue;
        if (target.skip) {
          idempotent.push(target.skip);
          continue;
        }
        const btnId = await page.eval(`(() => { const bs = Array.from(document.querySelectorAll('button')).filter(b => { const r = b.getBoundingClientRect(); return r.width > 0 && r.height > 0; }); return bs[${i}].id; })()`);
        await page.clickSelector(`#${btnId}`);
        await settle(400);
        const eff = await page.eval(`({ mut: window.__mut, ipc: window.__ipcLog.length - window.__ipc0, canvas: window.__e2e.canvasStats()?.hash !== window.__cv0 })`);
        const alive = eff.mut > 0 || eff.ipc > 0 || eff.canvas;
        if (!alive) dead.push(target);
      }
      R.record('Dead buttons', `${mode}: ${buttons.length} visible buttons each produce DOM/IPC/canvas effect`, dead.length === 0, (dead.length ? `dead: ${dead.join(' ; ')}` : `${buttons.length - idempotent.length} alive`) + (idempotent.length ? ` · already-active (skipped): ${idempotent.join(' ; ')}` : ''));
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
