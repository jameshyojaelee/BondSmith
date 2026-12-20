#!/usr/bin/env node
/**
 * BondSmith live download-portal + release-filename parity audit.
 *
 *   node tests/e2e/portal_audit.mjs [--base=https://jameshyojaelee.github.io/BondSmith] [--shot=/abs/dir/download_portal_audit.png]
 *
 * Drives the deployed GitHub Pages site in headless local Chrome over raw CDP:
 * desktop 1440x900 + mobile 390x844, Light + Dark, OS auto-detection via UA-CH
 * spoofing and #hash routes, OS tabs, alt chips, theme toggle persistence, copy
 * buttons (clipboard read-back), console/page errors, >=400 responses, horizontal
 * overflow, and every link's live HTTP status. Also checks exact installer
 * filename parity across README.md, docs/site/download/index.html and
 * .github/workflows/release.yml. api.github.com is fetched once from Node and
 * replayed to every page load (avoids the 60 req/h unauthenticated limit while
 * keeping the page's real-world response). Exit 1 on any FAIL.
 */

import { execFileSync } from 'node:child_process';
import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { Page, Results, launchChrome, sleep } from './lib/cdp.mjs';

const HERE = dirname(fileURLToPath(import.meta.url));
const ROOT = resolve(HERE, '../..');
const OUT = join(HERE, 'out');
mkdirSync(OUT, { recursive: true });
const arg = (k, d) => (process.argv.find((a) => a.startsWith(`--${k}=`)) || '').split('=').slice(1).join('=') || d;
const BASE = arg('base', 'https://jameshyojaelee.github.io/BondSmith').replace(/\/$/, '');
const SHOT = arg('shot', join(OUT, 'download_portal_audit.png'));
const REPO = 'jameshyojaelee/BondSmith';
const R = new Results('BondSmith Download Portal Live Audit');

const DESKTOP = { width: 1440, height: 900, dsf: 1, mobile: false };
const MOBILE = { width: 390, height: 844, dsf: 3, mobile: true };
const INSTALLERS = [
  'BondSmith-macOS-arm64.dmg',
  'BondSmith-macOS-x64.dmg',
  'BondSmith-Windows-x64-Setup.exe',
  'BondSmith-Linux-x64.deb',
  'BondSmith-Linux-x64.AppImage',
];
const EXPECT = {
  'macos-arm64': { file: 'BondSmith-macOS-arm64.dmg', cmd: 'xattr -cr /Applications/BondSmith.app', verify: 'shasum -a 256 -c SHA256SUMS.txt --ignore-missing' },
  'macos-x64': { file: 'BondSmith-macOS-x64.dmg', cmd: 'xattr -cr /Applications/BondSmith.app', verify: 'shasum -a 256 -c SHA256SUMS.txt --ignore-missing' },
  windows: { file: 'BondSmith-Windows-x64-Setup.exe', cmd: 'Get-FileHash .\\BondSmith-Windows-x64-Setup.exe -Algorithm SHA256', verify: 'Get-FileHash .\\BondSmith-Windows-x64-Setup.exe -Algorithm SHA256' },
  linux: { file: 'BondSmith-Linux-x64.deb', cmd: 'sudo apt install ./BondSmith-Linux-x64.deb', verify: 'sha256sum -c SHA256SUMS.txt --ignore-missing' },
};
const BRANDS = [{ brand: 'Google Chrome', version: '143' }, { brand: 'Chromium', version: '143' }, { brand: 'Not_A Brand', version: '24' }];
const UAS = {
  windows: { userAgent: 'Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/143.0.0.0 Safari/537.36', platform: 'Win32', md: { platform: 'Windows', platformVersion: '15.0.0', architecture: 'x86', model: '', mobile: false, bitness: '64' } },
  linux: { userAgent: 'Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/143.0.0.0 Safari/537.36', platform: 'Linux x86_64', md: { platform: 'Linux', platformVersion: '6.8.0', architecture: 'x86', model: '', mobile: false, bitness: '64' } },
  'macos-x64': { userAgent: 'Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/143.0.0.0 Safari/537.36', platform: 'MacIntel', md: { platform: 'macOS', platformVersion: '15.2.0', architecture: 'x86', model: '', mobile: false, bitness: '64' } },
  'macos-arm64': { userAgent: 'Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/143.0.0.0 Safari/537.36', platform: 'MacIntel', md: { platform: 'macOS', platformVersion: '15.2.0', architecture: 'arm', model: '', mobile: false, bitness: '64' } },
};

// ---- 0. Release state + API replay ---------------------------------------------
const stamp = new Date().toISOString();
let releases = '';
try {
  releases = execFileSync('gh', ['release', 'list', '-R', REPO], { encoding: 'utf8' }).trim();
} catch (e) {
  releases = `gh unavailable: ${e.message.split('\n')[0]}`;
}
const apiRes = await fetch(`https://api.github.com/repos/${REPO}/releases/latest`, { headers: { 'User-Agent': 'bondsmith-e2e' } });
const apiBody = await apiRes.text();
const apiStatus = apiRes.status;
R.record('Release', `GitHub releases/latest API (${stamp})`, apiStatus === 200, `HTTP ${apiStatus}${apiStatus === 200 ? ' tag ' + JSON.parse(apiBody).tag_name : ''} · gh: ${releases.replace(/\n/g, ' ; ').replace(/\t/g, ' ')}`);

// ---- 1. Filename parity (static) -----------------------------------------------
{
  const readme = readFileSync(join(ROOT, 'README.md'), 'utf8');
  const portal = readFileSync(join(ROOT, 'docs/site/download/index.html'), 'utf8');
  const wf = readFileSync(join(ROOT, '.github/workflows/release.yml'), 'utf8');
  const names = (txt) => new Set(txt.match(/BondSmith-[A-Za-z0-9_.${}-]+?\.(?:dmg|exe|deb|AppImage)\b/g) || []);
  const expand = (set) => {
    const out = new Set();
    for (const n of set) if (n.includes('${ARCH}')) ['arm64', 'x64'].forEach((a) => out.add(n.replace('${ARCH}', a)));
    else out.add(n);
    return out;
  };
  const expectedBlock = (wf.match(/EXPECTED=\(([\s\S]*?)\)/) || [, ''])[1];
  const wfExpected = new Set(expectedBlock.match(/BondSmith-[^"\s]+/g) || []);
  const wfProduced = expand(new Set((wf.match(/release-artifacts\/(BondSmith-[^"\s]+)/g) || []).map((s) => s.replace('release-artifacts/', ''))));
  const wfNotes = new Set([...names(wf)].filter((n) => !n.includes('${')));
  const sets = { 'README.md': names(readme), 'docs/site/download/index.html': names(portal), 'release.yml EXPECTED': wfExpected, 'release.yml built (cp/hdiutil)': wfProduced, 'release.yml notes': wfNotes };
  const canon = new Set(INSTALLERS);
  for (const [k, s] of Object.entries(sets)) {
    const missing = INSTALLERS.filter((n) => !s.has(n));
    const extra = [...s].filter((n) => !canon.has(n));
    R.record('Parity', `${k}: exactly the 5 canonical installer names`, missing.length === 0 && extra.length === 0,
      missing.length || extra.length ? `missing=[${missing}] extra=[${extra}]` : [...s].sort().join(', '));
  }
  R.record('Parity', 'SHA256SUMS.txt: produced by release.yml and linked by portal', /SHA256SUMS\.txt/.test(wf) && /SHA256SUMS\.txt/.test(portal), `README mentions it: ${/SHA256SUMS/.test(readme)}`);
  const readmeUrls = readme.match(/https:\/\/github\.com\/[^\s)"']+releases[^\s)"']*/g) || [];
  R.record('Parity', 'README release URLs all target releases/latest/download/<canonical>', readmeUrls.filter((u) => /\/download\//.test(u)).every((u) => canon.has(u.split('/').pop())), readmeUrls.length + ' URLs');
  const hasAnchor = /^#{1,6}\s+build from source\s*$/im.test(readme) || /<a\s+(?:id|name)="build-from-source"/i.test(readme);
  R.record('Parity', 'README has #build-from-source anchor (portal + README button target)', hasAnchor, hasAnchor ? 'found (explicit <a id>; GitHub prefixes user-content-)' : 'anchor not found');
  try {
    const remote = execFileSync('gh', ['api', `repos/${REPO}/readme`, '-H', 'Accept: application/vnd.github.raw'], { encoding: 'utf8' });
    R.record('Parity', 'Pushed README on GitHub == local README.md', remote === readme, remote === readme ? 'identical' : `remote ${remote.length} B vs local ${readme.length} B`);
  } catch (e) {
    R.record('Parity', 'Pushed README on GitHub == local README.md', null, 'gh api failed');
  }
  for (const [path, local] of [['/download/', portal], ['/', readFileSync(join(ROOT, 'docs/site/index.html'), 'utf8')]]) {
    const live = await (await fetch(BASE + path)).text();
    R.record('Parity', `Deployed ${path} == local docs/site${path}index.html`, live === local, live === local ? 'identical' : `live ${live.length} B vs local ${local.length} B`);
  }
}

// ---- 2. Browser audit -------------------------------------------------------------
const chrome = await launchChrome();
const ORIGIN = new URL(BASE).origin;
await chrome.browser.send('Browser.grantPermissions', { origin: ORIGIN, permissions: ['clipboardReadWrite', 'clipboardSanitizedWrite'] });

async function open(path, { vp = DESKTOP, scheme = 'light', ua = null, hash = '', clearStorage = true } = {}) {
  const p = await chrome.newPage();
  await p.init({ viewport: { width: vp.width, height: vp.height }, deviceScaleFactor: vp.dsf, mobile: vp.mobile });
  await p.send('Emulation.setEmulatedMedia', { features: [{ name: 'prefers-color-scheme', value: scheme }] });
  if (ua) {
    await p.send('Emulation.setUserAgentOverride', { userAgent: ua.userAgent, platform: ua.platform, userAgentMetadata: { brands: BRANDS, fullVersionList: BRANDS, ...ua.md } });
  }
  if (vp.mobile) await p.send('Emulation.setTouchEmulationEnabled', { enabled: true, maxTouchPoints: 5 });
  // Replay the single real api.github.com response
  await p.send('Fetch.enable', { patterns: [{ urlPattern: 'https://api.github.com/*', requestStage: 'Request' }] });
  p.on('Fetch.requestPaused', (ev) => {
    p.send('Fetch.fulfillRequest', {
      requestId: ev.requestId,
      responseCode: apiStatus,
      responseHeaders: [{ name: 'Content-Type', value: 'application/json' }, { name: 'Access-Control-Allow-Origin', value: '*' }],
      body: Buffer.from(apiBody).toString('base64'),
    }).catch(() => {});
  });
  if (clearStorage) await p.addInitScript(`try { if (!sessionStorage.getItem('e2e-kept')) { localStorage.clear(); sessionStorage.setItem('e2e-kept', '1'); } } catch {}`);
  await p.goto(BASE + path + hash);
  await sleep(700);
  return p;
}
const overflow = (p) => p.eval(`(() => { const d = document.documentElement; const offenders = Array.from(document.querySelectorAll('body *')).filter(e => { const r = e.getBoundingClientRect(); return r.right > d.clientWidth + 1 && getComputedStyle(e).position !== 'fixed'; }).slice(0, 4).map(e => e.tagName.toLowerCase() + (e.id ? '#' + e.id : '') + (e.className && typeof e.className === 'string' ? '.' + e.className.split(' ')[0] : ''));
  return { sw: d.scrollWidth, cw: d.clientWidth, offenders }; })()`);
const state = (p) => p.eval(`({ tab: document.querySelector('.os-tab.active')?.dataset.os, detected: document.getElementById('detected-text')?.textContent, href: document.getElementById('primary-btn')?.href,
  meta: document.getElementById('primary-meta')?.textContent, cmd: document.getElementById('cmd-code')?.textContent, verify: document.getElementById('verify-code')?.textContent,
  steps: document.getElementById('steps-heading')?.textContent, hash: location.hash, theme: document.documentElement.getAttribute('data-theme'),
  bodyBg: getComputedStyle(document.body).backgroundColor, ink: getComputedStyle(document.body).color, themeBtn: document.getElementById('theme-toggle')?.textContent.trim() })`);
const lum = (rgb) => {
  const [r, g, b] = (rgb.match(/\d+(\.\d+)?/g) || [0, 0, 0]).slice(0, 3).map(Number);
  return (0.2126 * r + 0.7152 * g + 0.0722 * b) / 255;
};
const realErrors = (p) => p.errors.filter((e) => !/favicon\.ico/.test(e.text));
const bad = (p) => p.network.filter((n) => n.status >= 400 && !/favicon\.ico/.test(n.url));
const allLinks = new Set();

try {
  // 2a. viewport x theme matrix on both pages
  for (const path of ['/download/', '/']) {
    for (const [vpName, vp] of [['desktop 1440x900', DESKTOP], ['mobile 390x844', MOBILE]]) {
      for (const scheme of ['light', 'dark']) {
        const p = await open(path, { vp, scheme });
        if (path === '/download/') await p.eval(`document.querySelectorAll('details').forEach(d => d.open = true)`);
        await sleep(150);
        const o = await overflow(p);
        const s = await state(p);
        const tag = `${path} ${vpName} ${scheme}`;
        R.record('Layout', `${tag}: no horizontal overflow`, o.sw <= o.cw, `scrollWidth ${o.sw} vs ${o.cw}${o.offenders.length ? ' · ' + o.offenders.join(', ') : ''}`);
        R.record('Theme', `${tag}: OS ${scheme} scheme honored`, scheme === 'dark' ? lum(s.bodyBg) < 0.3 : lum(s.bodyBg) > 0.7, `body ${s.bodyBg} ink ${s.ink}`);
        const errs = realErrors(p);
        R.record('Errors', `${tag}: 0 console/page errors`, errs.length === 0, errs.map((e) => `${e.source}: ${e.text}`).join(' ; ').slice(0, 260) || '0');
        R.record('Errors', `${tag}: 0 responses >= 400`, bad(p).length === 0, bad(p).map((n) => `${n.status} ${n.url}`).join(' ; ').slice(0, 260) || '0');
        for (const h of await p.eval(`Array.from(document.querySelectorAll('a[href]')).map(a => a.href)`)) allLinks.add(h);
        for (const src of await p.eval(`Array.from(document.querySelectorAll('img[src],link[href],script[src]')).map(e => e.src || e.href)`)) allLinks.add(src);
        if (path === '/download/') writeFileSync(join(OUT, `portal_${vp.mobile ? 'mobile' : 'desktop'}_${scheme}.png`), await p.screenshot({ fullPage: true }));
        else writeFileSync(join(OUT, `site_${vp.mobile ? 'mobile' : 'desktop'}_${scheme}.png`), await p.screenshot({ fullPage: true }));
        await p.close();
      }
    }
  }

  // 2b. OS auto-detection via UA + UA-CH
  for (const [os, ua] of Object.entries(UAS)) {
    const p = await open('/download/', { ua });
    await sleep(300);
    const s = await state(p);
    R.record('Detect', `UA ${os} → auto-selects ${os}`, s.tab === os && s.href.endsWith('/' + EXPECT[os].file), `tab=${s.tab} detected="${s.detected}" href=…/${s.href.split('/').pop()}`);
    await p.close();
  }
  // 2c. #hash routes (incl. aliases) on the host UA
  const hashes = { '#macos': ['macos-arm64', 'macos-x64'], '#mac': ['macos-arm64', 'macos-x64'], '#macos-arm64': ['macos-arm64'], '#mac-arm64': ['macos-arm64'], '#macos-x64': ['macos-x64'], '#mac-intel': ['macos-x64'], '#windows': ['windows'], '#win': ['windows'], '#linux': ['linux'], '#linux-x64': ['linux'] };
  for (const [hash, ok] of Object.entries(hashes)) {
    const p = await open('/download/', { hash, ua: UAS.windows });
    const s = await state(p);
    R.record('Detect', `${hash} (on a Windows UA) → ${ok.join(' or ')}`, ok.includes(s.tab) && s.href.endsWith('/' + EXPECT[s.tab]?.file), `tab=${s.tab} href=…/${s.href.split('/').pop()}`);
    await p.close();
  }
  for (const [hash, os] of [['#macos', 'macos-x64'], ['#mac', 'macos-x64'], ['#macos', 'macos-arm64']]) {
    // README "Download for macOS" button lands on #macos: UA-CH architecture must still win over the WebGL guess.
    const p = await open('/download/', { hash, ua: UAS[os] });
    await sleep(300);
    const s = await state(p);
    const gl = await p.eval(`(() => { try { const g = document.createElement('canvas').getContext('webgl'); const d = g.getExtension('WEBGL_debug_renderer_info'); return g.getParameter(d.UNMASKED_RENDERER_WEBGL); } catch { return 'n/a'; } })()`);
    R.record('Detect', `${hash} on ${os} UA (UA-CH arch ${UAS[os].md.architecture}) → ${os}`, s.tab === os, `tab=${s.tab} detected="${s.detected}" WebGL="${String(gl).slice(0, 60)}"`);
    await p.close();
  }
  {
    const p = await open('/download/', { ua: UAS['macos-arm64'] });
    await p.eval(`location.hash = '#linux'`);
    await sleep(300);
    const s = await state(p);
    R.record('Detect', 'hashchange #linux after load re-renders', s.tab === 'linux', `tab=${s.tab}`);
    await p.close();
  }

  // 2d. Tabs, alt chips, copy buttons (desktop + mobile)
  for (const [vpName, vp] of [['desktop', DESKTOP], ['mobile', MOBILE]]) {
    const p = await open('/download/', { vp, ua: UAS['macos-arm64'] });
    for (const os of Object.keys(EXPECT)) {
      await p.clickSelector(`.os-tab[data-os="${os}"]`);
      await sleep(150);
      const s = await state(p);
      const e = EXPECT[os];
      R.record('Tabs', `${vpName}: tab ${os} → primary/meta/cmd/verify/hash`, s.tab === os && s.href.endsWith('/' + e.file) && s.meta.includes(e.file) && s.cmd === e.cmd && s.verify === e.verify && s.hash === '#' + os,
        `href …/${s.href.split('/').pop()} · cmd "${s.cmd}" · verify "${s.verify}" · ${s.hash}`);
      // Copy buttons: read back clipboard
      await p.eval(`navigator.clipboard.writeText('__sentinel__').catch(()=>{})`);
      await p.clickSelector('#cmd-copy');
      await sleep(150);
      const clip = await p.eval(`navigator.clipboard.readText().catch(e => 'ERR ' + e)`);
      const label = await p.eval(`document.getElementById('cmd-copy').textContent`);
      R.record('Copy', `${vpName} ${os}: #cmd-copy puts exact command on clipboard`, clip === e.cmd, `clipboard="${clip}" button="${label}"`);
      await p.eval(`document.querySelector('details.all-files').open = true`);
      await sleep(80);
      await p.clickSelector('#verify-copy');
      await sleep(150);
      const clip2 = await p.eval(`navigator.clipboard.readText().catch(e => 'ERR ' + e)`);
      R.record('Copy', `${vpName} ${os}: #verify-copy puts exact verify command on clipboard`, clip2 === e.verify, `clipboard="${clip2}"`);
      await p.eval(`document.querySelector('details.all-files').open = false`);
      if (os === 'windows' && vpName === 'desktop') R.record('UX', 'Info: Windows cmd box and verify box show the same command', null, `both "${e.cmd}"`);
    }
    // alt chips
    await p.clickSelector('.os-tab[data-os="macos-arm64"]');
    await sleep(120);
    await p.clickSelector('#alt-links .alt-chip');
    await sleep(150);
    R.record('Tabs', `${vpName}: Apple Silicon alt chip → macOS Intel`, (await state(p)).tab === 'macos-x64');
    await p.clickSelector('#alt-links .alt-chip');
    await sleep(150);
    R.record('Tabs', `${vpName}: Intel alt chip → Apple Silicon`, (await state(p)).tab === 'macos-arm64');
    await p.clickSelector('.os-tab[data-os="linux"]');
    await sleep(120);
    const appimg = await p.eval(`document.querySelector('#alt-links a.alt-chip')?.href || ''`);
    R.record('Tabs', `${vpName}: Linux AppImage alt chip link`, appimg.endsWith('/BondSmith-Linux-x64.AppImage'), appimg);
    const tabsFit = await p.eval(`Array.from(document.querySelectorAll('.os-tab')).every(t => { const r = t.getBoundingClientRect(); return r.right <= document.documentElement.clientWidth && r.width >= 44 && r.height >= 32; })`);
    R.record('Layout', `${vpName}: OS tabs on-screen and >= 44x32 tap targets`, tabsFit);
    await p.close();
  }

  // 2e. Theme toggle + persistence
  for (const scheme of ['light', 'dark']) {
    const p = await open('/download/', { scheme });
    const s0 = await state(p);
    await p.clickSelector('#theme-toggle');
    await sleep(200);
    const s1 = await state(p);
    const stored = await p.eval(`localStorage.getItem('bondsmith:theme')`);
    R.record('Theme', `OS ${scheme}: toggle flips theme + background + label`, s1.theme === (scheme === 'light' ? 'dark' : 'light') && s1.bodyBg !== s0.bodyBg && s1.themeBtn !== s0.themeBtn,
      `${s0.theme ?? 'auto'}/${s0.bodyBg}/"${s0.themeBtn}" → ${s1.theme}/${s1.bodyBg}/"${s1.themeBtn}" stored=${stored}`);
    await p.goto(BASE + '/download/');
    await sleep(400);
    const s2 = await state(p);
    R.record('Theme', `OS ${scheme}: theme choice persists across reload`, s2.theme === s1.theme && s2.bodyBg === s1.bodyBg, `${s2.theme} ${s2.bodyBg}`);
    await p.clickSelector('#theme-toggle');
    await sleep(200);
    const s3 = await state(p);
    R.record('Theme', `OS ${scheme}: toggle back restores`, s3.bodyBg === s0.bodyBg, `${s3.bodyBg}`);
    await p.close();
  }
  {
    // Root site theme toggle (if any)
    const p = await open('/');
    const btn = await p.eval(`!!document.getElementById('theme-toggle')`);
    if (btn) {
      const a = await state(p);
      await p.clickSelector('#theme-toggle');
      await sleep(200);
      const b = await state(p);
      R.record('Theme', 'Root site: theme toggle flips background', a.bodyBg !== b.bodyBg, `${a.bodyBg}→${b.bodyBg}`);
    } else R.record('Theme', 'Root site: theme toggle present', null, 'no #theme-toggle on /');
    await p.close();
  }

  // 2f. Clean screenshot: desktop light, detected Apple Silicon
  {
    const p = await open('/download/', { ua: UAS['macos-arm64'] });
    await sleep(300);
    mkdirSync(dirname(SHOT), { recursive: true });
    writeFileSync(SHOT, await p.screenshot({ fullPage: true }));
    R.record('Artifacts', 'Saved download_portal_audit.png', true, SHOT);
    await p.close();
  }
} catch (err) {
  R.record('Harness', 'Uncaught harness error', false, err.stack || String(err));
} finally {
  await chrome.close();
}

// ---- 3. Live link check ------------------------------------------------------------
const linkRows = [];
for (const url of [...allLinks].filter((u) => /^https?:/.test(u)).sort()) {
  let status = 'ERR';
  let final = '';
  try {
    const res = await fetch(url, { method: 'GET', redirect: 'follow', headers: { 'User-Agent': 'bondsmith-e2e', Range: 'bytes=0-0' } });
    status = res.status;
    final = res.url;
    await res.body?.cancel();
  } catch (e) {
    status = `ERR ${e.cause?.code || e.message}`;
  }
  const isRelease = /releases\/latest\/download\//.test(url);
  const ok = typeof status === 'number' && status < 400;
  linkRows.push({ url, status, final });
  R.record(isRelease ? 'Links (release assets)' : 'Links', url.replace('https://', ''), ok,
    `${status}${final && final !== url ? ' → ' + final.replace('https://', '').slice(0, 90) : ''}`);
}

const meta = { Base: BASE, Run: stamp, 'API releases/latest': `HTTP ${apiStatus}`, Screenshot: SHOT };
writeFileSync(join(OUT, 'portal_audit_report.md'), R.toMarkdown(meta));
writeFileSync(join(OUT, 'portal_audit_report.json'), JSON.stringify({ meta, rows: R.rows, links: linkRows }, null, 2));
const c = R.summary();
console.log(`\n${c.PASS} pass · ${c.FAIL} fail · ${c.SKIP} skip  →  ${join(OUT, 'portal_audit_report.md')}`);
process.exit(c.FAIL ? 1 : 0);
