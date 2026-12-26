// Minimal zero-dependency Chrome DevTools Protocol driver for BondSmith E2E QA.
// Uses the local Chrome binary (CHROME env or the macOS default) and Node's
// built-in WebSocket (Node 22+). No npm installs.

import { spawn } from 'node:child_process';
import { mkdtempSync, readFileSync, existsSync, rmSync, statSync } from 'node:fs';
import { createServer } from 'node:http';
import { tmpdir } from 'node:os';
import { join, extname, normalize, sep } from 'node:path';
import { once } from 'node:events';

export const CHROME =
  process.env.CHROME || '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome';

const sleep = (ms) => new Promise((r) => setTimeout(r, ms));
export { sleep };

export async function launchChrome({ headless = true, extraArgs = [] } = {}) {
  if (!existsSync(CHROME)) throw new Error(`Chrome not found at ${CHROME} (set CHROME=...)`);
  const userDataDir = mkdtempSync(join(process.env.TMPDIR || tmpdir(), 'bondsmith-e2e-chrome-'));
  const args = [
    ...(headless ? ['--headless'] : []),
    '--remote-debugging-port=0',
    `--user-data-dir=${userDataDir}`,
    '--no-first-run',
    '--no-default-browser-check',
    '--disable-background-networking',
    '--disable-background-timer-throttling',
    '--disable-renderer-backgrounding',
    '--disable-backgrounding-occluded-windows',
    '--force-color-profile=srgb',
    '--hide-scrollbars',
    ...extraArgs,
    'about:blank',
  ];
  const proc = spawn(CHROME, args, { stdio: 'ignore' });
  const portFile = join(userDataDir, 'DevToolsActivePort');
  let wsPath = null;
  let port = null;
  for (let i = 0; i < 200; i++) {
    if (existsSync(portFile)) {
      const [p, path] = readFileSync(portFile, 'utf8').trim().split('\n');
      if (p && path) {
        port = p;
        wsPath = path;
        break;
      }
    }
    await sleep(50);
  }
  if (!wsPath) {
    proc.kill('SIGKILL');
    throw new Error('Chrome did not expose DevToolsActivePort');
  }
  const browser = new CdpConnection(`ws://127.0.0.1:${port}${wsPath}`);
  await browser.open();
  const version = await browser.send('Browser.getVersion');
  return {
    browser,
    version,
    async close() {
      try {
        await browser.send('Browser.close');
      } catch {}
      browser.close();
      await Promise.race([once(proc, 'exit'), sleep(3000)]);
      if (proc.exitCode === null) proc.kill('SIGKILL');
      try {
        rmSync(userDataDir, { recursive: true, force: true });
      } catch {}
    },
    async newPage() {
      const { targetId } = await browser.send('Target.createTarget', { url: 'about:blank' });
      const { sessionId } = await browser.send('Target.attachToTarget', { targetId, flatten: true });
      return new Page(browser, sessionId, targetId);
    },
    async newIsolatedPage() {
      const { browserContextId } = await browser.send('Target.createBrowserContext', {});
      const { targetId } = await browser.send('Target.createTarget', {
        url: 'about:blank',
        browserContextId,
      });
      const { sessionId } = await browser.send('Target.attachToTarget', { targetId, flatten: true });
      return new Page(browser, sessionId, targetId, browserContextId);
    },
  };
}

class CdpConnection {
  constructor(url) {
    this.url = url;
    this.nextId = 1;
    this.pending = new Map();
    this.listeners = new Set();
  }
  async open() {
    this.ws = new WebSocket(this.url);
    await new Promise((resolve, reject) => {
      this.ws.addEventListener('open', resolve, { once: true });
      this.ws.addEventListener('error', reject, { once: true });
    });
    this.ws.addEventListener('message', (ev) => {
      const msg = JSON.parse(typeof ev.data === 'string' ? ev.data : ev.data.toString());
      if (msg.id && this.pending.has(msg.id)) {
        const { resolve, reject, method } = this.pending.get(msg.id);
        this.pending.delete(msg.id);
        if (msg.error) reject(new Error(`${method}: ${msg.error.message}`));
        else resolve(msg.result);
      } else if (msg.method) {
        for (const l of this.listeners) l(msg);
      }
    });
  }
  send(method, params = {}, sessionId) {
    const id = this.nextId++;
    const payload = { id, method, params };
    if (sessionId) payload.sessionId = sessionId;
    return new Promise((resolve, reject) => {
      this.pending.set(id, { resolve, reject, method });
      this.ws.send(JSON.stringify(payload));
    });
  }
  close() {
    try {
      this.ws.close();
    } catch {}
  }
}

export class Page {
  constructor(conn, sessionId, targetId, browserContextId = null) {
    this.conn = conn;
    this.sessionId = sessionId;
    this.targetId = targetId;
    this.browserContextId = browserContextId;
    this.handlers = new Map();
    this.errors = []; // {source, text}
    this.network = []; // {url, status, type}
    this.failedRequests = [];
    this._onConnMessage = (msg) => {
      if (msg.sessionId !== this.sessionId) return;
      const hs = this.handlers.get(msg.method);
      if (hs) for (const h of hs) h(msg.params);
    };
    conn.listeners.add(this._onConnMessage);
  }
  send(method, params = {}) {
    return this.conn.send(method, params, this.sessionId);
  }
  on(method, fn) {
    if (!this.handlers.has(method)) this.handlers.set(method, new Set());
    this.handlers.get(method).add(fn);
    return () => this.handlers.get(method).delete(fn);
  }
  waitForEvent(method, predicate = () => true, timeoutMs = 15000) {
    return new Promise((resolve, reject) => {
      const t = setTimeout(() => {
        off();
        reject(new Error(`timeout waiting for ${method}`));
      }, timeoutMs);
      const off = this.on(method, (p) => {
        if (predicate(p)) {
          clearTimeout(t);
          off();
          resolve(p);
        }
      });
    });
  }

  /** Enables domains and installs the 4-source error collector. */
  async init({ viewport = { width: 1440, height: 900 }, deviceScaleFactor = 1, mobile = false } = {}) {
    await Promise.all([
      this.send('Page.enable'),
      this.send('Runtime.enable'),
      this.send('Log.enable'),
      this.send('Network.enable'),
    ]);
    this.on('Runtime.consoleAPICalled', (p) => {
      if (p.type === 'error' || p.type === 'assert') {
        const text = p.args.map((a) => a.value ?? a.description ?? a.type).join(' ');
        this.errors.push({ source: `console.${p.type}`, text });
      }
    });
    this.on('Runtime.exceptionThrown', (p) => {
      const d = p.exceptionDetails;
      this.errors.push({
        source: 'uncaught',
        text: d.exception?.description || d.text || JSON.stringify(d),
      });
    });
    this.on('Log.entryAdded', (p) => {
      if (p.entry.level === 'error') {
        this.errors.push({ source: `log.${p.entry.source}`, text: `${p.entry.text} ${p.entry.url || ''}`.trim() });
      }
    });
    this.on('Network.responseReceived', (p) => {
      this.network.push({ url: p.response.url, status: p.response.status, type: p.type });
    });
    this.on('Network.loadingFailed', (p) => {
      if (!p.canceled) this.failedRequests.push({ id: p.requestId, error: p.errorText, type: p.type });
    });
    await this.setViewport(viewport, deviceScaleFactor, mobile);
    await this.send('Emulation.setFocusEmulationEnabled', { enabled: true });
  }

  async setViewport({ width, height }, deviceScaleFactor = 1, mobile = false) {
    await this.send('Emulation.setDeviceMetricsOverride', { width, height, deviceScaleFactor, mobile });
  }

  async addInitScript(source) {
    await this.send('Page.addScriptToEvaluateOnNewDocument', { source });
  }

  async goto(url, { waitMs = 0 } = {}) {
    const loaded = this.waitForEvent('Page.loadEventFired', () => true, 30000);
    const res = await this.send('Page.navigate', { url });
    if (res.errorText) throw new Error(`navigate ${url}: ${res.errorText}`);
    await loaded;
    if (waitMs) await sleep(waitMs);
  }

  async eval(expression, { awaitPromise = true } = {}) {
    const res = await this.send('Runtime.evaluate', {
      expression,
      awaitPromise,
      returnByValue: true,
      userGesture: true,
    });
    if (res.exceptionDetails) {
      throw new Error(`eval failed: ${res.exceptionDetails.exception?.description || res.exceptionDetails.text}`);
    }
    return res.result.value;
  }

  async waitFor(expression, timeoutMs = 8000, intervalMs = 50) {
    const t0 = Date.now();
    let last;
    while (Date.now() - t0 < timeoutMs) {
      last = await this.eval(expression);
      if (last) return last;
      await sleep(intervalMs);
    }
    return last;
  }

  // ---- Input -------------------------------------------------------------
  static MOD = { Alt: 1, Ctrl: 2, Meta: 4, Shift: 8 };

  async key(key, { modifiers = 0, code } = {}) {
    const isLetter = /^[a-zA-Z]$/.test(key);
    const isDigit = /^[0-9]$/.test(key);
    const derivedCode =
      code ||
      (isLetter ? `Key${key.toUpperCase()}` : isDigit ? `Digit${key}` : key === ' ' ? 'Space' : key);
    const vk = isLetter ? key.toUpperCase().charCodeAt(0) : isDigit ? key.charCodeAt(0) : key === 'Escape' ? 27 : key === 'Enter' ? 13 : key === ' ' ? 32 : 0;
    // Only emit text for unmodified / shift-only printable keys (avoids char insertion on chords)
    const printable = key.length === 1 && (modifiers & ~Page.MOD.Shift) === 0;
    await this.send('Input.dispatchKeyEvent', {
      type: printable ? 'keyDown' : 'rawKeyDown',
      key,
      code: derivedCode,
      windowsVirtualKeyCode: vk,
      nativeVirtualKeyCode: vk,
      modifiers,
      ...(printable ? { text: key, unmodifiedText: key } : {}),
    });
    await this.send('Input.dispatchKeyEvent', {
      type: 'keyUp',
      key,
      code: derivedCode,
      windowsVirtualKeyCode: vk,
      nativeVirtualKeyCode: vk,
      modifiers,
    });
  }

  async mouse(type, x, y, { button = 'none', buttons = 0, clickCount = 0, modifiers = 0 } = {}) {
    await this.send('Input.dispatchMouseEvent', { type, x, y, button, buttons, clickCount, modifiers });
  }

  async click(x, y) {
    await this.mouse('mouseMoved', x, y);
    await this.mouse('mousePressed', x, y, { button: 'left', buttons: 1, clickCount: 1 });
    await this.mouse('mouseReleased', x, y, { button: 'left', buttons: 0, clickCount: 1 });
  }

  async drag(x1, y1, x2, y2, steps = 8, button = 'left') {
    const mask = button === 'right' ? 2 : 1;
    await this.mouse('mouseMoved', x1, y1);
    await this.mouse('mousePressed', x1, y1, { button, buttons: mask, clickCount: 1 });
    for (let i = 1; i <= steps; i++) {
      const t = i / steps;
      await this.mouse('mouseMoved', x1 + (x2 - x1) * t, y1 + (y2 - y1) * t, { button, buttons: mask });
    }
    await this.mouse('mouseReleased', x2, y2, { button, buttons: 0, clickCount: 1 });
  }

  /** Clicks the center of the first element matching a CSS selector. Returns false if absent/hidden. */
  async clickSelector(selector) {
    const box = await this.eval(`(() => {
      const el = document.querySelector(${JSON.stringify(selector)});
      if (!el) return null;
      el.scrollIntoView({block: 'center', inline: 'center'});
      const r = el.getBoundingClientRect();
      if (r.width === 0 || r.height === 0) return null;
      return { x: r.left + r.width / 2, y: r.top + r.height / 2 };
    })()`);
    if (!box) return false;
    await this.click(box.x, box.y);
    return true;
  }

  async screenshot({ fullPage = false } = {}) {
    let clip;
    if (fullPage) {
      const m = await this.send('Page.getLayoutMetrics');
      const s = m.cssContentSize || m.contentSize;
      clip = { x: 0, y: 0, width: Math.ceil(s.width), height: Math.ceil(s.height), scale: 1 };
    }
    const { data } = await this.send('Page.captureScreenshot', {
      format: 'png',
      ...(clip ? { clip, captureBeyondViewport: true } : {}),
    });
    return Buffer.from(data, 'base64');
  }

  async close() {
    this.conn.listeners.delete(this._onConnMessage);
    this.handlers.clear();
    try {
      await this.conn.send('Target.closeTarget', { targetId: this.targetId });
    } catch {}
    if (this.browserContextId) {
      try {
        await this.conn.send('Target.disposeBrowserContext', {
          browserContextId: this.browserContextId,
        });
      } catch {}
    }
  }
}

// ---- Static file server ---------------------------------------------------
const MIME = {
  '.html': 'text/html; charset=utf-8',
  '.js': 'text/javascript; charset=utf-8',
  '.mjs': 'text/javascript; charset=utf-8',
  '.css': 'text/css; charset=utf-8',
  '.svg': 'image/svg+xml',
  '.png': 'image/png',
  '.ttf': 'font/ttf',
  '.woff2': 'font/woff2',
  '.json': 'application/json',
  '.ico': 'image/x-icon',
};

/** Serves `root` at `/` (SPA fallback to index.html). Logs 404s. Caches immutable dist assets in memory. */
export async function serveStatic(root) {
  const misses = [];
  const cache = new Map();
  const rootPrefix = normalize(root + sep);
  const rootNorm = normalize(root);
  const server = createServer((req, res) => {
    const urlPath = decodeURIComponent(new URL(req.url, 'http://x').pathname);
    const cached = cache.get(urlPath);
    if (cached) {
      res.writeHead(200, cached.headers);
      return res.end(cached.body);
    }
    let file = normalize(join(root, urlPath));
    if (!file.startsWith(rootPrefix) && file !== rootNorm) {
      res.writeHead(403);
      return res.end();
    }
    try {
      if (statSync(file).isDirectory()) file = join(file, 'index.html');
    } catch {}
    if (!existsSync(file)) {
      misses.push(urlPath);
      res.writeHead(404);
      return res.end('not found');
    }
    const body = readFileSync(file);
    const headers = {
      'Content-Type': MIME[extname(file)] || 'application/octet-stream',
      'Cache-Control': 'public, max-age=3600',
    };
    cache.set(urlPath, { headers, body });
    res.writeHead(200, headers);
    res.end(body);
  });
  server.listen(0, '127.0.0.1');
  await once(server, 'listening');
  return {
    origin: `http://127.0.0.1:${server.address().port}`,
    misses,
    close: () => new Promise((r) => server.close(r)),
  };
}

// ---- Tiny result recorder --------------------------------------------------
export class Results {
  constructor(title) {
    this.title = title;
    this.rows = [];
  }
  record(group, name, pass, detail = '') {
    const status = pass === null ? 'SKIP' : pass ? 'PASS' : 'FAIL';
    this.rows.push({ group, name, status, detail: String(detail) });
    const icon = status === 'PASS' ? '✔' : status === 'FAIL' ? '✘' : '–';
    console.log(`  ${icon} [${group}] ${name}${detail ? ` — ${detail}` : ''}`);
    return pass;
  }
  get failed() {
    return this.rows.filter((r) => r.status === 'FAIL');
  }
  summary() {
    const c = { PASS: 0, FAIL: 0, SKIP: 0 };
    for (const r of this.rows) c[r.status]++;
    return c;
  }
  toMarkdown(meta = {}) {
    const c = this.summary();
    const lines = [`# ${this.title}`, ''];
    for (const [k, v] of Object.entries(meta)) lines.push(`- **${k}:** ${v}`);
    lines.push(`- **Result:** ${c.PASS} pass · ${c.FAIL} fail · ${c.SKIP} skip`, '');
    lines.push('| Group | Check | Status | Detail |', '| :-- | :-- | :-- | :-- |');
    for (const r of this.rows) {
      lines.push(`| ${r.group} | ${r.name} | ${r.status} | ${r.detail.replace(/\|/g, '\\|').replace(/\n/g, ' ')} |`);
    }
    return lines.join('\n') + '\n';
  }
}
