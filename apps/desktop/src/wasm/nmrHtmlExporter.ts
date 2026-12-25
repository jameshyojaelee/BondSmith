/**
 * Air-gapped single-file `.nmr.html` collaborator viewer exporter.
 *
 * Emits a 100% self-contained offline HTML5 document with strict Content Security Policy
 * (`default-src 'none'; connect-src 'none'`), zero external URLs or network requests,
 * embedded vector structure SVG, interactive Canvas2D 1D + sparse-tiled 2D NMR viewer,
 * Fulmer (2010) trace solvent impurity overlay toggle, Raw-FID SHA-256 provenance badge,
 * and 1-click offline Copy SMILES / Copy Experimental Text / Download `.cdx` actions.
 */

export interface AirgappedMultiplet {
  readonly id: string;
  readonly label?: string | null;
  readonly ppmCenter: number;
  readonly ppmHigh: number;
  readonly ppmLow: number;
  readonly normalizedH?: number | null;
  readonly multiplicity: string;
  readonly jHz: readonly number[];
}

export interface AirgappedSpectrum1D {
  readonly id: string;
  readonly name: string;
  readonly nucleus: string;
  readonly spectrometerMhz: number;
  readonly solvent: string;
  readonly pulprog: string;
  readonly rawSha256: string;
  readonly ppmLeft: number;
  readonly ppmRight: number;
  readonly ppmAxis?: readonly number[];
  readonly intensities?: readonly number[];
  readonly multiplets: readonly AirgappedMultiplet[];
}

export interface AirgappedContourLevel {
  readonly levelValue: number;
  readonly isPositive: boolean;
  /** Flat `[x0, y0, x1, y1, ...]` coordinate segments in ppm (`F2`, `F1`). */
  readonly segments: readonly number[];
}

export interface AirgappedCrossPeak2D {
  readonly id: string;
  readonly f2Ppm: number;
  readonly f1Ppm: number;
  readonly label?: string | null;
  readonly isPositive: boolean;
}

export interface AirgappedSpectrum2D {
  readonly id: string;
  readonly name: string;
  readonly experiment: string;
  readonly f2Nucleus: string;
  readonly f1Nucleus: string;
  readonly f2Mhz: number;
  readonly f1Mhz: number;
  readonly solvent: string;
  readonly f2MinPpm: number;
  readonly f2MaxPpm: number;
  readonly f1MinPpm: number;
  readonly f1MaxPpm: number;
  readonly levels: readonly AirgappedContourLevel[];
  readonly crossPeaks: readonly AirgappedCrossPeak2D[];
}

export interface AirgappedImpurityMarker {
  readonly name: string;
  readonly shortName: string;
  readonly shiftsPpm: readonly number[];
  readonly solvent?: string;
}

export interface AirgappedCompoundBundle {
  readonly id: string;
  readonly code: string;
  readonly name: string;
  readonly formula: string;
  readonly smiles: string;
  readonly exactMass?: number | null;
  readonly hrmsFoundMz?: number | null;
  readonly hrmsDeltaPpm?: number | null;
  readonly structureSvg?: string | null;
  readonly experimentalText: string;
  /** Optional base64-encoded legacy CDX binary payload for 1-click offline download. */
  readonly cdxBase64?: string | null;
  /** Optional fallback MOL V2000 text if binary CDX bytes were not supplied. */
  readonly molText?: string | null;
  readonly spectra1D: readonly AirgappedSpectrum1D[];
  readonly spectra2D?: readonly AirgappedSpectrum2D[];
  readonly impurities?: readonly AirgappedImpurityMarker[];
}

export interface AirgappedStudyBundle {
  readonly title: string;
  readonly authors?: string;
  readonly generatedAtIso?: string;
  readonly bondsmithVersion?: string;
  readonly auditSummary?: {
    readonly isSubmittable: boolean;
    readonly hardBlockerCount: number;
    readonly advisoryCount: number;
  };
  readonly compounds: readonly AirgappedCompoundBundle[];
}

const STRICT_AIRGAPPED_CSP =
  "default-src 'none'; script-src 'unsafe-inline'; style-src 'unsafe-inline'; img-src data:; connect-src 'none';";

function escapeHtml(raw: string): string {
  return raw
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;")
    .replace(/'/g, "&#39;");
}

/** Prevents `</script>` or HTML-comment breakouts inside inline JSON script payloads. */
function safeInlineJson(value: unknown): string {
  return JSON.stringify(value)
    .replace(/</g, "\\u003c")
    .replace(/>/g, "\\u003e")
    .replace(/&/g, "\\u0026")
    .replace(/\u2028/g, "\\u2028")
    .replace(/\u2029/g, "\\u2029");
}

/** Strips any `<script>` or external `href="http..."` references from embedded structure SVGs. */
function sanitizeInlineSvg(rawSvg: string | null | undefined): string | null {
  if (!rawSvg || !rawSvg.trim()) return null;
  const cleaned = rawSvg
    .replace(/<script[\s\S]*?<\/script>/gi, "")
    .replace(/\son[a-z]+\s*=\s*(?:"[^"]*"|'[^']*'|[^\s>]+)/gi, "")
    .replace(/(?:xlink:)?href\s*=\s*(?:"https?:[^"]*"|'https?:[^']*')/gi, "");
  return cleaned.includes("<svg") ? cleaned : null;
}

/** Generates a self-contained, air-gapped HTML5 `.nmr.html` collaborator viewer (zero network calls). */
export function generateAirgappedNmrHtml(bundle: AirgappedStudyBundle): string {
  const title = bundle.title.trim() || "BondSmith Collaborator NMR Viewer";
  const generatedAt = bundle.generatedAtIso || new Date().toISOString();
  const version = bundle.bondsmithVersion || "1.2.0";

  const sanitizedBundle: AirgappedStudyBundle = {
    ...bundle,
    title,
    generatedAtIso: generatedAt,
    bondsmithVersion: version,
    compounds: bundle.compounds.map((c) => ({
      ...c,
      structureSvg: sanitizeInlineSvg(c.structureSvg),
      spectra1D: c.spectra1D.map((s) => ({
        ...s,
        // Cap embedded 1D trace length so single-file exports stay compact and snappy offline.
        ppmAxis: s.ppmAxis && s.ppmAxis.length > 4096 ? decimateArray(s.ppmAxis, 4096) : s.ppmAxis,
        intensities:
          s.intensities && s.intensities.length > 4096
            ? decimateArray(s.intensities, 4096)
            : s.intensities,
      })),
    })),
  };

  const payloadJson = safeInlineJson(sanitizedBundle);

  return `<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<meta http-equiv="Content-Security-Policy" content="${STRICT_AIRGAPPED_CSP}">
<title>${escapeHtml(title)} — Air-Gapped NMR Viewer</title>
<style>
:root{--bg:#f8f7f4;--card:#ffffff;--ink:#16181d;--muted:#5c6270;--line:#dcdad3;--accent:#9e1b32;--blue:#0072b2;--teal:#009e73;--amber:#d55e00;--mono:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;--sans:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,sans-serif}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--ink);font:13px/1.45 var(--sans);padding:16px}
.shell{max-width:1180px;margin:0 auto;display:flex;flex-direction:column;gap:12px}
.topbar{display:flex;flex-wrap:wrap;align-items:center;justify-content:space-between;gap:10px;padding:12px 16px;background:var(--card);border:1px solid var(--line);border-radius:10px}
.title-wrap h1{margin:0;font-size:16px;font-weight:700;letter-spacing:-.01em}
.sub{font-size:11.5px;color:var(--muted);margin-top:2px}
.pill-row{display:flex;flex-wrap:wrap;gap:6px;align-items:center}
.pill{font:600 10.5px/1.2 var(--mono);padding:3px 8px;border-radius:999px;border:1px solid var(--line);background:#f2f0ea;color:var(--ink)}
.pill.ok{border-color:#84c9a8;background:#e8f7ef;color:#0e6245}
.pill.warn{border-color:#e5a4a4;background:#fdecec;color:#9b1c1c}
.pill.airgap{border-color:#a5c7e3;background:#eaf4fc;color:#0b4f7c}
.grid{display:grid;grid-template-columns:320px minmax(0,1fr);gap:12px}
@media(max-width:860px){.grid{grid-template-columns:1fr}}
.card{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:12px 14px;display:flex;flex-direction:column;gap:10px}
.sec-head{display:flex;align-items:center;justify-content:space-between;gap:8px;flex-wrap:wrap}
.sec-label{font:700 10.5px/1 var(--sans);letter-spacing:.06em;text-transform:uppercase;color:var(--muted)}
.cmpd-tabs{display:flex;flex-wrap:wrap;gap:5px}
.btn{font:600 11.5px/1.2 var(--sans);padding:6px 10px;border-radius:7px;border:1px solid var(--line);background:#faf9f6;color:var(--ink);cursor:pointer}
.btn:hover{border-color:#b5b1a6;background:#f0eee8}
.btn.active{border-color:var(--accent);background:#faeef0;color:var(--accent)}
.btn.primary{border-color:var(--accent);background:var(--accent);color:#fff}
.btn.primary:hover{filter:brightness(1.06)}
.svg-box{border:1px solid var(--line);border-radius:8px;background:#fff;min-height:170px;display:flex;align-items:center;justify-content:center;padding:8px;overflow:hidden}
.svg-box svg{max-width:100%;max-height:220px;height:auto}
.meta-kv{display:grid;grid-template-columns:auto 1fr;gap:4px 10px;font-size:11.5px}
.meta-kv dt{color:var(--muted);font-weight:600}
.meta-kv dd{margin:0;font-family:var(--mono);overflow-wrap:anywhere}
.exp-box{font:11.5px/1.5 var(--mono);background:#faf9f6;border:1px solid var(--line);border-radius:7px;padding:8px 10px;white-space:pre-wrap;max-height:130px;overflow:auto;user-select:text}
.toolbar{display:flex;flex-wrap:wrap;align-items:center;gap:6px}
.canvas-wrap{position:relative;border:1px solid var(--line);border-radius:8px;background:#fff;overflow:hidden}
canvas{display:block;width:100%;height:340px;cursor:crosshair;touch-action:none}
.hud{display:flex;flex-wrap:wrap;align-items:center;justify-content:space-between;gap:8px;font:11px/1.2 var(--mono);color:var(--muted);padding:6px 10px;border-top:1px solid var(--line);background:#faf9f6}
.prov-box{border:1px solid var(--line);border-radius:8px;padding:8px 10px;background:#faf9f6;display:flex;flex-direction:column;gap:4px}
.prov-hash{font:10.5px/1.3 var(--mono);color:var(--ink);overflow-wrap:anywhere}
table{width:100%;border-collapse:collapse;font-size:11.5px}
th,td{padding:5px 7px;border-bottom:1px solid var(--line);text-align:left}
th{font:600 10.5px/1.2 var(--sans);color:var(--muted);background:#faf9f6}
.mono{font-family:var(--mono)}
.toast{position:fixed;right:18px;bottom:18px;padding:8px 12px;border-radius:8px;background:#16181d;color:#fff;font-size:12px;opacity:0;pointer-events:none;transition:opacity .18s}
.toast.show{opacity:.95}
</style>
</head>
<body>
<div class="shell">
  <header class="topbar">
    <div class="title-wrap">
      <h1 id="study-title">${escapeHtml(title)}</h1>
      <div class="sub" id="study-meta">Generated offline by BondSmith v${escapeHtml(version)} · ${escapeHtml(generatedAt.slice(0, 19).replace("T", " "))} UTC</div>
    </div>
    <div class="pill-row">
      <span class="pill airgap">Air-Gapped · 0 Network Calls</span>
      <span class="pill" id="audit-pill"></span>
    </div>
  </header>

  <div class="cmpd-tabs" id="cmpd-tabs"></div>

  <div class="grid">
    <section class="card">
      <div class="sec-head">
        <span class="sec-label">Structure &amp; Characterization</span>
        <span class="pill" id="hrms-pill"></span>
      </div>
      <div class="svg-box" id="structure-svg"></div>
      <dl class="meta-kv" id="compound-meta"></dl>
      <div class="toolbar">
        <button type="button" class="btn primary" id="btn-copy-smiles">Copy SMILES</button>
        <button type="button" class="btn" id="btn-copy-exp">Copy Experimental Text</button>
        <button type="button" class="btn" id="btn-dl-cdx">Download .cdx</button>
      </div>
      <div class="exp-box" id="exp-text"></div>
      <div class="prov-box" id="prov-box">
        <div class="sec-head"><span class="sec-label">Raw-FID Provenance</span><span class="mono" id="prov-spec"></span></div>
        <div class="prov-hash" id="prov-hash"></div>
      </div>
    </section>

    <section class="card">
      <div class="sec-head">
        <span class="sec-label">Interactive NMR Viewer</span>
        <div class="toolbar">
          <button type="button" class="btn active" id="btn-mode-1d">1D NMR</button>
          <button type="button" class="btn" id="btn-mode-2d">2D Contour</button>
          <button type="button" class="btn" id="btn-fulmer">Fulmer Impurities: Off</button>
          <button type="button" class="btn" id="btn-reset-view">Reset Zoom</button>
          <button type="button" class="btn" id="btn-2d-up" style="display:none">Lvl +</button>
          <button type="button" class="btn" id="btn-2d-dn" style="display:none">Lvl −</button>
        </div>
      </div>
      <div class="canvas-wrap">
        <canvas id="nmr-canvas"></canvas>
        <div class="hud">
          <span id="cursor-readout">Hover spectrum to inspect · Drag to zoom · Shift+Drag to pan · Wheel to zoom</span>
          <span id="peak-readout"></span>
        </div>
      </div>
      <div class="sec-head"><span class="sec-label" id="table-title">Multiplets / Cross-Peaks</span></div>
      <div style="max-height:190px;overflow:auto">
        <table id="peak-table"><thead></thead><tbody></tbody></table>
      </div>
    </section>
  </div>
</div>
<div class="toast" id="toast" role="status" aria-live="polite"></div>

<script id="bondsmith-bundle" type="application/json">${payloadJson}</script>
<script>
(function(){
"use strict";
var DATA=JSON.parse(document.getElementById("bondsmith-bundle").textContent);
var FULMER={
  cdcl3:[["CHCl3",7.26],["H2O",1.56],["EtOAc",4.12],["EtOAc",2.05],["EtOAc",1.26],["DCM",5.30],["Grease",0.07],["Acetone",2.17],["THF",3.76],["THF",1.85]],
  dmso:[["DMSO-d5",2.50],["H2O",3.33],["EtOAc",4.03],["EtOAc",1.99],["EtOAc",1.17],["DCM",5.76],["Acetone",2.09]],
  cd3od:[["CD2HOD",3.31],["HDO",4.87],["EtOAc",4.09],["EtOAc",2.01],["EtOAc",1.24],["DCM",5.49]],
  d2o:[["HDO",4.79],["Acetone",2.22],["MeOH",3.34]],
  cd2cl2:[["CHDCl2",5.32],["H2O",1.52],["EtOAc",4.09],["EtOAc",2.01],["EtOAc",1.24]],
  acetone:[["Acetone-d5",2.05],["H2O",2.84],["EtOAc",4.05],["EtOAc",1.97],["EtOAc",1.20]]
};
var state={cIdx:0,mode:"1d",fulmer:false,v1:{l:12,r:-0.5,fl:12,fr:-0.5},v2:{x0:0,x1:10,y0:0,y1:160,fx0:0,fx1:10,fy0:0,fy1:160,scale:1},drag:null,hover:null};
var cvs=document.getElementById("nmr-canvas"),ctx=cvs.getContext("2d");
var toastEl=document.getElementById("toast"),toastTimer=null;
function notify(m){toastEl.textContent=m;toastEl.classList.add("show");clearTimeout(toastTimer);toastTimer=setTimeout(function(){toastEl.classList.remove("show");},2200);}
function curCmpd(){return DATA.compounds[state.cIdx]||DATA.compounds[0];}
function cur1D(){var c=curCmpd();return (c&&c.spectra1D&&c.spectra1D[0])||null;}
function cur2D(){var c=curCmpd();return (c&&c.spectra2D&&c.spectra2D[0])||null;}
function solventKey(s){var t=String(s||"cdcl3").toLowerCase();if(t.indexOf("dmso")>=0)return"dmso";if(t.indexOf("cd3od")>=0||t.indexOf("meod")>=0)return"cd3od";if(t.indexOf("d2o")>=0)return"d2o";if(t.indexOf("cd2cl2")>=0)return"cd2cl2";if(t.indexOf("acetone")>=0)return"acetone";return"cdcl3";}
function synthTrace(s){
  var n=640,ax=[],ys=[],l=s.ppmLeft,r=s.ppmRight;
  for(var i=0;i<n;i++){var p=l-(i/(n-1))*(l-r),y=0;
    for(var m=0;m<s.multiplets.length;m++){var mp=s.multiplets[m],g=Math.max(0.012,(mp.ppmHigh-mp.ppmLow)*0.22),d=p-mp.ppmCenter,amp=Math.max(0.3,mp.normalizedH||1);y+=amp*(g*g)/(d*d+g*g);}
    ax.push(p);ys.push(y);
  }
  return {ppmAxis:ax,intensities:ys};
}
function resetBounds(){
  var s1=cur1D(),s2=cur2D();
  if(s1){state.v1={l:s1.ppmLeft,r:s1.ppmRight,fl:s1.ppmLeft,fr:s1.ppmRight};}
  if(s2){state.v2={x0:s2.f2MinPpm,x1:s2.f2MaxPpm,y0:s2.f1MinPpm,y1:s2.f1MaxPpm,fx0:s2.f2MinPpm,fx1:s2.f2MaxPpm,fy0:s2.f1MinPpm,fy1:s2.f1MaxPpm,scale:1};}
}
function renderMeta(){
  var c=curCmpd(); if(!c)return;
  var auditEl=document.getElementById("audit-pill");
  if(DATA.auditSummary){
    auditEl.textContent=DATA.auditSummary.isSubmittable?"Reviewer #2 Audit: Pass ("+DATA.auditSummary.advisoryCount+" advisories)":"Audit: "+DATA.auditSummary.hardBlockerCount+" blocker(s)";
    auditEl.className="pill "+(DATA.auditSummary.isSubmittable?"ok":"warn");
  }else{auditEl.textContent="Offline Archive";auditEl.className="pill";}
  var hp=document.getElementById("hrms-pill");
  if(typeof c.hrmsFoundMz==="number"&&typeof c.hrmsDeltaPpm==="number"&&Math.abs(c.hrmsDeltaPpm)<=5){
    hp.textContent="HRMS ✓ ("+(c.hrmsDeltaPpm>=0?"+":"")+c.hrmsDeltaPpm.toFixed(2)+" ppm)";hp.className="pill ok";
  }else if(typeof c.hrmsFoundMz==="number"){
    hp.textContent="HRMS Out-of-Spec";hp.className="pill warn";
  }else{hp.textContent="HRMS Unverified";hp.className="pill";}
  var svgBox=document.getElementById("structure-svg");
  svgBox.innerHTML=c.structureSvg||'<div style="color:#5c6270;font-family:monospace;padding:12px">'+c.smiles.replace(/</g,"&lt;")+'</div>';
  var kv=document.getElementById("compound-meta");
  kv.innerHTML="<dt>Compound</dt><dd>"+c.code+" · "+c.name.replace(/</g,"&lt;")+"</dd>"+
    "<dt>Formula</dt><dd>"+(c.formula||"—").replace(/</g,"&lt;")+"</dd>"+
    "<dt>Exact Mass</dt><dd>"+(typeof c.exactMass==="number"?c.exactMass.toFixed(4)+" Da":"—")+"</dd>"+
    "<dt>Exp. HRMS</dt><dd>"+(typeof c.hrmsFoundMz==="number"?c.hrmsFoundMz.toFixed(4)+(typeof c.hrmsDeltaPpm==="number"?" (Δ "+(c.hrmsDeltaPpm>=0?"+":"")+c.hrmsDeltaPpm.toFixed(2)+" ppm)":""):"Not provided")+"</dd>"+
    "<dt>SMILES</dt><dd>"+(c.smiles||"—").replace(/</g,"&lt;")+"</dd>";
  document.getElementById("exp-text").textContent=c.experimentalText||"No experimental text embedded.";
  var s1=cur1D(),s2=cur2D();
  document.getElementById("prov-spec").textContent=s1?(s1.nucleus+" · "+s1.spectrometerMhz.toFixed(0)+" MHz · "+s1.solvent+" · "+s1.pulprog):(s2?(s2.experiment+" · "+s2.solvent):"No FID");
  document.getElementById("prov-hash").textContent="SHA-256: "+((s1&&s1.rawSha256)||"Not recorded in export");
  var has2d=Boolean(s2&&s2.levels&&s2.levels.length>0);
  document.getElementById("btn-mode-2d").disabled=!has2d;
  document.getElementById("btn-mode-2d").style.opacity=has2d?"1":"0.45";
  if(state.mode==="2d"&&!has2d)state.mode="1d";
  document.getElementById("btn-mode-1d").classList.toggle("active",state.mode==="1d");
  document.getElementById("btn-mode-2d").classList.toggle("active",state.mode==="2d");
  document.getElementById("btn-2d-up").style.display=state.mode==="2d"?"inline-block":"none";
  document.getElementById("btn-2d-dn").style.display=state.mode==="2d"?"inline-block":"none";
  renderTable();
}
function renderTable(){
  var th=document.querySelector("#peak-table thead"),tb=document.querySelector("#peak-table tbody");
  if(state.mode==="1d"){
    var s1=cur1D();
    document.getElementById("table-title").textContent="1D Multiplets ("+(s1?s1.multiplets.length:0)+")";
    th.innerHTML="<tr><th>ID</th><th>δ (ppm)</th><th>Range</th><th>Mult</th><th>J (Hz)</th><th>nH</th></tr>";
    tb.innerHTML=(s1?s1.multiplets:[]).map(function(m){
      return "<tr><td class=mono>"+(m.label||m.id)+"</td><td class=mono>"+m.ppmCenter.toFixed(2)+"</td><td class=mono>"+m.ppmHigh.toFixed(2)+"–"+m.ppmLow.toFixed(2)+"</td><td class=mono>"+m.multiplicity+"</td><td class=mono>"+(m.jHz&&m.jHz.length?m.jHz.map(function(j){return j.toFixed(1);}).join(", "):"—")+"</td><td class=mono>"+(typeof m.normalizedH==="number"?m.normalizedH.toFixed(2):"—")+"</td></tr>";
    }).join("");
  }else{
    var s2=cur2D();
    document.getElementById("table-title").textContent="2D Cross-Peaks ("+(s2?s2.crossPeaks.length:0)+")";
    th.innerHTML="<tr><th>ID</th><th>F2 (ppm)</th><th>F1 (ppm)</th><th>Phase</th><th>Label</th></tr>";
    tb.innerHTML=(s2?s2.crossPeaks:[]).map(function(p){
      return "<tr><td class=mono>"+p.id+"</td><td class=mono>"+p.f2Ppm.toFixed(2)+"</td><td class=mono>"+p.f1Ppm.toFixed(1)+"</td><td class=mono>"+(p.isPositive?"+":"−")+"</td><td>"+(p.label||"—").replace(/</g,"&lt;")+"</td></tr>";
    }).join("");
  }
}
function draw(){
  var dpr=window.devicePixelRatio||1,rect=cvs.getBoundingClientRect();
  var w=Math.max(300,Math.floor(rect.width)),h=Math.max(260,Math.floor(rect.height));
  if(cvs.width!==w*dpr||cvs.height!==h*dpr){cvs.width=w*dpr;cvs.height=h*dpr;}
  ctx.setTransform(dpr,0,0,dpr,0,0);
  ctx.clearRect(0,0,w,h);ctx.fillStyle="#ffffff";ctx.fillRect(0,0,w,h);
  var padL=48,padR=16,padT=18,padB=32,pw=w-padL-padR,ph=h-padT-padB;
  if(state.mode==="1d"){
    var s1=cur1D(); if(!s1){ctx.fillStyle="#5c6270";ctx.fillText("No 1D NMR trace embedded.",padL,padT+24);return;}
    var tr=(s1.ppmAxis&&s1.intensities&&s1.ppmAxis.length>1)?s1:synthTrace(s1);
    var v=state.v1,span=Math.max(1e-4,v.l-v.r);
    var xOf=function(ppm){return padL+((v.l-ppm)/span)*pw;};
    var yMin=0,yMax=1e-6;
    for(var i=0;i<tr.ppmAxis.length;i++){var p=tr.ppmAxis[i];if(p<=v.l&&p>=v.r){var val=tr.intensities[i];if(val<yMin)yMin=val;if(val>yMax)yMax=val;}}
    var ySpan=Math.max(1e-6,(yMax-yMin)*1.12);
    var yOf=function(val){return padT+ph-((val-yMin)/ySpan)*ph;};
    ctx.strokeStyle="#e5e3dc";ctx.lineWidth=1;ctx.beginPath();ctx.moveTo(padL,padT+ph);ctx.lineTo(padL+pw,padT+ph);ctx.stroke();
    ctx.fillStyle="#5c6270";ctx.font="10px ui-monospace,monospace";ctx.textAlign="center";
    for(var t=0;t<=8;t++){var tp=v.l-(t/8)*span,tx=xOf(tp);ctx.beginPath();ctx.moveTo(tx,padT+ph);ctx.lineTo(tx,padT+ph+4);ctx.stroke();ctx.fillText(tp.toFixed(2),tx,padT+ph+16);}
    ctx.fillText("δ ("+s1.nucleus+", ppm)",padL+pw/2,h-4);
    if(state.fulmer){
      var impList=FULMER[solventKey(s1.solvent)]||FULMER.cdcl3;
      var c=curCmpd();
      var extra=(c&&c.impurities)||[];
      var markers=impList.slice();
      for(var ei=0;ei<extra.length;ei++){var ex=extra[ei];for(var si=0;si<ex.shiftsPpm.length;si++){markers.push([ex.shortName||ex.name,ex.shiftsPpm[si]]);}}
      ctx.save();ctx.strokeStyle="rgba(213,94,0,0.55)";ctx.setLineDash([3,3]);ctx.fillStyle="#b44c00";ctx.font="9.5px ui-monospace,monospace";
      for(var fi=0;fi<markers.length;fi++){var fp=markers[fi][1];if(fp<=v.l&&fp>=v.r){var fx=xOf(fp);ctx.beginPath();ctx.moveTo(fx,padT);ctx.lineTo(fx,padT+ph);ctx.stroke();ctx.fillText(markers[fi][0],fx,padT+10+(fi%2)*10);}}
      ctx.restore();
    }
    ctx.strokeStyle="#0f3d6e";ctx.lineWidth=1.2;ctx.beginPath();var started=false;
    for(var k=0;k<tr.ppmAxis.length;k++){var pp=tr.ppmAxis[k];if(pp<=v.l+span*0.02&&pp>=v.r-span*0.02){var cx=xOf(pp),cy=yOf(tr.intensities[k]);if(!started){ctx.moveTo(cx,cy);started=true;}else ctx.lineTo(cx,cy);}}
    ctx.stroke();
    ctx.fillStyle="#9e1b32";ctx.font="9.5px ui-monospace,monospace";ctx.textAlign="center";
    for(var mi=0;mi<s1.multiplets.length;mi++){var mp=s1.multiplets[mi];if(mp.ppmCenter<=v.l&&mp.ppmCenter>=v.r){var mx=xOf(mp.ppmCenter);ctx.fillText(mp.ppmCenter.toFixed(2),mx,padT+12);}}
  }else{
    var s2=cur2D(); if(!s2){ctx.fillStyle="#5c6270";ctx.fillText("No 2D spectrum embedded.",padL,padT+24);return;}
    var v2=state.v2,sx=Math.max(1e-4,v2.x1-v2.x0),sy=Math.max(1e-4,v2.y1-v2.y0);
    var x2=function(f2){return padL+((v2.x1-f2)/sx)*pw;};
    var y2=function(f1){return padT+((f1-v2.y0)/sy)*ph;};
    ctx.strokeStyle="#d7d4cb";ctx.lineWidth=1;ctx.strokeRect(padL,padT,pw,ph);
    ctx.fillStyle="#5c6270";ctx.font="10px ui-monospace,monospace";ctx.textAlign="center";
    for(var ix=0;ix<=6;ix++){var fx=v2.x1-(ix/6)*sx;ctx.fillText(fx.toFixed(1),x2(fx),padT+ph+15);}
    ctx.textAlign="right";
    for(var iy=0;iy<=5;iy++){var fy=v2.y0+(iy/5)*sy;ctx.fillText(fy.toFixed(0),padL-6,y2(fy)+3);}
    ctx.save();ctx.beginPath();ctx.rect(padL,padT,pw,ph);ctx.clip();
    // Sparse-tiled 2D contour viewport culling
    for(var li=0;li<s2.levels.length;li++){
      var lv=s2.levels[li];
      if(Math.abs(lv.levelValue)<0.0001*v2.scale)continue;
      if(li%Math.max(1,Math.floor(v2.scale))!==0&&v2.scale>1.8)continue;
      ctx.strokeStyle=lv.isPositive?"#0072b2":"#d55e00";ctx.lineWidth=1;ctx.beginPath();
      var segs=lv.segments;
      for(var si=0;si+3<segs.length;si+=4){
        var ax0=segs[si],ay0=segs[si+1],ax1=segs[si+2],ay1=segs[si+3];
        if((ax0<v2.x0&&ax1<v2.x0)||(ax0>v2.x1&&ax1>v2.x1)||(ay0<v2.y0&&ay1<v2.y0)||(ay0>v2.y1&&ay1>v2.y1))continue;
        ctx.moveTo(x2(ax0),y2(ay0));ctx.lineTo(x2(ax1),y2(ay1));
      }
      ctx.stroke();
    }
    for(var pi=0;pi<s2.crossPeaks.length;pi++){
      var cp=s2.crossPeaks[pi];
      if(cp.f2Ppm<v2.x0||cp.f2Ppm>v2.x1||cp.f1Ppm<v2.y0||cp.f1Ppm>v2.y1)continue;
      var px=x2(cp.f2Ppm),py=y2(cp.f1Ppm);
      ctx.strokeStyle=cp.isPositive?"#004e7c":"#9e1b32";ctx.beginPath();ctx.moveTo(px-4,py);ctx.lineTo(px+4,py);ctx.moveTo(px,py-4);ctx.lineTo(px,py+4);ctx.stroke();
    }
    ctx.restore();
  }
  if(state.drag&&state.drag.mode==="box"){
    ctx.fillStyle="rgba(0,114,178,0.12)";ctx.strokeStyle="#0072b2";ctx.lineWidth=1;
    var bx=Math.min(state.drag.x0,state.drag.x1),bw=Math.abs(state.drag.x1-state.drag.x0);
    var by=state.mode==="2d"?Math.min(state.drag.y0,state.drag.y1):padT;
    var bh=state.mode==="2d"?Math.abs(state.drag.y1-state.drag.y0):ph;
    ctx.fillRect(bx,by,bw,bh);ctx.strokeRect(bx,by,bw,bh);
  }
}
cvs.addEventListener("pointerdown",function(e){
  var r=cvs.getBoundingClientRect(),x=e.clientX-r.left,y=e.clientY-r.top;
  cvs.setPointerCapture(e.pointerId);
  state.drag={mode:e.shiftKey?"pan":"box",x0:x,y0:y,x1:x,y1:y,v1:Object.assign({},state.v1),v2:Object.assign({},state.v2)};
});
cvs.addEventListener("pointermove",function(e){
  var r=cvs.getBoundingClientRect(),x=e.clientX-r.left,y=e.clientY-r.top,padL=48,padR=16,padT=18,padB=32,pw=Math.max(1,r.width-padL-padR),ph=Math.max(1,r.height-padT-padB);
  if(state.mode==="1d"){
    var ppm=state.v1.l-((x-padL)/pw)*(state.v1.l-state.v1.r);
    document.getElementById("cursor-readout").textContent="δ "+ppm.toFixed(3)+" ppm";
    var s1=cur1D(),best=null,bd=0.12;
    if(s1)for(var i=0;i<s1.multiplets.length;i++){var d=Math.abs(s1.multiplets[i].ppmCenter-ppm);if(d<bd){bd=d;best=s1.multiplets[i];}}
    document.getElementById("peak-readout").textContent=best?((best.label||best.id)+": "+best.ppmCenter.toFixed(2)+" ppm ("+best.multiplicity+(best.jHz&&best.jHz.length?", J="+best.jHz.map(function(j){return j.toFixed(1);}).join(",")+" Hz":"")+")"):"";
  }else{
    var f2=state.v2.x1-((x-padL)/pw)*(state.v2.x1-state.v2.x0);
    var f1=state.v2.y0+((y-padT)/ph)*(state.v2.y1-state.v2.y0);
    document.getElementById("cursor-readout").textContent="F2 "+f2.toFixed(3)+" ppm · F1 "+f1.toFixed(2)+" ppm";
  }
  if(!state.drag)return;
  state.drag.x1=x;state.drag.y1=y;
  if(state.drag.mode==="pan"){
    if(state.mode==="1d"){var dppm=((x-state.drag.x0)/pw)*(state.drag.v1.l-state.drag.v1.r);state.v1.l=state.drag.v1.l+dppm;state.v1.r=state.drag.v1.r+dppm;}
    else{var dx=((x-state.drag.x0)/pw)*(state.drag.v2.x1-state.drag.v2.x0),dy=((y-state.drag.y0)/ph)*(state.drag.v2.y1-state.drag.v2.y0);state.v2.x0=state.drag.v2.x0+dx;state.v2.x1=state.drag.v2.x1+dx;state.v2.y0=state.drag.v2.y0-dy;state.v2.y1=state.drag.v2.y1-dy;}
  }
  draw();
});
cvs.addEventListener("pointerup",function(){
  if(!state.drag)return;
  var r=cvs.getBoundingClientRect(),padL=48,padR=16,padT=18,padB=32,pw=Math.max(1,r.width-padL-padR),ph=Math.max(1,r.height-padT-padB);
  if(state.drag.mode==="box"&&Math.abs(state.drag.x1-state.drag.x0)>10){
    var xA=Math.min(state.drag.x0,state.drag.x1),xB=Math.max(state.drag.x0,state.drag.x1);
    if(state.mode==="1d"){
      var span=state.v1.l-state.v1.r;
      var nl=state.v1.l-((xA-padL)/pw)*span,nr=state.v1.l-((xB-padL)/pw)*span;
      if(nl-nr>0.01){state.v1.l=nl;state.v1.r=nr;}
    }else if(Math.abs(state.drag.y1-state.drag.y0)>10){
      var yA=Math.min(state.drag.y0,state.drag.y1),yB=Math.max(state.drag.y0,state.drag.y1);
      var sx=state.v2.x1-state.v2.x0,sy=state.v2.y1-state.v2.y0;
      state.v2.x1=state.v2.x1-((xA-padL)/pw)*sx;state.v2.x0=state.v2.x1-((xB-xA)/pw)*sx;
      var ny0=state.v2.y0+((yA-padT)/ph)*sy,ny1=state.v2.y0+((yB-padT)/ph)*sy;
      state.v2.y0=ny0;state.v2.y1=ny1;
    }
  }
  state.drag=null;draw();
});
cvs.addEventListener("wheel",function(e){
  e.preventDefault();
  var factor=e.deltaY>0?1.2:0.82;
  if(state.mode==="1d"){var c=(state.v1.l+state.v1.r)/2,hs=((state.v1.l-state.v1.r)/2)*factor;state.v1.l=Math.min(state.v1.fl,c+hs);state.v1.r=Math.max(state.v1.fr,c-hs);}
  else{var cx=(state.v2.x0+state.v2.x1)/2,cy=(state.v2.y0+state.v2.y1)/2,hx=((state.v2.x1-state.v2.x0)/2)*factor,hy=((state.v2.y1-state.v2.y0)/2)*factor;state.v2.x0=cx-hx;state.v2.x1=cx+hx;state.v2.y0=cy-hy;state.v2.y1=cy+hy;}
  draw();
},{passive:false});
document.getElementById("btn-mode-1d").onclick=function(){state.mode="1d";renderMeta();draw();};
document.getElementById("btn-mode-2d").onclick=function(){if(cur2D()){state.mode="2d";renderMeta();draw();}};
document.getElementById("btn-fulmer").onclick=function(){state.fulmer=!state.fulmer;this.classList.toggle("active",state.fulmer);this.textContent="Fulmer Impurities: "+(state.fulmer?"On":"Off");draw();};
document.getElementById("btn-reset-view").onclick=function(){resetBounds();draw();};
document.getElementById("btn-2d-up").onclick=function(){state.v2.scale=Math.min(8,state.v2.scale*1.35);draw();};
document.getElementById("btn-2d-dn").onclick=function(){state.v2.scale=Math.max(0.25,state.v2.scale/1.35);draw();};
function copyClip(txt,lbl){if(navigator.clipboard&&navigator.clipboard.writeText){navigator.clipboard.writeText(txt).then(function(){notify("Copied "+lbl);}).catch(function(){notify("Copy blocked by browser");});}else{notify("Clipboard unavailable");}}
document.getElementById("btn-copy-smiles").onclick=function(){var c=curCmpd();copyClip(c?c.smiles:"","SMILES");};
document.getElementById("btn-copy-exp").onclick=function(){var c=curCmpd();copyClip(c?c.experimentalText:"","Experimental text");};
document.getElementById("btn-dl-cdx").onclick=function(){
  var c=curCmpd(); if(!c)return;
  var slug=(c.code+"_"+c.name).replace(/[^A-Za-z0-9_-]+/g,"_").slice(0,48)||"compound";
  var blob,fname;
  if(c.cdxBase64){
    var bin=atob(c.cdxBase64),arr=new Uint8Array(bin.length);
    for(var i=0;i<bin.length;i++)arr[i]=bin.charCodeAt(i);
    blob=new Blob([arr],{type:"chemical/x-cdx"});fname=slug+".cdx";
  }else{
    blob=new Blob([c.molText||(c.smiles+"\\n")],{type:"chemical/x-mdl-molfile"});fname=slug+".mol";
  }
  var u=URL.createObjectURL(blob),a=document.createElement("a");a.href=u;a.download=fname;document.body.appendChild(a);a.click();document.body.removeChild(a);setTimeout(function(){URL.revokeObjectURL(u);},1000);
  notify("Downloaded "+fname);
};
var tabs=document.getElementById("cmpd-tabs");
if(DATA.compounds.length>1){
  DATA.compounds.forEach(function(c,idx){
    var b=document.createElement("button");b.type="button";b.className="btn"+(idx===0?" active":"");b.textContent=c.code+": "+c.name;
    b.onclick=function(){state.cIdx=idx;Array.prototype.forEach.call(tabs.children,function(el,j){el.classList.toggle("active",j===idx);});resetBounds();renderMeta();draw();};
    tabs.appendChild(b);
  });
}
resetBounds();renderMeta();draw();window.addEventListener("resize",draw);
})();
</script>
</body>
</html>`;
}

function decimateArray(values: readonly number[], maxLen: number): number[] {
  if (values.length <= maxLen) return [...values];
  const out: number[] = [];
  const step = (values.length - 1) / (maxLen - 1);
  for (let i = 0; i < maxLen; i++) {
    out.push(values[Math.round(i * step)] ?? 0);
  }
  return out;
}
