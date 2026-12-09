// Front end of the buckling tool. Plain JavaScript and SVG, no libraries.
"use strict";

const $ = (id) => document.getElementById(id);
const S = {
  layup: "crossply", side: "symmetry", bs: 150, beta: 1.69, tol: 0.05, start: "network",
  range: null, checked: [], result: null, modeWhich: "check", busy: false,
};
const C = { ink: "#1b2733", net: "#9c3d7a", chk: "#1baf7a", gbt: "#2a78d6", muted: "#7b8692", rule: "#d9dee4" };
const fmt = (v, d = 2) => (v == null || !isFinite(v) ? "–" : v.toFixed(d));

async function api(path, body) {
  let r;
  try {
    r = await fetch(path, body === undefined ? {} : { method: "POST", body: typeof body === "string" ? body : JSON.stringify(body) });
  } catch (e) {
    throw new Error("The tool is not answering: it has stopped. Look at the terminal window for the message, then start it again with python tool\\app.py.");
  }
  const ct = r.headers.get("Content-Type") || "";
  const data = ct.includes("json") ? await r.json() : await r.text();
  if (!r.ok) throw new Error(data.error || data);
  return data;
}

// ------------------------------------------------------------------ small SVG helpers
const NS = "http://www.w3.org/2000/svg";
function el(tag, attrs = {}, parent) {
  const e = document.createElementNS(NS, tag);
  for (const k in attrs) e.setAttribute(k, attrs[k]);
  if (parent) parent.appendChild(e);
  return e;
}
function niceTicks(lo, hi, n = 5) {
  const span = hi - lo || 1, raw = span / n, mag = Math.pow(10, Math.floor(Math.log10(raw)));
  const step = [1, 2, 2.5, 5, 10].map((m) => m * mag).find((s) => span / s <= n) || 10 * mag;
  const t = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi + 1e-9; v += step) t.push(+v.toFixed(10));
  return t;
}
function frame(svg, box, x, y, xt, yt, xlab, ylab, ylog = false) {
  const g = el("g", { class: "axis" }, svg);
  for (const v of yt) {
    const yy = y(v);
    el("line", { x1: box.l, x2: box.r, y1: yy, y2: yy, class: "gridline" }, g);
    const t = el("text", { x: box.l - 6, y: yy + 3.5, "text-anchor": "end" }, g);
    t.textContent = ylog ? (v >= 1 ? v.toFixed(0) : v >= 0.1 ? v.toFixed(1) : v.toFixed(2)) + " %" : v;
  }
  for (const v of xt) {
    const xx = x(v);
    el("line", { x1: xx, x2: xx, y1: box.b, y2: box.b + 4 }, g);
    const t = el("text", { x: xx, y: box.b + 16, "text-anchor": "middle" }, g);
    t.textContent = v;
  }
  el("path", { d: `M${box.l},${box.t}V${box.b}H${box.r}`, fill: "none" }, g);
  if (xlab) { const t = el("text", { x: (box.l + box.r) / 2, y: box.b + 32, "text-anchor": "middle", class: "alabel" }, svg); t.textContent = xlab; }
  if (ylab) {
    const t = el("text", { x: 14, y: (box.t + box.b) / 2, "text-anchor": "middle", class: "alabel", transform: `rotate(-90 14 ${(box.t + box.b) / 2})` }, svg);
    const m = ylab.match(/^N(cr)(.*)$/);
    if (m) { t.textContent = "N"; const s = el("tspan", { "baseline-shift": "sub", "font-size": "9" }, t); s.textContent = "cr"; const r = el("tspan", {}, t); r.textContent = m[2]; }
    else t.textContent = ylab;
  }
}
const path = (pts) => pts.map((p, i) => (i ? "L" : "M") + p[0].toFixed(1) + "," + p[1].toFixed(1)).join("");

// ------------------------------------------------------------------ setup
async function init() {
  const o = await api("/api/options");
  S.range = o.range;
  const sel = $("layup");
  for (const [k, v] of Object.entries(o.layups)) sel.add(new Option(v, k));
  sel.value = S.layup;
  const seg = $("side");
  for (const [k, v] of Object.entries(o.sides)) {
    const b = document.createElement("button");
    b.dataset.v = k; b.textContent = k === "symmetry" ? "symmetry line" : "periodic cell"; b.title = v;
    if (k === S.side) b.classList.add("is-on");
    seg.appendChild(b);
  }
  for (const [id, key] of [["bs", "bs"], ["beta", "beta"]]) {
    for (const e of [$(id), $(id + "-r")]) { e.min = o.range[key][0]; e.max = o.range[key][1]; e.value = S[key]; }
    $(id + "-r").addEventListener("input", (ev) => { $(id).value = ev.target.value; setDesign(key, +ev.target.value); });
    $(id).addEventListener("change", (ev) => { const v = +ev.target.value; if (isFinite(v) && v > 0) { $(id + "-r").value = v; setDesign(key, v); } });
  }
  sel.addEventListener("change", () => setDesign("layup", sel.value));
  segment("side", (v) => setDesign("side", v));
  segment("start", (v) => (S.start = v));
  segment("mode-which", (v) => { S.modeWhich = v; drawMode(); });
  $("tol").addEventListener("change", (e) => (S.tol = +e.target.value));
  $("run").addEventListener("click", runCheck);
  document.querySelectorAll(".tab").forEach((t) => t.addEventListener("click", () => showView(t.dataset.view)));
  $("batch-run").addEventListener("click", runBatch);
  $("csv-file").addEventListener("change", async (e) => { const f = e.target.files[0]; if (f) $("csv").value = await f.text(); });
  drawConv(null);
  update();
}
function segment(id, cb) {
  $(id).addEventListener("click", (e) => {
    const b = e.target.closest("button"); if (!b) return;
    $(id).querySelectorAll("button").forEach((x) => x.classList.toggle("is-on", x === b));
    cb(b.dataset.v);
  });
}
function showView(v) {
  document.querySelectorAll(".tab").forEach((t) => { const on = t.dataset.view === v; t.classList.toggle("is-on", on); t.setAttribute("aria-selected", on); });
  $("view-single").hidden = v !== "single"; $("view-batch").hidden = v !== "batch";
}
function setDesign(k, v) { S[k] = v; update(); }

// ------------------------------------------------------------------ instant answers (on every change)
let pending = 0;
async function update() {
  const ticket = ++pending;
  const inside = S.bs >= S.range.bs[0] && S.bs <= S.range.bs[1] && S.beta >= S.range.beta[0] && S.beta <= S.range.beta[1];
  $("range-warn").hidden = inside;
  $("derived").textContent = `Panel length a = ${(S.beta * S.bs).toFixed(1)} mm`;
  const [b0, b1] = S.range.beta, n = 56;
  const betas = Array.from({ length: n }, (_, i) => b0 + ((b1 - b0) * i) / (n - 1));
  const pts = [[S.bs, S.beta], ...betas.map((b) => [S.bs, b])];
  if (!S.netReady) setStatus("Loading the network for this lay-up and side (first time only, a few seconds)…");
  try {
    const r = await api("/api/instant", { layup: S.layup, side: S.side, points: pts, models: ["hybrid_L120", "physics_L0"] });
    if (ticket !== pending) return;
    S.netReady = true; if (!S.busy) setStatus("");
    $("n-inst").innerHTML = `${fmt(r.hybrid_L120[0])}<small>N/mm</small>`;
    drawBeta(betas, r.hybrid_L120.slice(1), r.physics_L0.slice(1), r.hybrid_L120[0]);
    const cmp = await api("/api/compare", { side: S.side, bs: S.bs, beta: S.beta });
    if (ticket === pending) drawCompare(cmp);
  } catch (e) { setStatus(e.message, true); }
}
function setStatus(t, err = false) { const s = $("status"); s.textContent = t; s.classList.toggle("err", err); }

function drawBeta(betas, nh, np, now) {
  const svg = $("plot-beta"); svg.innerHTML = "";
  const box = { l: 58, r: 505, t: 12, b: 252 };
  const mine = S.checked.filter((c) => c.layup === S.layup && c.side === S.side && Math.abs(c.bs - S.bs) < 1e-6);
  const all = [...nh, ...np, ...mine.map((c) => c.N), ...mine.filter((c) => c.full).map((c) => c.full)];
  let lo = Math.min(...all), hi = Math.max(...all); const pad = 0.08 * (hi - lo || 1); lo -= pad; hi += pad;
  const x = (v) => box.l + ((v - S.range.beta[0]) / (S.range.beta[1] - S.range.beta[0])) * (box.r - box.l);
  const y = (v) => box.b - ((v - lo) / (hi - lo)) * (box.b - box.t);
  frame(svg, box, x, y, niceTicks(S.range.beta[0], S.range.beta[1], 6), niceTicks(lo, hi, 5), "aspect ratio β", "Ncr [N/mm]");
  el("path", { d: path(betas.map((b, i) => [x(b), y(np[i])])), fill: "none", stroke: C.net, "stroke-width": 1.6, "stroke-dasharray": "5 4" }, svg);
  el("path", { d: path(betas.map((b, i) => [x(b), y(nh[i])])), fill: "none", stroke: C.net, "stroke-width": 2 }, svg);
  if (S.beta >= S.range.beta[0] && S.beta <= S.range.beta[1]) {
    el("line", { x1: x(S.beta), x2: x(S.beta), y1: box.t, y2: box.b, stroke: C.ink, "stroke-width": 0.8, "stroke-dasharray": "2 3" }, svg);
    el("circle", { cx: x(S.beta), cy: y(now), r: 5, fill: "#fff", stroke: C.net, "stroke-width": 2 }, svg);
  }
  for (const c of mine) {
    el("rect", { x: x(c.beta) - 4, y: y(c.N) - 4, width: 8, height: 8, fill: C.chk }, svg);
    if (c.full) el("circle", { cx: x(c.beta), cy: y(c.full), r: 4.5, fill: "none", stroke: C.gbt, "stroke-width": 1.6 }, svg);
  }
  const t = el("text", { x: box.r, y: box.t + 10, "text-anchor": "end", class: "alabel" }, svg);
  t.textContent = `pitch ${S.bs} mm`;
}

function drawCompare(cmp) {
  const names = { crossply: "Cross-ply", quasiiso: "Quasi-isotropic", zerorich: "0°-rich", pm45: "±45°" };
  const mx = Math.max(...Object.values(cmp));
  const rows = Object.entries(cmp).map(([k, v]) =>
    `<tr class="${k === S.layup ? "sel" : ""}"><td>${names[k]}</td><td class="n">${fmt(v)} N/mm</td><td><div class="bar" style="width:${(100 * v / mx).toFixed(1)}%"></div></td></tr>`);
  $("compare").innerHTML = `<tr><th>Lay-up</th><th class="n">Instant N<sub>cr</sub></th><th></th></tr>${rows.join("")}`;
}

// ------------------------------------------------------------------ the check
async function runCheck() {
  if (S.busy) return;
  S.busy = true; $("run").disabled = true; drawConv(null);
  $("n-chk").textContent = "…"; $("n-chk-d").textContent = "running";
  const want = $("fullgbt").checked;
  try {
    const { job } = await api("/api/check", { layup: S.layup, side: S.side, bs: S.bs, beta: S.beta, tol: S.tol, start: S.start, full_gbt: want });
    let j;
    for (;;) {
      await new Promise((r) => setTimeout(r, 300));
      j = await api("/api/job/" + job);
      if (j.history) drawConv(j.history);
      if (j.state !== "running") break;
      const it = j.history ? j.history.length - 1 : null;
      setStatus(it == null ? j.stage + "…" : `${j.stage}: iteration ${it}, η = ${(100 * j.history[it].eta).toFixed(2)} %`);
    }
    if (j.state === "error") throw new Error(j.error);
    show(j.result);
  } catch (e) {
    setStatus(e.message, true); $("n-chk").textContent = "–"; $("n-chk-d").textContent = "failed";
  } finally { S.busy = false; $("run").disabled = false; }
}
function show(r) {
  S.result = r;
  $("n-chk").innerHTML = `${fmt(r.N_check)}<small>N/mm</small>`;
  $("n-chk-d").textContent = `${r.steps} iterations, η = ${(100 * r.eta).toFixed(2)} %` + (r.converged ? "" : " (not converged)");
  if (r.N_full != null) {
    $("n-full").innerHTML = `${fmt(r.N_full)}<small>N/mm</small>`;
    $("n-full-d").textContent = `check is ${(100 * (r.N_check / r.N_full - 1)).toFixed(2)} % above, instant ${(100 * (r.N_head / r.N_full - 1)).toFixed(2)} %`;
  } else { $("n-full").textContent = "–"; $("n-full-d").textContent = "tick the option to compute"; }
  setStatus(`Done: matrices ${r.t_matrices} s, check ${r.t_check} s. Panel length ${r.length.toFixed(1)} mm.` + (r.in_range ? "" : " Design outside the trained range."));
  const sb = document.querySelector('#mode-which button[data-v="start"]');
  sb.textContent = r.start === "random" ? "random start" : "network mode";
  S.checked.push({ layup: r.layup, side: r.side, bs: r.bs, beta: r.beta, N: r.N_check, full: r.N_full });
  drawMode(); update();
}

function drawConv(h) {
  const svg = $("plot-conv"); svg.innerHTML = "";
  const top = { l: 58, r: 505, t: 12, b: 120 }, bot = { l: 58, r: 505, t: 150, b: 252 };
  if (!h || !h.length) {
    const t = el("text", { x: 260, y: 150, "text-anchor": "middle", class: "alabel" }, svg);
    t.textContent = "Run a check to see the iterations"; return;
  }
  const n = Math.max(8, h.length - 1);
  const x = (v) => top.l + (v / n) * (top.r - top.l);
  const Ns = h.map((p) => p.N), lo0 = Math.min(...Ns), hi0 = Math.max(...Ns);
  const pad = 0.06 * (hi0 - lo0 || hi0 * 0.05), lo = lo0 - pad, hi = hi0 + pad;
  const y1 = (v) => top.b - ((v - lo) / (hi - lo)) * (top.b - top.t);
  frame(svg, top, x, y1, [], niceTicks(lo, hi, 4), null, "Ncr [N/mm]");
  el("path", { d: path(h.map((p) => [x(p.it), y1(p.N)])), fill: "none", stroke: C.chk, "stroke-width": 2 }, svg);
  for (const p of h) el("circle", { cx: x(p.it), cy: y1(p.N), r: 2.6, fill: C.chk }, svg);
  const e = h.map((p) => Math.max(1e-4, 100 * p.eta));
  const elo = Math.min(Math.log10(Math.min(...e, 100 * S.tol)) - 0.2, -0.5), ehi = Math.log10(Math.max(...e)) + 0.2;
  const y2 = (v) => bot.b - ((Math.log10(v) - elo) / (ehi - elo)) * (bot.b - bot.t);
  const dec = []; for (let k = Math.ceil(elo); k <= Math.floor(ehi); k++) dec.push(Math.pow(10, k));
  frame(svg, bot, x, y2, niceTicks(0, n, Math.min(n, 8)).filter((v) => Number.isInteger(v)), dec, "iteration", "η", true);
  el("line", { x1: bot.l, x2: bot.r, y1: y2(100 * S.tol), y2: y2(100 * S.tol), stroke: C.ink, "stroke-dasharray": "4 3", "stroke-width": 1 }, svg);
  const tl = el("text", { x: bot.r, y: y2(100 * S.tol) - 4, "text-anchor": "end", class: "alabel" }, svg); tl.textContent = `tolerance ${100 * S.tol} %`;
  el("path", { d: path(h.map((p, i) => [x(p.it), y2(e[i])])), fill: "none", stroke: C.ink, "stroke-width": 1.6 }, svg);
}

// ------------------------------------------------------------------ mode pictures
function cmap(v) {           // diverging blue - white - red, v in [-1, 1]
  const stops = [[-1, [33, 102, 172]], [-0.5, [146, 197, 222]], [0, [247, 247, 247]], [0.5, [244, 165, 130]], [1, [178, 24, 43]]];
  v = Math.max(-1, Math.min(1, v));
  for (let i = 1; i < stops.length; i++) if (v <= stops[i][0]) {
    const [a, ca] = stops[i - 1], [b, cb] = stops[i], t = (v - a) / (b - a);
    return `rgb(${ca.map((c, k) => Math.round(c + t * (cb[k] - c))).join(",")})`;
  }
  return "rgb(178,24,43)";
}
function drawMode() {
  const r = S.result; const svg = $("mode-section"); svg.innerHTML = "";
  const cv = $("mode-skin"), ctx = cv.getContext("2d"); ctx.clearRect(0, 0, cv.width, cv.height);
  if (!r) return;
  const m = r.mode, key = S.modeWhich === "check" ? "check" : "start";
  const X = m.nodes, U = m["section_" + key];
  const xs = X.map((p) => p[0]), ys = X.map((p) => p[1]);
  const x0 = Math.min(...xs), x1 = Math.max(...xs), y0 = Math.min(...ys), y1 = Math.max(...ys);
  const amp = 0.08 * (x1 - x0), sc = Math.min(490 / (x1 - x0), 120 / (y1 - y0 + 2 * amp));
  const px = (x) => 15 + (x - x0) * sc, py = (y) => 150 - (y - y0 + amp) * sc;
  for (const w of m.walls) {
    el("path", { d: path(w.map((i) => [px(X[i][0]), py(X[i][1])])), fill: "none", stroke: "#c3c9d0", "stroke-width": 1 }, svg);
    el("path", { d: path(w.map((i) => [px(X[i][0] + amp * U[i][0]), py(X[i][1] + amp * U[i][1])])), fill: "none", stroke: key === "check" ? C.chk : C.net, "stroke-width": 1.8 }, svg);
  }
  $("mode-section-note").textContent = `Deformed cross-section at ${m.z_peak.toFixed(0)} mm from the loaded end, where the displacement is largest (grey: undeformed).` +
    (key === "start" ? (r.start === "random" ? " Starting mode: best combination of the eight random vectors." : " Network mode: best combination of the network's eight candidate modes, before any GBT iteration.") : "");
  const W = m["skin_" + key], sx = m.skin_x, sz = m.skin_z;
  const L = cv.width, H = cv.height, xmax = sx[sx.length - 1], zmax = sz[sz.length - 1];
  for (let j = 0; j < sz.length; j++) {
    const za = j ? (sz[j - 1] + sz[j]) / 2 : 0, zb = j < sz.length - 1 ? (sz[j] + sz[j + 1]) / 2 : zmax;
    for (let i = 0; i < sx.length; i++) {
      const xa = i ? (sx[i - 1] + sx[i]) / 2 : 0, xb = i < sx.length - 1 ? (sx[i] + sx[i + 1]) / 2 : xmax;
      ctx.fillStyle = cmap(W[j][i]);
      ctx.fillRect(Math.floor((xa / xmax) * L), Math.floor(H - (zb / zmax) * H), Math.ceil(((xb - xa) / xmax) * L) + 1, Math.ceil(((zb - za) / zmax) * H) + 1);
    }
  }
}

// ------------------------------------------------------------------ list of designs
async function runBatch() {
  try {
    const csv = await api("/api/batch", $("csv").value);
    const lines = csv.trim().split(/\r?\n/).map((l) => l.split(","));
    const head = lines[0].map((h) => `<th>${h}</th>`).join("");
    const body = lines.slice(1, 501).map((r) => `<tr>${r.map((c) => `<td>${c}</td>`).join("")}</tr>`).join("");
    $("batch-out").innerHTML = `<tr>${head}</tr>${body}` + (lines.length > 501 ? `<tr><td colspan="6">${lines.length - 501} more rows in the download</td></tr>` : "");
    const a = $("batch-dl"); a.href = URL.createObjectURL(new Blob([csv], { type: "text/csv" })); a.hidden = false;
  } catch (e) { $("batch-out").innerHTML = `<tr><td class="err">${e.message}</td></tr>`; }
}

init();
