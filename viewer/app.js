"use strict";
const $ = id => document.getElementById(id);
const ORDER = ["use_new_ephemeris", "use_published_ephemeris", "observe", "review_first"];
const TARGET = 2462502.5;               // 2030-01-01 in BJD
const RULES = "https://github.com/FelipeBeltranING/lost-transits/blob/main/blindtest/PROTOCOL.md";
const DEFAULT = "2601.01";              // a clear example
const store = { get: k => { try { return localStorage.getItem(k); } catch { return null; } },
  set: (k, v) => { try { localStorage.setItem(k, v); } catch { /* private window */ } } };

let lang = store.get("lang") || (navigator.language.startsWith("es") ? "es" : "en");
let redraw = null, T = TEXT[lang], objects = [], byToi = new Map(), action = null, view = "new", current = null;

const esc = s => String(s).replace(/[&<>"]/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" })[c]);
const num = (v, d = 0) => v == null ? "–" : v.toLocaleString(lang, { minimumFractionDigits: d, maximumFractionDigits: d, useGrouping: "always" });
function span(h) {                       // a length of time, in the unit that reads best
  const a = Math.abs(h);
  if (a < 1) { const m = a * 60; return `${num(m, m < 10 ? 1 : 0)} ${T.min}`; }
  return a < 72 ? `${num(a, 1)} ${T.h}` : `${num(a / 24, 1)} ${T.d}`;
}

// ---------------------------------------------------------------- ephemerides
const table = o => ({ kind: "old", p: o.p, ep: o.ep, t0: o.t0, et0: o.et0, cov: 0 });
const sigma = (e, n) => Math.sqrt(Math.max(0, e.et0 ** 2 + (n * e.ep) ** 2 + 2 * n * e.cov)) * 24;
const sigmaAt = (e, bjd) => sigma(e, Math.ceil((bjd - e.t0) / e.p));
const err2030 = e => sigmaAt(e, TARGET);
const toDate = bjd => new Date((bjd - 2440587.5) * 864e5 - 69184);   // TDB runs 69.184 s ahead of UTC

// ---------------------------------------------------------------- list
function drawChrome() {
  document.documentElement.lang = lang;
  $("lang").textContent = T.other;
  $("lang").lang = lang === "es" ? "en" : "es";
  $("q").placeholder = T.search; $("q").setAttribute("aria-label", T.search);
  $("sortlabel").textContent = T.sortBy;
  const s = $("sort").value || "rank";
  $("sort").innerHTML = Object.entries(T.sorts).map(([k, v]) => `<option value="${k}">${v}</option>`).join("");
  $("sort").value = s;
  $("none").textContent = T.none;
  $("colname").textContent = T.object; $("colerr").textContent = T.e2030;
  const n = Object.fromEntries(ORDER.map(a => [a, objects.filter(o => o.action === a).length]));
  $("finding").textContent = T.finding(num(objects.length), num(n[ORDER[0]] + n[ORDER[1]]));
  $("only").hidden = action !== "observe";
  $("groundtext").textContent = T.ground(num(objects.filter(o => o.action === "observe" && !o.next).length));
  $("share").setAttribute("aria-label", T.filter);
  $("share").innerHTML = `<div class="bar" aria-hidden="true">${ORDER.map(a =>
    `<i class="c-${a} ${action && action !== a ? "off" : ""}" style="flex:${n[a]} 1 0"></i>`).join("")}</div>` +
    ORDER.map(a => `<button type="button" data-a="${a}" aria-pressed="${action === a}"><span class="dot c-${a}"></span>${T.actions[a]}<span>${num(n[a])}</span></button>`).join("");
}
const KEY = { rank: o => o.rank, err: o => -err2030(table(o)), radius: o => o.radius ?? 1e9, tmag: o => o.tmag ?? 1e9, toi: o => +o.toi };
function drawList() {
  const q = $("q").value.trim().toLowerCase().replace(/^(toi|tic)[-\s]*/, "");
  const key = KEY[$("sort").value];
  const rows = objects.filter(o => (!action || o.action === action) && !(action === "observe" && $("ground").checked && o.next) && (!q || o.toi.startsWith(q) || String(o.tic).startsWith(q)))
    .sort((a, b) => key(a) - key(b));
  $("count").textContent = rows.length === 1 ? T.one : T.results(num(rows.length));
  $("none").hidden = rows.length > 0; $("list").hidden = $("cols").hidden = !rows.length;
  $("list").innerHTML = rows.map(o => `<li><a href="#${o.toi}" ${current === o.toi ? 'aria-current="true"' : ""}>` +
    `<span class="dot c-${o.action}" title="${T.actions[o.action]}"></span><b>TOI-${o.toi}</b><span class="v">${span(err2030(table(o)))}</span>` +
    `<small>${num(o.radius, 1)} ${T.earths} · ${T.mag} ${num(o.tmag, 1)}</small><small class="v">${o.sectors === 1 ? T.oneSector : T.nSectors(o.sectors)}</small></a></li>`).join("");
}
function markCurrent(scroll) {
  for (const a of $("list").querySelectorAll("a[aria-current]")) a.removeAttribute("aria-current");
  const a = current && $("list").querySelector(`a[href="#${current}"]`);
  if (a) { a.setAttribute("aria-current", "true"); if (scroll) a.scrollIntoView({ block: "center" }); }
}

// ---------------------------------------------------------------- charts
const el = (tag, a, inner = "") => `<${tag} ${Object.entries(a).map(([k, v]) => `${k}="${v}"`).join(" ")}>${inner}</${tag}>`;
const text = (x, y, s, a = {}) => el("text", { x: x.toFixed(1), y: y.toFixed(1), ...a }, esc(s));
function ticks(max, n) {
  const raw = max / n, p = 10 ** Math.floor(Math.log10(raw));
  const step = [1, 2, 2.5, 5, 10].map(k => k * p).find(k => k >= raw), out = [];
  for (let v = 0; v <= max * 1.0001; v += step) out.push(+v.toPrecision(6));
  return out;
}
const label = v => v.toLocaleString(lang, { maximumFractionDigits: 3 }).replace("-", "−");
function scale(o, lists) {               // deepest dip to show, and noise, in ppm
  const v = lists.flat().filter(x => x != null).sort((a, b) => a - b);
  const at = f => v[Math.floor(f * (v.length - 1))] || 0;
  return { lo: Math.min(-1.25 * o.depth, 1.15 * at(.004)), hi: Math.max(.25 * o.depth, 1.15 * at(.99)) };
}
function hourAxis(W, x, y0, y1, w) {
  const t = ticks(w, 3).filter(v => v <= w * .93), all = [...t.slice(1).map(v => -v), ...t];
  return all.map(v => text(x(v), y1 + 18, label(v), { "text-anchor": "middle" })).join("");
}
function rowsChart(o, d, W) {
  const wide = W > 480, left = wide ? 84 : 44, n = d.rows.length, h = wide ? Math.max(58, 392 / n) : 62, H = n * h, w = d.w;
  const x = v => left + (v + w) / (2 * w) * (W - left), k = (W - left) / (2 * w);
  const s = scale(o, d.rows.map(r => r.y)), y = v => 8 + (s.hi - Math.max(s.lo, Math.min(s.hi, v))) / (s.hi - s.lo) * (h - (wide ? 26 : 18));
  const r = wide ? 2.1 : 1.7, hasNew = !!o.new;
  let g = el("clipPath", { id: "plot" }, el("rect", { x: left, y: 0, width: W - left, height: H }));
  g += el("rect", { x: x(-o.dur / 2).toFixed(1), y: 0, width: (o.dur * k).toFixed(1), height: H, fill: "var(--band)" });
  d.rows.forEach((q, i) => {
    const year = toDate(q.t).getUTCFullYear();
    g += text(0, i * h + h / 2 - 1, year, { class: "strong" }) + (wide ? text(0, i * h + h / 2 + 15, `${T.sector} ${q.s}`) : "");
    if (i) g += el("line", { x1: left, x2: W, y1: i * h, y2: i * h, stroke: "var(--grid)" });
    const pts = q.y.map((v, j) => v == null ? "" : el("circle", { cx: x(q.x0 + (j + .5) * d.step).toFixed(1), cy: (i * h + y(v)).toFixed(1), r })).join("");
    // the transit label travels with the row
    const late = q.off > 0, far = Math.abs(q.off) > .25 * o.dur, side = late ? 1 : -1;
    const end = x(q.off) + side * (o.dur * k / 2 + 84);   // where the label would stop
    const outward = end > left && end < W ? side : -side;
    const note = hasNew ? text(x(0) + (far ? outward : 1) * (o.dur * k / 2 + 8), i * h + h - 12, far ? (late ? T.late : T.early)(span(q.off)) : T.ontime,
      { class: "sw when", "text-anchor": far && outward < 0 ? "end" : "start" }) : "";
    g += el("g", { "clip-path": "url(#plot)" }, el("g", { class: "slide", "data-dx": (q.off * k).toFixed(2), fill: "var(--fit)" }, pts + note));
  });
  g += el("line", { x1: left, x2: W, y1: H, y2: H, stroke: "var(--control)" }) + hourAxis(W, x, 0, H, w);
  g += text((left + W) / 2, H + 36, T.hours, { "text-anchor": "middle" });
  return `<svg viewBox="0 0 ${W} ${H + 40}" role="img" aria-label="${esc(T.chartRows)}">${g}</svg>`;
}
function foldChart(o, d, W) {
  const H = 140, left = 52, w = d.w, s = scale(o, [d.new || d.old]);
  const x = v => left + (v + w) / (2 * w) * (W - left), y = v => (s.hi - Math.max(s.lo, Math.min(s.hi, v))) / (s.hi - s.lo) * H;
  let g = el("rect", { x: x(-o.dur / 2).toFixed(1), y: 0, width: (x(o.dur / 2) - x(-o.dur / 2)).toFixed(1), height: H, fill: "var(--band)" });
  for (const v of ticks(-s.lo / 1e4, 3)) g += el("line", { x1: left, x2: W, y1: y(-v * 1e4), y2: y(-v * 1e4), stroke: "var(--grid)" }) +
    text(left - 7, y(-v * 1e4) + 4, (v ? "−" : "") + label(v) + " %", { "text-anchor": "end" });
  for (const key of ["old", "new"]) if (d[key]) g += el("g", { class: "sw fold", "data-view": key, fill: "var(--fit)" },
    d[key].map((v, j) => v == null ? "" : el("circle", { cx: x(-w + (j + .5) * d.fine).toFixed(1), cy: y(v).toFixed(1), r: 2.1 })).join(""));
  return `<svg viewBox="0 0 ${W} ${H + 40}" role="img" aria-label="${esc(T.foldTitle)}">${g}${hourAxis(W, x, 0, H, w)}${text((left + W) / 2, H + 36, T.hours, { "text-anchor": "middle" })}</svg>`;
}
function growthChart(o, W) {
  const H = 140, left = 52, a = table(o), b = o.new, y0 = 2018, y1 = 2030;
  const bjd = v => 2451544.5 + (v - 2000) * 365.25, start = 2000 + (o.t0 - 2451544.5) / 365.25;
  const days = err2030(a) > 72, u = days ? 24 : 1, max = Math.max(err2030(a), b ? Math.max(sigmaAt(b, bjd(y0)), err2030(b)) : 0, o.dur / 2) * 1.05 / u;
  const x = v => left + (v - y0) / (y1 - y0) * (W - left - 6), y = v => H - Math.min(v / u, max) / max * H;
  let g = el("rect", { x: left, y: y(o.dur / 2).toFixed(1), width: W - left - 6, height: (H - y(o.dur / 2)).toFixed(1), fill: "var(--safe)" });
  for (const v of ticks(max, 3)) g += el("line", { x1: left, x2: W - 6, y1: y(v * u), y2: y(v * u), stroke: v ? "var(--grid)" : "var(--control)" }) + text(left - 7, y(v * u) + 4, `${label(v)} ${days ? T.d : T.h}`, { "text-anchor": "end" });
  for (const v of [2018, 2021, 2024, 2027, 2030]) g += text(x(v), H + 18, v, { "text-anchor": v === 2018 ? "start" : v === 2030 ? "end" : "middle" });
  const path = (e, from) => { const p = []; for (let v = from; v <= y1 + 1e-6; v += (y1 - from) / 60) p.push(`${x(v).toFixed(1)},${y(sigma(e, (bjd(v) - e.t0) / e.p)).toFixed(1)}`); return p.join(" "); };
  const from = Math.max(y0, Math.min(start, y1));
  g += el("polyline", { points: path(a, from), fill: "none", stroke: "var(--old-line)", "stroke-width": 2 });
  if (b) g += el("polyline", { points: path(b, y0), fill: "none", stroke: b.kind === "lit" ? "var(--lit)" : "var(--fit)", "stroke-width": 2 });
  return `<svg viewBox="0 0 ${W} ${H + 24}" role="img" aria-label="${esc(T.growTitle)}">${g}</svg>`;
}

// ---------------------------------------------------------------- detail
const month = m => new Intl.DateTimeFormat(lang, { month: "long", year: "numeric", timeZone: "UTC" }).format(new Date(m + "-15"));
function reasons(o) {
  const out = [];
  if (o.action === "observe" && o.new) out.push((err2030(o.new) > o.dur / 2 ? T.observeFit : T.observeEdge)(span(err2030(o.new))));
  if (T.status[o.status] && o.action !== "use_published_ephemeris") out.push(T.status[o.status]);
  for (const f of (o.flags || "").split(";")) if (T.flags[f]) out.push(T.flags[f]);
  if (o.action === "observe") out.push(o.next ? T.tessBack(month(o.nextm), o.next) : T.tessNever);
  if (o.action === "use_new_ephemeris" && o.next <= 121) out.push(`${T.blind(month(o.nextm), o.next)} <a href="${RULES}">${T.rules}</a>.`);
  return out.join(" ");
}
function exofop(o) {                     // what the TESS team wrote, always in its own words
  if (!o.note) return "";
  const list = (o.caution || "").split(";").filter(Boolean).map(k => T.cautions[k]);
  return `<div class="exofop${list.length ? " warn" : ""}">${list.length ? `<p><strong>${list.join(" ")}</strong></p>` : ""}
    <p><a href="https://exofop.ipac.caltech.edu/tess/target.php?id=${o.tic}">${T.noteFrom}</a>: <q lang="en">${esc(o.note)}</q></p></div>`;
}
function nextTransits(e) {
  const now = Date.now() / 864e5 + 2440587.5 + 69.184 / 86400, n0 = Math.ceil((now - e.t0) / e.p);
  const f = new Intl.DateTimeFormat(lang, { dateStyle: "medium", timeStyle: "short", timeZone: "UTC" });
  return [0, 1, 2, 3, 4].map(i => `<tr><td>${f.format(toDate(e.t0 + (n0 + i) * e.p))}</td><td>± ${span(sigma(e, n0 + i))}</td></tr>`).join("");
}
function ephemerides(o) {
  const a = table(o), b = o.new, g = v => v.toLocaleString(lang, { maximumSignificantDigits: 2 });
  const row = (t, f) => `<tr><td>${t}</td><td>${f(a)}</td>${b ? `<td>${f(b)}</td>` : ""}</tr>`;
  return `<table><tr><th>${T.quantity}</th><th>${T.table}</th>${b ? `<th>${T[b.kind]}</th>` : ""}</tr>` +
    row(T.t0, e => e.t0.toLocaleString(lang, { minimumFractionDigits: 5, maximumFractionDigits: 5, useGrouping: false })) + row(T.te, e => g(e.et0)) + row(T.period, e => num(e.p, 7)) + row(T.pe, e => g(e.ep)) + row(T.e2030, e => span(err2030(e))) + "</table>";
}
function setView(v, o) {
  view = v;
  const old = v === "old" || !o.new;
  for (const g of $("detail").querySelectorAll(".slide")) g.style.transform = old ? `translateX(${g.dataset.dx}px)` : "none";
  for (const g of $("detail").querySelectorAll(".when")) g.style.opacity = old ? 1 : 0;
  for (const g of $("detail").querySelectorAll(".fold")) g.style.opacity = g.dataset.view === (old ? "old" : "new") ? 1 : 0;
  for (const b of $("detail").querySelectorAll(".seg button")) b.setAttribute("aria-pressed", b.dataset.v === v);
  const s = $("foldsub"); if (s) s.textContent = T.foldSub[old ? "old" : o.new.kind];
}
const cache = new Map();
async function curves(toi) {
  if (!cache.has(toi)) {
    const r = await fetch(`data/${toi}.json`);
    if (!r.ok) throw new Error(r.status);
    cache.set(toi, await r.json());
  }
  return cache.get(toi);
}
async function show(toi, demo) {
  const o = byToi.get(toi), D = $("detail");
  const back = `<a class="back" href="#">← ${T.back}</a>`;
  if (!o) { D.innerHTML = `<div class="inner">${back}<h1>TOI-${esc(toi)}</h1><p>${esc(T.missing(toi))}</p></div>`; return; }
  document.title = `TOI-${toi} · lost-transits`;
  const e = o.new, a = span(err2030(table(o))), b = e && span(err2030(e)), why = reasons(o);
  const fact = (k, v) => `<div><dt>${T.facts[k]}</dt><dd>${v}</dd></div>`;
  D.innerHTML = `<div class="inner">${back}
    <div><div class="titlerow"><h1>TOI-${toi}</h1><span>TIC ${o.tic}, ${T.disp[o.disp]}</span></div>
      <p class="verdict">${T.verdict[o.action](a, b)}</p>${why ? `<p class="why">${why}</p>` : ""}${exofop(o)}</div>
    <dl class="facts">${fact("rank", `${num(o.rank)} ${T.of(num(objects.length))}`)}${fact("radius", num(o.radius, 1))}${fact("tmag", num(o.tmag, 1))}${fact("p", `${num(o.p, 3)} ${T.days}`)}${fact("dur", span(o.dur))}${fact("sectors", num(o.sectors))}</dl>
    <div id="charts"><p class="sub">${T.loading}</p></div>
    <div class="two">
      <section class="panel"><h2>${T.nextTitle}</h2><p class="sub">${T.nextWith[e ? e.kind : "old"]}</p>
        <table><tr><th>${T.date}</th><th>${T.err}</th></tr>${nextTransits(e || table(o))}</table>
        <p class="note">${["observe", "review_first"].includes(o.action) || o.caution ? T.unsafe + " " : ""}${T.nextNote}</p></section>
      <section class="panel"><div class="head"><div><h2>${T.ephTitle}</h2></div>${e ? `<button class="btn" type="button" id="copy">${T.copy}</button>` : ""}</div>${ephemerides(o)}
        <p class="note">${e && e.ref ? esc(T.source(e.ref)) : e ? T.ps : ""}</p></section>
    </div></div>`;
  if (e) $("copy").onclick = async ev => {
    const b = ev.currentTarget;
    await navigator.clipboard.writeText(`TOI-${toi}  T0 = ${e.t0} +/- ${e.et0} BJD_TDB  P = ${e.p} +/- ${e.ep} d`);
    b.textContent = T.copied; setTimeout(() => { b.textContent = T.copy; }, 1600);
  };
  let d;
  try { d = await curves(toi); } catch {
    if (current !== toi) return;
    $("charts").innerHTML = `<p>${T.fail} <button class="btn" type="button">${T.retry}</button></p>`;
    $("charts").querySelector("button").onclick = () => show(toi);
    return;
  }
  if (current !== toi) return;           // another object was chosen meanwhile
  const seg = e ? `<div class="seg" role="group" aria-label="${T.ephTitle}"><button type="button" data-v="old">${T.table}</button><button type="button" data-v="new">${T[e.kind]}</button></div>` : "";
  $("charts").innerHTML = `<div class="grid"><section class="panel"><div class="head"><div><h2>${T.rowsTitle}</h2><p class="sub">${T.rowsSub(num(d.rows.length), num(Math.max(o.sectors, d.rows.length)))} ${e ? "" : T.onlyOld}</p></div>${seg}</div>
      <div class="plot" id="c-rows"></div>
      <div class="key"><span><i style="background:var(--band)"></i>${T.band}</span><span><i style="background:var(--fit);width:7px;height:7px;border-radius:50%"></i>${T.data}</span></div></section>
    <div class="col"><section class="panel"><h2>${T.foldTitle}</h2><p class="sub" id="foldsub">${T.foldSub.old}</p><div class="plot" id="c-fold"></div></section>
      <section class="panel"><h2>${T.growTitle}</h2><p class="sub">${T.growSub}</p><div class="plot" id="c-grow"></div>
      <div class="key"><span><i class="l" style="background:var(--old-line)"></i>${T.table}</span>${e ? `<span><i class="l" style="background:var(--${e.kind})"></i>${T[e.kind]}</span>` : ""}<span><i style="background:var(--safe)"></i>${T.safe}</span></div></section></div></div>`;
  for (const b of $("charts").querySelectorAll(".seg button")) b.onclick = () => setView(b.dataset.v, o);
  const draw = () => {                   // drawn at its real width, so that the text keeps its size
    const width = id => Math.floor($(id).clientWidth);
    $("c-rows").innerHTML = rowsChart(o, d, width("c-rows"));
    $("c-fold").innerHTML = foldChart(o, d, width("c-fold"));
    $("c-grow").innerHTML = growthChart(o, width("c-grow"));
    $("charts").classList.add("still");  // a new drawing appears in place; only the switch moves it
    setView(view, o);
    $("charts").getBoundingClientRect();
    $("charts").classList.remove("still");
  };
  if (demo && e) view = "old";
  redraw = draw; draw();
}
function route() {
  redraw = null;
  const toi = decodeURIComponent(location.hash.slice(1)).replace(/^TOI-/i, "");
  const listed = !!toi, before = current;
  current = toi || (matchMedia("(min-width: 721px)").matches ? DEFAULT : null);
  $("app").classList.toggle("open", listed);
  markCurrent(!before && listed);
  document.title = "lost-transits";
  if (!current) { $("detail").innerHTML = ""; return; }
  // the first object opens on the table's prediction, so that the switch has something to show
  show(current, !before);
  $("detail").scrollTop = 0;
  if (listed && before !== null) $("detail").focus({ preventScroll: true });
}

$("share").onclick = ev => { const b = ev.target.closest("button"); if (!b) return;
  action = action === b.dataset.a ? null : b.dataset.a; drawChrome(); drawList();
  $("share").querySelector(`[data-a="${b.dataset.a}"]`).focus(); $("list").scrollTop = 0; };
$("q").oninput = $("sort").onchange = $("ground").onchange = () => { drawList(); $("list").scrollTop = 0; };
$("lang").onclick = () => { lang = lang === "es" ? "en" : "es"; store.set("lang", lang); T = TEXT[lang]; drawChrome(); drawList(); if (current) show(current); };
addEventListener("hashchange", route);
let timer; addEventListener("resize", () => { clearTimeout(timer); timer = setTimeout(() => redraw && $("c-rows") && redraw(), 120); });
matchMedia("(min-width: 721px)").onchange = () => objects.length && route();
(async () => {
  try {
    const r = await fetch("data/index.json");
    if (!r.ok) throw new Error(r.status);
    objects = (await r.json()).objects;
  } catch {
    $("detail").innerHTML = `<div class="inner"><h1>lost-transits</h1><p>${T.fail} ${T.failHint}</p></div>`;
    $("app").classList.add("open"); return;
  }
  byToi = new Map(objects.map(o => [o.toi, o]));
  drawChrome(); drawList(); route();
})();
