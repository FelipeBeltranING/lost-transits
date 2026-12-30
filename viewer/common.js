"use strict";
// Shared by the viewer and the planner.
const $ = id => document.getElementById(id);
const store = { get: k => { try { return localStorage.getItem(k); } catch { return null; } },
  set: (k, v) => { try { localStorage.setItem(k, v); } catch { /* private window */ } } };
let lang = store.get("lang") || (navigator.language.startsWith("es") ? "es" : "en"), T = TEXT[lang];

const esc = s => String(s).replace(/[&<>"]/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" })[c]);
const num = (v, d = 0) => v == null ? "–" : v.toLocaleString(lang, { minimumFractionDigits: d, maximumFractionDigits: d, useGrouping: "always" });
function span(h) {                       // a length of time, in the unit that reads best
  const a = Math.abs(h);
  if (a < 1) { const m = a * 60; return `${num(m, m < 10 ? 1 : 0)} ${T.min}`; }
  return a < 72 ? `${num(a, 1)} ${T.h}` : `${num(a / 24, 1)} ${T.d}`;
}
const table = o => ({ kind: "old", p: o.p, ep: o.ep, t0: o.t0, et0: o.et0, cov: 0 });   // the TOI table
const month = m => new Intl.DateTimeFormat(lang, { month: "long", year: "numeric", timeZone: "UTC" }).format(new Date(m + "-15"));

function topBar(finding, other, href) {
  document.documentElement.lang = lang;
  $("lang").textContent = T.other; $("lang").lang = lang === "es" ? "en" : "es";
  $("finding").textContent = finding;
  $("nav").textContent = other; $("nav").href = href;
}
function switchLanguage() { lang = lang === "es" ? "en" : "es"; store.set("lang", lang); T = TEXT[lang]; }
