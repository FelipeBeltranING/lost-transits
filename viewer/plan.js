"use strict";
const METHOD = "https://github.com/FelipeBeltranING/lost-transits/blob/main/docs/planner.md";
const NIGHTS = 90, LIKELY = .05, GOOD = 5, FAIR = 3;
let objects = [], places = [], place = null, hard = false;
const plain = s => s.normalize("NFD").replace(/[\u0300-\u036f]/g, "").toLowerCase().trim();
const SETS = { ground: o => o.action === "observe" && !o.next, observe: o => o.action === "observe", fixed: o => o.action.startsWith("use_") };

// ---------------------------------------------------------------- places and clocks
const zones = new Map();
function offset(zone, jd) {              // local time minus UTC, in days
  if (!zones.has(zone)) zones.set(zone, new Intl.DateTimeFormat("en-US", { timeZone: zone, hourCycle: "h23", year: "numeric", month: "numeric", day: "numeric", hour: "numeric", minute: "numeric" }));
  const ms = Math.round((jd - 2440587.5) * 1440) * 6e4, p = Object.fromEntries(zones.get(zone).formatToParts(ms).map(x => [x.type, +x.value]));
  return (Date.UTC(p.year, p.month - 1, p.day, p.hour, p.minute) - ms) / 864e5;
}
const distance = (a, b) => Math.acos(Math.min(1, Math.sin(a.lat * RAD) * Math.sin(b.lat * RAD) + Math.cos(a.lat * RAD) * Math.cos(b.lat * RAD) * Math.cos((a.lon - b.lon) * RAD)));
function findPlace(s) {
  const c = s.trim().match(/^([+-]?\d+(?:\.\d+)?)\s*[,;\s]\s*([+-]?\d+(?:\.\d+)?)$/);
  if (c) {
    const at = { lat: +c[1], lon: +c[2], height: 0 };
    if (Math.abs(at.lat) > 90 || Math.abs(at.lon) > 180) return null;
    // the clock of this device if it is from around there, else that of the nearest town
    const own = places.find(p => p.zone === Intl.DateTimeFormat().resolvedOptions().timeZone);
    const near = own && distance(own, at) < .2 ? own : places.reduce((a, b) => distance(b, at) < distance(a, at) ? b : a);
    return { ...at, zone: near.zone, name: `${num(at.lat, 2)}°, ${num(at.lon, 2)}°` };
  }
  const q = plain(s).split(",")[0];
  return q && (places.find(p => plain(p.name) === q) || places.find(p => plain(p.name).startsWith(q)) || places.find(p => plain(p.name).includes(q))) || null;
}
const isoDay = day => new Date((day - 2440587.5) * 864e5).toISOString().slice(0, 10);
const jdDay = iso => Date.parse(iso + "T12:00Z") / 864e5 + 2440587.5;
const nowJd = () => Date.now() / 864e5 + 2440587.5;
const tonight = () => Math.floor(nowJd() + offset(place.zone, nowJd()) + 5 / 24);   // from 7 am, the coming night
const longDay = (day, o) => new Intl.DateTimeFormat(lang, { timeZone: "UTC", ...o }).format((day - 2440587.5) * 864e5);

// ---------------------------------------------------------------- one night
// Hours are counted from the noon before the night, on the clock of the place.
function night(day) {
  const off = offset(place.zone, day), solar = day + Math.round(place.lon / 360 - off);
  const dark = darkness(solar, place.lat, place.lon), mid = noon(solar, place.lon) + .5;
  const shift = offset(place.zone, mid);
  return { day, dark, mid, hour: jd => (jd + shift - day) * 24, moon: moon(mid) };
}
function chanceOf(o, n) {                // everything a row needs, or null if the star is never high enough
  const p = ofDate(o, n.mid), up = visible(p, n.dark, place.lat, place.lon);
  if (!up.length) return null;
  const e = o.new || table(o), dur = o.dur / 24, a = n.dark[0][0], b = n.dark.at(-1)[1];
  const c = centres(e, bjdOffset(p, n.mid), a, b);
  let top = 0;
  for (const [x, y] of up) for (let t = x; t <= y; t += 1 / 144) top = Math.max(top, altitude(p, place.lat, place.lon, t));
  return { o, n, up, c, dur, chance: wholeTransit(c, dur, up), top: top / RAD, moon: separation(p, n.moon) / RAD };
}
const clock = h => `${String(Math.floor(mod(12 + h, 24))).padStart(2, "0")}:${String(Math.floor(mod(h, 1) * 60)).padStart(2, "0")}`;
const percent = v => v < .01 ? "<1 %" : `${num(100 * Math.min(v, .99))} %`;
const level = o => { const s = strength(o, telescope(), place.height); return s >= GOOD ? "good" : s >= FAIR ? "fair" : "weak"; };
const telescope = () => Math.max(3, Math.min(1000, parseFloat($("cm").value) || 25));

const curve = r => {                     // chance that the planet is in front of the star, through the night
  const a = r.n.dark[0][0], b = r.n.dark.at(-1)[1], N = 240;
  return Array.from({ length: N + 1 }, (_, i) => { const t = a + (b - a) * i / N; return [t, inTransit(r.c, r.dur, t)]; });
};
function strip(r, x0, x1, max, id) {
  const W = 1000, H = 36, x = h => ((h - x0) / (x1 - x0) * W).toFixed(1), n = r.n;
  const box = ([a, b], cls) => `<rect class="${cls}" x="${x(n.hour(a))}" width="${(x(n.hour(b)) - x(n.hour(a))).toFixed(1)}" y="0" height="${H}"/>`;
  const pts = r.y.map(([t, v]) => `${x(n.hour(t))},${(H - v / max * (H - 4)).toFixed(1)}`);
  const area = cls => `<polygon class="${cls}" points="${pts[0].split(",")[0]},${H} ${pts.join(" ")} ${pts.at(-1).split(",")[0]},${H}"/>`;
  return `<svg viewBox="0 0 ${W} ${H}" preserveAspectRatio="none" aria-hidden="true">${n.dark.map(d => box(d, "dark")).join("")}${area("dip off")}<clipPath id="${id}">${r.up.map(d => box(d, "")).join("")}</clipPath>${r.up.map(d => box(d, "up")).join("")}<g clip-path="url(#${id})">${area("dip")}</g></svg>`;
}
function axis(x0, x1) {
  const step = x1 - x0 > 9 ? 2 : 1, out = [];
  for (let h = Math.ceil(x0 / step) * step; h <= x1; h += step) out.push(`<span style="left:${((h - x0) / (x1 - x0) * 100).toFixed(2)}%">${String(mod(12 + h, 24)).padStart(2, "0")}</span>`);
  return `<div class="hours" aria-hidden="true">${out.join("")}</div>`;
}
function rowsHtml(rows, first, head) {   // name and content of the first column
  for (const r of rows) r.y = curve(r);
  const max = Math.max(1e-9, ...rows.flatMap(r => r.y.map(v => v[1])));   // one scale for the whole list
  const P = T.plan, x0 = Math.floor(Math.min(...rows.map(r => r.n.hour(r.n.dark[0][0])))), x1 = Math.ceil(Math.max(...rows.map(r => r.n.hour(r.n.dark.at(-1)[1]))));
  return `<div class="prow phead"><span>${first}</span><span>${P.cols[0]}</span><div><span class="only-wide">${P.cols[1]}</span>${axis(x0, x1)}</div><span>${P.cols[2]}</span></div>
  <ul class="prows">${rows.map((r, i) => { const o = r.o, l = level(o); return `<li class="prow">${head(r)}
    <b class="chance">${percent(r.chance)}</b><div class="strip">${strip(r, x0, x1, max, "clip" + i)}</div>
    <div class="sig"><span class="lv ${l}">${P.signal[l]}</span><small>${[P.drop(num(o.depth / 1e4, o.depth < 1e3 ? 2 : 1)), P.lasts(span(o.dur)), P.off(span(r.c.s * 24)), P.high(num(r.top)),
      r.n.moon.lit > .5 && r.moon < 40 ? P.nearMoon : "", o.status === "ambiguous_period" ? P.doubt : ""].filter(Boolean).join(", ")}</small></div></li>`; }).join("")}</ul>
  <div class="key"><span><i class="k-up"></i>${P.keyUp}</span><span><i class="k-dip"></i>${P.keyDip}</span></div>
  <p class="note">${P.how} ${P.rough} <a href="${METHOD}">${P.method}</a>.</p>`;
}

// ---------------------------------------------------------------- page
function nightView() {
  const P = T.plan, day = jdDay($("night").value), n = night(day), list = objects.filter(SETS[$("set").value]);
  const title = `<h1>${esc(P.title(longDay(day, { day: "numeric", month: "long", year: "numeric" }), place.name))}</h1>`;
  if (!n.dark.length) return `${title}<p class="verdict">${P.noDark}</p>`;
  const rows = list.map(o => chanceOf(o, n)).filter(r => r && r.chance >= .001).sort((a, b) => b.chance - a.chance);
  const easy = rows.filter(r => r.chance >= LIKELY && level(r.o) !== "weak"), show = hard ? rows : easy, rest = rows.length - easy.length;
  return `${title}<p class="sub2">${P.dark(clock(n.hour(n.dark[0][0])), clock(n.hour(n.dark.at(-1)[1])), esc(places.find(p => p.country && p.zone === place.zone)?.name ?? place.zone))} ${P.moon(num(100 * n.moon.lit))}</p>
    ${rest ? `<label class="only"><input type="checkbox" id="hard" ${hard ? "checked" : ""}> <span>${P.hard(num(rest))}</span></label>` : ""}
    ${show.length ? rowsHtml(show, P.object, r => `<div class="who"><a href="#${r.o.toi}">TOI-${r.o.toi}</a><small>${num(r.o.radius, 1)} ${T.earths} · ${T.mag} ${num(r.o.tmag, 1)}</small></div>`) : `<p class="none">${P.none}</p>`}`;
}
function objectView(o) {
  const P = T.plan, first = tonight(), rows = []; let seen = false;
  for (let d = first; d < first + NIGHTS; d++) {
    const n = night(d), r = n.dark.length ? chanceOf(o, n) : null;
    if (r) { seen = true; if (r.chance >= .01) rows.push(r); }
  }
  const best = rows.sort((a, b) => b.chance - a.chance).slice(0, 12).sort((a, b) => a.n.day - b.n.day);
  const warn = [T.status[o.status], o.gaia === "transit_period" && T.gaia.transit_period(num(o.gaiam, 2)), ...(o.caution || "").split(";").map(k => T.cautions[k])].filter(Boolean).join(" ");
  return `<a class="up-link" href="#">← ${P.all}</a><h1>${esc(P.objectTitle(o.toi, place.name))}</h1>
    <p class="sub2">${P.best} ${o.action === "observe" && o.next ? P.late(month(o.nextm)) : ""} <a href="index.html#${o.toi}">${P.curves}</a>.</p>${warn ? `<div class="exofop warn"><p>${warn}</p></div>` : ""}
    ${best.length ? rowsHtml(best, P.night, r => `<div class="who"><a href="#" data-day="${r.n.day}">${longDay(r.n.day, { weekday: "short", day: "numeric", month: "short" })}</a><small>${P.moonShort(num(100 * r.n.moon.lit))}</small></div>`) : `<p class="none">${seen ? P.noNights : P.low}</p>`}`;
}
function draw() {
  const toi = decodeURIComponent(location.hash.slice(1)), o = toi && objects.find(x => x.toi === toi);
  $("problem").hidden = !!place;
  $("problem").textContent = T.plan.unknown;
  $("nightbox").hidden = !!o; $("set").closest(".f").hidden = !!o;
  if (!place) { $("out").innerHTML = ""; return; }
  if (!$("night").value) $("night").value = isoDay(tonight());
  $("out").innerHTML = o ? objectView(o) : (toi ? `<p class="none">${esc(T.missing(toi))}</p>` : "") + nightView();
  document.title = `${o ? `TOI-${toi} · ` : ""}${T.plan.name} · lost-transits`;
}
function chrome() {
  const P = T.plan, set = $("set").value || "ground";
  topBar(P.intro, P.back, "index.html");
  for (const [id, s] of [["l-place", P.place], ["here", P.here], ["l-cm", P.cm], ["l-set", P.which], ["l-night", P.night]]) $(id).textContent = s;
  $("place").placeholder = P.placeHint; $("before").setAttribute("aria-label", P.before); $("after").setAttribute("aria-label", P.after);
  $("set").innerHTML = Object.entries(SETS).map(([k, f]) => `<option value="${k}">${P.sets[k](num(objects.filter(f).length))}</option>`).join("");
  $("set").value = set;
  const country = new Intl.DisplayNames(lang, { type: "region" });
  $("places").innerHTML = places.map(p => `<option value="${esc(p.name)}, ${esc(p.country ? country.of(p.country) : P.observatory)}">`).join("");
}
function setPlace(s) {
  place = findPlace(s);
  if (place) {
    if (place.name && place.country != null) $("place").value = s = place.name;
    store.set("place", s);
  }
  draw();
}
const move = d => { $("night").value = isoDay(jdDay($("night").value) + d); draw(); };
$("ask").onsubmit = ev => ev.preventDefault();
$("place").onchange = () => setPlace($("place").value);
$("here").onclick = () => navigator.geolocation.getCurrentPosition(
  p => { $("place").value = `${p.coords.latitude.toFixed(2)}, ${p.coords.longitude.toFixed(2)}`; setPlace($("place").value); },
  () => { $("problem").hidden = false; $("problem").textContent = T.plan.hereNo; });
$("cm").onchange = () => { store.set("cm", $("cm").value); draw(); };
$("set").onchange = draw; $("night").onchange = () => { if (!$("night").value && place) $("night").value = isoDay(tonight()); draw(); };
$("before").onclick = () => move(-1); $("after").onclick = () => move(1);
$("out").onchange = ev => { if (ev.target.id === "hard") { hard = ev.target.checked; draw(); $("hard")?.focus(); } };
$("out").onclick = ev => { const a = ev.target.closest("[data-day]"); if (a) $("night").value = isoDay(+a.dataset.day); };
$("lang").onclick = () => { switchLanguage(); chrome(); if (place) place = findPlace($("place").value) || place; draw(); };
addEventListener("hashchange", () => { draw(); document.querySelector(".plan").scrollTop = 0; });
(async () => {
  try {
    const get = async f => { const r = await fetch(f); if (!r.ok) throw new Error(r.status); return r.json(); };
    const [a, b] = await Promise.all([get("data/index.json"), get("places.json")]);
    objects = a.objects;
    places = b.map(([name, country, lat, lon, zone, height]) => ({ name, country, lat, lon, zone, height }));
  } catch { $("out").innerHTML = `<p class="none">${T.fail} ${T.failHint}</p>`; return; }
  const zone = Intl.DateTimeFormat().resolvedOptions().timeZone, own = places.find(p => p.zone === zone && p.country) || places[0];
  $("cm").value = store.get("cm") || 25;
  $("place").value = store.get("place") || own.name;
  chrome(); setPlace($("place").value);
})();
