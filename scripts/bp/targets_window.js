/* All tab: window 'Insect targets' - the phylogeny of the insect species the entries are recorded against (data/all/targets.json, bp10_targets.py) with one column per class,
   and the tanglegram of the toxin tree of the All tab against that species tree.  Appended to index.html by patch_bp_page.py. */
(function () {
"use strict";
var CSS = '#tgBtn{display:none}html[data-pack="all"] #tgBtn{display:inline-flex}' +
  '#tgWin{position:fixed;inset:12px;z-index:400;background:var(--panel);color:var(--ink);border:1px solid var(--line);border-radius:8px;box-shadow:0 8px 40px rgba(0,0,0,.35);display:flex;flex-direction:column;font-size:13px}' +
  '#tgWin[hidden]{display:none}#tgWin .tgbar{display:flex;flex-wrap:wrap;gap:6px 10px;align-items:center;padding:8px 10px;border-bottom:1px solid var(--line)}' +
  '#tgWin [data-cls][aria-pressed="false"]{opacity:.4}#tgWin select{font:inherit;background:var(--panel);color:var(--ink);border:1px solid var(--line);border-radius:6px;padding:2px 4px}' +
  '#tgBody{flex:1;overflow:auto;position:relative}#tgHead{position:sticky;top:0;background:var(--panel);z-index:2;border-bottom:1px solid var(--line)}#tgHead:empty{display:none}' +
  '#tgBody svg{display:block}#tgBody text{font-size:11px;fill:var(--ink)}#tgBody .tree{fill:none;stroke:var(--muted);stroke-width:1}#tgBody .lk{fill:none;stroke-width:1;opacity:.28}' +
  '#tgBody svg.dim .lk{opacity:.04}#tgBody svg.dim .lk.hl{opacity:1;stroke-width:1.8}#tgBody svg.dim text.lf{opacity:.25}#tgBody svg.dim text.lf.hl{opacity:1;font-weight:700}' +
  '#tgBody .hit{fill:transparent}#tgTip{position:fixed;z-index:401;max-width:340px;background:var(--panel);color:var(--ink);border:1px solid var(--line);border-radius:6px;padding:6px 8px;font-size:12px;pointer-events:none;box-shadow:0 4px 16px rgba(0,0,0,.25)}' +
  '#tgFoot{padding:6px 10px;border-top:1px solid var(--line);color:var(--muted);font-size:11.5px}';
var D = null, W = null, tip = null, pinned = null;
var P = { view: "tree", frame: "struct_A", off: {}, order: "", tested: false, fit: false };

function esc(s) { return String(s == null ? "" : s).replace(/[&<>"]/g, function (c) { return { "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]; }); }
function get(f) { return fetch("data/all/" + f).then(function (r) { if (!r.ok) throw new Error(f + " " + r.status); return r.json(); }); }

function load() {
  if (D) return Promise.resolve();
  return Promise.all([get("targets.json"), get("rows.json"), get("trees.json")]).then(function (a) {
    var T = a[0], rows = a[1], trees = a[2].trees;
    var classes = [], byId = {};
    rows.forEach(function (r) { byId[r.id] = r; if (classes.indexOf(r.class) < 0) classes.push(r.class); });
    var col = {}; classes.forEach(function (c, i) { col[c] = "var(--c-fam" + (i ? i + 1 : "") + ")"; });   // the same colours as the FAMILY chips of the tab
    D = { T: T, byId: byId, classes: classes, col: col, trees: trees, parsed: {} };
  });
}

/* newick (with branch lengths) -> midpoint-rooted nested arrays of leaf ids */
function midpoint(nw) {
  var adj = [], name = [], n = 0, stack = [], cur = null, last = null;
  function node() { adj.push([]); name.push(null); return n++; }
  function link(a, b) { var e = { a: a, b: b, len: 0 }; adj[a].push(e); adj[b].push(e); return e; }
  var tok = nw.match(/\(|\)[^,():;]*|,|:[^,();]+|;|[^(),:;]+/g), up = {};
  tok.forEach(function (t) {
    if (t === "(") { var v = node(); if (stack.length) up[v] = link(stack[stack.length - 1], v); stack.push(v); }
    else if (t[0] === ")") { last = stack.pop(); }
    else if (t === "," || t === ";") { }
    else if (t[0] === ":") { if (up[last]) up[last].len = +t.slice(1); }
    else { var l = node(); name[l] = t.trim(); up[l] = link(stack[stack.length - 1], l); last = l; }
  });
  function far(s) {
    var dist = [], from = [], q = [s], best = s; dist[s] = 0;
    while (q.length) { var v = q.pop(); adj[v].forEach(function (e) { var u = e.a === v ? e.b : e.a; if (dist[u] === undefined) { dist[u] = dist[v] + e.len; from[u] = e; q.push(u); if (name[u] !== null && dist[u] > dist[best]) best = u; } }); }
    return { end: best, dist: dist, from: from };
  }
  var first = name.findIndex(function (x) { return x !== null; });
  var a = far(first).end, F = far(a), v = F.end, half = F.dist[v] / 2;
  while (F.dist[v] - (F.dist[v] - F.dist[F.from[v].a === v ? F.from[v].b : F.from[v].a]) > half) {
    var e = F.from[v], u = e.a === v ? e.b : e.a; if (F.dist[u] <= half) break; v = u;
  }
  var mid = F.from[v], other = mid.a === v ? mid.b : mid.a;
  function down(x, via) {
    if (name[x] !== null) return name[x];
    var kids = adj[x].filter(function (e) { return e !== via; }).map(function (e) { return down(e.a === x ? e.b : e.a, e); });
    return kids.length === 1 ? kids[0] : kids;
  }
  return [down(v, mid), down(other, mid)];
}

function prune(t, keep) {
  if (!Array.isArray(t)) return keep(t) ? t : null;
  var k = t.map(function (c) { return prune(c, keep); }).filter(function (c) { return c !== null; });
  return !k.length ? null : k.length === 1 ? k[0] : k;
}
function leaves(t, out) { out = out || []; if (Array.isArray(t)) t.forEach(function (c) { leaves(c, out); }); else out.push(t); return out; }
function size(t) { return Array.isArray(t) ? t.reduce(function (s, c) { return s + size(c); }, 0) : 1; }
function ladder(t) { if (Array.isArray(t)) { t.forEach(ladder); t.sort(function (a, b) { return size(a) - size(b); }); } return t; }
/* rotate every node so that its children follow the mean position of what they are linked to */
function rotate(t, want) {
  if (!Array.isArray(t)) { var w = want[t]; return w === undefined ? [0, 0] : [w, 1]; }
  var k = t.map(function (c) { var r = rotate(c, want); return { c: c, s: r[0], n: r[1] }; });
  k.sort(function (a, b) { return (a.n ? a.s / a.n : 0) - (b.n ? b.s / b.n : 0); });
  k.forEach(function (x, i) { t[i] = x.c; });
  return k.reduce(function (p, x) { return [p[0] + x.s, p[1] + x.n]; }, [0, 0]);
}
/* cladogram path: tips at x1, root at x0 ; dir 1 = root on the left */
function treePath(t, y, x0, x1) {
  var H = 0; (function h(n) { if (!Array.isArray(n)) return 0; var v = 1 + Math.max.apply(null, n.map(h)); H = Math.max(H, v); return v; })(t);
  var d = "";
  (function draw(n) {
    if (!Array.isArray(n)) return { x: x1, y: y(n), h: 0 };
    var k = n.map(draw), h = 1 + Math.max.apply(null, k.map(function (c) { return c.h; })), x = x1 - (x1 - x0) * h / (H || 1);
    var ys = k.map(function (c) { return c.y; }), a = Math.min.apply(null, ys), b = Math.max.apply(null, ys);
    k.forEach(function (c) { d += "M" + x.toFixed(1) + " " + c.y.toFixed(1) + "H" + c.x.toFixed(1); });
    d += "M" + x.toFixed(1) + " " + a.toFixed(1) + "V" + b.toFixed(1);
    return { x: x, y: (a + b) / 2, h: h };
  })(t);
  return d;
}

function selectedLinks() {                                   // [rowId, speciesIndex, nYes, nNo, exact] for the classes and insect order chosen
  return D.T.links.filter(function (l) { var r = D.byId[l[0]]; return r && !P.off[r.class] && (!P.order || D.T.species[l[1]].order === P.order); });
}

function drawTree(body, head) {
  var T = D.T, links = selectedLinks(), cls = D.classes.filter(function (c) { return !P.off[c]; });
  var cell = {}, seen = {};
  links.forEach(function (l) {
    var c = D.byId[l[0]].class, k = l[1] + "|" + c, q = cell[k] || (cell[k] = { yes: [], no: [] });
    if (l[2]) { q.yes.push(l); seen[l[1]] = true; } else { q.no.push(l); if (P.tested) seen[l[1]] = true; }
  });
  var t = prune(T.tree, function (i) { return !!seen[i]; });
  if (t === null) { body.innerHTML = '<p style="padding:20px">No insect record for this choice.</p>'; head.innerHTML = ""; return; }
  var order = leaves(t), rh = 15, top = 6, y = {}; order.forEach(function (i, k) { y[i] = top + k * rh + rh / 2; });
  var tx = 8, tw = 300, nx = tx + tw + 6, ow = nx + 205, mx = ow + 100, cw = 30, width = mx + cls.length * cw + 20, H = top * 2 + order.length * rh;
  var h = '<svg width="' + width + '" height="64">';
  cls.forEach(function (c, k) { var x = mx + k * cw + cw / 2; h += '<circle cx="' + x + '" cy="54" r="4" style="fill:' + D.col[c] + '"/><text transform="translate(' + (x + 4) + ',44) rotate(-55)">' + c + "</text>"; });
  h += '<text x="' + tx + '" y="56">' + order.length + " insect species (cladogram)</text><text x=\"" + ow + '" y="56">Insect order</text></svg>';
  head.innerHTML = h;
  var s = '<svg width="' + width + '" height="' + H + '"><path class="tree" d="' + treePath(t, function (i) { return y[i]; }, tx, tx + tw) + '"/>';
  var runs = [];
  order.forEach(function (i, k) {
    var sp = T.species[i], last = runs[runs.length - 1];
    if (last && last.o === sp.order) last.b = k; else runs.push({ o: sp.order, a: k, b: k });
    if (k % 2) s += '<rect x="' + nx + '" y="' + (y[i] - rh / 2) + '" width="' + (width - nx - 20) + '" height="' + rh + '" style="fill:var(--line);opacity:.25"/>';
    s += '<text x="' + nx + '" y="' + (y[i] + 4) + '" style="font-style:italic">' + esc(sp.name) + "</text>";
  });
  runs.forEach(function (r) {
    var a = top + r.a * rh + 1, b = top + (r.b + 1) * rh - 1;
    s += '<path class="tree" d="M' + (ow - 4) + " " + a + "H" + ow + "V" + b + "H" + (ow - 4) + '"/>';
    var n = Math.max(1, Math.ceil((r.b - r.a + 1) / 36));                  // long orders are named again every screenful
    for (var k = 0; k < n; k++) s += '<text x="' + (ow + 5) + '" y="' + (n === 1 ? (a + b) / 2 + 4 : a + 11 + k * (b - a) / n) + '">' + r.o + "</text>";
  });
  var OP = [0.22, 0.4, 0.6, 0.8, 1];
  order.forEach(function (i) {
    cls.forEach(function (c, k) {
      var q = cell[i + "|" + c]; if (!q) return;
      var x = mx + k * cw, n = q.yes.length;
      if (n) {
        var b = n >= 30 ? 4 : n >= 10 ? 3 : n >= 4 ? 2 : n >= 2 ? 1 : 0;
        s += '<rect x="' + (x + 2) + '" y="' + (y[i] - 6.5) + '" width="' + (cw - 4) + '" height="13" rx="3" style="fill:var(--accent);fill-opacity:' + OP[b] + '"/><text x="' + (x + cw / 2) + '" y="' + (y[i] + 4) + '" text-anchor="middle" style="fill:' + (b >= 2 ? "var(--panel)" : "var(--ink)") + '">' + n + "</text>";
      } else s += '<circle cx="' + (x + cw / 2) + '" cy="' + y[i] + '" r="2.5" style="fill:none;stroke:var(--muted)"/>';
      s += '<rect class="hit" x="' + x + '" y="' + (y[i] - rh / 2) + '" width="' + cw + '" height="' + rh + '" data-cell="' + i + "|" + c + '"/>';
    });
  });
  body.innerHTML = s + "</svg>";
  D.cell = cell;
  D.foot = "Cell: number of entries of the class recorded as active on that species (darker = more: 1, 2-3, 4-9, 10-29, 30+). Open circle: tested, no activity recorded. Empty: no record, which is not the same as inactive.";
}

function drawTangle(body, head) {
  head.innerHTML = "";
  var T = D.T, links = selectedLinks().filter(function (l) { return l[2]; });
  if (!links.length) { body.innerHTML = '<p style="padding:20px">No activity record for this choice.</p>'; return; }
  if (!D.parsed[P.frame]) D.parsed[P.frame] = JSON.stringify(midpoint(D.trees[P.frame].newick));
  var ent = {}, sps = {}; links.forEach(function (l) { ent[l[0]] = true; sps[l[1]] = true; });
  var L = ladder(prune(JSON.parse(D.parsed[P.frame]), function (i) { return !!ent[i]; }));
  var R = prune(JSON.parse(JSON.stringify(T.tree)), function (i) { return !!sps[i]; });
  var round, posL, posR;
  function positions(t) { var o = {}, a = leaves(t); a.forEach(function (i, k) { o[i] = (k + 0.5) / a.length; }); return o; }
  function means(key, other, pos) { var sum = {}, n = {}; links.forEach(function (l) { sum[l[key]] = (sum[l[key]] || 0) + pos[l[other]]; n[l[key]] = (n[l[key]] || 0) + 1; }); for (var k in sum) sum[k] /= n[k]; return sum; }
  for (round = 0; round < 8; round++) { posL = positions(L); rotate(R, means(1, 0, posL)); posR = positions(R); rotate(L, means(0, 1, posR)); }
  var a = leaves(L), b = leaves(R), H = P.fit ? Math.max(300, body.clientHeight - 6) : Math.max(a.length * 11, b.length * 14, 300) + 30, top = 26;
  var sl = (H - top - 6) / a.length, sr = (H - top - 6) / b.length, yl = {}, yr = {};
  a.forEach(function (i, k) { yl[i] = top + (k + 0.5) * sl; }); b.forEach(function (i, k) { yr[i] = top + (k + 0.5) * sr; });
  var width = Math.max(body.clientWidth - 4, 940), tw = Math.min(230, width * 0.2), labL = sl >= 8 ? 175 : 6, labR = sr >= 8 ? 205 : 6;
  var x1 = 8 + tw, x2 = x1 + labL + 8, x4 = width - 8 - tw, x3 = x4 - labR - 8, mid = (x2 + x3) / 2;
  var s = '<svg width="' + width + '" height="' + H + '"><text x="8" y="15" style="font-weight:700">Toxin tree: ' + a.length + " entries (" + (P.frame === "struct_A" ? "structure" : "sequence") + '-based)</text><text x="' + (width - 8) + '" y="15" text-anchor="end" style="font-weight:700">Insect tree: ' + b.length + " species</text>";
  s += '<path class="tree" d="' + treePath(L, function (i) { return yl[i]; }, 8, x1) + '"/><path class="tree" d="' + treePath(R, function (i) { return yr[i]; }, width - 8, x4) + '"/>';
  links.forEach(function (l) { s += '<path class="lk" data-e="' + l[0] + '" data-s="' + l[1] + '" style="stroke:' + D.col[D.byId[l[0]].class] + '" d="M' + x2 + " " + yl[l[0]].toFixed(1) + "C" + mid + " " + yl[l[0]].toFixed(1) + " " + mid + " " + yr[l[1]].toFixed(1) + " " + x3 + " " + yr[l[1]].toFixed(1) + '"/>'; });
  a.forEach(function (i) {
    var r = D.byId[i], yy = yl[i];
    s += '<circle cx="' + (x1 + 3) + '" cy="' + yy.toFixed(1) + '" r="' + Math.min(3.2, Math.max(1.2, sl / 2)) + '" style="fill:' + D.col[r.class] + '"/>';
    if (sl >= 8) s += '<text class="lf" data-e="' + i + '" x="' + (x1 + 9) + '" y="' + (yy + 3.8).toFixed(1) + '" style="font-size:' + Math.min(11, sl) + 'px">' + esc(r.label.split(" \u00b7 ")[0]) + "</text>";
    s += '<rect class="hit" data-e="' + i + '" x="' + x1 + '" y="' + (yy - sl / 2).toFixed(1) + '" width="' + (x2 - x1) + '" height="' + sl.toFixed(1) + '"/>';
  });
  b.forEach(function (i) {
    var sp = T.species[i], yy = yr[i];
    if (sr >= 8) s += '<text class="lf" data-s="' + i + '" x="' + (x4 - 5) + '" y="' + (yy + 3.8).toFixed(1) + '" text-anchor="end" style="font-style:italic;font-size:' + Math.min(11, sr) + 'px">' + esc(sp.name) + "</text>";
    s += '<rect class="hit" data-s="' + i + '" x="' + x3 + '" y="' + (yy - sr / 2).toFixed(1) + '" width="' + (x4 - x3) + '" height="' + sr.toFixed(1) + '"/>';
  });
  body.innerHTML = s + "</svg>";
  D.shown = links;
  D.foot = links.length + " lines: each joins an entry to an insect species it is recorded as active on, coloured by the class of the entry. Hover a name to follow its lines; click to keep it. Both trees are cladograms (branch lengths not drawn) rotated to reduce crossings; crossing lines are not a test of co-evolution.";
}

function render() {
  var body = W.querySelector("#tgBody"), head = W.querySelector("#tgHead"), inner = W.querySelector("#tgInner");
  pinned = null; tip.hidden = true;
  (P.view === "tree" ? drawTree : drawTangle)(inner, head);
  W.querySelector("#tgFoot").innerHTML = D.foot + " Records: BPPRC specificity data; a record given for a whole group (e.g. Cry1Ac) is shown on the first entry of the group (Cry1Ac1). Species tree: Open Tree of Life.";
  W.querySelectorAll("[data-view]").forEach(function (b) { b.setAttribute("aria-pressed", b.dataset.view === P.view); });
  W.querySelectorAll("[data-cls]").forEach(function (b) { b.setAttribute("aria-pressed", !P.off[b.dataset.cls]); });
  W.querySelector("#tgFrame").hidden = P.view !== "tangle"; W.querySelector("#tgFit").hidden = P.view !== "tangle"; W.querySelector("#tgTestedL").hidden = P.view !== "tree";
}

function names(list) { var a = list.map(function (l) { return D.byId[l[0]].label.split(" \u00b7 ")[0] + (l[4] ? "" : " (group record)"); }); return esc(a.slice(0, 14).join(", ")) + (a.length > 14 ? " \u2026 +" + (a.length - 14) : ""); }

function hover(t, ev) {
  var svg = t.closest("svg"), html = "";
  if (t.dataset.cell) {
    var p = t.dataset.cell.split("|"), q = D.cell[t.dataset.cell];
    html = "<b><i>" + esc(D.T.species[p[0]].name) + "</i> \u00b7 " + p[1] + "</b>" + (q.yes.length ? "<br>Active (" + q.yes.length + "): " + names(q.yes) : "") + (q.no.length ? "<br>Tested, no activity (" + q.no.length + "): " + names(q.no) : "");
  } else if (t.dataset.e !== undefined && t.dataset.s === undefined) {
    var l = D.shown.filter(function (x) { return x[0] === t.dataset.e; }), r = D.byId[t.dataset.e];
    html = "<b>" + esc(r.label) + "</b> (" + r.class + ")<br>Active on " + l.length + " species: <i>" + esc(l.slice(0, 16).map(function (x) { return D.T.species[x[1]].name; }).join(", ")) + (l.length > 16 ? " \u2026" : "") + "</i>";
    if (!pinned) mark(svg, "e", t.dataset.e);
  } else if (t.dataset.s !== undefined && t.dataset.e === undefined) {
    var m = D.shown.filter(function (x) { return String(x[1]) === t.dataset.s; });
    html = "<b><i>" + esc(D.T.species[t.dataset.s].name) + "</i></b> (" + D.T.species[t.dataset.s].order + ")<br>" + m.length + " entries active: " + names(m);
    if (!pinned) mark(svg, "s", t.dataset.s);
  } else return;
  tip.innerHTML = html; tip.hidden = false;
  tip.style.left = Math.min(ev.clientX + 14, innerWidth - 360) + "px"; tip.style.top = Math.min(ev.clientY + 14, innerHeight - tip.offsetHeight - 8) + "px";
}
function mark(svg, key, val) {
  svg.querySelectorAll(".hl").forEach(function (x) { x.classList.remove("hl"); });
  svg.classList.toggle("dim", val !== null);
  if (val === null) return;
  var other = key === "e" ? "s" : "e", far = {};
  svg.querySelectorAll('.lk[data-' + key + '="' + val + '"]').forEach(function (x) { x.classList.add("hl"); far[x.dataset[other]] = true; });
  svg.querySelectorAll("text.lf").forEach(function (x) { if (x.dataset[key] === val || far[x.dataset[other]]) x.classList.add("hl"); });
}

function save() {
  var svgs = W.querySelectorAll("#tgHead svg, #tgInner svg"); if (!svgs.length) return;
  var css = getComputedStyle(document.documentElement), y = 0, w = 0, parts = "";
  svgs.forEach(function (s) { var sw = +s.getAttribute("width"), sh = +s.getAttribute("height"); parts += '<g transform="translate(0,' + y + ')">' + s.innerHTML.replace(/<rect class="hit"[^>]*?(\/>|><\/rect>)/g, "") + "</g>"; y += sh; w = Math.max(w, sw); });
  var out = '<?xml version="1.0" encoding="UTF-8"?><svg xmlns="http://www.w3.org/2000/svg" width="' + w + '" height="' + y + '" font-family="sans-serif" font-size="11"><style>text{fill:var(--ink)}.tree{fill:none;stroke:var(--muted)}.lk{fill:none;opacity:.4}</style><rect width="100%" height="100%" style="fill:var(--panel)"/>' + parts + "</svg>";
  out = out.replace(/var\((--[a-z0-9\-]+)\)/g, function (m, v) { return css.getPropertyValue(v).trim() || "#888"; });
  var fn = "BPPRC_" + (P.view === "tree" ? "insect_species_tree" : "tanglegram_" + P.frame.split("_")[0]) + ".svg";
  function anchor() { var a = document.createElement("a"); a.href = URL.createObjectURL(new Blob([out], { type: "image/svg+xml" })); a.download = fn; document.body.appendChild(a); a.click(); a.remove(); }
  if (window.claude && window.claude.use) window.claude.use("downloads").then(function (dl) { return dl.save({ filename: fn, data: out }); }).catch(anchor); else anchor();
}

function build() {
  W = document.createElement("div"); W.id = "tgWin"; W.hidden = true; W.setAttribute("role", "dialog"); W.setAttribute("aria-label", "Insect targets");
  var orders = {}; D.T.species.forEach(function (s) { orders[s.order] = (orders[s.order] || 0) + 1; });
  W.innerHTML = '<div class="tgbar"><b>Insect targets</b><button class="chip" data-view="tree">Species tree</button><button class="chip" data-view="tangle">Tanglegram</button>' +
    '<select id="tgFrame" aria-label="Toxin tree"><option value="struct_A">Toxin tree: structure-based</option><option value="seq_A">Toxin tree: sequence-based</option></select>' +
    '<select id="tgOrder" aria-label="Insect order"><option value="">All insect orders</option>' + Object.keys(orders).sort(function (a, b) { return orders[b] - orders[a]; }).map(function (o) { return "<option value=\"" + o + "\">" + o + " (" + orders[o] + ")</option>"; }).join("") + "</select>" +
    '<label id="tgTestedL"><input type="checkbox" id="tgTested"> also species only tested, not affected</label><button class="chip" id="tgFit" aria-pressed="false">Fit window</button>' +
    '<button class="chip" id="tgSave">Save SVG</button><button class="chip" id="tgClose" style="margin-left:auto">Close \u00d7</button>' +
    '<div style="flex-basis:100%;display:flex;flex-wrap:wrap;gap:4px"><button class="chip" id="tgAll">All classes</button><button class="chip" id="tgNone">None</button>' +
    D.classes.map(function (c) { return '<button class="chip" data-cls="' + c + '"><span style="width:8px;height:8px;border-radius:50%;background:' + D.col[c] + '"></span>' + c + "</button>"; }).join("") + "</div></div>" +
    '<div id="tgBody"><div id="tgHead"></div><div id="tgInner" style="height:100%"></div></div><div id="tgFoot"></div>';
  document.body.appendChild(W);
  tip = document.createElement("div"); tip.id = "tgTip"; tip.hidden = true; document.body.appendChild(tip);
  W.addEventListener("click", function (e) {
    var b = e.target.closest("button");
    if (b) {
      if (b.dataset.view) P.view = b.dataset.view;
      else if (b.dataset.cls) P.off[b.dataset.cls] = !P.off[b.dataset.cls];
      else if (b.id === "tgAll") P.off = {};
      else if (b.id === "tgNone") D.classes.forEach(function (c) { P.off[c] = true; });
      else if (b.id === "tgFit") { P.fit = !P.fit; b.setAttribute("aria-pressed", P.fit); }
      else if (b.id === "tgSave") { save(); return; }
      else if (b.id === "tgClose") { W.hidden = true; tip.hidden = true; return; }
      render(); return;
    }
    var h = e.target.closest("#tgInner [data-e], #tgInner [data-s]"), svg = W.querySelector("#tgInner svg");
    if (!svg || P.view !== "tangle") return;
    if (h && !h.classList.contains("lk")) { var k = h.dataset.e !== undefined ? "e" : "s"; pinned = [k, h.dataset[k]]; mark(svg, k, h.dataset[k]); }
    else { pinned = null; mark(svg, "e", null); }
  });
  W.addEventListener("change", function (e) {
    if (e.target.id === "tgFrame") P.frame = e.target.value; else if (e.target.id === "tgOrder") P.order = e.target.value; else if (e.target.id === "tgTested") P.tested = e.target.checked; else return;
    render();
  });
  W.addEventListener("mousemove", function (e) {
    var t = e.target.closest ? e.target.closest(".hit") : null;
    if (t) hover(t, e); else { tip.hidden = true; var svg = W.querySelector("#tgInner svg"); if (svg && !pinned && svg.classList.contains("dim")) mark(svg, "e", null); }
  });
  document.addEventListener("keydown", function (e) { if (e.key === "Escape" && !W.hidden) { W.hidden = true; tip.hidden = true; } });
}

function open() {
  load().then(function () { if (!W) build(); W.hidden = false; render(); }).catch(function (e) { alert("The insect target data could not be loaded: " + e.message); });
}

function addButton() {
  var at = document.getElementById("stBtn"); if (!at || document.getElementById("tgBtn")) return;
  var st = document.createElement("style"); st.textContent = CSS; document.head.appendChild(st);
  var b = document.createElement("button"); b.className = "chip"; b.id = "tgBtn"; b.textContent = "Insect targets";
  b.title = "Phylogeny of the insect species the entries are recorded against, one column per class, and the tanglegram of the toxin tree against it";
  b.addEventListener("click", open); at.insertAdjacentElement("afterend", b);
}
if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", addButton); else addButton();
})();
