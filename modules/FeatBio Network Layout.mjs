#!/usr/bin/env node
/* =====================================================================================================================
   FeatBio Network Layout                                                                          (Module 2)
   "Orthogonal grid with circular cycles": automatic drawing of metabolic pathway maps
   =====================================================================================================================

   WHAT IT DOES
   Computes the position of every metabolite and reaction of every pathway map shown by FeatBio. Module 1
   ("FeatBio Data Update.py") calls it; it can also be run on its own or imported from another script.
   It has no dependencies: one file, Node.js 18 or later.

   USAGE
     node "FeatBio Network Layout.mjs" <atlas.json> <layouts.json> [--names display_names.json]
     import { layoutPathway } from "./FeatBio Network Layout.mjs";   // layoutPathway(atlas, names, pathway)

   INPUT (atlas.json, written by Module 1)
     mets[i]     = [id, name, display name, compartment, ...]
     genes[i]    = [Ensembl id, symbol, ...]
     rxns[i]     = {s: [[metabolite index, stoichiometry], ...], p: [main metabolites, i.e. without cofactors],
                    g: [gene indices], lb: lower bound (< 0 = reversible), bigg, label}
     pathways[i] = {id, name, rxns: [reaction indices], transport: [attached transport reactions]}
     display_names.json (optional): {"reactions": {BiGG reaction id: label}} overrides the label of a reaction

   OUTPUT (layouts.json): one entry per pathway id
     g    merged reactions: [member reactions, substrates, products, reversible 0/1, transport only 0/1, label]
     m    {metabolite index: [x, y]}
     r    {merged reaction index: [x, y]}
     s    {"merged reaction:metabolite": [x, y]}   copies of the metabolites that are drawn once per reaction
     cyc  [[x, y, radius], ...]                    circles drawn for the cycles
   Coordinates are for node spacing 1x; the web application multiplies them by the spacing chosen by the user.

   ---------------------------------------------------------------------------------------------------------------------
   ALGORITHM
   ---------------------------------------------------------------------------------------------------------------------
   0. Map graph (buildMapGraph)
      - Cofactors are left out: only the main metabolites of each reaction are drawn.
      - Reactions that link the same main metabolites, in any direction, are merged into one edge. Its label is the gene
        symbols (GeneA/GeneB; with more than three, GeneA/GeneB/others), ordered by the number of merged reactions they
        catalyse and then by length. Its direction is that of the majority of its irreversible reactions.
      - A metabolite with 10 or more merged reactions in the map (SPLIT) is drawn once per reaction, next to it.

   1. Metabolite graph (metGraph): two metabolites are neighbours when a merged reaction converts one into the other.
      Each connected part is laid out separately and the parts are packed in rows, largest first (componentsOf, pack).

   2. Cycles (findCycle): depth-first search for simple cycles of 5 to 12 metabolites, with a budget of 400,000 steps.
      The score favours long cycles whose irreversible reactions all run in the same direction and penalises changes of
      compartment; cycles scoring below 4 are ignored. Metabolites with more than 7 neighbours (ATP, acetyl-CoA...) are
      never part of a cycle. Up to 4 disjoint cycles per part; the whole part is searched first, then each compartment.

   3. Initial positions (stressMajorization): stress majorisation, 250 iterations from seeded random positions. The target
      distance of two metabolites is their number of steps in the graph x 230 units, with weight 1/distance^2. Members of
      a cycle have the distances of points on a circle as targets, with 8 times the weight.

   4. Circles: each cycle is placed on an exact circle of radius max(230, 230 n / 2 pi), keeping the order and rotation of
      step 3, with its centre on a grid cell. The cells it covers are reserved. A cycle that repeats at least 3 metabolites
      of a circle already placed, in another compartment (e.g. the cytosolic part of the Krebs cycle), becomes a concentric
      ring, with each metabolite at the angle of its counterpart.

   5. Grid: stress majorisation is repeated (150 iterations) with the circles fixed. Every other metabolite then takes the
      nearest free cell of a 230-unit square grid, the ones with most neighbours first.

   6. Compaction: empty rows and columns are removed, except those spanned by a circle.

   7. Reactions (placeReactions): a reaction of a cycle sits on the arc. Any other sits on the corner of the L-shaped path
      between its substrate and its product, so that both segments are horizontal or vertical; if both corners are taken,
      at the midpoint (the line is then diagonal).

   8. Overlaps are removed by pushing nodes apart (8 rounds), without moving the members of a circle. The map is scaled so
      that the median distance between neighbouring metabolites is 220 units (toLayout).

   The random numbers come from a seeded generator: the same input always gives the same maps.

   ---------------------------------------------------------------------------------------------------------------------
   ORIGIN AND REFERENCES
   ---------------------------------------------------------------------------------------------------------------------
   This is FeatBio's own heuristic, not an implementation of a published algorithm. It is inspired by the
   topology-shape-metrics approach to orthogonal drawing (first the arrangement, then the shape on a grid, then
   compaction), but it has no planarisation and does not minimise bends, so crossings and diagonal lines can remain.
   Only step 3 implements a published method directly.
     - Topology-shape-metrics: Tamassia R. On embedding a graph in the grid with the minimum number of bends.
       SIAM J Comput 1987;16(3):421-444.  Nodes with more than 4 edges (Kandinsky model): Foessmeier U, Kaufmann M. Drawing
       high degree graphs with low bend numbers. Graph Drawing 1995, LNCS 1027, Springer 1996.
     - Stress majorisation: Gansner ER, Koren Y, North S. Graph drawing by stress majorization. Graph Drawing 2004,
       LNCS 3383:239-250.
     - Cycles drawn as circles in metabolic pathways: Karp PD, Paley S. Automated drawing of metabolic pathways. 1994;
       Becker MY, Rojas I. A graph layout algorithm for drawing metabolic pathways. Bioinformatics 2001.
     - Related work, not used here: Li W, Kurata H. A grid layout algorithm for automatic drawing of biochemical networks.
       Bioinformatics 2005;21(9):2036-2042;  Kieffer S et al. HOLA: human-like orthogonal network layout.
       IEEE Trans Vis Comput Graph 2016;22(1):349-358.
   ===================================================================================================================== */
import fs from "node:fs";
import { pathToFileURL } from "node:url";

// ============================================================================================ step 0: the map graph
const SPLIT = 10;

function geneLabel(A, DN, members, genes) {
  if (members.length === 1) { const b = (A.rxns[members[0]].bigg || "").split(";")[0]; if (DN.reactions[b]) return DN.reactions[b]; }
  // genes ordered by how many of the merged reactions they catalyse, then shortest symbol (canonical enzyme first)
  const cnt = new Map(); for (const ri of members) for (const g of A.rxns[ri].g) cnt.set(g, (cnt.get(g) || 0) + 1);
  const syms = [...new Set(genes.map(g => A.genes[g][1]).filter(Boolean))]
    .sort((a, b) => (cntOf(b) - cntOf(a)) || a.length - b.length || a.localeCompare(b));
  function cntOf(sym) { let n = 0; for (const [g, c] of cnt) if (A.genes[g][1] === sym) n = Math.max(n, c); return n; }
  if (!syms.length) return A.rxns[members[0]].label;
  return syms.length <= 3 ? syms.join("/") : syms.slice(0, 2).join("/") + "/others";
}

function buildMapGraph(A, DN, pw, { transport = true } = {}) {
  const RX = A.rxns, own = new Set(pw.rxns);
  const rx = [...pw.rxns, ...(transport ? pw.transport : [])];
  const byKey = new Map();
  for (const ri of rx) {
    const r = RX[ri], cm = new Map(r.s);
    const sub = r.p.filter(m => cm.get(m) < 0).sort((a, b) => a - b), pro = r.p.filter(m => cm.get(m) > 0).sort((a, b) => a - b);
    const k1 = sub.join(","), k2 = pro.join(","), fwd = k1 <= k2, key = fwd ? k1 + "|" + k2 : k2 + "|" + k1;
    if (!byKey.has(key)) byKey.set(key, { A: fwd ? sub : pro, B: fwd ? pro : sub, members: [] });
    byKey.get(key).members.push({ ri, fwd, rev: r.lb < 0 });
  }
  const groups = [];
  for (const g of byKey.values()) {
    // orientation from the irreversible members (majority), otherwise from the first member
    const irr = g.members.filter(m => !m.rev);
    const vote = irr.length ? irr.filter(m => m.fwd).length * 2 >= irr.length : g.members[0].fwd;
    const conflict = irr.length && irr.some(m => m.fwd !== vote);
    const members = g.members.map(m => m.ri);
    const genes = [...new Set(members.flatMap(ri => RX[ri].g))];
    groups.push({ id: "g" + groups.length, members, subs: vote ? g.A : g.B, prods: vote ? g.B : g.A,
                  rev: g.members.some(m => m.rev) || !!conflict, transport: members.every(ri => !own.has(ri)),
                  genes, label: geneLabel(A, DN, members, genes) });
  }
  const deg = new Map();
  for (const g of groups) if (!g.transport) for (const m of [...g.subs, ...g.prods]) deg.set(m, (deg.get(m) || 0) + 1);
  const split = new Set([...deg].filter(([, d]) => d >= SPLIT).map(([m]) => m));
  const nodes = [...new Set(groups.flatMap(g => [...g.subs, ...g.prods]).filter(m => !split.has(m)))];
  const copies = groups.flatMap(g => [...g.subs, ...g.prods].filter(m => split.has(m)).map(m => [g.id, m]));
  return { pw, groups, split, nodes, copies };
}

// convert {key:[x,y]} into the {m, r, s} layout format. Node keys: "m<met>" metabolite, "r<gid>" merged reaction,
// "s<gid>:<met>" copy of a split hub. Scaled so that the median distance between a metabolite and its nearest
// metabolite is 220 units: labels have a fixed size, so this keeps them readable on every map
function toLayout(G, pos, extra = {}) {
  const L = { m: {}, r: {}, s: {}, ...extra };
  for (const [k, p] of Object.entries(pos)) {
    if (!p || !isFinite(p[0]) || !isFinite(p[1])) continue;
    if (k[0] === "m") L.m[k.slice(1)] = p; else if (k[0] === "r") L.r[k.slice(1)] = p; else L.s[k.slice(1)] = p;
  }
  const mp = Object.entries(pos).filter(([key, p]) => key[0] !== "r" && p && isFinite(p[0])).map(([, p]) => p), nn = [];
  for (let i = 0; i < mp.length; i++) { let b = Infinity; for (let j = 0; j < mp.length; j++) if (i !== j) b = Math.min(b, Math.hypot(mp[i][0] - mp[j][0], mp[i][1] - mp[j][1])); if (isFinite(b) && b > 0) nn.push(b); }
  nn.sort((x, y) => x - y); const med = nn[nn.length >> 1] || 220, k = 220 / med;
  const all = [...Object.values(L.m), ...Object.values(L.r), ...Object.values(L.s)];
  const x0 = Math.min(...all.map(p => p[0])), y0 = Math.min(...all.map(p => p[1]));
  for (const t of [L.m, L.r, L.s]) for (const key in t) t[key] = [Math.round((t[key][0] - x0) * k + 150), Math.round((t[key][1] - y0) * k + 150)];
  if (L.cyc) L.cyc = L.cyc.map(([x, y, R]) => [Math.round((x - x0) * k + 150), Math.round((y - y0) * k + 150), Math.round(R * k)]);
  if (L.boxes) L.boxes = L.boxes.map(b => ({ ...b, x0: (b.x0 - x0) * k + 150, x1: (b.x1 - x0) * k + 150, y0: (b.y0 - y0) * k + 150, y1: (b.y1 - y0) * k + 150 }));
  return L;
}

// ================================================================================================ shared helpers
const comp = (A, m) => A.mets[m][3];
let seed = 1;
const rand = () => ((seed = (seed * 1103515245 + 12345) & 0x7fffffff) / 0x7fffffff);

// ==================================================================== step 1: metabolite graph, connected parts, packing
function metGraph(G) {
  const adj = new Map(G.nodes.map(m => [m, new Set()])), irr = new Set();
  for (const g of G.groups) { const s = g.subs.filter(m => adj.has(m)), p = g.prods.filter(m => adj.has(m));
    for (const a of s) for (const b of p) if (a !== b) { adj.get(a).add(b); adj.get(b).add(a); if (!g.rev) irr.add(a + ">" + b); }
    const one = s.length ? s : p; for (let i = 1; i < one.length && !(s.length && p.length); i++) { adj.get(one[0]).add(one[i]); adj.get(one[i]).add(one[0]); } }
  return { adj: new Map([...adj].map(([k, v]) => [k, [...v]])), irr };
}
function componentsOf(nodes, adj) {
  const seen = new Set(), out = [];
  for (const n of nodes) { if (seen.has(n)) continue; const q = [n]; seen.add(n); for (let h = 0; h < q.length; h++) for (const w of adj.get(q[h]) || []) if (!seen.has(w)) { seen.add(w); q.push(w); } out.push(q); }
  return out.sort((a, b) => b.length - a.length);
}
// shelf-pack groups of positions {key:[x,y]} (each group = one component), largest first
function pack(parts, gap = 260) {
  const bb = p => { let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity; for (const [x, y] of Object.values(p)) { x0 = Math.min(x0, x); x1 = Math.max(x1, x); y0 = Math.min(y0, y); y1 = Math.max(y1, y); } return { x0, x1, y0, y1 }; };
  const items = parts.filter(p => Object.keys(p).length).map(p => ({ p, b: bb(p) }));
  const area = items.reduce((s, i) => s + (i.b.x1 - i.b.x0 + gap) * (i.b.y1 - i.b.y0 + gap), 0), W = Math.max(...items.map(i => i.b.x1 - i.b.x0), Math.sqrt(area) * 1.4);
  const out = {}; let cx = 0, cy = 0, rowH = 0;
  for (const { p, b } of items) { const w = b.x1 - b.x0, h = b.y1 - b.y0; if (cx > 0 && cx + w > W) { cx = 0; cy += rowH + gap; rowH = 0; }
    for (const [k, [x, y]] of Object.entries(p)) out[k] = [x - b.x0 + cx, y - b.y0 + cy]; cx += w + gap; rowH = Math.max(rowH, h); }
  return out;
}

// ================================================================================================= step 2: cycles
function findCycle(A, nodes, adj, excluded, irr) {
  const idx = new Map(nodes.map((n, i) => [n, i])); let best = null, bestScore = -Infinity, budget = 400000;
  const score = p => { let fw = 0, bw = 0;
    for (let i = 0; i < p.length; i++) { const a = p[i], b = p[(i + 1) % p.length]; if (irr.has(a + ">" + b)) fw++; if (irr.has(b + ">" + a)) bw++; }
    const hops = new Set(p.map(m => comp(A, m))).size - 1;
    if (fw + bw >= 2 && Math.min(fw, bw) === 0) return 10 + p.length - 1.5 * hops;
    const consist = fw + bw ? 1 - 2 * Math.min(fw, bw) / (fw + bw) : 0.6; return 0.5 * p.length * consist - 1.5 * hops; };
  for (const s of nodes) { if (budget <= 0) break; const pa = [s], on = new Set([s]);
    const dfs = v => { for (const w of adj.get(v)) { if (--budget <= 0) return; if (excluded.has(w) || !idx.has(w)) continue;
      if (w === s && pa.length >= 5) { const sc = score(pa); if (sc > bestScore) { bestScore = sc; best = [...pa]; } continue; }
      if (on.has(w) || idx.get(w) < idx.get(s) || pa.length >= 12) continue; pa.push(w); on.add(w); dfs(w); pa.pop(); on.delete(w); } };
    dfs(s); }
  return bestScore >= 4 ? { members: best, score: bestScore } : null;
}

// ==================================================================================== step 3: stress majorisation
// cycles: [{keys, R}] get the distances of points on a circle of radius R; fixed: keys that do not move
function stressMajorization(keys, edges, init, { compOf, cycles = [], iters = 260, unit = 115, fixed = new Set(), compSep = 1.35 }) {
  const n = keys.length, ix = new Map(keys.map((k, i) => [k, i])), adj = keys.map(() => []);
  for (const [a, b] of edges) { const i = ix.get(a), j = ix.get(b); if (i == null || j == null) continue; adj[i].push(j); adj[j].push(i); }
  const D = new Float32Array(n * n).fill(Infinity);
  for (let s = 0; s < n; s++) { D[s * n + s] = 0; const q = [s]; for (let h = 0; h < q.length; h++) { const v = q[h]; for (const w of adj[v]) if (D[s * n + w] === Infinity) { D[s * n + w] = D[s * n + v] + 1; q.push(w); } } }
  const d = new Float32Array(n * n), W = new Float32Array(n * n);
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) { if (i === j || D[i * n + j] === Infinity) continue;
    const t = D[i * n + j] * unit * (compOf(keys[i]) !== compOf(keys[j]) ? compSep : 1); d[i * n + j] = t; W[i * n + j] = 1 / (t * t); }
  for (const c of cycles) { const ks = c.keys.map(k => ix.get(k)), m = ks.length, R = c.R;     // cycle members on a circle
    for (let a = 0; a < m; a++) for (let b = 0; b < m; b++) if (a !== b) { const i = ks[a], j = ks[b], t = 2 * R * Math.sin(Math.PI * Math.min(Math.abs(a - b), m - Math.abs(a - b)) / m);
      d[i * n + j] = t; W[i * n + j] = 8 / (t * t); } }
  const X = keys.map(k => [...init[k]]);
  for (let it = 0; it < iters; it++) for (let i = 0; i < n; i++) { if (fixed.has(keys[i])) continue; let sx = 0, sy = 0, sw = 0;
    for (let j = 0; j < n; j++) { const w = W[i * n + j]; if (!w) continue; const dx = X[i][0] - X[j][0], dy = X[i][1] - X[j][1], dist = Math.hypot(dx, dy) || 1e-3, t = d[i * n + j];
      sx += w * (X[j][0] + t * dx / dist); sy += w * (X[j][1] + t * dy / dist); sw += w; }
    if (sw) X[i] = [sx / sw, sy / sw]; }
  const out = {}; keys.forEach((k, i) => out[k] = X[i]); return out;
}

// ================================================================================ step 7: reactions and hub copies
function placeReactions(G, P, { corner = false, cycles = [] } = {}) {
  const pos = {}; for (const [m, p] of P) pos["m" + m] = [...p];
  const cen = a => [a.reduce((t, m) => t + P.get(m)[0], 0) / a.length, a.reduce((t, m) => t + P.get(m)[1], 0) / a.length];
  const used = new Set(Object.values(pos).map(p => Math.round(p[0]) + "," + Math.round(p[1])));
  let lx = 0; const ly = Math.max(0, ...Object.values(pos).map(p => p[1])) + 420;
  for (const g of G.groups) {
    const s = g.subs.filter(m => P.has(m)), p = g.prods.filter(m => P.has(m)); let C, u;
    if (s.length && p.length) { const a = cen(s), b = cen(p); u = [b[0] - a[0], b[1] - a[1]];
      C = [(a[0] + b[0]) / 2, (a[1] + b[1]) / 2];
      const cy = cycles.find(c => [...s, ...p].every(m => c.set.has(m)));
      if (cy) { let vx = 0, vy = 0; for (const m of [...s, ...p]) { const q = P.get(m), d = Math.hypot(q[0] - cy.cx, q[1] - cy.cy) || 1; vx += (q[0] - cy.cx) / d; vy += (q[1] - cy.cy) / d; }
        const d = Math.hypot(vx, vy) || 1; C = [cy.cx + cy.R * vx / d, cy.cy + cy.R * vy / d]; }
      else if (corner && Math.abs(u[0]) > 1 && Math.abs(u[1]) > 1) {          // orthogonal: put the reaction on an L-corner
        const c1 = [a[0], b[1]], c2 = [b[0], a[1]], k1 = Math.round(c1[0]) + "," + Math.round(c1[1]), k2 = Math.round(c2[0]) + "," + Math.round(c2[1]);
        C = !used.has(k1) ? c1 : !used.has(k2) ? c2 : C; } }
    else if (s.length || p.length) { const a = cen(s.length ? s : p); u = [0, s.length ? 1 : -1]; C = [a[0] + 120, a[1] + (s.length ? 120 : -120)]; }
    else { C = [lx, ly]; u = [0, 1]; lx += 420; }
    const key = Math.round(C[0]) + "," + Math.round(C[1]); if (used.has(key)) C = [C[0] + 35, C[1] + 35]; used.add(Math.round(C[0]) + "," + Math.round(C[1]));
    pos["r" + g.id] = C; const ul = Math.hypot(...u) || 1; u = [u[0] / ul, u[1] / ul];
    let j = 0; for (const m of [...g.subs, ...g.prods]) { if (!G.split.has(m)) continue; const dir = g.subs.includes(m) ? -1 : 1, sg = j % 2 ? -1 : 1, off = 90 + Math.floor(j / 2) * 60; j++;
      pos[`s${g.id}:${m}`] = [C[0] + dir * u[0] * 110 - u[1] * sg * off, C[1] + dir * u[1] * 110 + u[0] * sg * off]; }
  }
  return pos;
}

// =============================================================================================== the whole layout
function gridCircleLayout(A, G) {
  const { adj, irr } = metGraph(G), mets = G.nodes, CELL = 230, edges = [], base = m => A.mets[m][0].slice(0, -1);
  for (const [a, ns] of adj) for (const b of ns) if (a < b) edges.push(["m" + a, "m" + b]);
  seed = 31; const init = {}; mets.forEach(m => init["m" + m] = [(rand() - .5) * 2000, (rand() - .5) * 2000]);
  const Rof = n => Math.max(CELL, CELL * n / (2 * Math.PI));
  const meta = [];
  const parts = componentsOf(mets, adj).map(c => { const ks = c.map(m => "m" + m), ss = new Set(ks);
    if (c.length < 2) { meta.push([]); return { [ks[0]]: [0, 0] }; }
    const sub = new Map(c.map(m => [m, adj.get(m).filter(x => ss.has("m" + x))])), cyc = [];
    // hubs (> HUB neighbours, e.g. ATP, acetyl-CoA) are co-substrates rather than cycle intermediates: never on a circle
    const HUB = 7, excl = new Set(c.filter(m => sub.get(m).length > HUB)), hubs = excl.size;
    // search the whole part, then each compartment on its own (the search budget runs out on large parts)
    const byComp = new Map(); for (const m of c) { const k = comp(A, m); if (!byComp.has(k)) byComp.set(k, []); byComp.get(k).push(m); }
    for (const set of [c, ...[...byComp.values()].sort((x, y) => y.length - x.length)]) for (let t = 0; t < 2 && cyc.length < 4; t++) {
      if (set.filter(m => !excl.has(m)).length < 5) break; const f = findCycle(A, set, sub, excl, irr); if (!f) break; cyc.push(f.members); f.members.forEach(m => excl.add(m)); }
    meta.push(cyc);
    return stressMajorization(ks, edges.filter(([a]) => ss.has(a)), init, { compOf: () => 0, compSep: 1, unit: 230, iters: 250,
      cycles: cyc.map(m => ({ keys: m.map(x => "m" + x), R: Rof(m.length) })) }); });
  const S = pack(parts, 460), taken = new Map(), keepCols = new Set(), keepRows = new Set(), circ = [];
  // step 4, circles: the longest first; a cycle that repeats one already placed (>= 3 shared metabolites in another
  // compartment, e.g. citrate/isocitrate/AKG/malate/OAA [c] next to the Krebs cycle [m]) becomes a concentric ring whose
  // members sit at their counterparts' angles, so transport between them is a short radial spoke
  const reserve = (gx, gy, R) => { const rc = Math.ceil(R / CELL); for (let dx = -rc; dx <= rc; dx++) for (let dy = -rc; dy <= rc; dy++) {
    if (Math.hypot(dx, dy) * CELL > R + CELL * .75) continue; taken.set((gx + dx) + "," + (gy + dy), "circle"); keepCols.add(gx + dx); keepRows.add(gy + dy); } };
  for (const members of meta.flat().sort((a, b) => b.length - a.length)) {
    const host = circ.find(c => members.filter(m => c.byBase.has(base(m))).length >= 3);
    let gx, gy, R, ang;
    if (host) { R = host.outer + CELL * .9; host.outer = R; gx = host.gx; gy = host.gy;
      const known = members.map(m => host.byBase.has(base(m)) ? host.ang.get(host.byBase.get(base(m))) : null);
      // members without a counterpart: spread evenly between the neighbouring known angles (keeping the cycle order)
      ang = known.slice(); const n = members.length, idx = known.map((a, i) => a == null ? -1 : i).filter(i => i >= 0);
      for (let k = 0; k < idx.length; k++) { const i0 = idx[k], i1 = idx[(k + 1) % idx.length]; let a0 = known[i0], a1 = known[i1], gap = (i1 - i0 + n) % n || n;
        let d = a1 - a0; while (d <= 0) d += 2 * Math.PI; if (d > 1.5 * Math.PI && gap < n) d -= 2 * Math.PI;
        for (let j = 1; j < gap; j++) ang[(i0 + j) % n] = a0 + d * j / gap; } }
    else { R = Rof(members.length); const ps = members.map(m => S["m" + m]), cx = ps.reduce((t, p) => t + p[0], 0) / ps.length, cy = ps.reduce((t, p) => t + p[1], 0) / ps.length;
      const a0 = Math.atan2(ps[0][1] - cy, ps[0][0] - cx), turn = ((Math.atan2(ps[1][1] - cy, ps[1][0] - cx) - a0 + 3 * Math.PI) % (2 * Math.PI)) - Math.PI > 0 ? 1 : -1;
      ang = members.map((_, i) => a0 + turn * 2 * Math.PI * i / members.length);
      gx = Math.round(cx / CELL); gy = Math.round(cy / CELL); const rc = Math.ceil((R + CELL) / CELL);
      const free = (x, y) => { for (let dx = -rc; dx <= rc; dx++) for (let dy = -rc; dy <= rc; dy++) if (taken.get((x + dx) + "," + (y + dy)) === "circle") return false; return true; };
      search: for (let r = 0; r < 40; r++) for (let dx = -r; dx <= r; dx++) for (let dy = -r; dy <= r; dy++) if (Math.max(Math.abs(dx), Math.abs(dy)) === r && free(gx + dx, gy + dy)) { gx += dx; gy += dy; break search; } }
    const c = host || { gx, gy, outer: R, byBase: new Map(), ang: new Map(), rings: [] };
    members.forEach((m, i) => { c.byBase.set(base(m), c.byBase.get(base(m)) ?? m); c.ang.set(m, ang[i]); });
    c.rings.push({ members, R, set: new Set(members) }); if (!host) circ.push(c);
    reserve(c.gx, c.gy, c.outer); }
  // step 5, the rest: stress again with the circles fixed where they now are, then nearest free grid cell (hubs first)
  const inCycle = new Set(circ.flatMap(c => c.rings.flatMap(r => r.members)));
  for (const c of circ) for (const r of c.rings) for (const m of r.members) { const a = c.ang.get(m); S["m" + m] = [c.gx * CELL + r.R * Math.cos(a), c.gy * CELL + r.R * Math.sin(a)]; }
  const St = inCycle.size ? stressMajorization(mets.map(m => "m" + m), edges, S, { compOf: () => 0, compSep: 1, unit: 230, iters: 150, fixed: new Set([...inCycle].map(m => "m" + m)) }) : S;
  const cell = {}, order = mets.filter(m => !inCycle.has(m)).sort((a, b) => adj.get(b).length - adj.get(a).length);
  for (const m of order) { const [x, y] = St["m" + m], gx = Math.round(x / CELL), gy = Math.round(y / CELL); let best = null;
    for (let r = 0; r < 60 && !best; r++) for (let dx = -r; dx <= r; dx++) for (let dy = -r; dy <= r; dy++) {
      if (Math.max(Math.abs(dx), Math.abs(dy)) !== r) continue; const k = (gx + dx) + "," + (gy + dy); if (taken.has(k)) continue;
      const d = Math.hypot(gx + dx - x / CELL, gy + dy - y / CELL); if (!best || d < best[0]) best = [d, gx + dx, gy + dy]; }
    taken.set(best[1] + "," + best[2], m); cell[m] = [best[1], best[2]]; }
  // step 6, compaction, keeping every row/column a circle spans
  const xs = [...new Set([...Object.values(cell).map(c => c[0]), ...keepCols])].sort((a, b) => a - b), ys = [...new Set([...Object.values(cell).map(c => c[1]), ...keepRows])].sort((a, b) => a - b);
  const P = new Map(Object.entries(cell).map(([m, c]) => [+m, [xs.indexOf(c[0]) * CELL, ys.indexOf(c[1]) * CELL]]));
  const cyc = [], cycInfo = [];
  for (const c of circ) { const cx = xs.indexOf(c.gx) * CELL, cy = ys.indexOf(c.gy) * CELL;
    for (const r of c.rings) { r.members.forEach(m => { const a = c.ang.get(m); P.set(m, [cx + r.R * Math.cos(a), cy + r.R * Math.sin(a)]); });
      cyc.push([cx, cy, r.R]); cycInfo.push({ set: r.set, cx, cy, R: r.R }); } }
  // steps 7 and 8: reactions on arcs / L-corners; overlap removal that never moves circle members
  const pos = placeReactions(G, P, { corner: true, cycles: cycInfo });
  const fixed = new Set([...inCycle].map(m => "m" + m)), ks = Object.keys(pos);
  for (let r = 0; r < 8; r++) for (let i = 0; i < ks.length; i++) for (let j = i + 1; j < ks.length; j++) { const a = ks[i], b = ks[j], p = pos[a], q = pos[b], mn = a[0] === "r" || b[0] === "r" ? 60 : 150;
    let dx = q[0] - p[0], dy = q[1] - p[1], d = Math.hypot(dx, dy); if (d >= mn) continue; if (d < 1e-3) { dx = 1; dy = .3; d = 1; }
    const fa = fixed.has(a), fb = fixed.has(b); if (fa && fb) continue; const push = (mn - d) / (fa || fb ? 1 : 2);
    if (!fa) { p[0] -= dx / d * push; p[1] -= dy / d * push; } if (!fb) { q[0] += dx / d * push; q[1] += dy / d * push; } }
  return toLayout(G, pos, { cyc, modes: { [`circle${cyc.length === 1 ? "" : "s"}`]: cyc.length } });
}

// one pathway -> its entry of layouts.json
export function layoutPathway(A, names, pw) {
  const G = buildMapGraph(A, names, pw), L = gridCircleLayout(A, G), gi = id => +id.slice(1);
  return {
    g: G.groups.map(g => [g.members, g.subs, g.prods, g.rev ? 1 : 0, g.transport ? 1 : 0, g.label]),
    m: Object.fromEntries(Object.entries(L.m).map(([k, p]) => [k, p.map(Math.round)])),
    r: Object.fromEntries(Object.entries(L.r).map(([k, p]) => [gi(k), p.map(Math.round)])),
    s: Object.fromEntries(Object.entries(L.s).map(([k, p]) => [gi(k.split(":")[0]) + ":" + k.split(":")[1], p.map(Math.round)])),
    cyc: (L.cyc || []).map(c => c.map(Math.round)),
  };
}

// ==================================================================================================== command line
function main(argv) {
  const k = argv.indexOf("--names"), namesFile = k >= 0 ? argv.splice(k, 2)[1] : null, [input, output] = argv;
  if (!input || !output) { console.error('Usage: node "FeatBio Network Layout.mjs" <atlas.json> <layouts.json> [--names display_names.json]'); process.exit(1); }
  const rd = p => JSON.parse(fs.readFileSync(p, "utf8")), A = rd(input), names = { reactions: {}, ...(namesFile ? rd(namesFile) : {}) };
  const out = {}, t0 = Date.now();
  A.pathways.forEach((pw, i) => { out[pw.id] = layoutPathway(A, names, pw); if ((i + 1) % 25 === 0) console.log(`  ${i + 1} of ${A.pathways.length} pathways`); });
  fs.writeFileSync(output, JSON.stringify(out));
  console.log(`  layouts for ${A.pathways.length} pathways (${Object.values(out).reduce((n, l) => n + l.cyc.length, 0)} circles) in ${((Date.now() - t0) / 1000).toFixed(1)} s`);
}
if (process.argv[1] && import.meta.url === pathToFileURL(fs.realpathSync(process.argv[1])).href) main(process.argv.slice(2));
