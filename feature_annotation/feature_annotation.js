// FeatBio · feature annotation in the browser
// JavaScript port of feature_annotation.R (same rules, same steps, same output tables), so that the
// dashboard can run the whole analysis after its Review step without R. Keep both in step: the R script
// is the command-line version and the reference (see README).
//
// runFeatureAnnotation(proc, rules, progress) -> {annotation, cor}
//   proc     : the processing object built by the dashboard (format "featbio-feature-enrichment")
//   rules    : rows of annotation_rules.csv as objects (numbers parsed, main as boolean)
//   progress : (fraction 0..1, message) => void
//   annotation: the object feature_annotation.R writes as <name>_annotation.json (tables column-wise)
//   cor      : sparse correlations r >= threshold, {i, j: Int32Array of 0-based feature rows (i < j), r: Float32Array, n}
// Works in a Web Worker (see the bottom of this file) or on the main thread, and in Node for testing.
"use strict";
function runFeatureAnnotation(proc, rules, progress) {
  const say = progress || (() => {});
  const NA = null, isNum = v => typeof v === "number" && isFinite(v);
  const round = (x, d) => { if (!isNum(x)) return NA; const f = 10 ** d; return Math.round(x * f) / f; };
  const signif = (x, d) => isNum(x) ? Number(x.toPrecision(d)) : NA;

  // ------------------------------------------------------------ input
  say(0.01, "Reading the features");
  const cols = proc.features.columns, data = proc.features.data, nc = cols.length, n = data.length;
  if (cols[0] !== "featureId" || cols[1] !== "rt" || cols[2] !== "mz" || cols[nc - 2] !== "foldChange" || cols[nc - 1] !== "pValue")
    throw new Error("Unexpected feature columns in the processing file");
  const sampleNames = nc > 5 ? cols.slice(3, nc - 2) : [], S = sampleNames.length;
  const fid = new Int32Array(n), rtIn = new Float64Array(n), mz = new Float64Array(n), fcIn = new Float64Array(n), pIn = new Float64Array(n);
  const X = new Float64Array(n * S);                    // NaN = not detected (missing, 0 or negative)
  const val = v => v == null || v === "" ? NaN : +v;
  for (let i = 0; i < n; i++) {
    const r = data[i]; fid[i] = r[0]; rtIn[i] = val(r[1]); mz[i] = val(r[2]); fcIn[i] = val(r[nc - 2]); pIn[i] = val(r[nc - 1]);
    for (let s = 0; s < S; s++) { const v = val(r[3 + s]); X[i * S + s] = isFinite(v) && v > 0 ? v : NaN; }
  }
  const P = proc.metadata.parameters, ion = P.ionMode === "negative" ? "neg" : "pos";
  const ppm = +P.ppm, rtTol = +P.rtTolerance, corThr = +P.correlationThreshold, maxIso = 6;
  if (!(ppm >= 1)) throw new Error("ppm must be >= 1");
  const corFilter = P.correlationFilter == null ? true : !!P.correlationFilter;
  const rtS = Float64Array.from(rtIn, v => P.rtUnit === "seconds" ? v : v * 60);
  const samplesMeta = proc.metadata.samples || [], idsMeta = proc.metadata.identifiers || [];

  const AD = rules.filter(r => r.group === "adduct" && r.ion_mode === ion);
  const ISO = rules.filter(r => r.group === "isotope"), ISF = rules.filter(r => r.group === "in-source fragment"), NAD = rules.filter(r => r.group === "neutral adduct");
  if (!AD.some(r => r.main)) throw new Error("No main adducts for " + ion + " mode in the rules");

  // ------------------------------------------------------------ intensities and correlations
  say(0.03, "Scaling intensities");
  const nObs = new Int32Array(n); for (let i = 0; i < n; i++) { let c = 0; for (let s = 0; s < S; s++) if (!isNaN(X[i * S + s])) c++; nObs[i] = c; }
  let Z = null; const usable = new Uint8Array(n);
  if (S >= 3) {
    // log2 intensities, missing -> half the feature's minimum; rows scaled so that a dot product = Pearson r
    Z = new Float64Array(n * S);
    for (let i = 0; i < n; i++) {
      let mn = Infinity; for (let s = 0; s < S; s++) { const v = X[i * S + s]; if (!isNaN(v)) { const l = Math.log2(v); if (l < mn) mn = l; } }
      let mu = 0; for (let s = 0; s < S; s++) { const v = X[i * S + s]; const l = isNaN(v) ? mn - 1 : Math.log2(v); Z[i * S + s] = l; mu += l; }
      mu /= S; let ss = 0; for (let s = 0; s < S; s++) { const d = Z[i * S + s] - mu; ss += d * d; }
      const sd = Math.sqrt(ss / (S - 1));
      usable[i] = nObs[i] >= 3 && isFinite(sd) && sd > 0 ? 1 : 0;
      const k = sd * Math.sqrt(S - 1); for (let s = 0; s < S; s++) Z[i * S + s] = usable[i] ? (Z[i * S + s] - mu) / k : NaN;
    }
  }
  const cor1 = (a, b) => { if (!Z || !usable[a] || !usable[b]) return NA; let t = 0; const oa = a * S, ob = b * S; for (let s = 0; s < S; s++) t += Z[oa + s] * Z[ob + s]; return t; };
  const useCorFilter = corFilter && !!Z;
  const corOk = r => !useCorFilter || r === NA || r >= corThr;    // NA: too few values to judge
  const median = v => { if (!v.length) return NA; v.sort((x, y) => x - y); const h = v.length >> 1; return v.length % 2 ? v[h] : (v[h - 1] + v[h]) / 2; };
  const ratioMed = (a, b) => { if (!S) return NA; const v = []; for (let s = 0; s < S; s++) { const x = X[a * S + s], y = X[b * S + s]; if (!isNaN(x) && !isNaN(y)) v.push(y / x); } return median(v); };

  // ------------------------------------------------------------ mass lookups
  const ok = []; for (let i = 0; i < n; i++) if (isFinite(mz[i]) && mz[i] > 0 && isFinite(rtS[i])) ok.push(i);
  const om = ok.slice().sort((a, b) => mz[a] - mz[b]), mzs = Float64Array.from(om, i => mz[i]);
  const countLess = (A, x) => { let lo = 0, hi = A.length; while (lo < hi) { const m = (lo + hi) >> 1; if (A[m] < x) lo = m + 1; else hi = m; } return lo; };
  const countLE = (A, x) => { let lo = 0, hi = A.length; while (lo < hi) { const m = (lo + hi) >> 1; if (A[m] <= x) lo = m + 1; else hi = m; } return lo; };
  const errPpm = (obs, theo, ref) => (obs - theo) / ref * 1e6;
  // features b whose m/z is mz[a] + delta (within ppm of the heavier ion) and that elute within rtTol of a
  function partners(delta) {
    const out = [];
    for (const a of ok) {
      const t = mz[a] + delta, tol = ppm * 1e-6 * Math.max(t, mz[a]);
      for (let k = countLess(mzs, t - tol), up = countLE(mzs, t + tol); k < up; k++) {
        const b = om[k], drt = Math.abs(rtS[a] - rtS[b]);
        if (drt <= rtTol && a !== b) out.push({ a, b, err: errPpm(mz[b] - mz[a], delta, Math.max(mz[a], mz[b])), drt });
      }
    }
    return out;
  }
  const ann = [], grp = [];
  const pairKey = (a, b) => a < b ? a * n + b : b * n + a;

  // ------------------------------------------------------------ 1. isotopes
  say(0.06, "Isotopes");
  const C13 = ISO.filter(r => /^13C-12C/.test(r.label)), OTH = ISO.filter(r => !/^13C-12C/.test(r.label));
  const isoCharge = Array.from({ length: n }, () => []), isoPair = new Set(), isoPairDir = new Set(), m0Group = new Map();
  const isoHeavy = new Set(), isoM0 = new Set(); let nIso = 0;
  const gidOf = (p, k) => p + String(k).padStart(6, "0");
  for (const rule of C13) {
    const z = rule.charge, step = rule.mass / z;
    let e = partners(step); if (!e.length) continue;
    for (const x of e) x.r = cor1(x.a, x.b);
    e = e.filter(x => corOk(x.r));
    // each peak of the chain is smaller than the previous one (M+1 < M+0, M+2 < M+1, ...) and
    // M+1 / M+0 <= 1.3 x 1.1 % x (maximum number of carbons = neutral mass / 12)
    if (S && e.length) e = e.filter(x => { const rat = ratioMed(x.a, x.b); return rat === NA || (rat < 1 && rat <= Math.max(0.05, 1.3 * 0.0107 * mz[x.a] * z / 12)); });
    if (!e.length) continue;
    e.sort((x, y) => Math.abs(x.err) - Math.abs(y.err));
    const sa = new Set(); e = e.filter(x => sa.has(x.a) ? false : (sa.add(x.a), true));
    const sb = new Set(); e = e.filter(x => sb.has(x.b) ? false : (sb.add(x.b), true));
    const succ = new Map(e.map(x => [x.a, x])), isB = new Set(e.map(x => x.b));
    for (const x0 of e) {
      const m0 = x0.a; if (isB.has(m0)) continue;
      const chain = [m0], errs = [0], rs = [1]; let cur = m0, nx;
      while (chain.length <= maxIso && (nx = succ.get(cur))) { errs.push(nx.err); rs.push(nx.r); chain.push(nx.b); cur = nx.b; }
      nIso++; const gid = gidOf("ISO", nIso);
      for (let k = 1; k < chain.length; k++) { isoPair.add(pairKey(chain[k - 1], chain[k])); isoPairDir.add(chain[k - 1] * n + chain[k]); }
      for (const f of chain) if (!isoCharge[f].includes(z)) isoCharge[f].push(z);
      chain.slice(1).forEach(f => isoHeavy.add(f)); isoM0.add(m0);
      if (z === 1) m0Group.set(m0, gid);
      chain.forEach((f, k) => ann.push({ fi: f, group_id: gid, group_type: "isotope", role: "M+" + k, rule_id: rule.rule_id, rule_label: rule.label,
        ref: m0, charge: z, mass_error_ppm: round(errs[k], 2), rt_diff_s: round(Math.abs(rtS[f] - rtS[m0]), 3), correlation: round(rs[k], 3) }));
      grp.push({ group_id: gid, group_type: "isotope", ref: m0, charge: z, neutral_mass: NA, label: `13C isotopes (z=${z})`, n_features: chain.length });
    }
  }
  // other isotopes (pairs with the M+0): 34S, 37Cl, 18O, 13C2, 15N, 2H, ...  (heavier peak smaller)
  for (const rule of OTH) {
    let e = partners(rule.mass / rule.charge); if (!e.length) continue;
    e = e.filter(x => !isoPairDir.has(x.a * n + x.b)); if (!e.length) continue;
    for (const x of e) x.r = cor1(x.a, x.b);
    e = e.filter(x => corOk(x.r));
    if (S && e.length) e = e.filter(x => { const rat = ratioMed(x.a, x.b); return rat === NA || rat < 1; });
    for (const x of e) {
      const m0 = x.a; let gid = m0Group.get(m0);
      if (!gid) {
        nIso++; gid = gidOf("ISO", nIso); m0Group.set(m0, gid);
        ann.push({ fi: m0, group_id: gid, group_type: "isotope", role: "M+0", rule_id: rule.rule_id, rule_label: rule.label, ref: m0, charge: 1, mass_error_ppm: 0, rt_diff_s: 0, correlation: 1 });
        grp.push({ group_id: gid, group_type: "isotope", ref: m0, charge: 1, neutral_mass: NA, label: "isotopes", n_features: 1 });
      }
      ann.push({ fi: x.b, group_id: gid, group_type: "isotope", role: `M+${Math.round(rule.mass)} (${rule.label.replace(/-.*/, "")})`, rule_id: rule.rule_id, rule_label: rule.label,
        ref: m0, charge: rule.charge, mass_error_ppm: round(x.err, 2), rt_diff_s: round(x.drt, 3), correlation: round(x.r, 3) });
    }
  }

  // ------------------------------------------------------------ 2. adducts (neutral masses)
  say(0.16, "Adducts and neutral masses");
  // Isotope chains are one ion: only their M+0 (and features outside chains) take adduct roles.
  const okA = ok.filter(i => !(isoHeavy.has(i) && !isoM0.has(i)));
  let nodes = [];
  AD.forEach((rule, a) => { for (const f of okA) {
    const M = (mz[f] * rule.charge - rule.mass) / rule.nmol; if (!(M > 20)) continue;
    if (isoCharge[f].length && !isoCharge[f].includes(rule.charge)) continue;   // charge known from the isotopes
    nodes.push({ f, a, M }); } });
  nodes.sort((x, y) => x.M - y.M);
  const NM = Float64Array.from(nodes, x => x.M), isMain = nodes.map(x => AD[x.a].main);
  const fr = AD.map(r => isNum(r.freq) ? r.freq : 0);
  const pa = [], pb = [], pr = [];
  for (let i = 0; i < nodes.length; i++) {
    const up = countLE(NM, NM[i] * (1 + ppm * 1e-6)), A = nodes[i];
    for (let j = i + 1; j < up; j++) {
      const B = nodes[j];
      if (A.f === B.f || A.a === B.a || !(isMain[i] || isMain[j]) || Math.abs(rtS[A.f] - rtS[B.f]) > rtTol || isoPair.has(pairKey(A.f, B.f))) continue;
      const r = cor1(A.f, B.f); if (!corOk(r)) continue;
      pa.push(i); pb.push(j); pr.push(r);
    }
  }
  const rrMean = v => { const w = v.filter(isNum); return w.length ? w.reduce((s, x) => s + x, 0) / w.length : 0; };
  const taken = new Uint8Array(n), G = [];
  // a. sets of >= 2 features linked by main adducts, best supported first; accepted with >= 2 unused features
  const mm = pa.map((_, k) => isMain[pa[k]] && isMain[pb[k]]);
  let nAnchorSets = 0;
  {
    const par = new Map(), find = x => { while (par.get(x) !== x) { par.set(x, par.get(par.get(x))); x = par.get(x); } return x; };
    for (let k = 0; k < pa.length; k++) if (mm[k]) { for (const x of [pa[k], pb[k]]) if (!par.has(x)) par.set(x, x); const u = find(pa[k]), v = find(pb[k]); if (u !== v) par.set(Math.max(u, v), Math.min(u, v)); }
    const comp = new Map(); [...par.keys()].sort((x, y) => x - y).forEach(x => { const c = find(x); if (!comp.has(c)) comp.set(c, []); comp.get(c).push(x); });
    const eR = new Map(); for (let k = 0; k < pa.length; k++) if (mm[k]) { const c = find(pa[k]); if (!eR.has(c)) eR.set(c, []); eR.get(c).push(pr[k]); }
    const cand = [...comp.entries()].sort((x, y) => x[0] - y[0]).map(([c, nd]) => ({ c, nd })).filter(x => new Set(x.nd.map(k => nodes[k].f)).size >= 2);
    nAnchorSets = cand.length;
    for (const x of cand) { x.nF = new Set(x.nd.map(k => nodes[k].f)).size; x.freq = x.nd.reduce((s, k) => s + fr[nodes[k].a], 0); x.r = rrMean(eR.get(x.c) || []); }
    cand.sort((x, y) => (y.nF - x.nF) || (y.freq - x.freq) || (y.r - x.r));
    for (const x of cand) { const f = x.nd.map(k => nodes[k].f); if (new Set(f.filter(v => !taken[v])).size < 2) continue; f.forEach(v => taken[v] = 1); G.push(x.nd.slice()); }
  }
  const nA1 = G.length;
  // b. one main adduct with supporting adducts, all features unused
  const ms = []; for (let k = 0; k < pa.length; k++) if (!mm[k]) ms.push(k);
  const mainEnd = ms.map(k => isMain[pa[k]] ? pa[k] : pb[k]), supEnd = ms.map(k => isMain[pa[k]] ? pb[k] : pa[k]), supR = ms.map(k => pr[k]);
  const byR = ks => ks.slice().sort((x, y) => (isNum(supR[y]) ? supR[y] : -1) - (isNum(supR[x]) ? supR[x] : -1));
  const firstPerFeature = ks => { const s = new Set(); return ks.filter(k => { const f = nodes[supEnd[k]].f; return s.has(f) ? false : (s.add(f), true); }); };
  if (ms.length) {
    const bm = new Map(); ms.forEach((_, k) => { const m = mainEnd[k]; if (!bm.has(m)) bm.set(m, []); bm.get(m).push(k); });
    const keys = [...bm.keys()].sort((x, y) => x - y).map(m => ({ m, sc: new Set(bm.get(m).map(k => nodes[supEnd[k]].f)).size + rrMean(bm.get(m).map(k => supR[k])) }));
    keys.sort((x, y) => y.sc - x.sc);
    for (const { m } of keys) {
      const ks = bm.get(m), f = [nodes[m].f, ...ks.map(k => nodes[supEnd[k]].f)];
      if (f.some(v => taken[v])) continue;
      const kk = firstPerFeature(byR(ks)); f.forEach(v => taken[v] = 1); G.push([m, ...kk.map(k => supEnd[k])]);
    }
  }
  const nA2 = G.length - nA1;
  // c. remaining supporting adducts join an accepted neutral mass through one of its main adducts
  const nodeG = new Map(); G.forEach((nd, g) => nd.forEach(k => nodeG.set(k, g)));
  if (ms.length) {
    let ks = ms.map((_, k) => k).filter(k => nodeG.has(mainEnd[k]) && !taken[nodes[supEnd[k]].f]);
    ks = firstPerFeature(byR(ks));
    for (const k of ks) G[nodeG.get(mainEnd[k])].push(supEnd[k]);
    for (const k of ks) taken[nodes[supEnd[k]].f] = 1;
  }
  let nAdd = 0;
  for (const nd of G) {
    const f = nd.map(k => nodes[k].f), a = nd.map(k => nodes[k].a), M = nd.map(k => nodes[k].M);
    const Mg = median(M.filter((_, i) => AD[a[i]].main));
    let ref = f[0], best = -Infinity; f.forEach((v, i) => { const sc = (AD[a[i]].main ? 1e6 : 0) + (isNum(AD[a[i]].freq) ? AD[a[i]].freq : -1); if (sc > best) { best = sc; ref = v; } });
    nAdd++; const gid = gidOf("ADD", nAdd);
    f.forEach((v, i) => ann.push({ fi: v, group_id: gid, group_type: "adduct", role: AD[a[i]].label, rule_id: AD[a[i]].rule_id, rule_label: AD[a[i]].label, ref, charge: AD[a[i]].charge,
      mass_error_ppm: round(errPpm(M[i], Mg, Mg), 2), rt_diff_s: round(Math.abs(rtS[v] - rtS[ref]), 3), correlation: round(v === ref ? 1 : cor1(ref, v), 3) }));
    const ord = a.map((x, i) => i).sort((i, j) => (AD[a[i]].main ? 0 : 1) - (AD[a[j]].main ? 0 : 1) || fr[a[j]] - fr[a[i]]);
    grp.push({ group_id: gid, group_type: "adduct", ref, charge: NA, neutral_mass: round(Mg, 5), label: [...new Set(ord.map(i => AD[a[i]].label))].join(" + "), n_features: new Set(f).size });
  }

  // ------------------------------------------------------------ 3-4. in-source fragments and neutral adducts
  function diffGroups(RU, type, prefix, refRole, memberRole, refIsHeavy, p0, p1) {
    const hits = [];
    RU.forEach((rule, k) => {
      say(p0 + (p1 - p0) * k / RU.length, type === "neutral adduct" ? "Neutral adducts" : "In-source fragments");
      let e = partners(rule.mass); e = e.filter(x => !isoPairDir.has(x.a * n + x.b));
      for (const x of e) { x.r = cor1(x.a, x.b); if (corOk(x.r)) { x.k = k; hits.push(x); } } });
    const by = new Map(); for (const h of hits) { const ref = refIsHeavy ? h.b : h.a; if (!by.has(ref)) by.set(ref, []); by.get(ref).push(h); }
    let ng = 0;
    for (const ref of [...by.keys()].sort((x, y) => x - y)) {
      const hh = by.get(ref); ng++; const gid = gidOf(prefix, ng);
      ann.push({ fi: ref, group_id: gid, group_type: type, role: refRole, rule_id: NA, rule_label: NA, ref, charge: 1, mass_error_ppm: 0, rt_diff_s: 0, correlation: 1 });
      for (const h of hh) ann.push({ fi: refIsHeavy ? h.a : h.b, group_id: gid, group_type: type, role: memberRole.replace("%s", RU[h.k].label), rule_id: RU[h.k].rule_id, rule_label: RU[h.k].label,
        ref, charge: 1, mass_error_ppm: round(h.err, 2), rt_diff_s: round(h.drt, 3), correlation: round(h.r, 3) });
      grp.push({ group_id: gid, group_type: type, ref, charge: 1, neutral_mass: NA, label: [...new Set(hh.map(h => RU[h.k].label))].join(", "), n_features: 1 + new Set(hh.map(h => refIsHeavy ? h.a : h.b)).size });
    }
    return ng;
  }
  const nIsf = diffGroups(ISF, "in-source fragment", "ISF", "precursor", "fragment (-%s)", true, 0.22, 0.27);
  const nNad = diffGroups(NAD, "neutral adduct", "NAD", "base ion", "cluster (+%s)", false, 0.27, 0.31);

  // ------------------------------------------------------------ 5. correlations (sparse, RT not used)
  let corI = new Int32Array(1 << 20), corJ = new Int32Array(1 << 20), corR = new Float32Array(1 << 20), nCor = 0;
  const push = (i, j, r) => { if (nCor === corI.length) { const g = (A, T) => { const B = new T(A.length * 2); B.set(A); return B; }; corI = g(corI, Int32Array); corJ = g(corJ, Int32Array); corR = g(corR, Float32Array); } corI[nCor] = i; corJ[nCor] = j; corR[nCor] = r; nCor++; };
  if (Z) {
    const use = []; for (let i = 0; i < n; i++) if (usable[i]) use.push(i);
    const nu = use.length, U = new Float64Array(nu * S); use.forEach((i, k) => U.set(Z.subarray(i * S, i * S + S), k * S));
    const total = nu * (nu - 1) / 2; let done = 0, last = 0;
    for (let a = 0; a < nu; a++) {
      const oa = a * S;
      for (let b = a + 1; b < nu; b++) {
        const ob = b * S; let t = 0, s = 0;
        for (; s + 3 < S; s += 4) t += U[oa + s] * U[ob + s] + U[oa + s + 1] * U[ob + s + 1] + U[oa + s + 2] * U[ob + s + 2] + U[oa + s + 3] * U[ob + s + 3];
        for (; s < S; s++) t += U[oa + s] * U[ob + s];
        if (t >= corThr) push(use[a], use[b], Math.round(t * 1e4) / 1e4);
      }
      done += nu - 1 - a; if (done - last > total / 100) { last = done; say(0.31 + 0.6 * done / total, `Correlations among ${nu.toLocaleString("en")} features`); }
    }
  }
  corI = corI.slice(0, nCor); corJ = corJ.slice(0, nCor); corR = corR.slice(0, nCor);

  // ------------------------------------------------------------ 6. fold change and p-value
  say(0.92, "Fold change and p-value");
  const st = P.statistics || {}; let log2fc = new Float64Array(n).fill(NaN), pval = new Float64Array(n).fill(NaN), statNote = "";
  if (st.source === "classes") {
    const cls = new Map(samplesMeta.map(s => [s.sample, s.class]));
    const ia = [], ib = []; sampleNames.forEach((s, k) => { if (cls.get(s) === st.groupA) ia.push(k); else if (cls.get(s) === st.groupB) ib.push(k); });
    if (ia.length < 2 || ib.length < 2) throw new Error("Each class needs at least 2 samples");
    for (let i = 0; i < n; i++) {
      const mA = mom(i, ia), mB = mom(i, ib);
      const fc = Math.log2(mA.raw / mB.raw); log2fc[i] = isFinite(fc) ? fc : NaN;
      const se2 = mA.v / mA.n + mB.v / mB.n;
      if (mA.n < 2 || mB.n < 2 || !isFinite(se2) || se2 <= 0) continue;
      const t = (mA.m - mB.m) / Math.sqrt(se2), df = se2 * se2 / ((mA.v / mA.n) ** 2 / (mA.n - 1) + (mB.v / mB.n) ** 2 / (mB.n - 1));
      pval[i] = studentTwoSided(t, df);
    }
    statNote = `Welch t-test on log2 intensities, ${st.groupA} (A, n=${ia.length}) vs ${st.groupB} (B, n=${ib.length}); log2 fold change = log2(mean A / mean B)`;
  } else {
    const f = [...fcIn].filter(isFinite);
    if (f.length && f.every(v => v > 0)) { log2fc = fcIn.map(Math.log2); statNote = "fold change from the input (ratios, log2-transformed)"; }
    else { log2fc = Float64Array.from(fcIn); statNote = "fold change from the input (already log2)"; }
    pval = Float64Array.from(pIn);
  }
  function mom(i, idx) {   // mean of raw intensities, mean and variance of log2 intensities, over detected values
    let sr = 0, sl = 0, c = 0; for (const s of idx) { const v = X[i * S + s]; if (!isNaN(v)) { sr += v; sl += Math.log2(v); c++; } }
    const m = sl / c; let ss = 0; for (const s of idx) { const v = X[i * S + s]; if (!isNaN(v)) ss += (Math.log2(v) - m) ** 2; }
    return { raw: sr / c, m, v: ss / (c - 1), n: c };
  }
  const qval = bh(pval);

  // ------------------------------------------------------------ tables
  say(0.95, "Writing the tables");
  const idsByF = new Map(); for (const r of idsMeta) { const i = r.featureId; if (!idsByF.has(i)) idsByF.set(i, []); idsByF.get(i).push(String(r.identifier)); }
  const collapse = v => { const u = [...new Set(v.filter(x => x != null && x !== ""))]; return u.length ? u.join(";") : ""; };
  const idStr = Array.from(fid, id => collapse(idsByF.get(id) || []));
  const byF = Array.from({ length: n }, () => []); ann.forEach(x => byF[x.fi].push(x));
  const nCorF = new Int32Array(n); for (let k = 0; k < nCor; k++) { nCorF[corI[k]]++; nCorF[corJ[k]]++; }
  const F = { featureId: [], mz: [], rt: [], rt_s: [], charge: [], isotope: [], isotope_groups: [], adducts: [], adduct_groups: [], in_source_fragment: [], isf_precursors: [],
    neutral_adduct_of: [], n_annotation_groups: [], identifiers: [], log2FC: [], pValue: [], qValue: [], n_samples_detected: [], n_correlated: [], mean_intensity: [], multiple_annotations: [] };
  let nMulti = 0;
  for (let i = 0; i < n; i++) {
    const A = byF[i], iso = A.filter(x => x.group_type === "isotope"), add = A.filter(x => x.group_type === "adduct");
    const isf = A.filter(x => x.group_type === "in-source fragment" && x.role !== "precursor"), nad = A.filter(x => x.group_type === "neutral adduct" && x.role !== "base ion");
    const nag = new Set(A.filter(x => x.group_type !== "isotope").map(x => x.group_id)).size;
    let sr = 0, c = 0; for (let s = 0; s < S; s++) { const v = X[i * S + s]; if (!isNaN(v)) { sr += v; c++; } }
    F.featureId.push(fid[i]); F.mz.push(isNum(mz[i]) ? mz[i] : NA); F.rt.push(isNum(rtIn[i]) ? rtIn[i] : NA); F.rt_s.push(round(rtS[i], 3));
    F.charge.push(isoCharge[i].length ? isoCharge[i].slice().sort((a, b) => a - b).join(";") : "");
    F.isotope.push(collapse(iso.map(x => x.role))); F.isotope_groups.push(collapse(iso.map(x => x.group_id)));
    F.adducts.push(collapse(add.map(x => x.role))); F.adduct_groups.push(collapse(add.map(x => x.group_id)));
    F.in_source_fragment.push(isf.length > 0); F.isf_precursors.push(collapse(isf.map(x => String(fid[x.ref])))); F.neutral_adduct_of.push(collapse(nad.map(x => String(fid[x.ref]))));
    F.n_annotation_groups.push(nag); F.identifiers.push(idStr[i]);
    F.log2FC.push(round(log2fc[i], 4)); F.pValue.push(signif(pval[i], 4)); F.qValue.push(signif(qval[i], 4));
    F.n_samples_detected.push(nObs[i]); F.n_correlated.push(nCorF[i]); F.mean_intensity.push(c ? signif(sr / c, 5) : NA);
    F.multiple_annotations.push(nag >= 2); if (nag >= 2) nMulti++;
  }
  const Gt = { group_id: [], group_type: [], reference_feature: [], charge: [], neutral_mass: [], label: [], n_features: [], features: [], rt_s: [], identifiers: [], mean_correlation: [] };
  const annByG = new Map(); ann.forEach(x => { if (!annByG.has(x.group_id)) annByG.set(x.group_id, []); annByG.get(x.group_id).push(x); });
  for (const g of grp) {
    const A = annByG.get(g.group_id) || [], u = [...new Set(A.map(x => x.fi))], nonref = A.filter(x => x.fi !== x.ref).map(x => x.correlation).filter(isNum);
    Gt.group_id.push(g.group_id); Gt.group_type.push(g.group_type); Gt.reference_feature.push(fid[g.ref]); Gt.charge.push(g.charge); Gt.neutral_mass.push(g.neutral_mass); Gt.label.push(g.label);
    Gt.n_features.push(u.length); Gt.features.push(u.map(i => fid[i]).join(";")); Gt.rt_s.push(round(u.reduce((s, i) => s + rtS[i], 0) / u.length, 3));
    Gt.identifiers.push(collapse(u.flatMap(i => idStr[i] ? idStr[i].split(";") : [])));
    Gt.mean_correlation.push(nonref.length ? round(nonref.reduce((s, x) => s + x, 0) / nonref.length, 3) : NA);
  }
  const At = { featureId: [], group_id: [], group_type: [], role: [], rule_id: [], rule_label: [], reference_feature: [], charge: [], mass_error_ppm: [], rt_diff_s: [], correlation: [] };
  for (const x of ann) { At.featureId.push(fid[x.fi]); At.group_id.push(x.group_id); At.group_type.push(x.group_type); At.role.push(x.role); At.rule_id.push(x.rule_id); At.rule_label.push(x.rule_label);
    At.reference_feature.push(fid[x.ref]); At.charge.push(x.charge); At.mass_error_ppm.push(x.mass_error_ppm); At.rt_diff_s.push(x.rt_diff_s); At.correlation.push(x.correlation); }
  const params = Object.assign({}, P, { rulesFile: "annotation_rules.csv", nRules: rules.length, statisticsNote: statNote, annotationCorrelationFilter: useCorFilter,
    correlationMethod: "Pearson on log2 intensities; missing values set to half the feature minimum; features with < 3 detected values excluded",
    massDifferenceTolerance: "ppm relative to the heavier m/z", annotatedAt: new Date().toISOString(), annotatedWith: "FeatBio dashboard (JavaScript port of feature_annotation.R)" });
  say(1, "Done");
  return {
    annotation: { format: "featbio-feature-annotation", formatVersion: 1, parameters: params,
      counts: { features: n, isotopeGroups: nIso, adductGroups: nAdd, inSourceFragmentGroups: nIsf, neutralAdductGroups: nNad, annotations: ann.length, correlations: nCor,
        adductGroupsFromMainSets: nA1, adductGroupsFromOneMain: nA2, anchorSets: nAnchorSets, featuresWithMultipleAnnotations: nMulti },
      files: {}, features: F, groups: Gt, annotations: At },
    cor: { i: corI, j: corJ, r: corR, n: nCor }
  };
}

// ---------- statistics helpers ----------
function bh(p) {   // Benjamini-Hochberg, NaN kept (as p.adjust(..., "BH"))
  const idx = []; for (let i = 0; i < p.length; i++) if (isFinite(p[i])) idx.push(i);
  idx.sort((a, b) => p[b] - p[a]); const m = idx.length, q = new Float64Array(p.length).fill(NaN); let mn = 1;
  idx.forEach((i, k) => { const rank = m - k; mn = Math.min(mn, p[i] * m / rank); q[i] = Math.min(1, mn); });
  return q;
}
function studentTwoSided(t, df) { const x = df / (df + t * t); return Math.min(1, ibeta(x, df / 2, 0.5)); }
function lgamma(x) { const c = [76.18009172947146, -86.50532032941677, 24.01409824083091, -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5];
  let y = x, tmp = x + 5.5; tmp -= (x + 0.5) * Math.log(tmp); let ser = 1.000000000190015; for (const v of c) ser += v / ++y; return -tmp + Math.log(2.5066282746310005 * ser / x); }
function ibeta(x, a, b) {   // regularized incomplete beta I_x(a, b)
  if (x <= 0) return 0; if (x >= 1) return 1;
  const bt = Math.exp(lgamma(a + b) - lgamma(a) - lgamma(b) + a * Math.log(x) + b * Math.log(1 - x));
  return x < (a + 1) / (a + b + 2) ? bt * betacf(x, a, b) / a : 1 - bt * betacf(1 - x, b, a) / b;
}
function betacf(x, a, b) {
  const FPMIN = 1e-300; let qab = a + b, qap = a + 1, qam = a - 1, c = 1, d = 1 - qab * x / qap; if (Math.abs(d) < FPMIN) d = FPMIN; d = 1 / d; let h = d;
  for (let m = 1; m <= 300; m++) { const m2 = 2 * m; let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
    d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN; c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN; d = 1 / d; h *= d * c;
    aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2)); d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN; c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN; d = 1 / d;
    const del = d * c; h *= del; if (Math.abs(del - 1) < 3e-16) break; }
  return h;
}

// ---------- Web Worker / Node entry points ----------
if (typeof module !== "undefined" && module.exports) module.exports = { runFeatureAnnotation, bh, studentTwoSided };
else if (typeof WorkerGlobalScope !== "undefined" && self instanceof WorkerGlobalScope) {
  self.onmessage = e => {
    try {
      let last = 0;
      const res = runFeatureAnnotation(e.data.proc, e.data.rules, (f, m) => { const now = Date.now(); if (now - last > 120 || f >= 1) { last = now; self.postMessage({ type: "progress", f, m }); } });
      self.postMessage({ type: "done", res }, [res.cor.i.buffer, res.cor.j.buffer, res.cor.r.buffer]);
    } catch (err) { self.postMessage({ type: "error", message: err.message || String(err) }); }
  };
}
