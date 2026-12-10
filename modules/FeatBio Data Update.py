#!/usr/bin/env python3
"""
=======================================================================================================================
FeatBio Data Update                                                                                    (Module 1)
=======================================================================================================================
Downloads Human-GEM (reactions, metabolites, genes and their cross-references to BiGG, Recon3D, KEGG, HMDB, ChEBI,
PubChem, MetaNetX, UniProt, Ensembl and NCBI Gene), rebuilds the internal database of FeatBio and calls Module 2
("FeatBio Network Layout.mjs") to draw the pathway maps. The result is ONE file:

    output/featbio-data.js

To update the web application, replace  webapp/data/featbio-data.js  on the server with this file. Nothing else
changes. This script never contacts the server: run it on any computer and copy the file yourself.

REQUIREMENTS
    Python 3.9 or later (standard library only), Node.js 18 or later (for Module 2), internet access for the download.
    Keep these three files in the same folder:
        FeatBio Data Update.py          this script
        FeatBio Network Layout.mjs      Module 2
        display_names.json              editable: common metabolite names and reaction labels

USAGE
    python3 "FeatBio Data Update.py"                    latest Human-GEM release
    python3 "FeatBio Data Update.py" --version 2.1.1    a given release
    python3 "FeatBio Data Update.py" --source FOLDER    files already downloaded (Human-GEM.yml, metabolites.tsv,
                                                        reactions.tsv, genes.tsv); no internet needed
    Options: --out FOLDER (default: output, next to this script) · --compare FILE (the data file in use, to report what
    changes; default: ../webapp/data/featbio-data.js if it exists)

STEPS
    1. Download   the four model files of the release from github.com/SysBioChalmers/Human-GEM
    2. Database   pathways = Human-GEM subsystems (transport, exchange, artificial and pool reactions excluded). Subsystems
                  with fewer than 12 reactions that share at least 60 % of their main metabolites with another one of the
                  same category are merged into it; those with more than 110 reactions are split into communities (Louvain)
                  named after their hub metabolite. Transport reactions between metabolites of a pathway are attached to it.
                  Cofactors are separated from the main metabolites of each reaction.
    3. Masses     neutral monoisotopic mass and formula of every metabolite. Human-GEM gives the ion at pH 7.3 (formula +
                  charge): protons are added or removed to charge 0. Generic formulas (R, X) and metal ions get no mass.
    4. Layouts    Module 2: orthogonal grid with circular cycles, for every pathway
    5. Checks     the output is written only if the checks pass; output/update_report.txt lists what changed

Human-GEM is distributed under CC BY 4.0 (Robinson et al. 2020, Sci Signal 13:eaaz1482). The output file is an adapted
version of it and carries the attribution in its first lines: keep them.
"""
import argparse, collections, csv, datetime, json, math, os, pathlib, random, re, shutil, subprocess, sys, tempfile
import urllib.request

HERE = pathlib.Path(__file__).resolve().parent
REPO = 'SysBioChalmers/Human-GEM'
FILES = ['Human-GEM.yml', 'metabolites.tsv', 'reactions.tsv', 'genes.tsv']
LAYOUT_SCRIPT = 'FeatBio Network Layout.mjs'
FORMAT_VERSION = 1      # the web application refuses a data file with another format version

# ---------------------------------------------------------------------------------------------------- settings
EXCLUDED = {"Transport reactions", "Exchange/demand reactions", "Artificial reactions", "Pool reactions"}
MAX_PART = 110          # max reactions per map before splitting
SMALL = 12              # subsystems below this size may be merged into a partner
NO_MERGE = {"Isolated", "Miscellaneous", "Oxidative phosphorylation"}
MERGE_OVERLAP = 0.6     # fraction of the small subsystem's main metabolites shared with the partner

CURRENCY = set("""H+ H2O CoA NADP+ NADPH O2 ATP NAD+ NADH ADP Pi PPi UDP AMP FAD FADH2 CO2 H2O2 NH3 sulfate SAM SAH CMP
PAP PAPS GDP GTP HCO3- UTP CTP CDP GMP UMP Na+ K+ Fe2+ Fe3+ Ca2+ ubiquinone ubiquinol thiamin-PP lipoamide
dihydrolipoamide L-carnitine FMN FMNH2 iodide Mg2+ Cu2+ selenide""".split())

CATEGORIES = [  # (category, regex on subsystem name) - first match wins
    ("Xenobiotics", r"drug|xenobiotic|toluene|octane|alkaloid|hippurate"),
    ("Nucleotides", r"purine|pyrimidine|nucleotide metabolism"),
    ("Glycans", r"glycan|keratan|chondroitin|heparan|blood group|gpi-anchor|amino sugar|dietary fiber"),
    ("Cofactors & vitamins", r"vitamin|folate|biopterin|porphyrin|heme|nicotin|pantothen|riboflavin|thiamin|biotin|lipoic|ubiquinone|retinol|ros detox"),
    ("Lipids", r"fatty|beta oxidation|carnitine|cholesterol|steroid|bile|sphingo|glycerolipid|glycerophospholipid|acylglyceride|ether lipid|leukotriene|prostaglandin|eicosanoid|arachidon|omega|linoleate|acyl-coa|estrogen|androgen|glucocorticoid|terpenoid|triacylglycerol|phosphatidylinositol|insect hormone"),
    ("Amino acids & proteins", r"amino|arginine|urea|glutamate|lysine|histidine|tryptophan|tyrosine|phenylalanine|valine|cysteine|glycine|alanine|glutathione|serotonin|peptide|protein|sulfur|c5-branched"),
    ("Carbohydrates & energy", r"glycoly|tricarboxylic|pentose|pyruvate|galactose|fructose|starch|ascorbate|inositol|propanoate|butanoate|glyoxylate|oxidative phosph"),
    ("Other", r".*"),
]

# ---------------------------------------------------------------------------------------------------- 1. download
def fetch(url):
    """bytes of a URL; falls back to curl when Python has no certificates (common with python.org builds on macOS)"""
    try:
        with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': 'featbio-data-update'}), timeout=120) as r:
            return r.read()
    except OSError as e:
        if getattr(e, 'code', None) or not shutil.which('curl'):
            raise SystemExit(f'Download failed: {url}\n  {e}')
        p = subprocess.run(['curl', '-sSfL', url], capture_output=True)
        if p.returncode: raise SystemExit(f'Download failed: {url}\n  {p.stderr.decode().strip()}')
        return p.stdout

def download(version, folder):
    if not version:
        version = json.loads(fetch(f'https://api.github.com/repos/{REPO}/releases/latest'))['tag_name']
    tag = 'v' + version.lstrip('v')
    folder.mkdir(parents=True, exist_ok=True)
    print(f'1. Downloading Human-GEM {tag}')
    for f in FILES:
        data = fetch(f'https://raw.githubusercontent.com/{REPO}/{tag}/model/{f}')
        (folder / f).write_bytes(data)
        print(f'  {f}: {len(data) / 1e6:.1f} MB')
    return folder

# ---------------------------------------------------------------------------------------------------- 2. database
def parse_items(path, section):
    """minimal reader for the Human-GEM YAML (one section: metabolites or reactions)"""
    items, cur, key, in_sec = [], None, None, False
    with open(path, encoding='utf-8') as f:
        for line in f:
            if line.startswith('- '):
                in_sec = line.startswith('- ' + section + ':'); continue
            if not in_sec: continue
            if line.startswith('  - !!omap'):
                cur = {}; items.append(cur); key = None; continue
            m = re.match(r'^    - (\w+):\s*(.*)$', line)
            if m:
                key, val = m.group(1), m.group(2).strip()
                if key == 'metabolites': cur[key] = {}
                elif key in ('subsystem', 'annotation'): cur[key] = []
                else: cur[key] = val.strip('"')
                continue
            m = re.match(r'^      - (\S+): ([-\d.eE]+)$', line)
            if m and key == 'metabolites':
                cur['metabolites'][m.group(1)] = float(m.group(2)); continue
            m = re.match(r'^      - (.+)$', line)
            if m and key == 'subsystem':
                cur['subsystem'].append(m.group(1).strip().strip('"')); continue
            m = re.match(r'^        - (.+)$', line)
            if m and key == 'annotation':
                cur['annotation'].append(m.group(1).strip())
    return items

def build_atlas(DL, DN):
    """the internal database: metabolites, genes, reactions and pathway maps. DL: folder of the model, DN: display names"""
    random.seed(7)      # the communities of the large subsystems are reproducible
    def tsv(name, key):
        with open(DL / name, encoding='utf-8') as f:
            return {r[key]: r for r in csv.DictReader(f, delimiter='\t')}
    y = DL / 'Human-GEM.yml'
    version = next((l.split(':', 1)[1].strip().strip('"') for l in open(y, encoding='utf-8') if l.startswith('  - version:')), '')
    MET = parse_items(y, 'metabolites'); RXN = parse_items(y, 'reactions')
    metx, rxnx, genex = tsv('metabolites.tsv', 'mets'), tsv('reactions.tsv', 'rxns'), tsv('genes.tsv', 'genes')

    # ---------- metabolites ----------
    ABBR = {"AKG": "α-Ketoglutarate", "OAA": "Oxaloacetate", "GSH": "Glutathione", "GSSG": "Glutathione disulfide",
            "PEP": "Phosphoenolpyruvate", "DHAP": "DHAP"}
    def common_name(m, x):
        n = m.get('name', '')
        base_bigg = (x.get('metBiGGID') or '').split(';')[0]
        if base_bigg in DN['metabolites']: return DN['metabolites'][base_bigg]
        if n in ABBR: return ABBR[n]
        if re.match(r'^[a-z][a-z]+( |$)', n): n = n[0].upper() + n[1:]
        return n
    mi = {}; mets_out = []
    for m in MET:
        x = metx.get(m['id'], {})
        mi[m['id']] = len(mets_out)
        mets_out.append([m['id'], m.get('name', ''), common_name(m, x), m.get('compartment', ''), m.get('formula', ''),
                         x.get('metBiGGID', ''), x.get('metRecon3DID', ''), x.get('metKEGGID', ''), x.get('metHMDBID', ''),
                         x.get('metChEBIID', ''), x.get('metPubChemID', ''), x.get('metMetaNetXID', '')])
    is_cur = [m[1] in CURRENCY for m in mets_out]

    # ---------- genes ----------
    gi = {}; genes_out = []
    for g, x in genex.items():
        gi[g] = len(genes_out)
        genes_out.append([g, x.get('geneSymbols', ''), x.get('geneNames', ''), x.get('geneUniProtID', ''),
                          x.get('geneEntrezID', ''), x.get('geneAliases', '')])

    # ---------- reactions ----------
    def rxn_label(bigg, syms, name):
        if bigg in DN['reactions']: return DN['reactions'][bigg]
        if not syms: return (bigg or name)[:22]
        if len(syms) == 1: return syms[0]
        p = os.path.commonprefix(syms).rstrip('-')
        if len(p) >= 3: return p
        main = sorted(syms, key=lambda x: (len(x), x))[0]     # shortest symbol is usually the canonical enzyme (OGDH vs DHTKD1)
        return f"{main} +{len(syms)-1}"

    subs = sorted({r['subsystem'][0] for r in RXN if r.get('subsystem')})
    si = {s: i for i, s in enumerate(subs)}
    rxns_out = []
    for r in RXN:
        x = rxnx.get(r['id'], {})
        gpr = r.get('gene_reaction_rule', '')
        gl = sorted({gi[g] for g in re.findall(r'ENSG\d+', gpr) if g in gi})
        syms = sorted({genes_out[g][1] for g in gl if genes_out[g][1]})
        gpr_c = re.sub(r'ENSG\d+', lambda m: f"#{gi.get(m.group(0), m.group(0))}", gpr)
        bigg = (x.get('rxnBiGGID') or '').split(';')[0]
        rxns_out.append({
            'id': r['id'], 'name': r.get('name', ''), 'sub': si[r['subsystem'][0]] if r.get('subsystem') else -1,
            'lb': float(r.get('lower_bound', 0)), 'ub': float(r.get('upper_bound', 1000)),
            's': [[mi[m], c] for m, c in r['metabolites'].items()], 'g': gl, 'gpr': gpr_c,
            'bigg': x.get('rxnBiGGID', ''), 'recon3d': x.get('rxnRecon3DID', ''), 'kegg': x.get('rxnKEGGID', ''),
            'ec': ';'.join(a for a in r.get('annotation', []) if re.match(r'^[\d.\-n]+$', a)),
            'label': rxn_label(bigg, syms, r.get('name', '')),
        })

    # primary ("main") metabolites per reaction; if a reaction only has cofactors (e.g. OxPhos), promote them
    LIGHT = {"H+", "H2O"}
    # generic small molecules / ions are never promoted to main metabolites
    GENERIC = set("H+ H2O Pi PPi O2 CO2 NH3 H2O2 Na+ K+ HCO3- Fe2+ Fe3+ Cl- Ca2+ Mg2+ Zn2+ Cu2+ Mn2+ I- iodide sulfate".split())
    # energy / redox carrier pairs: when both halves appear on opposite sides they are cofactors
    PAIRS = [("ATP", "ADP"), ("ATP", "AMP"), ("GTP", "GDP"), ("UTP", "UDP"), ("CTP", "CDP"), ("NAD+", "NADH"), ("NADP+", "NADPH"),
             ("FAD", "FADH2"), ("FMN", "FMNH2"), ("ubiquinone", "ubiquinol"), ("SAM", "SAH"), ("PAPS", "PAP"), ("lipoamide", "dihydrolipoamide")]
    PARTNER = collections.defaultdict(set)
    for a, b in PAIRS: PARTNER[a].add(b); PARTNER[b].add(a)
    for r in rxns_out:
        s_side = [m for m, c in r['s'] if c < 0]; p_side = [m for m, c in r['s'] if c > 0]
        ms = [m for m in s_side if not is_cur[m]]; mp = [m for m in p_side if not is_cur[m]]
        # a side without a main metabolite (e.g. GMP -> guanosine, because GMP is usually a cofactor) gets its
        # cofactor-listed metabolites promoted, unless they are only an energy/redox carrier paired across the reaction
        def promote(side, other):
            names = {mets_out[x][1] for x in other}
            return [m for m in side if is_cur[m] and mets_out[m][1] not in GENERIC and not (PARTNER[mets_out[m][1]] & names)]
        if ms and not mp: mp = promote(p_side, s_side)
        elif mp and not ms: ms = promote(s_side, p_side)
        p = ms + mp
        if not p: p = [m for m, c in r['s'] if mets_out[m][1] not in LIGHT]
        if not p: p = [m for m, c in r['s']]
        r['p'] = p

    def main_mets(ri, nocomp=False):
        return {mets_out[m][0][:-1] if nocomp else m for m in rxns_out[ri]['p']}

    def category(name):
        for c, rx in CATEGORIES:
            if re.search(rx, name, re.I): return c

    # ---------- group subsystems ----------
    by_sub = collections.defaultdict(list)
    for i, r in enumerate(rxns_out):
        if r['sub'] >= 0 and subs[r['sub']] not in EXCLUDED: by_sub[subs[r['sub']]].append(i)
    mset = {s: set().union(*(main_mets(i, True) for i in rs)) for s, rs in by_sub.items()}

    parent = {s: s for s in by_sub}
    def find(s):
        while parent[s] != s: s = parent[s]
        return s
    merged_into = {}
    for s in sorted(by_sub, key=lambda s: len(by_sub[s])):
        if len(by_sub[s]) >= SMALL or s in NO_MERGE or not mset[s]: continue
        best, score = None, 0
        for t in by_sub:
            if t == s or t in NO_MERGE or len(by_sub[t]) < len(by_sub[s]): continue
            shared = len(mset[s] & mset[t])
            ov = shared / len(mset[s])
            if category(t) != category(s): continue      # only merge within the same broad category
            if shared >= min(2, len(mset[s])) and ov > score: best, score = t, ov
        if best and score >= MERGE_OVERLAP and len(by_sub[find(best)]) + len(by_sub[s]) <= 2 * MAX_PART:
            parent[s] = find(best); merged_into[s] = (best, round(score, 2))
    groups = collections.defaultdict(list)
    for s in by_sub: groups[find(s)].append(s)

    # ---------- Louvain (pure python) for splitting large groups ----------
    def louvain(nodes, w):
        """nodes: list; w: dict node->dict(node->weight). returns dict node->community"""
        comm = {n: n for n in nodes}
        cur_nodes, cur_w, members = list(nodes), w, {n: [n] for n in nodes}
        while True:
            m2 = sum(sum(d.values()) for d in cur_w.values()) or 1
            k = {n: sum(cur_w[n].values()) for n in cur_nodes}
            c_of = {n: n for n in cur_nodes}; tot = dict(k)
            improved, moved = True, False
            for _ in range(20):
                if not improved: break
                improved = False
                order = cur_nodes[:]; random.shuffle(order)
                for n in order:
                    cn = c_of[n]; tot[cn] -= k[n]
                    links = collections.defaultdict(float)
                    for v, wt in cur_w[n].items():
                        if v != n: links[c_of[v]] += wt
                    best, gain = cn, links.get(cn, 0) - tot[cn] * k[n] / m2
                    for c, l in links.items():
                        g = l - tot[c] * k[n] / m2
                        if g > gain + 1e-12: best, gain = c, g
                    c_of[n] = best; tot[best] += k[n]
                    if best != cn: improved = moved = True
            if not moved: break
            new_members = collections.defaultdict(list)
            for n in cur_nodes: new_members[c_of[n]].extend(members[n])
            new_w = {c: collections.defaultdict(float) for c in new_members}
            for n in cur_nodes:
                for v, wt in cur_w[n].items(): new_w[c_of[n]][c_of[v]] += wt
            cur_nodes, cur_w, members = list(new_members), {a: dict(b) for a, b in new_w.items()}, dict(new_members)
        for c, ms in members.items():
            for n in ms: comm[n] = c
        return comm

    def split(rs):
        """split reaction list into parts of <= MAX_PART reactions using shared main metabolites."""
        met_r = collections.defaultdict(list)
        for i in rs:
            for m in main_mets(i): met_r[m].append(i)
        w = {i: collections.defaultdict(float) for i in rs}
        for m, lst in met_r.items():
            if len(lst) < 2: continue
            wt = 1.0 / (len(lst) - 1)
            for a in lst:
                for b in lst:
                    if a != b: w[a][b] += wt
        comm = louvain(rs, w)
        parts = collections.defaultdict(list)
        for i in rs: parts[comm[i]].append(i)
        parts = [p for p in parts.values()]
        # greedily merge small / strongly linked communities while respecting MAX_PART
        def link(a, b): return sum(w[i].get(j, 0) for i in a for j in b)
        changed = True
        while changed:
            changed = False
            parts.sort(key=len)
            for idx, p in enumerate(parts):
                if len(p) >= MAX_PART * 0.35: continue
                best, bl = None, 0
                for jdx, q in enumerate(parts):
                    if jdx == idx or len(p) + len(q) > MAX_PART: continue
                    l = link(p, q)
                    if l > bl: best, bl = jdx, l
                if best is None:   # weakly/un-connected leftovers: pack with the smallest part that fits
                    cands = sorted((len(q), j) for j, q in enumerate(parts) if j != idx and len(p) + len(q) <= MAX_PART)
                    if cands: best = cands[0][1]
                if best is not None:
                    parts[best] = parts[best] + p; parts.pop(idx); changed = True; break
        # parts still > MAX_PART (dense cores): recurse
        out = []
        for p in parts:
            out.extend(split(p) if len(p) > MAX_PART and len(p) < len(rs) else [p])
        return out

    pathways = []
    for root, members in sorted(groups.items()):
        members.sort(key=lambda s: -len(by_sub[s]))
        rs = sorted(set().union(*(by_sub[s] for s in members)))
        title = members[0] + (" + " + ", ".join(members[1:]) if len(members) > 1 else "")
        parts = split(rs) if len(rs) > MAX_PART else [rs]
        parts.sort(key=lambda p: -len(p))
        for k, p in enumerate(parts):
            # name the part after its most connected main metabolite
            cnt = collections.Counter(mets_out[m][2] for i in p for m in main_mets(i))
            hub = cnt.most_common(1)[0][0] if cnt else ""
            pathways.append({'name': title if len(parts) == 1 else f"{title} · part {k+1}/{len(parts)}",
                             'hub': hub if len(parts) > 1 else "", 'group': title, 'subsystems': members,
                             'category': category(members[0]), 'rxns': p})

    # ---------- attach transport reactions that connect metabolites of a pathway ----------
    transport = [i for i, r in enumerate(rxns_out) if r['sub'] >= 0 and subs[r['sub']] == "Transport reactions"]
    for pw in pathways:
        ms = set().union(*(main_mets(i) for i in pw['rxns']))
        pw['transport'] = [i for i in transport if (mm := main_mets(i)) and mm <= ms]

    pathways.sort(key=lambda p: ([c for c, _ in CATEGORIES].index(p['category']), p['name']))
    for k, p in enumerate(pathways): p['id'] = k

    atlas = {'meta': {'source': 'Human-GEM', 'version': version, 'subsystems': subs, 'excluded': sorted(EXCLUDED),
                      'merged': merged_into, 'maxPart': MAX_PART},
             'mets': mets_out, 'cur': [i for i, c in enumerate(is_cur) if c], 'genes': genes_out,
             'rxns': rxns_out, 'pathways': pathways}
    return atlas, MET

# ---------------------------------------------------------------------------------------------------- 3. neutral masses
MASS = {'H': 1.00782503207, 'C': 12.0, 'N': 14.0030740048, 'O': 15.99491461956, 'P': 30.97376163, 'S': 31.97207100,
        'Cl': 34.96885268, 'Na': 22.9897692809, 'K': 38.96370668, 'Ca': 39.96259098, 'Fe': 55.9349375, 'Mg': 23.9850417,
        'Se': 79.9165213, 'I': 126.904473, 'F': 18.99840322, 'Co': 58.9331950, 'Cu': 62.9295975, 'Zn': 63.9291422,
        'Mn': 54.9380451, 'Mo': 97.9054082, 'Br': 78.9183371, 'Li': 7.01600455, 'Hg': 201.970643, 'Cd': 113.9033585,
        'Ni': 57.9353429, 'As': 74.9215965, 'B': 11.0093054, 'Si': 27.9769265, 'Pt': 194.9647911, 'Ag': 106.905097}

def neutral(formula, charge):
    if not formula or not re.fullmatch(r'([A-Z][a-z]?\d*)+', formula): return None, None
    cnt = {}
    for el, n in re.findall(r'([A-Z][a-z]?)(\d*)', formula):
        if el not in MASS: return None, None
        cnt[el] = cnt.get(el, 0) + (int(n) if n else 1)
    z = int(round(float(charge or 0)))
    h = cnt.get('H', 0) - z
    if h < 0 or 'C' not in cnt: return None, None      # metal ions and the like: not an LC-MS feature
    cnt['H'] = h
    if not h: del cnt['H']
    order = ['C', 'H'] + sorted(k for k in cnt if k not in ('C', 'H'))
    f = ''.join(f"{e}{cnt[e] if cnt[e] > 1 else ''}" for e in order if e in cnt)
    return round(sum(MASS[e] * n for e, n in cnt.items()), 6), f

def build_masses(atlas, MET):
    """aligned with atlas["mets"]: one mass and one formula per metabolite"""
    by_id = {m['id']: m for m in MET}; mass, form = [], []
    for row in atlas['mets']:
        x = by_id[row[0]]; m, f = neutral(x.get('formula', ''), x.get('charge', 0))
        mass.append(m); form.append(f or '')
    return {'source': f"Human-GEM {atlas['meta']['version']}", 'note': 'neutral monoisotopic mass (formula +/- protons to charge 0), aligned with atlas.json mets',
            'mass': mass, 'formula': form}

# ---------------------------------------------------------------------------------------------------- 4. layouts (Module 2)
def build_layouts(atlas, names_file):
    node = shutil.which('node'); script = HERE / LAYOUT_SCRIPT
    if not node: raise SystemExit('Node.js was not found: install it from https://nodejs.org and run this script again.')
    if not script.exists(): raise SystemExit(f'Module 2 was not found: put "{LAYOUT_SCRIPT}" next to this script.')
    with tempfile.TemporaryDirectory() as t:
        a, l = pathlib.Path(t) / 'atlas.json', pathlib.Path(t) / 'layouts.json'
        a.write_text(json.dumps(atlas, separators=(',', ':')), encoding='utf-8')
        subprocess.run([node, str(script), str(a), str(l), '--names', str(names_file)], check=True)
        return json.loads(l.read_text(encoding='utf-8'))

# ---------------------------------------------------------------------------------------------------- 5. checks and output
def check(D):
    """(errors, warnings): errors stop the update"""
    A, L, M = D['atlas'], D['layouts'], D['masses']; err, warn = [], []
    nm, ng, nr = len(A['mets']), len(A['genes']), len(A['rxns'])
    if not A['meta']['version']: err.append('no Human-GEM version found in Human-GEM.yml')
    if min(nm, ng, nr) < 1000: err.append(f'too few entries: {nm} metabolites, {ng} genes, {nr} reactions')
    if len(M['mass']) != nm: err.append('the masses are not aligned with the metabolites')
    elif nm and sum(m is not None for m in M['mass']) < 0.5 * nm: err.append('fewer than half of the metabolites have a mass')
    if len({m[0] for m in A['mets']}) != nm: err.append('duplicated metabolite ids')
    if not A['pathways']: err.append('no pathways')
    for r in A['rxns']:
        if not r['s']: warn.append(f"reaction {r['id']} has no metabolites")
    for pw in A['pathways']:
        l = L.get(str(pw['id']))
        if not l: err.append(f"no layout for {pw['name']}"); continue
        drawn = set(map(int, l['m'])) | {int(k.split(':')[1]) for k in l['s']}
        need = {m for g in l['g'] for m in g[1] + g[2]}
        if need - drawn: err.append(f"{len(need - drawn)} metabolites without a position in {pw['name']}")
        if set(map(int, l['r'])) != set(range(len(l['g']))): err.append(f"reactions without a position in {pw['name']}")
        if not set(pw['rxns']) <= {i for g in l['g'] for i in g[0]}: err.append(f"reactions missing from the layout of {pw['name']}")
        if not all(isinstance(v, (int, float)) and math.isfinite(v) for t in ('m', 'r', 's') for p in l[t].values() for v in p): err.append(f"invalid coordinates in {pw['name']}")
    miss = EXCLUDED - set(A['meta']['subsystems'])
    if miss: warn.append('subsystems to exclude that this release does not have (renamed?): ' + ', '.join(sorted(miss)))
    names = {m[1] for m in A['mets']}; gone = sorted(c for c in CURRENCY if c not in names)
    if gone: warn.append('cofactors of the CURRENCY list that this release does not have (renamed?): ' + ', '.join(gone))
    return err, warn

def summary(D):
    A, M = D['atlas'], D['masses']
    return [('Human-GEM version', A['meta']['version']), ('Reactions', len(A['rxns'])), ('Metabolites', len(A['mets'])), ('Genes', len(A['genes'])),
            ('Subsystems', len(A['meta']['subsystems'])), ('Pathway maps', len(A['pathways'])), ('Metabolites with a neutral mass', sum(m is not None for m in M['mass'])),
            ('Circles (cycles)', sum(len(l['cyc']) for l in D['layouts'].values()))]

PREFIX = 'window.FEATBIO_DATA='
def read_data_file(path):
    t = path.read_text(encoding='utf-8'); return json.loads(t[t.index(PREFIX) + len(PREFIX):].rstrip().rstrip(';'))

def write_data_file(path, D):
    v, day = D['atlas']['meta']['version'], D['built'][:10]
    head = (f'/* FeatBio data · Human-GEM v{v} · built {day}\n'
            '   Adapted from Human-GEM (https://github.com/SysBioChalmers/Human-GEM), (c) its authors, CC BY 4.0\n'
            '   (https://creativecommons.org/licenses/by/4.0/). Changes: subsystems merged and split into pathway maps, cofactors\n'
            '   separated, neutral masses computed, map coordinates added.\n'
            '   Cite: Robinson et al. 2020, Sci Signal 13:eaaz1482.\n'
            '   Written by "FeatBio Data Update.py". Do not edit. */\n')
    tmp = path.with_suffix('.tmp')
    tmp.write_text(head + PREFIX + json.dumps(D, separators=(',', ':'), ensure_ascii=False) + ';\n', encoding='utf-8')
    os.replace(tmp, path)

def report(D, old, warn):
    new = summary(D); prev = dict(summary(old)) if old else {}
    L = [f"FeatBio data update · {D['built']}", '']
    L.append(f"{'':34}{'new':>12}" + (f"{'in use':>12}" if old else ''))
    L += [f"{k:34}{v:>12}" + (f"{prev[k]:>12}" if old else '') for k, v in new]
    if old:
        a, b = ({p['name'] for p in X['atlas']['pathways']} for X in (D, old))
        L += ['', f'Pathway maps only in the new file ({len(a - b)}): ' + ('; '.join(sorted(a - b)) or 'none'), f'Pathway maps only in the file in use ({len(b - a)}): ' + ('; '.join(sorted(b - a)) or 'none')]
        same = all(D[k] == old[k] for k in ('atlas', 'layouts', 'masses'))
        L += ['', 'The content is identical to the file in use: no update is needed.' if same else 'The content differs from the file in use.']
    L += ['', 'Warnings:'] + (['  ' + w for w in warn] or ['  none'])
    return '\n'.join(L) + '\n'

def main():
    sys.stdout.reconfigure(line_buffering=True)
    ap = argparse.ArgumentParser(description='Rebuild the FeatBio data file from Human-GEM.')
    ap.add_argument('--version', help='Human-GEM release, e.g. 2.1.1 (default: the latest)')
    ap.add_argument('--source', type=pathlib.Path, help='folder with ' + ', '.join(FILES) + ' already downloaded')
    ap.add_argument('--out', type=pathlib.Path, default=HERE / 'output')
    ap.add_argument('--compare', type=pathlib.Path, default=HERE.parent / 'webapp' / 'data' / 'featbio-data.js')
    a = ap.parse_args()
    names_file = HERE / 'display_names.json'
    if not names_file.exists(): raise SystemExit('display_names.json was not found next to this script.')
    a.out.mkdir(parents=True, exist_ok=True)
    if a.source:
        miss = [f for f in FILES if not (a.source / f).exists()]
        if miss: raise SystemExit(f"Not found in {a.source}: {', '.join(miss)}")
        print(f'1. Using the Human-GEM files of {a.source}'); src = a.source
    else: src = download(a.version, a.out / 'human-gem')
    print('2. Building the database'); atlas, MET = build_atlas(src, json.loads(names_file.read_text(encoding='utf-8')))
    print('3. Computing neutral masses'); masses = build_masses(atlas, MET)
    print('4. Drawing the pathway maps (Module 2)'); layouts = build_layouts(atlas, names_file)
    print('5. Checking')
    D = {'format': 'featbio-data', 'formatVersion': FORMAT_VERSION, 'built': datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),
         'atlas': atlas, 'layouts': layouts, 'masses': masses}
    D = json.loads(json.dumps(D))      # as it will be read back: comparable with the file in use
    err, warn = check(D)
    if err: raise SystemExit('The update was stopped; no data file was written:\n  ' + '\n  '.join(err[:20]))
    old = None
    if a.compare.exists():
        try: old = read_data_file(a.compare)
        except (ValueError, KeyError): warn.append(f'could not read {a.compare} to compare')
    out = a.out / 'featbio-data.js'; write_data_file(out, D)
    rep = report(D, old, warn); (a.out / 'update_report.txt').write_text(rep, encoding='utf-8')
    print('\n' + rep)
    print(f'Written: {out} ({out.stat().st_size / 1e6:.1f} MB)\nTo update the site, replace webapp/data/featbio-data.js on the server with this file.')

if __name__ == '__main__':
    main()
