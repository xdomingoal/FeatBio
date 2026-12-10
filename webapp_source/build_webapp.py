#!/usr/bin/env python3
"""Build the web application: webapp_source/ -> webapp/

    python3 webapp_source/build_webapp.py

  pathway_enrichment.html   -> webapp/pathway-enrichment.html
  feature_enrichment.html   -> webapp/feature-enrichment.html            (with the annotation rules and code of feature_annotation/)
  feature_results.html      -> webapp/feature-enrichment-results.html
  pages/<page>.html         -> webapp/index.html, tutorial.html, about.html, cookies.html   (inside pages/_layout.html)

Run it after editing a page, the annotation code or the rules. It is NOT needed to update the database: the pages read
webapp/data/featbio-data.js, which Module 1 writes. webapp/assets/ and webapp/data/ are not touched.
"""
import csv, json, pathlib, re

SRC = pathlib.Path(__file__).resolve().parent
ROOT = SRC.parent
OUT = ROOT / 'webapp'
ANN = ROOT / 'feature_annotation'

NAV = [('home', 'index.html', 'Home'), ('pathway', 'pathway-enrichment.html', 'Pathway enrichment'),
       ('feature', 'feature-enrichment.html', 'Feature Enrichment'), ('tutorial', 'tutorial.html', 'Tutorial'), ('about', 'about.html', 'About')]
LOGOS = ''.join(f'<a href="{u}" target="_blank" rel="noopener"><img src="assets/img/{f}" alt="{a}"></a>' for u, f, a in [
    ('https://www.urv.cat/', 'urv_logo.png', 'Universitat Rovira i Virgili'), ('https://www.eurecat.org/', 'eurecat_logo.png', 'EURECAT'),
    ('https://metsyslab.com/', 'metsyslab_logo.png', 'MetSysLab'), ('https://www.ciencia.gob.es/', 'miciu_logo.jpg', 'MICIU')])

def nav(active):
    current = ' class="active" aria-current="page"'
    return ''.join(f'<a href="{h}"{current if k == active else ""}>{t}</a>' for k, h, t in NAV)

def write(name, html):
    left = re.findall(r'<!--(?:NAV|LOGOS)-->|/\*(?:RULES|WORKER)\*/|\{\{\w+\}\}', html)
    if left: raise SystemExit(f'{name}: not filled in: {sorted(set(left))}')
    (OUT / name).write_text(html, encoding='utf-8')
    print(f'wrote webapp/{name} ({len(html.encode()) / 1e3:.0f} kB)')

def page(name, active):
    return (SRC / name).read_text(encoding='utf-8').replace('<!--NAV-->', nav(active)).replace('<!--LOGOS-->', LOGOS)

# ---- annotation rules (feature_annotation/annotation_rules.csv)
def num(v):
    try: return float(v) if v != '' else None
    except ValueError: return v
rules = []
with (ANN / 'annotation_rules.csv').open(encoding='utf-8') as f:
    for r in csv.DictReader(f):
        for k in ('nmol', 'charge', 'mass', 'freq', 'massdiff_source'): r[k] = num(r[k])
        r['main'] = r.get('main') == 'TRUE'
        rules.append(r)

# ---- dashboards
write('pathway-enrichment.html', page('pathway_enrichment.html', 'pathway'))
write('feature-enrichment-results.html', page('feature_results.html', 'feature'))
write('feature-enrichment.html', page('feature_enrichment.html', 'feature')
      .replace('/*RULES*/null', json.dumps(rules, separators=(',', ':')).replace('</', '<\\/'))
      .replace('/*WORKER*/', (ANN / 'feature_annotation.js').read_text(encoding='utf-8').replace('</script', '<\\/script')))

# ---- site pages: the database numbers are filled in by assets/stats.js from the data file
layout = (SRC / 'pages/_layout.html').read_text(encoding='utf-8')
for src in sorted((SRC / 'pages').glob('[!_]*.html')):
    text = src.read_text(encoding='utf-8')
    meta = dict(kv.split(':', 1) for kv in re.match(r'<!--(.*?)-->', text).group(1).split('|'))
    meta = {k.strip(): v.strip() for k, v in meta.items()}
    body, _, script = text[text.index('-->') + 3:].partition('<!-- script -->')
    write(meta['out'], layout.replace('{{TITLE}}', meta['title']).replace('{{NAV}}', nav(meta['nav'])).replace('{{LOGOS}}', LOGOS)
          .replace('{{CONTENT}}', body.strip()).replace('{{SCRIPT}}', script.strip()))
