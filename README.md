# FeatBio

Pathway and feature enrichment for human metabolism, in the browser. FeatBio maps metabolites, genes and untargeted LC-MS features onto the genome-scale model Human-GEM, draws every pathway automatically, finds the hubs closest to the dysregulated features, and ranks the candidate features of each metabolite.

The web application is static: HTML, CSS and JavaScript without libraries or a backend. User data never leaves the browser.

## Structure

```
modules/               Build the data file. Run on any computer, not on the server
  FeatBio Data Update.py       Module 1: downloads Human-GEM, builds the database, calls Module 2
  FeatBio Network Layout.mjs   Module 2: draws the pathway maps (algorithm described in its header)
  display_names.json           editable: common metabolite names and reaction labels
feature_annotation/    Annotation of LC-MS features (isotopes, adducts, in-source fragments, correlations)
  feature_annotation.js             used by the web application
  feature_annotation.R              the same analysis for the command line. Change both together
  annotation_rules.csv              the 121 rules; build_annotation_rules.R rebuilds them
webapp_source/         Sources of the web pages; build_webapp.py writes them to webapp/
webapp/                The web application: upload this folder to the server
  data/featbio-data.js              the whole database, the only file to replace in an update
```

## Publish the web application

Upload the **contents** of `webapp/` to any web server. Nothing has to be installed on it. `.htaccess` is optional: on Apache it makes browsers check for a new data file on every visit. On another server, set `Cache-Control: no-cache` for `data/featbio-data.js`, otherwise some visitors may see the old data for a while after an update.

To try it locally:

```bash
python3 -m http.server 8765 --directory webapp
```

## Update the database

Needs Python 3.9+, Node.js 18+ and internet access. The `modules/` folder works on its own, so it can be copied to another computer.

```bash
python3 "modules/FeatBio Data Update.py"
```

1. It downloads the latest Human-GEM release, or a given one with `--version 2.1.1`, or uses files already downloaded with `--source FOLDER`.
2. It writes `modules/output/featbio-data.js` and `update_report.txt`, which compares the new data with the file in use. If a check fails, no data file is written.
3. Replace `webapp/data/featbio-data.js` on the server with the new file. The pages, including the numbers on the Home page, read everything from it.

The same Human-GEM release always gives the same database and maps.

## Cookies and browser storage

FeatBio sets no cookies. It can keep the last analysis, the user's marks and the display settings in the browser, so every page asks for permission first (`webapp/assets/consent.js`). Without it, they are only kept for the session. The pages must store data only through `FBStore`, defined in that file. If they start to store something new, update `webapp_source/pages/cookies.html` and increase `VERSION` in `consent.js`, so that visitors are asked again.

## Change the web application

Edit the files in `webapp_source/` (or the annotation code and rules in `feature_annotation/`), never the HTML files in `webapp/`, then run:

```bash
python3 webapp_source/build_webapp.py
```

| Source | Page |
|---|---|
| `pathway_enrichment.html` | `pathway-enrichment.html` |
| `feature_enrichment.html` | `feature-enrichment.html`: upload, assign columns, review, run |
| `feature_results.html` | `feature-enrichment-results.html` |
| `pages/*.html` | Home, Tutorial, About, Cookies Policy |

## How it works

**Pathway maps.** 162 maps built from the 146 subsystems of Human-GEM. Transport, exchange, artificial and pool reactions are excluded. Small subsystems are merged into a related one (shared metabolites ≥ 60 %), those with more than 110 reactions are split into communities, and transport reactions between metabolites of a map are attached to it. Reactions between the same main metabolites are drawn as one edge.

**Enrichment.** One-sided hypergeometric tests, with compartments merged and cofactors excluded, not corrected for multiple testing.

**Hubs.** Score = Σ 1/d over the dysregulated nodes within the maximum distance (default 4) on the reaction graph, without transport, pool, exchange, protein assembly/degradation and peptide-hydrolysis reactions. A node counts twice when it is reached through a dysregulated node of the other kind.

**Feature annotation.** Isotopes, adducts and neutral masses, in-source fragments and neutral adducts, from m/z (10 ppm), retention time (2 s) and correlation across samples (r ≥ 0.75). Metabolites are matched to features by identifier, by their [M+H]⁺ / [M−H]⁻, or by the neutral mass of an adduct group.

**Ranking of the candidate features of a metabolite.** Score = N + best path.
- N = 1 + 0.25 per isotope peak + 0.25 per adduct, fragment or cluster peak (0.5 if it correlates), × 2 if the feature is dysregulated. The bonuses count only for the [M+H]⁺ / [M−H]⁻. N = 0 for in-source fragments, and for adducts or clusters of a more intense feature, except a feature that is itself the [M+H]⁺ / [M−H]⁻ of an adduct group.
- The best path goes up to 4 reaction steps from the metabolite. The k-th metabolite on it adds N / (k + 1) of its best feature that correlates with the ranked one. A feature counts once per path.
- Ties are broken by mean intensity. Identifications and annotations do not change the scores.
- Parameters, set in step 2 of Feature Enrichment: dysregulated if the p-value or q-value is below 0.05 (default, p-value), 0.01, 0.001 or 0.0001 and the fold change above 1.2 (default); correlation r ≥ 0.75, 0.80, 0.85 or 0.90 (default). The correlation used is never below the annotation threshold, because lower pairs are not kept. The path length is fixed (`RANK_D` in `feature_results.html`).
- **Discard** applies to a feature as a match of one metabolite. The feature is then left out of that metabolite's ranking, hits and enrichment, and of every path of other metabolites that goes through it. It can still count as a match of an isomer, unless it is discarded there too.

**Command line.** `Rscript feature_annotation/feature_annotation.R <file>_processing.json` (needs R with `jsonlite` and `Matrix`) annotates the processing file downloaded in step 3. Its output opens in the results page.

## Licence

© 2026 Universitat Rovira i Virgili. FeatBio is licensed under [Creative Commons Attribution-NonCommercial 4.0 International](https://creativecommons.org/licenses/by-nc/4.0/) (CC BY-NC 4.0): you may use, share and adapt it for non-commercial purposes, with credit to Universitat Rovira i Virgili and the authors, a link to the licence and an indication of the changes made. For commercial use, contact the authors. Full text: [LICENSE](LICENSE).

This licence covers FeatBio's own code and content only. Third-party material keeps its own terms, in particular the Human-GEM data (CC BY 4.0), the Inter font (SIL OFL 1.1) and the institutional logos: see [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

## Funding

This research has been funded by the project PID2024-159303OB-I00.
