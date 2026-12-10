# Third-party notices

What FeatBio uses from other projects, and under which terms. The FeatBio licence (CC BY-NC 4.0, see `LICENSE`) does not apply to this material. This is a working summary, not legal advice.

## Data distributed with the application

| Resource | What is used | Licence | What we do |
|---|---|---|---|
| **Human-GEM** v2.1.1, SysBioChalmers ([GitHub](https://github.com/SysBioChalmers/Human-GEM)) | The whole model: reactions, metabolites, genes, gene rules, subsystems, and its identifier cross-reference tables. Adapted into `webapp/data/featbio-data.js` | **CC BY 4.0**. Commercial use is allowed with attribution | Credit, licence link and list of changes in the header of the data file and on the About page. Cite Robinson et al. 2020, *Sci Signal* 13:eaaz1482 |
| **Inter** font, Rasmus Andersson (`webapp/assets/inter-latin.woff2`) | Latin subset, self-hosted | **SIL Open Font License 1.1** ([text](https://openfontlicense.org)). Commercial use is allowed | Licence text in `webapp/assets/inter-LICENSE.txt`: keep it with the font |

Changes made to Human-GEM: small subsystems merged and large ones split into pathway maps, cofactors separated from the main metabolites, some display names replaced by common names, neutral formulas and monoisotopic masses computed, map coordinates added.

## Identifiers

The identifiers of BiGG, Recon3D, KEGG, HMDB, ChEBI, PubChem, MetaNetX, UniProt, Ensembl, NCBI Gene and EC numbers come from the Human-GEM files, which are CC BY 4.0. FeatBio does not download or redistribute any file, model, map, image, structure or description from those databases; it stores their identifiers and links to their pages.

- **BiGG Models** and **Recon3D**: identifiers only. The BiGG licence, which asks for an agreement with UC San Diego for commercial use, applies to BiGG Models itself.
- **KEGG** and **HMDB**: identifiers only. Both ask for a licence or permission for commercial use of their data. Do not add KEGG pathway images, KEGG files or HMDB records to this project without one.

Good practice: cite King et al. 2016, *Nucleic Acids Res* 44:D515 (BiGG Models) and Brunk et al. 2018, *Nat Biotechnol* 36:272 (Recon3D).

## Feature annotation rules (`feature_annotation/annotation_rules.csv`)

| Source | What is used |
|---|---|
| **Nash et al. 2024**, *Anal Chem* 96:10935–10942 ([doi](https://doi.org/10.1021/acs.analchem.4c00966)) | Which isotope, in-source fragment and neutral adduct differences to consider. Masses recomputed from their formulas |

The source file itself (`nash2024_differences.csv`) is not part of the repository.

## Network layout (`modules/FeatBio Network Layout.mjs`)

Own code, without third-party libraries. The methods that inspired it are cited in its header.

## Logos

The logos in `webapp/assets/img/` (Universitat Rovira i Virgili, EURECAT, MetSysLab, MICIU) belong to their institutions. They are shown to acknowledge affiliation and funding and are not covered by any licence of this repository.
