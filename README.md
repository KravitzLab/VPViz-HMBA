# VPViz HMBA data

Independent data host for the Allen HMBA human and rhesus macaque ventral
pallidum datasets in [VPViz](https://kravitzlab.github.io/VPViz/).

Source: [Cross-species consensus atlas of the primate basal ganglia](https://pubmed.ncbi.nlm.nih.gov/41446173/),
[Allen ABC Atlas](https://alleninstitute.github.io/abc_atlas_access/descriptions/HMBA-10XMultiome-BG-Cross-Species.html),
CC BY-NC 4.0. The pinned `releases/20261130/manifest.json` identifies expression
and taxonomy release **20261031**.

## Anatomical selection and source annotations

`tools/prepare_macaque.py` selects **11,057 nuclei** from exactly two anatomical
VeP dissection libraries, both from *Macaca mulatta* donors:

| Donor | Age and sex | Library | Nuclei | Source enrichment |
| --- | --- | --- | ---: | --- |
| QM23.50.002 | 14 years, male | L8XR_240118_21_C03 | 4,290 | 70% NeuN+, 20% OLIG2−, 10% OLIG2+ |
| QM23.50.003 | 6 years, male | L8XR_240208_01_B04 | 6,767 | 46% NeuN+, 38% OLIG2−, 16% OLIG2+ |

The source library and donor tables determine inclusion. Taxonomy membership
does not determine anatomical selection. The import retains published
Neighborhood, Class, Subclass, Group, cluster alias, cluster label and UMAP
coordinates, plus source donor, library, barcode, specimen, sex, age, species
and enrichment identifiers. `annotation-summary.json` exposes the complete
Group → Class/Subclass mapping for the selected cohort.

The 16,630 genes are the source cross-species aligned gene set. Raw integer
counts are read by HTTP ranges from the pinned 15.4 GB CSR H5AD, then converted
losslessly into VPViz's `u16-gzip` packets. Every gene packet is decoded again
and every nucleus's total is independently reconstructed. The normalization
denominator is the aligned-gene total, not an unobserved whole-transcriptome
total. These library enrichments mean displayed cell fractions are not unbiased
estimates of tissue abundance. No cross-study batch correction or inferred
cell-type homology is introduced by this import.

The source manifest SHA-256, metadata MD5s, matrix ETag and matrix byte length
are pinned and checked. `qc.json` records the official full-matrix MD5 but
explicitly identifies it as **not recomputed**, since the matrix is read in
ranges. It also records the exact transferred bytes and elapsed extraction
time. The extracted CSR remains outside the public bundle for expression-based
PCA sidecars, with the same cell and gene order as `index.json`.

## Existing human data are preserved

The deployed human bundle contains 25,455 nuclei, 16,630 genes, five donors and
391,376,765 counts. The workflow restores its original Pages artifact when
available. If that artifact has expired, it copies the exact published files
from the existing public data host. It does not rerun human scientific
preprocessing.

`tools/assemble_site.py` verifies all **16,685 original human files**, including
gene packets and discovery summaries, against a pinned deterministic tree
SHA-256. The original human `index.json` hash is
`4a86cf5aff3c00ef742bb8e54459121967c513bd210ad928dbc13137c736202e`.
The original `version.json` human release marker remains compatible with
existing clients; the macaque release is added under `datasets.hmba_macaque`.

## Rebuild

```bash
python -m pip install -r requirements.txt
python tools/prepare_macaque.py
python /path/to/VPViz/tools/prepare_discovery.py staging/hmba_macaque
python tools/assemble_site.py --human-artifact /path/to/original-pages-artifact.tar
```

Omit `--human-artifact` to restore human files from the existing public host.
Data and temporary caches are excluded from Git. The workflow builds and
validates feature branches; only `main` can deploy the combined Pages site.
The site-size check remains below the GitHub Pages 1 GB limit.
