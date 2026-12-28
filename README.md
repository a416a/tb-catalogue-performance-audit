# Ethambutol remains the exception: genotype–phenotype discordance, borderline embB mutations and prevalence-dependent performance metrics in genomic tuberculosis drug-resistance prediction

Suggested repository name: `tb-catalogue-performance-audit` (final name is the authors' decision).

**Authors:** Muhammad Azeem¹, Muhammad Zulqarnain²

¹ Department of Computer Science, Government College University Faisalabad, Allama Iqbal Road, Faisalabad 38000, Punjab, Pakistan
² Department of Bioinformatics, Government College University Faisalabad, Allama Iqbal Road, Faisalabad 38000, Punjab, Pakistan

Correspondence: Muhammad Azeem, muhammadazeem0416@gmail.com · ORCID: 0009-0007-2159-3000 · Muhammad Zulqarnain: janjuasahb51@gmail.com

## Summary

Exploratory audit of WHO mutation catalogue (version 2) prediction performance in
CRyPTIC Release 3 (v3.4.1), using Pakistan-origin isolates (717 genome isolates,
72% lineage 3) as a worked example against non-Pakistan isolates, for rifampicin,
isoniazid, ethambutol and pyrazinamide. Specificity was lower in Pakistan-origin
isolates for every drug (rifampicin 0.809 vs 0.969; ethambutol 0.584 vs 0.916) in a
collection with markedly higher resistance prevalence (rifampicin 72.7% vs 29.4%).
For rifampicin, isoniazid and pyrazinamide, positive predictive value (PPV) was
nearly identical (rifampicin 0.931 vs 0.928); ethambutol was the exception
(PPV 0.522 vs 0.651). Neither specificity nor PPV should be compared across
collections without prevalence and composition context. Most isolates belonged to
CRyPTIC releases that contributed to catalogue derivation, so these estimates are
an audit, not external validation. Full text: `manuscript/manuscript_draft_v9.md`.

## Data source (not included in this repository)

The analysis uses CRyPTIC Release 3 (v3.4.1), distributed under CC-BY 4.0 via Zenodo:

- Version DOI: 10.5281/zenodo.22128395
- Collection DOI: 10.5281/zenodo.15679730

The original CRyPTIC data are **not** redistributed here. Download the following
tables from the Zenodo record and place them in a `data/` folder at the repository
root (the folder is git-ignored):

```
data/PREDICTIONS.parquet
data/DST_MEASUREMENTS.parquet
data/DST_SAMPLES.parquet
data/UKMYC_PHENOTYPES.parquet
data/EFFECTS.parquet
data/GENOMES.parquet
data/WGS_SAMPLES.parquet
data/SITES.csv.gz          (site identities; used for documentation checks)
```

## Requirements

- Python 3.12 (developed and run with Python 3.12.3)
- pyarrow (parquet reading)
- matplotlib (figures in `followup_checks.py` and `mutation_matched.py`)

Install with:

```
pip install -r requirements.txt
```

No pandas is required; the scripts use the standard library plus pyarrow/matplotlib.

## Running the scripts

Run from the repository root, in this order (later scripts reuse the primary
phenotype hierarchy defined in `clean_analysis.py`):

```
python3 scripts/clean_analysis.py          # primary per-drug performance by origin
python3 scripts/followup_checks.py         # site-vs-country, overlap, discordant agreement
python3 scripts/mutation_matched.py        # mutation-matched comparison + MIC figure
python3 scripts/ppv_mdr_analysis.py        # PPV/false-susceptible, Bayes check, MDR strata
python3 scripts/emb_site06_residual.py     # ethambutol residual check within site 06
python3 scripts/lj_method_matched.py       # method-matched LJ comparison
python3 scripts/manuscript_v3_checks.py    # independent numeric checks from raw tables
python3 scripts/effects_discordant_check.py  # discordants with no EFFECTS resistant effect
```

Outputs are written to `results/` (CSVs) and `figures/` (PNGs), overwriting the
copies shipped in this repository.

## Repository contents

- `scripts/` — analysis scripts listed above
- `results/` — result tables (CSV) produced by the scripts
- `figures/` — figure PNGs (Figure 1 specificity vs PPV, Figure 2 mutation-matched,
  site/discordant figure, MIC distribution figure)
- `manuscript/` — manuscript draft v9 (Markdown and Word)
- `CITATION.cff` — citation metadata
- `checksums.sha256` — SHA-256 checksums of the packaged files

## AI-use statement

AI tools were used to assist with writing and running analysis code, drafting and editing text, and verifying references. The authors reviewed all code, numbers and text, and take full responsibility for the content.

## Licence

Code in this repository is released under the MIT licence (see `LICENSE`).
The CRyPTIC data remain under their original CC-BY 4.0 licence (see `LICENSE-DATA`);
cite the CRyPTIC consortium and the Zenodo DOIs above when reusing the data.
