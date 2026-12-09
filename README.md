# Geometry of the 14-3-3/C-RAF molecular-glue interface

Not yet passed internal AI review.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24920538.svg)](https://doi.org/10.5281/zenodo.24920538)

A retrospective analysis of 19 deposited structures, eight unassayed molecular graphs and public clinical and genetic records. The [manuscript](CRAF_14_3_3_Molecular_Glue_Preprint.md) and [print PDF](CRAF_14_3_3_Molecular_Glue_Preprint.pdf) credit the prior experimental work and document the coordinate and report definitions behind each result.

## Files

| Analysis | Script | Outputs |
| --- | --- | --- |
| Crystal coordinates | [pdb_1433_craf_sasa.py](pdb_1433_craf_sasa.py) | Structural summary, residue contacts, per-atom accessibility, variant-position CSVs and forensic checks |
| Chemical graphs and placement | [validate_1433_glues_rdkit.py](validate_1433_glues_rdkit.py) | Parent and analog descriptors, direct fits, alternative fits and bounded rigid-body checks |
| Spontaneous reports and labeling | [faers_raf_paradoxical_analysis.py](faers_raf_paradoxical_analysis.py) | Drug–endpoint tables, disjoint co-report tables, label flags and query definitions |
| Registry and human genetics | [clinical_genetics_raf_audit.py](clinical_genetics_raf_audit.py) | Deduplicated NCT entries, exclusion list, enrollment types and five-gene constraint snapshot |
| Figures and typesetting | [make_1433_figures.py](make_1433_figures.py), [build_pdf.py](build_pdf.py) | Four print-width figures and the preprint PDF |

The CSVs and JSON files at the repository root are the analysis snapshot. The graph audit distinguishes the C-RAF peptide, the full scaffold–peptide assembly and the adjusted assembly. Reference-score selection favors the target. Cross-client counts measure template-dependent geometry. The three-term SCC/KA endpoint includes non-site-specific squamous cell carcinoma. Loss-of-function metrics measure population genetic constraint.

## Reproduction

Run from this directory with Python 3.12. The analyses require NumPy, SciPy, pandas, RDKit, matplotlib, Pillow, certifi, Markdown and PyMuPDF. The PDF builder uses headless Chrome or Chromium. Set `CHROME_BIN` if the executable is outside a standard installation. With `uv` installed, the following commands create and use a local environment.

```sh
uv venv --python 3.12 .cache/venv
uv pip install --python .cache/venv/bin/python numpy==2.5.5 scipy==1.18.1 pandas==3.1.2 rdkit==2026.9.3 matplotlib==3.11.2 pillow==13.0.0 certifi==2026.11.20 markdown==3.11.4 pymupdf==2.2
.cache/venv/bin/python pdb_1433_craf_sasa.py
.cache/venv/bin/python validate_1433_glues_rdkit.py
.cache/venv/bin/python faers_raf_paradoxical_analysis.py
.cache/venv/bin/python clinical_genetics_raf_audit.py
.cache/venv/bin/python make_1433_figures.py
.cache/venv/bin/python build_pdf.py
```

The input queries require network access on first use. Cached responses and rendered PDF pages are written under `.cache/`. The three data-retrieval scripts recognize `BIO_API_CACHE_DIR` for a separate cache. A new query against a changing service can yield a newer snapshot. Manuscript tables describe the dated outputs supplied with this release. Where the local audit workspace is available, run `python3 .cache/verify_sync.py` to check its manuscript projections and negative controls.

## Sources and citation

The structure identifiers, ClinicalTrials.gov NCT identifiers and versioned ClinVar accessions are included in the data. PubMed links and DOIs for prior scholarship appear in the manuscript. Original code and manuscript materials are distributed under the [MIT License](LICENSE). For citation metadata see [CITATION.cff](CITATION.cff). Archived on Zenodo at [DOI 10.5281/zenodo.24920538](https://doi.org/10.5281/zenodo.24920538).
