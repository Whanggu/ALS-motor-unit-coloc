# Tissue-dependent regulatory associations at ALS risk loci

Code for: Bae JS. *Tissue-Dependent Regulatory Associations at ALS Risk Loci: An Integrative GWAS–eQTL Colocalization Study Across the Motor Unit.* Molecular Neurobiology (under revision).

The analysis colocalizes the European ALS GWAS (van Rheenen et al. 2021) with cis-eQTL summary statistics from GTEx v8 (spinal cord, tibial nerve, skeletal muscle, whole blood; via the eQTL Catalogue), with ALS spinal cord eQTL/sQTL from the NYGC ALS Consortium (Humphrey et al. 2023), and with FinnGen R12 traits. It uses approximate Bayes factor colocalization (coloc ABF), summary-data-based Mendelian randomization (SMR) and, in the revision, SuSiE-based multi-signal colocalization with a 1000 Genomes European LD reference.

## Contents

| File | Purpose |
|---|---|
| `scripts/ALS_region_fetch.py` | Downloads only the ±1 Mb regions around the 11 ALS lead variants from tabix-indexed eQTL Catalogue and FinnGen files (HTTP range requests). |
| `scripts/ALS_lumbar_fetch.py` | Extracts the same regions from the non-indexed NYGC lumbar spinal cord eQTL file on Zenodo (record 5248758). |
| `scripts/ALS_coloc_pipeline.py` | Original submission: harmonisation, coloc ABF, SMR, trait colocalization and the heatmap figure. |
| `scripts/revision/ALS_revision_fetch.py` | Revision downloads: GTEx eQTL for all genes in the windows, NYGC cervical and lumbar eQTL for all genes, four further FinnGen R12 endpoints, and 1000 Genomes phase 3 EUR genotypes (GRCh37) for the LD reference. Resumable. |
| `scripts/revision/revision_core.py` | Shared functions for the revision: coloc ABF (validated against R coloc 5.2.3, maximum difference < 1e-14), SMR at the top eQTL, and SNP-level allele harmonisation (palindromic and non-matching variants removed). |
| `scripts/revision/susie_coloc.R` | SuSiE-coloc (coloc::runsusie, coloc.susie) for the 11 main pairs, with LD computed from the 1000 Genomes genotypes, a coloc ABF comparison on the same variants and the susieR kriging_rss diagnostic. |
| `scripts/revision/fig2_regional.py` | Figure 2: C9orf72 regional association plots coloured by LD r² with rs2453555. |

## Requirements

Python ≥ 3.9 with the packages in `requirements.txt`:

```
pip install -r requirements.txt
```

For the SuSiE analysis: R ≥ 4.2 with `coloc` (5.2.3), `susieR` and `data.table`.

## Usage

1. Download the input regions (see the data sources below):
   ```
   cd scripts
   python ALS_region_fetch.py
   python ALS_lumbar_fetch.py
   python revision/ALS_revision_fetch.py
   ```
   The ALS GWAS summary statistics (GWAS Catalog GCST90027164) and the NYGC cervical eQTL/sQTL files must be obtained from their original sources and subset to the lead-locus windows as described in the Methods.
2. Run the original analysis with `python ALS_coloc_pipeline.py`; results are written to `results/`.
3. Revision analyses: load `revision/revision_core.py` (set `ALS_CACHE` and `ALS_DATA`, see the file header) and apply `gtex_pair()` to each gene–tissue pair; the same functions are used for NYGC, cross-tissue and trait colocalization.
4. SuSiE-coloc: put, for each pair, a CSV of aligned summary statistics (`snp, b1, v1, b2, v2`; ALS = trait 1, effects aligned to the 1000 Genomes ALT allele, ±500 kb, EUR MAF ≥ 0.01) and a genotype matrix (rows = the same SNPs, columns = 503 EUR samples, 0/1/2) in one folder with an `index.csv` (`pair, file, geno, N1, N2, type2`), set `ALS_SUSIE_DIR` to it and run `Rscript revision/susie_coloc.R`.

Priors: p1 = p2 = 1e-4, p12 = 1e-5; prior effect-size SD 0.2 (case–control) and 0.15 (quantitative traits, sdY = 1).

Note: the download scripts use a custom CA bundle at `~/macos_ca.pem` only if that file exists (needed behind some institutional proxies), and otherwise the system default.

## Data sources

Input data are not redistributed here; they are publicly available from the original providers:

- ALS GWAS: van Rheenen W et al. (2021) Nat Genet 53:1636–1648 — GWAS Catalog GCST90027164
- GTEx v8 eQTL via the eQTL Catalogue (QTD000201, QTD000281, QTD000286, QTD000356) — Kerimov N et al. (2021) Nat Genet 53:1290–1299
- NYGC ALS Consortium spinal cord QTL — Humphrey J et al. (2023) Nat Neurosci 26:150–162; Zenodo 5248758
- FinnGen release 12 summary statistics — Kurki MI et al. (2023) Nature 613:508–518
- 1000 Genomes Project phase 3 — 1000 Genomes Project Consortium (2015) Nature 526:68–74

## Licence

MIT (see `LICENSE`).
