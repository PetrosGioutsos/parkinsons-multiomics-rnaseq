# Parkinson's disease through the lens of systems biology: a multi-omics study

Group 04 project for DTU course **22140/22150 Introduction to Systems Biology** (autumn 2026).

**Research question:** do genetic (PRKN) and sporadic/LRRK2 Parkinson's disease converge on the same genes, isoforms and biological processes in patient skin fibroblasts?

We re-analyse two public RNA-seq datasets at gene and isoform level, place known PD genes in a protein-interaction network, and integrate all results across layers and datasets.

---

## Datasets

| GEO | Comparison | Samples used | Original study |
| --- | --- | --- | --- |
| [GSE90514](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE90514) | PRKN-PD vs healthy controls | 4 vs 4 | González-Casacuberta et al., *Neurobiology of Aging* 2018 ([doi](https://doi.org/10.1016/j.neurobiolaging.2018.01.021)) |
| [GSE167529](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE167529) | idiopathic + LRRK2 PD vs healthy controls | 12 vs 9 (25 mM glucose) | Fernández-Santiago et al., *npj Parkinson's Disease* 2021 ([doi](https://doi.org/10.1038/s41531-021-00255-x)) |

Each GSE167529 cell line was cultured at 25 mM and 5 mM glucose. The main analysis uses one sample per donor (25 mM, n = 21) to avoid pseudoreplication; the 5 mM samples are kept in `data/` for a robustness check.

Count matrices come from the course database via the exam functions (`loadIsoformCountMatrix()`, `extractGeneCountMatrixFromIsoCounts()`); sample metadata are parsed from GEO.

---

## Analysis pipeline

Run the scripts in `R/` in order. Each script writes its outputs to `results/` with its own number as prefix.

| Step | Script | What it does | Main methods | Outputs |
| --- | --- | --- | --- | --- |
| 0 | `00_load.qmd` | Loads counts and the InWeb PPI network, cleans GEO metadata, saves aligned count matrices | exam functions, GEO parsing | `data/*.rds` |
| 1 | `01_virtual_pulldown.qmd` | Known PD network from 11 literature-curated PD genes | InWeb (score ≥ 0.2), `ego()`, pulldown filter 0.2, `cluster_louvain(resolution = 0.4)`, `fora()` | `results/01_*` |
| 2 | `02_dge_fcs.qmd` | QC (PCA), differential gene expression, gene-set analysis | DESeq2 (`~ gender + condition`; `~ batch + gender + age_scaled + condition`), `fgseaMultilevel()` on GO:BP | `results/02_*` |
| 3 | `03_diu_fcs.qmd` | Differential isoform usage and its gene-set analysis | DEXSeq, gene level = minimum isoform p, `fgseaMultilevel()` | `results/03_*` |
| 4 | `04_GO_ORA.qmd` | Over-representation of GO:BP terms among DGE and DIU genes; comparison with FCS | `fora()` | `results/04_*` |
| 5 | `05_integration.qmd` | Multi-omics integration (details below) | `metap::sumlog()`, `metap::sump()`, `fisher.test()`, fgsea, igraph | `results/05_*` |

### Integration strategy (step 5)

1. **Within each dataset:** DGE and DIU p-values combined per gene with Fisher's method (a signal in either layer counts).
2. **Across datasets:** PRKN-PD and LRRK2/iPD combined per gene with Edgington's method (needs evidence in both), followed by a same-direction check (convergent vs divergent genes) and Fisher's exact tests for overlaps.
3. **Pathway level:** NES of GO:BP gene sets compared between datasets (Spearman correlation).
4. **Network level:** integration results mapped onto the known PD network from step 1.

Raw p-values are always combined first and corrected with Benjamini–Hochberg once afterwards. Significance threshold: FDR < 0.05.

---

## Key results

| Level | Finding |
| --- | --- |
| Known PD network | Three modules: stress/mitochondria, antigen presentation, endosome-to-Golgi transport; PRKN has the highest betweenness |
| Gene expression | 925 DEGs in PRKN-PD vs 39 in LRRK2/iPD; gene-set shifts largely unrelated (Spearman ρ = −0.10) |
| Isoform usage | 674 (PRKN-PD) vs 4,310 (LRRK2/iPD) genes with DIU; few genes change in both layers (71 and 12) |
| Integration | Expression overlap between the PD forms is at chance level (2 vs 1.8 expected); isoform-usage overlap is above chance (315 vs 234, OR 1.69). Shared ↑ RNA splicing and ↓ lysosomal processes; adhesion and cytoskeleton change in opposite directions |

**Conclusion:** partial convergence, in isoform usage and lysosomal trafficking rather than in gene expression.

---

## Repository structure

```
parkinsons-multiomics-rnaseq/
├── R/                  # analysis scripts, run in order 00 → 05
├── data/               # processed count matrices and metadata (.rds), raw GEO files in data/_raw
├── results/            # tables (.csv) and figures (.png/.pdf), prefixed by step number
├── pd_project.Rproj    # RStudio project
├── LICENSE
└── README.md
```

## How to reproduce

The analysis runs on the DTU 22140 RStudio server, which provides the count database, the exam functions and the InWeb network (`/home/projects/22140/`).

1. Open `pd_project.Rproj` in RStudio.
2. Render or run the scripts in `R/` in order (`00` → `05`). Each `.qmd` uses its own folder as working directory and reads/writes `../data` and `../results`.
3. Required R packages: `tidyverse`, `DESeq2`, `DEXSeq`, `fgsea`, `msigdbr`, `igraph`, `ggraph`, `metap`.

Random steps (`fgseaMultilevel`, `cluster_louvain`) use `set.seed(42)` in steps 2 and 5.

## Limitations

- Small and unequal cohorts (4 vs 4 and 12 vs 9) give unequal statistical power.
- Fibroblasts are a peripheral model and do not capture neuron-specific PD biology.
- Gene-level DIU uses the minimum isoform p-value (optimistic) and has no direction.
- LRRK2-PD and idiopathic PD are pooled in GSE167529.

## Team

| Name | Student ID | Main contribution |
| --- | --- | --- |
| Petros Gioutsos | s263499 | Virtual pulldown network (step 1) |
| Enrico Parisi | s263544 | Data loading, QC, DGE and FCS (steps 0, 2) |
| Taniya Dey | s263756 | Differential isoform usage and FCS (step 3) |
| Pedram Rastgoo | s263747 | GO over-representation analysis (step 4) |
| Ioannis Thymianidis | s263496 | Multi-omics integration (step 5) |

All members are responsible for all parts of the project.

## License

MIT, see [LICENSE](LICENSE).
