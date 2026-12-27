# Glycosaminoglycan genes in MSC to hiPSC reprogramming

Code for the paper on glycosaminoglycan (GAG) gene expression. Run every script from this folder, after `mkdir -p work cache/geo cache/ref cache/sc`.

## Order

| Script | Output |
|---|---|
| `00_limma.R` | four array contrasts and the reprogramming-specific class (limma, donor as block) |
| `01_metabolic_pathways.py` | screen of 178 Reactome metabolic pathways |
| `cgmap.py`, `03b_methylation_filtered.py` | gene-level methylation after removal of probes outside 0 to 1 |
| `04_main_analysis.py` | GAG panel, modules, external cohorts, robust core |
| `05_specificity_time_regulation.py` | control gene sets, timing, single-cell pseudobulk, regulons |
| `07_sensitivity.py` | module tests without array MEM4 and with other controls |
| `06_figures.py` | Figures 1 to 6 and Figure S1 |

`00_limma.R` documents how `inputs/deg_all_contrasts.csv` was made and writes its copy to `work/`. The Python scripts read `inputs/`.
Raw CEL files: https://doi.org/10.5281/zenodo.25610568 (RMA normalisation with the Bioconductor package oligo).

## Files to download into `cache/`

- `geo/t.gz` GSE310818 TPM table; `geo/c.gz` GSE242158 raw counts; `geo/e.gz` GSE139085-GPL10558 series matrix; `geo/a.gz` GPL10558 annotation; `geo/m.gz` GSE139085 methylation matrix; `geo/man.gz` GPL13534 manifest; `geo/cgmap.csv` probe-to-gene map
- `ref/reactome.db` contents of the Bioconductor package reactome.db 1.96.0; `ref/gi.gz` NCBI Homo_sapiens.gene_info; `ref/dor.tgz` dorothea 1.14.1
- `sc/*.pb` GSE242423 count matrices summed per sample with `pb.c`; `sc/genes.gz` gene list

## Notes on the cohorts

- GSE242158: BJ fibroblasts are compared with OSKM iPSCs at passages 4 and 7. The series is not a day-by-day reprogramming course.
- GSE310818: the second fibroblast line carries a PUS7 mutation, so timing uses the BJ line.
- GSE60608: arrest was induced by suspension culture in methylcellulose.

Software: Python 3.13 (pandas, SciPy, statsmodels, matplotlib, pyreadr), R with limma and statmod.
