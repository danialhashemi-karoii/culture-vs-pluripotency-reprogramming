# Paper 3: early secretory pathway in reprogramming
Order: 01_main.py (panel, own arrays, external cohorts, proteome), 02_mechanism.py (paralogues, timing, reversal, CREB3L1, controls), 03_figures.py. 04_manuscript.py builds the docx (project copy only).
Python 3 with pandas, numpy, scipy, statsmodels, matplotlib, openpyxl, xlrd.
In the GitHub package paths are relative: `inputs/` for downloads, `inputs/results/` for our array results, `work/` for intermediates, `output/` for tables and figures.
Inputs, renamed on download:
a.gz GSE310818_HC_BJ_Patient_iPSC_genes_counts_TPM.csv.gz | c.gz GSE242158_raw_counts.txt.gz | e2.gz GSE139085-GPL10558_series_matrix.txt.gz | an.gz GPL10558.annot.gz
x698/ files of GSE224698_RAW.tar | f658.gz GSE264658_fpkm.csv.gz | x128/ files of GSE206128_RAW.tar | ms5.xls supplementary file s5 of Munoz 2011 (PMC3261715)
creb965.gz normalised counts attached to GSM9051133 (GSE299965) | creb334.gz GSE23334_series_matrix.txt.gz | gpl6244.gz GPL6244.annot.gz | creb088.xlsx GSE194088_counts.xlsx
scgenes.gz GSE242423_scRNA_genes.tsv.gz; work/sc/<time point>.pb = each GSE242423 matrix piped through pb.c
rdb/ unpacked reactome.db 1.96.0 (Bioconductor) | hgnc.txt HGNC complete set
methylation_promoter_filtered.csv and methylation_enhancer_filtered.csv come from the paper2_gag scripts.
Caution: GSE224698 fibroblast (day 0) and iPSC files use different annotations.
