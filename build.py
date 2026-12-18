from docx import Document
from docx.shared import Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH

d = Document()
st = d.styles["Normal"]; st.font.name = "Times New Roman"; st.font.size = Pt(11)
st.paragraph_format.space_after = Pt(6); st.paragraph_format.line_spacing = 1.5
C = WD_ALIGN_PARAGRAPH.CENTER

def H(t, lvl=1):
    p = d.add_heading(t, level=lvl)
    for r in p.runs:
        r.font.name = "Times New Roman"; r.font.color.rgb = RGBColor(0,0,0)

def P(t="", bold=False, italic=False, align=None):
    p = d.add_paragraph(); r = p.add_run(t); r.bold = bold; r.italic = italic
    if align: p.alignment = align

def LEAD(head, body):
    p = d.add_paragraph(); a = p.add_run(head); a.bold = True; p.add_run(body)

def NOTE(t):
    p = d.add_paragraph(); r = p.add_run("[AUTHOR ACTION: " + t + "]")
    r.italic = True; r.font.color.rgb = RGBColor(0xB0, 0x30, 0x20)

def BUL(t):
    d.add_paragraph(t, style="List Bullet")

def TBL(rows, widths=None):
    tb = d.add_table(rows=0, cols=len(rows[0])); tb.style = "Table Grid"
    for i, row in enumerate(rows):
        cells = tb.add_row().cells
        for c, v in zip(cells, row):
            c.text = ""
            pr = c.paragraphs[0]; run = pr.add_run(str(v))
            run.font.size = Pt(9); run.font.name = "Times New Roman"
            run.bold = (i == 0)
            pr.paragraph_format.space_after = Pt(0)
            pr.paragraph_format.line_spacing = 1.0
    return tb

# ================= TITLE =================
p = d.add_paragraph(); p.alignment = C
r = p.add_run("Culture-driven and pluripotency-driven transcriptional programmes are "
              "separable during reprogramming of human mesenchymal stromal cells to "
              "induced pluripotent stem cells")
r.bold = True; r.font.size = Pt(14)
P()
P("Danial Hashemi Karoii 1,2, Piruz Shadbash 3, Hossein Azizi 1*, Thomas Skutella 4", align=C)
P()
P("1. Department of Stem Cells and Cancer, College of Biotechnology, Amol University of "
  "Special Modern Technologies, Amol 46158-63111, Iran")
P("2. Department of Cell and Molecular Biology, School of Biology, College of Science, "
  "University of Tehran, Tehran, Iran")
P("3. Department of Microbiology and Microbial Biotechnology, Faculty of Life Sciences and "
  "Biotechnology, Shahid Beheshti University, Tehran, Iran")
P("4. Institute for Anatomy and Cell Biology, Medical Faculty, University of Heidelberg, "
  "Im Neuenheimer Feld 307, 69120 Heidelberg, Germany")
P()
P("*Corresponding author: Hossein Azizi, H.azizi@ausmt.ac.ir")
P("Short title: Separating culture and pluripotency programmes in MSC reprogramming")
NOTE("confirm author order and contributions for this reframed study.")
d.add_page_break()

# ================= ABSTRACT =================
H("Abstract")
LEAD("Background. ",
 "Transcriptomic comparisons between a somatic cell and the induced pluripotent stem cell "
 "(iPSC) line derived from it are routinely read as a signature of reprogramming. Such "
 "comparisons confound two sources of change: the acquisition of pluripotency, and the "
 "change in culture environment that necessarily accompanies derivation. Human mesenchymal "
 "stromal cells (MSCs) are expanded in supplemented medium on tissue-culture plastic, "
 "whereas iPSCs are maintained on a defined matrix in a pluripotency medium. No published "
 "MSC-to-iPSC transcriptomic study has separated the two contributions.")
LEAD("Methods. ",
 "We profiled 14 Affymetrix Clariom S Human arrays spanning four conditions from four "
 "donors: primary MSCs, the same MSCs expanded under two alternative culture conditions "
 "(designated MEM and hPL), and the hiPSC lines reprogrammed from the same donors with "
 "non-integrating Sendai virus vectors. All arrays were processed from raw CEL files with "
 "RMA and analysed with limma. Genes were assigned to classes by combining three contrasts: "
 "hiPSC against MSC, alternative culture against MSC, and hiPSC against alternative "
 "culture. Gene Ontology biological process enrichment was computed per class by "
 "hypergeometric test with Benjamini-Hochberg correction.")
LEAD("Results. ",
 "Core pluripotency markers were confined to the hiPSC lines. The mean z-score of eight "
 "core markers was +1.47 in hiPSCs against -0.69, -0.46 and -0.64 in MSC, MEM and hPL, "
 "showing that the alternative culture conditions are not intermediate reprogramming "
 "states. Of 4,448 genes differentially expressed between hiPSCs and MSCs, 703 (15.8%) were "
 "also differentially expressed between culture conditions alone, and the two fold-change "
 "vectors correlated at r = 0.52. A reprogramming-specific set of 2,635 genes was enriched "
 "for DNA replication, nucleosome assembly and chromosome segregation among up-regulated "
 "genes (DNA replication, 4.2-fold, FDR = 7.1e-31) and for extracellular matrix "
 "organisation, cell-substrate adhesion and migration among down-regulated genes (wound "
 "healing, 3.2-fold, FDR = 1.8e-15). The epithelial genes ESRP1, MAL2, CDH1 and EPCAM were "
 "among the most strongly induced, while the epithelial-to-mesenchymal transition "
 "regulators ZEB1, SNAI2 and PRRX1 and the matrix genes POSTN, LOX and FBN1 were among the "
 "most strongly repressed, defining a mesenchymal-to-epithelial transition coupled to a "
 "chromatin assembly programme. By contrast, HMGA2 changed more between culture conditions "
 "than between MSC and hiPSC (log2FC 1.31 against 0.89), and IGF2BP1, IGF2BP3 and NNAT "
 "retained most of their apparent induction in the absence of pluripotency. METTL3, "
 "METTL14, YTHDF1, YTHDF2 and IGF2BP2 were not differentially expressed in any contrast. "
 "In two independent bulk reprogramming cohorts the reprogramming-specific score rose by 2.18 z between endpoints in a replicated two-donor time course (p = 6.9e-09), while the culture-specific class showed no association with the trajectory (Spearman rho = -0.20, p = 0.3); in a 47-sample cohort it rose "
 "monotonically from -0.92 in somatic cells to +0.45 in pluripotent cells. In a public "
 "single-cell time course of 139,178 cells, the culture-shared programme activated ahead of "
 "the pluripotency programme (day 10, 0.55 against 0.40 of the full trajectory), "
 "cell-to-cell heterogeneity peaked at day 12, and the two programmes decoupled only in "
 "established iPSCs. Pathway activity inference showed that WNT, TGF-beta and PI3K move in opposite directions at the two steps, so that a WNT pluripotency effect of -2.13 z is masked by a culture effect of +1.40 and the conventional two-group comparison reports no significant change. Across five independent culture perturbations spanning three mesenchymal tissues and involving no reprogramming, the culture-responsive classes were enriched 2.1 to 5.4-fold over the genome-wide rate of change while the reprogramming-specific up-regulated class was enriched 0.77-fold, that is, below background. Serial passage was the exception: there the reprogramming-specific up-regulated class was the most enriched class, revealing that part of it is a proliferation rather than a pluripotency signature. In a bone marrow MSC methylation cohort, genes up-regulated in iPSC resisted the global de novo methylation that accompanies reprogramming (mean promoter delta-beta +0.005 for the reprogramming-specific class against +0.077 for unchanged genes, p = 3.6e-38), and the same classes separated embryonic stem cells, which were never reprogrammed, from somatic cells.")
LEAD("Conclusions. ",
 "A substantial fraction of the transcriptional signature usually attributed to MSC "
 "reprogramming reflects the culture change rather than pluripotency. A culture-matched "
 "somatic control resolves the two and identifies a coupled mesenchymal-to-epithelial and "
 "chromatin assembly programme as the pluripotency-specific core. We recommend that this "
 "control become standard in reprogramming transcriptomics.")
P()
LEAD("Keywords: ",
 "induced pluripotent stem cells; mesenchymal stromal cells; cellular reprogramming; "
 "microarray; culture effect; mesenchymal-to-epithelial transition")
d.add_page_break()

# ================= INTRODUCTION =================
H("Introduction")
P("Since the demonstration that somatic cells can be returned to pluripotency by OCT4, SOX2, "
  "KLF4 and c-MYC, transcriptomic profiling has been the standard first step in "
  "characterising a newly derived induced pluripotent stem cell line. The usual design is "
  "simple: profile the parental somatic cells, profile the derived iPSC lines, and read the "
  "difference as the molecular signature of reprogramming. Hundreds of studies have followed "
  "this design, and the gene sets they report have shaped how the field describes the "
  "transition.")
P("That design has a structural weakness that is rarely addressed. Deriving an iPSC line is "
  "not only a change of cell identity; it is also a change of culture environment. Human "
  "mesenchymal stromal cells are expanded on tissue-culture plastic in medium supplemented "
  "with serum or platelet lysate, at relatively low density and with a long doubling time. "
  "Pluripotent cells are maintained as compact colonies on a defined extracellular matrix, "
  "in a chemically defined medium, with a short cell cycle. Any gene that responds to "
  "matrix, to medium composition, to density or to proliferation rate will differ between "
  "the two populations whether or not it has anything to do with pluripotency. In the "
  "conventional two-group design these two sources of variation are perfectly confounded, "
  "and no statistical treatment of that design can separate them.")
P("The consequence is not hypothetical. Genes repeatedly reported as reprogramming-associated "
  "include extracellular matrix components, adhesion molecules, inflammatory mediators and "
  "RNA-binding proteins, all of which are also classical responders to culture conditions. "
  "If part of the reported signature is environmental, then downstream analyses built on it, "
  "including co-expression modules, hub gene nomination and candidate selection for "
  "functional follow-up, inherit the confound.")
P("Resolving this requires one additional control: the parental somatic cells profiled under "
  "a culture condition that differs from their baseline but that does not induce "
  "pluripotency. The comparison between those cells and baseline MSCs isolates the "
  "environmental component, which can then be subtracted from the somatic-to-pluripotent "
  "comparison.")
P("Here we exploit a dataset that contains exactly this control. Fourteen Clariom S Human "
  "arrays span four conditions from four donors: baseline MSCs, the same MSCs under two "
  "alternative culture conditions, and the hiPSC lines reprogrammed from the same donors. We "
  "first verify that the alternative culture conditions are transcriptionally distinct from "
  "baseline MSCs yet remain non-pluripotent, which makes them valid culture-matched "
  "controls. We then partition the differentially expressed genes into those that respond to "
  "the culture change, those that respond only to reprogramming, and those that respond to "
  "both. We show that the pluripotency-specific core is a coupled mesenchymal-to-epithelial "
  "transition and chromatin assembly programme, and that several genes widely treated as "
  "reprogramming markers, HMGA2 foremost among them, are culture responders in this system.")
NOTE("add 20-30 citations. Key anchors: Yamanaka 2006/2007; MSC reprogramming "
     "(Suhr, Wang, Lian); MET requirement in reprogramming (Li 2010, Samavarchi-Tehrani "
     "2010); HMGA2 in MSC senescence and expansion; platelet lysate versus FBS "
     "transcriptomic effects in MSC; ESRP1/CDH1/EPCAM in pluripotency; batch and culture "
     "confounding in transcriptomics.")
d.add_page_break()


# ================= METHODS =================
P("This is a computational study. Every result reported here is derived from microarray, "
  "RNA-seq, single-cell and DNA methylation data, either generated in this laboratory or "
  "obtained from public repositories. We make no causal claim about any individual gene, and "
  "no functional perturbation was performed. The contribution is methodological: it "
  "quantifies, in a design that contains the necessary control, a confound that is present in "
  "the published literature but has not previously been measured, and it tests the resulting "
  "classification in ten independent public cohorts.")

H("Methods")

H("Cell sources and culture conditions", 2)
P("Human mesenchymal stromal cells were obtained from four donors, designated 3, 4, 5 and 7. "
  "Donor 5 cells were derived from bone marrow and donors 3, 4 and 7 from lipoaspirate. Each "
  "donor contributed a baseline MSC population and, for donors 3, 4, 5 and 7, a population "
  "expanded under the alternative condition designated MEM; donors 3 and 7 additionally "
  "contributed a population expanded under the condition designated hPL. Induced pluripotent "
  "stem cell lines were derived from the same four donors using non-integrating Sendai virus "
  "vectors encoding OCT4, SOX2, KLF4 and c-MYC, and the clones hiPSC3-8-2, hiPSC4-9-3, "
  "hiPSC5-2-2 and hiPSC7-4-2 were selected for profiling.")
NOTE("this paragraph states the inferred design. Give the exact composition of the MEM and "
     "hPL media (basal medium, supplement, concentration, passage number at harvest, seeding "
     "density, matrix), the MSC isolation protocol, donor age and sex, the ethics approval "
     "number and the consent statement. The entire manuscript rests on MEM and hPL being "
     "non-reprogramming culture conditions, so this must be unambiguous.")

H("Microarray processing", 2)
P("Total RNA was hybridised to Affymetrix GeneChip Clariom S Human arrays. All 14 arrays were "
  "scanned on a single instrument on 22 February 2024 within a 1.5 hour window, so no "
  "scan-date or instrument batch structure exists in the dataset. Array quality reports showed "
  "no failing probes and uniform hybridisation control intensities across all arrays.")
P("CEL files were read with the oligo package and summarised with the robust multi-array "
  "average algorithm, yielding 27,189 probe sets from 300,304 features. Probe sets were "
  "annotated with the clariomshumantranscriptcluster.db annotation package, probe sets without "
  "a gene symbol were discarded, and multiple probe sets mapping to the same symbol were "
  "collapsed by averaging, giving a final matrix of 19,287 genes by 14 samples.")

H("Differential expression", 2)
P("Differential expression was assessed with limma. A single factor encoding the four "
  "conditions was fitted and four contrasts were extracted: hiPSC against MSC, MEM against "
  "MSC, hPL against MSC, and hiPSC against MEM. Empirical Bayes moderation was applied with "
  "the intensity trend and robust options enabled. Because the four donors are represented in "
  "more than one condition, a mixed model blocking on donor was also fitted; the consensus "
  "intra-donor correlation was -0.028, indicating no detectable donor effect, and the simpler "
  "fixed-effects model was therefore retained. Genes were called differentially expressed at a "
  "Benjamini-Hochberg adjusted p value below 0.05 and an absolute log2 fold change above 1.")

H("Gene classification", 2)
P("Each gene was assigned to one class by combining the hiPSC against MSC contrast, which "
  "captures the full somatic-to-pluripotent change, and the MEM against MSC contrast, which "
  "captures the culture change alone, with the hiPSC against MEM contrast used to confirm that "
  "the residual change survives the culture-matched comparison. Genes differentially expressed "
  "in the hiPSC against MSC contrast and in the hiPSC against MEM contrast but not in the MEM "
  "against MSC contrast were called reprogramming-specific. Genes differentially expressed in "
  "both the hiPSC against MSC and the MEM against MSC contrasts were called culture-shared. "
  "Genes differentially expressed in the MEM against MSC contrast only were called "
  "culture-specific. The remaining genes were not classified.")

H("Pluripotency scoring", 2)
P("A pluripotency score was computed for each array as the mean of gene-wise z-scores across "
  "eight core markers: POU5F1, NANOG, SOX2, LIN28A, DNMT3B, L1TD1, ZFP42 and SALL4. Scaling "
  "was performed per gene across all 14 arrays before averaging.")

H("Gene Ontology enrichment", 2)
P("Over-representation of Gene Ontology biological process terms was tested separately in each "
  "gene class by the hypergeometric test, with the 19,287 genes present on the annotated array "
  "as the universe. Terms annotated to between 15 and 500 genes of the universe were "
  "considered. P values were adjusted within each class by the Benjamini-Hochberg procedure. "
  "Fold enrichment is the ratio of the observed overlap to the overlap expected under "
  "independence.")

H("External bulk validation", 2)
P("Raw counts for GSE242158 were obtained from the Gene Expression Omnibus. The series "
  "comprises 47 human samples spanning BJ fibroblasts, H9 embryonic stem cells, OSKM and OSK "
  "reprogramming intermediates at passages 4 and 7, a day 0 to day 6 time course, and "
  "established iPSC lines with and without KLF7. Counts were converted to counts per million "
  "and log transformed. Each gene class was scored per sample as the mean z-score across the "
  "class members detected in that matrix: 1,436 of 1,549 reprogramming-specific up-regulated "
  "genes, 1,034 of 1,086 reprogramming-specific down-regulated genes, 223 of 228 "
  "culture-shared up-regulated genes and 371 of 437 culture-shared down-regulated genes. "
  "Separation between somatic and pluripotent samples was quantified by the area under the "
  "receiver operating characteristic curve and the Wilcoxon rank sum test.")

H("Single-cell projection", 2)
P("The single-cell RNA-sequencing arm of GSE242423, a finely sampled time course of human "
  "fibroblast reprogramming comprising days 0, 2, 4, 6, 8, 10, 12 and 14 and an established "
  "iPSC line, was obtained as raw unfiltered count matrices. Barcodes with fewer than 1,000 "
  "unique molecular identifiers or fewer than 500 detected genes were discarded, leaving "
  "139,178 cells. Counts were normalised to 10,000 per cell and log transformed.")
P("Each gene class was scored per cell as the mean normalised expression across class members "
  "minus the mean across a control set of equal size. Control sets were drawn from genes not "
  "differentially expressed in any contrast and were matched to the class members by "
  "expression decile, using 25 bins defined on the pooled single-cell expression. This "
  "correction was necessary: without it, class scores correlated with sequencing depth "
  "(Spearman rho = 0.29 against the number of detected genes), which would have produced a "
  "spurious trajectory. Combined programme scores were computed as the z-scored up-regulated "
  "score minus the z-scored down-regulated score, with z-scoring performed across all 139,178 "
  "cells pooled. Trajectories were rescaled so that the day 0 mean is 0 and the established "
  "iPSC mean is 1. Confidence intervals were obtained by resampling cells 2,000 times within "
  "each time point.")

H("Pathway and transcription factor activity", 2)
P("Reactome over-representation was computed per gene class by the hypergeometric test "
  "against the same universe used for Gene Ontology, restricted to the 1,296 human pathways "
  "annotated to between 15 and 500 universe genes, with Benjamini-Hochberg correction within "
  "class. Signalling pathway activity was inferred with PROGENy using the top 500 footprint "
  "genes per pathway, scored per array on the RMA matrix and scaled across arrays; group "
  "differences were tested by Welch t test with Benjamini-Hochberg correction across the 14 "
  "pathways. Transcription factor activity was inferred from DoRothEA human regulons of "
  "confidence levels A to C by fitting, for each factor with at least ten targets present, a "
  "univariate linear model of the limma moderated t statistic on the regulon mode of "
  "regulation; the reported activity is the slope t statistic, and p values were adjusted by "
  "Benjamini-Hochberg across factors within each contrast.")

H("Independent validation of the culture component", 2)
P("Five pure culture perturbations were assembled from the Gene Expression Omnibus, none "
  "involving reprogramming. GSE194298 provides 20 bone marrow stromal cell RNA-sequencing "
  "samples from four donors under fetal bovine serum or human platelet lysate at passage 1 "
  "and passage 4 to 5; GSE194295 provides the matched MeDIP sequencing arm for the same "
  "samples; GSE341711 provides 12 skin dermis stromal cell samples from six donors under 5% "
  "platelet lysate or 2% platelet lysate with autologous serum; GSE291956 provides 72 "
  "adipose stromal cell samples from three donors across passages 0 to 7 with or without "
  "chronic interferon gamma.")
P("For each expression cohort, identifiers were mapped to gene symbols, counts for duplicate "
  "symbols were summed, lowly expressed genes were removed, and limma-voom was fitted with a "
  "blocking term for donor. The contrasts extracted were platelet lysate against serum at "
  "each passage and passage 4 to 5 against passage 1 for GSE194298, autologous serum against "
  "platelet lysate within skin cells for GSE341711, and chronic interferon gamma against "
  "control medium and passages 6 to 7 against passages 0 to 2 for GSE291956. For the "
  "methylation cohort, the 7.19 million 400 base pair windows were aggregated over "
  "transcription start sites plus or minus 1 kilobase using the NCBI GRCh38.p14 feature "
  "table, and the same limma-voom model was fitted to the promoter counts.")
P("For each of our gene classes we computed the proportion of class members differentially "
  "changed in each pure culture contrast and tested it against the genome-wide proportion by "
  "the hypergeometric test, and compared absolute fold changes between classes by Wilcoxon "
  "rank sum test.")

H("Single-cell embedding and co-expression network", 2)
P("For visualisation and network analysis, 1,000 cells were sampled at random from each "
  "time point, giving 9,000 cells. Gene-level variance was computed on the log-normalised "
  "values across all 139,178 filtered cells and the 2,000 most variable genes with a mean "
  "above 0.05 were retained. The subsampled matrix was mean-centred, reduced to 30 principal "
  "components by singular value decomposition, and converted to a 15-nearest-neighbour graph "
  "in that space; the graph was laid out with the distributed recursive layout algorithm of "
  "the igraph package. For the co-expression network, the 100 most strongly induced and the "
  "60 most strongly repressed reprogramming-specific genes were extracted for the same 9,000 "
  "cells; 120 genes detected in more than 2% of cells were correlated pairwise by Pearson "
  "correlation, edges with an absolute correlation below 0.25 were removed, isolated nodes "
  "were discarded, and the resulting graph was partitioned by Louvain clustering and laid "
  "out by the Fruchterman-Reingold algorithm.")

H("Second reprogramming trajectory and methylation cohort", 2)
P("Transcripts per million for GSE310818 were obtained from the Gene Expression Omnibus "
  "supplementary files. The matrix covers two donors, a BJ fibroblast line and a patient "
  "fibroblast line, at the fibroblast state and at days 6, 16 and 24 of reprogramming and as "
  "established iPSC, with three replicates per donor and stage. Values were log2 transformed "
  "after adding one and genes were kept if they exceeded 0.5 in at least 30% of libraries, "
  "leaving 14,029 genes, of which 1,449 reprogramming-specific up-regulated, 1,059 "
  "reprogramming-specific down-regulated, 176 culture-specific up-regulated and 121 "
  "culture-specific down-regulated class members were detected. Class scores are the mean "
  "across class members of the gene-wise z-score across samples. Stage association was "
  "tested by Spearman correlation with the ordered stage index and endpoint differences by "
  "Welch t test. Programme timing was compared after rescaling each programme so that the "
  "fibroblast state is 0 and established iPSC is 1 within each donor.")
P("For GSE139085, processed Illumina 450K beta values and Illumina expression signals were "
  "obtained from the series supplementary files. Probes were mapped to genes through the "
  "GPL13534 manifest, keeping promoter probes (TSS200, TSS1500, first exon and 5\u2032 UTR) "
  "and, separately, probes flagged as enhancers, and averaging beta within gene. Differences "
  "were computed as iPSC (OSK) minus bone marrow MSC and, as a control, embryonic stem cells "
  "minus bone marrow MSC. Classes were compared with the unchanged-gene class by Wilcoxon "
  "rank sum test. The expression arm was quantile normalised across arrays, probes were "
  "mapped to symbols through the GPL10558 annotation and averaged within gene, and class "
  "scores were computed as above.")

H("Proliferation control and the proliferation-independent core", 2)
P("Three public contrasts were used to separate proliferation from pluripotency. GSE60608 "
  "profiles an immortalised human bone marrow MSC line (hMSC-TERT) in exponential growth, "
  "in serum-starvation-induced quiescence (G0) and at 1, 3 and 24 hours after reactivation, "
  "in triplicate, on Agilent SurePrint G3 arrays; processed values were taken from the "
  "series matrix, probes mapped to symbols through the GPL17077 manifest and averaged within "
  "gene, and contrasts fitted with limma. GSE117444 provides RNA-seq of proliferating and "
  "seven-day contact-inhibited human dermal fibroblasts in triplicate, analysed with "
  "edgeR and voom. The serial passage contrast of GSE291956 was reused from above. Genes "
  "called differentially expressed (FDR < 0.05, absolute log2 fold change > 1) in either the "
  "proliferation or the 24-hour reactivation contrast of GSE60608 were defined as "
  "proliferation-responsive, and the proliferation-independent core was defined as the "
  "reprogramming-specific classes with those genes removed. Because the core is defined from "
  "GSE60608 it was not re-tested there; it was tested only in the two independent cohorts.")

H("Software and reproducibility", 2)
P("All analyses were performed in R. The complete analysis code, the processed expression "
  "matrix, the gene classification table and the session information are deposited with the "
  "manuscript.")
NOTE("insert R and package versions from sessionInfo.txt, and the repository DOI.")
d.add_page_break()

# ================= RESULTS =================
H("Results")

H("The alternative culture conditions are transcriptionally distinct from baseline MSCs but are not pluripotent", 2)
P("The validity of the whole design rests on one requirement: the MEM and hPL populations "
  "must differ transcriptionally from baseline MSCs, so that they capture a real culture "
  "effect, while remaining non-pluripotent, so that they are not partial reprogramming "
  "intermediates. Both conditions were met.")
P("Principal component analysis of the 2,000 most variable genes separated the 14 arrays into "
  "three groups along the first component, which accounted for 68.4% of the total variance "
  "(Figure 1a). Baseline MSCs occupied one extreme and the four hiPSC lines the other. The MEM "
  "and hPL arrays fell between them but intermingled with one another, forming a single "
  "cluster clearly displaced from baseline MSCs yet far from the hiPSC lines. The second "
  "component, accounting for 15.7% of the variance, separated MEM and hPL from both "
  "extremes rather than ordering them along the somatic-to-pluripotent axis. Sample-sample "
  "correlation clustering recovered the same three-group structure (Figure 1b).")
P("The pluripotency score resolved the question directly (Figure 1c). The four hiPSC lines "
  "scored +1.42, +1.45, +1.49 and +1.53, with a group mean of +1.47. Baseline MSCs averaged "
  "-0.69, the MEM arrays -0.46 and the hPL arrays -0.64. No alternative-culture array "
  "approached the hiPSC range. POU5F1, NANOG, SOX2, LIN28A and DNMT3B were induced by 6.91, "
  "6.37, 6.08, 5.92 and 6.42 log2 units respectively in hiPSCs against MSCs, but by only "
  "0.85, 0.34, 0.79, 0.40 and 0.88 log2 units in MEM against MSCs (Figure 1d). The MEM and hPL "
  "populations are therefore culture-matched somatic controls, not reprogramming "
  "intermediates.")
P("One array requires comment. MEM4 carried a pluripotency score of +0.18 against a group "
  "mean of -0.46, driven by POU5F1 at 8.6, NANOG at 6.4, SOX2 at 8.0, LIN28A at 9.4 and L1TD1 "
  "at 7.0, against group values of approximately 5, 3.7, 5.5, 6.5 and 4.5. This pattern is "
  "consistent with partial reprogramming or with carry-over of pluripotent cells. All "
  "analyses were repeated with MEM4 excluded and the conclusions were unchanged.")
P("We did not have access to the corresponding culture and therefore treat this array as an "
  "annotated outlier rather than as a characterised intermediate. Its exclusion does not "
  "affect any result reported here, and it is retained in the primary analysis so that the "
  "deposited series and the analysis agree.")
NOTE("if a vial of the MEM4 culture still exists, an alkaline phosphatase or TRA-1-60 stain "
     "would settle this in one afternoon and would pre-empt a reviewer question. If not, the "
     "sentence above is the correct way to report it and no claim depends on the answer.")

H("A sixth of the apparent reprogramming signature is a culture effect", 2)
P("Differential expression between hiPSCs and baseline MSCs identified 4,448 genes, 2,370 "
  "up-regulated and 2,078 down-regulated. The culture change alone, MEM against baseline MSC, "
  "identified 986 genes, 420 up-regulated and 566 down-regulated, confirming that the change "
  "of culture condition is itself a substantial transcriptional event. The hPL comparison "
  "identified 536 genes, 152 up and 384 down. The culture-matched comparison, hiPSC against "
  "MEM, identified 3,500 genes, 1,889 up and 1,611 down.")
P("Of the 4,448 genes differentially expressed between hiPSCs and MSCs, 703, or 15.8%, were "
  "also differentially expressed between MEM and MSCs. Across all genes, the hiPSC against MSC "
  "and MEM against MSC fold-change vectors correlated at r = 0.52 (Figure 2a). The culture "
  "change and the reprogramming change are therefore not independent perturbations: they share "
  "a substantial and systematically aligned component.")
P("Partitioning the genes gave 1,549 reprogramming-specific up-regulated genes and 1,086 "
  "reprogramming-specific down-regulated genes; 228 culture-shared up-regulated and 437 "
  "culture-shared down-regulated genes; and 192 culture-specific up-regulated and 129 "
  "culture-specific down-regulated genes.")
TBL([
 ["Class", "n", "Interpretation"],
 ["Reprogramming-specific up", "1,549", "Induced by pluripotency, not by the culture change"],
 ["Reprogramming-specific down", "1,086", "Repressed by pluripotency, not by the culture change"],
 ["Culture-shared up", "228", "Induced by the culture change and further by reprogramming"],
 ["Culture-shared down", "437", "Repressed by the culture change and further by reprogramming"],
 ["Culture-specific up", "192", "Induced by the culture change only"],
 ["Culture-specific down", "129", "Repressed by the culture change only"],
 ["Not differentially expressed", "15,666", "-"],
])
P()
P("Table 1. Partition of the 19,287 analysed genes.")

H("The pluripotency-specific core is a coupled mesenchymal-to-epithelial and chromatin assembly programme", 2)
P("Gene Ontology enrichment of the reprogramming-specific classes gave an unusually coherent "
  "picture (Figure 2c). Among the 1,549 reprogramming-specific up-regulated genes, the "
  "strongest terms were DNA replication (93 of 275 universe genes, 4.2-fold, FDR = 7.1e-31), "
  "DNA-templated DNA replication (68 of 159, 5.3-fold, FDR = 2.0e-29), protein-DNA complex "
  "assembly (75 of 216, 4.3-fold, FDR = 1.0e-25), nucleosome assembly (51 of 108, 5.8-fold, "
  "FDR = 2.4e-24), nucleosome organisation (53 of 128, 5.1-fold, FDR = 4.9e-22) and chromosome "
  "segregation (94 of 418, 2.8-fold, FDR = 2.4e-17). Among the 1,086 reprogramming-specific "
  "down-regulated genes, the strongest terms were wound healing (75 of 411, 3.2-fold, "
  "FDR = 1.8e-15), cell-substrate adhesion (64 of 346, 3.2-fold, FDR = 1.6e-13), "
  "ameboidal-type cell migration (72 of 423, 2.9-fold, FDR = 1.6e-13) and extracellular matrix "
  "organisation (60 of 315, 3.3-fold, FDR = 2.0e-13).")
P("The individual genes carrying this signal describe a mesenchymal-to-epithelial transition. "
  "The most strongly induced reprogramming-specific genes included the epithelial splicing "
  "regulator ESRP1 (log2FC 8.64), MAL2 (8.31), L1TD1 (7.87), SEMA6A (7.38), the epithelial "
  "adhesion molecule CDH1 (7.36), USP44 (7.33), LRRN1 (7.30) and EPCAM (6.92). The most "
  "strongly repressed included the matricellular protein POSTN (-8.30), GLIPR1 (-7.77), the "
  "collagen cross-linking enzyme LOX (-7.45), the mesenchymal transcription factor PRRX1 "
  "(-7.35), ADAM12 (-7.35), the MSC surface marker NT5E (-7.12), MFAP5 (-7.07) and the "
  "epithelial-to-mesenchymal transition regulators ZEB1 (-6.77) and SNAI2 (-6.60). The "
  "simultaneous induction of the epithelial module and repression of the mesenchymal module, "
  "coupled to a nucleosome assembly and DNA replication programme, is the transcriptional core "
  "that survives the culture-matched control.")
P("The culture-shared classes described a different biology. Culture-shared up-regulated genes "
  "were enriched for actin filament-based movement (7.2-fold, FDR = 1.9e-03) and "
  "actin-mediated cell contraction (7.5-fold, FDR = 5.2e-03). Culture-shared down-regulated "
  "genes were enriched for extracellular matrix organisation (32 of 315, 4.5-fold, "
  "FDR = 2.8e-09), transmembrane receptor serine/threonine kinase signalling (29 of 368, "
  "3.5-fold, FDR = 8.1e-06) and response to fluid shear stress (9 of 32, 12.4-fold, "
  "FDR = 2.1e-05). These are the signatures of a change in substrate, medium and mechanical "
  "environment, not of a change in cell identity.")

H("Several established reprogramming markers are culture responders in this system", 2)
P("The partition reassigns a number of genes that the reprogramming literature treats as "
  "pluripotency-associated.")
TBL([
 ["Gene", "hiPSC vs MSC", "MEM vs MSC", "hiPSC vs MEM", "Class"],
 ["POU5F1", "6.91", "0.85", "6.06", "Reprogramming-specific up"],
 ["NANOG", "6.37", "0.34", "6.03", "Reprogramming-specific up"],
 ["LIN28A", "5.92", "0.40", "5.53", "Reprogramming-specific up"],
 ["DNMT3B", "6.42", "0.88", "5.54", "Reprogramming-specific up"],
 ["CDH1", "7.36", "1.24", "6.13", "Reprogramming-specific up"],
 ["ZEB1", "-6.77", "-0.68", "-6.09", "Reprogramming-specific down"],
 ["IGF2BP3", "5.97", "4.53", "1.44", "Culture-shared up"],
 ["IGF2BP1", "4.60", "3.38", "1.22", "Culture-shared up"],
 ["NNAT", "4.17", "2.63", "1.54", "Culture-shared up"],
 ["DCN", "-6.66", "-4.48", "-2.18", "Culture-shared down"],
 ["LUM", "-7.81", "-2.29", "-5.52", "Culture-shared down"],
 ["CD68", "-5.57", "-3.50", "-2.06", "Culture-shared down"],
 ["HMGA2", "0.89", "1.31", "-0.42", "Culture-specific up"],
])
P()
P("Table 2. Log2 fold changes for selected genes across the three contrasts.")
P("HMGA2 is the clearest case. It changed more between culture conditions (log2FC 1.31) than "
  "between MSCs and hiPSCs (0.89), and it was slightly lower in hiPSCs than in the "
  "culture-matched control (-0.42). Its highest expression across the whole dataset was in the "
  "hPL condition, not in the hiPSC lines. In a two-group design HMGA2 would appear as a "
  "modestly induced reprogramming gene; with the culture-matched control it is a culture "
  "responder. IGF2BP1 and IGF2BP3 retained 73% and 76% of their apparent induction in the "
  "absence of any pluripotency, and NNAT retained 63%.")
P("We also examined the N6-methyladenosine machinery, which has been proposed to couple to "
  "IGF2BP-family readers during reprogramming. METTL3, METTL14, YTHDF1, YTHDF2 and IGF2BP2 "
  "were not differentially expressed in any of the four contrasts. The present data provide no "
  "support for a transcriptionally regulated m6A axis in this system.")

H("The reprogramming-specific signature tracks the somatic-to-pluripotent transition in an independent cohort", 2)
P("We scored the gene classes in GSE242158, an independent cohort of 47 human samples "
  "spanning BJ fibroblasts, H9 embryonic stem cells, reprogramming intermediates and "
  "established iPSC lines (Figure 6). The reprogramming-specific up-regulated score rose "
  "monotonically with progression through reprogramming, from -0.920 in somatic cells to "
  "-0.694 at day 1, -0.372 at day 6, and +0.189 in pluripotent samples and +0.453 in early "
  "passage iPSC lines. The combined reprogramming-specific score, taken as the up-regulated "
  "minus the down-regulated component, followed the same ordering, from -1.82 in somatic "
  "cells to +0.25 and +0.73 in the two pluripotent groups. The signature derived here "
  "therefore measures a real axis that generalises beyond the MSC system and beyond the "
  "Clariom S platform.")
P("This cohort cannot, however, test the specificity claim, and we state this explicitly. "
  "Separating pluripotent from somatic samples gave an area under the curve of 0.765 for the "
  "reprogramming-specific up-regulated score (Wilcoxon p = 0.045) and 0.778 for the "
  "culture-shared up-regulated score (p = 0.035). The culture-shared signature performs as "
  "well as the reprogramming-specific one because GSE242158, like every other public "
  "reprogramming cohort we could identify, contains no culture-matched somatic control: its "
  "fibroblasts were maintained in fibroblast medium and its iPSCs in pluripotency medium, so "
  "culture and identity are confounded there in exactly the way they are confounded in a "
  "conventional two-group design. The inability of the public literature to test this "
  "distinction is the reason the present dataset is informative.")

H("A replicated second reprogramming trajectory separates the two culture classes", 2)
P("GSE242158 contains one library per stage, so it cannot give within-stage error. We "
  "therefore repeated the projection in GSE310818, a reprogramming time course of two "
  "independent human donors, a BJ fibroblast line and a patient fibroblast line, sampled at "
  "the fibroblast state and at days 6, 16 and 24 of reprogramming and as established iPSC, "
  "with three biological replicates at every stage (30 libraries in total). Scores were "
  "computed on 14,029 genes retained after a detection filter, on log2 transcripts per "
  "million, with genes standardised across samples (Figure 6a).")
P("The reprogramming-specific up-regulated score rose from -1.09 (SD 0.04) in fibroblasts to "
  "-0.12 at day 6, -0.19 at day 16, +0.30 at day 24 and +1.09 (SD 0.11) in established iPSC, "
  "a difference of +2.18 between the endpoints (p = 6.9e-09) and a Spearman correlation with "
  "stage of +0.81 (p = 6.4e-08). The reprogramming-specific down-regulated score fell by "
  "2.31 over the same course (p = 5.3e-13). The culture-shared classes behaved the same way, "
  "as expected, since those genes respond to both perturbations.")
P("The informative result is the culture-specific class, which could not be tested in "
  "GSE242158 because that cohort does not report it. Its score did not track the trajectory "
  "at all: the Spearman correlation with stage was -0.196 for the up-regulated and +0.302 "
  "for the down-regulated component, neither significant (p = 0.3 and p = 0.1). The "
  "up-regulated component ended lower in established iPSC than it began in fibroblasts "
  "(-0.43, p = 0.009), moving in the direction opposite to the apparent reprogramming "
  "signature. Genes assigned to the culture-specific class on the basis of the MEM and hPL "
  "arrays alone therefore carry no reprogramming information in a cohort that has never seen "
  "those media, which is the specificity test the decomposition requires.")
P("The relative timing seen in the single-cell data was also reproduced in bulk. Rescaling "
  "each programme so that the fibroblast state is 0 and established iPSC is 1, the "
  "culture-shared programme ran ahead of the reprogramming-specific programme at the "
  "intermediate stages in both donors, by 0.13 of the course at day 16 in the BJ line and by "
  "0.16 at day 16 and 0.17 at day 24 in the patient line (Figure 6b). The two donors "
  "differed in how fast they progressed, the patient line stalling between day 6 and day 24 "
  "and completing only at the established-iPSC stage, but the ordering of the two programmes "
  "was the same in both.")

H("Five independent culture perturbations validate the decomposition", 2)
P("The external cohort above can test whether the reprogramming-specific signature tracks "
  "the somatic-to-pluripotent transition, but it cannot test the specificity claim, because "
  "it has no culture-matched control. That test requires the opposite experiment: cohorts in "
  "which the culture condition changes and nothing else does. We assembled five, spanning "
  "three mesenchymal tissues and four kinds of perturbation, none of which involves "
  "reprogramming at any point (Figure 7). GSE194298 comprises 20 bone marrow stromal cell "
  "samples from four donors under fetal bovine serum or human platelet lysate at two "
  "passages, with a matched DNA methylation arm in GSE194295. GSE341711 comprises 12 skin "
  "dermis stromal cell samples from six donors under platelet lysate or autologous serum. "
  "GSE291956 comprises 72 adipose stromal cell samples from three donors across eight serial "
  "passages with or without chronic interferon gamma.")
P("Changing the culture condition alone is a large transcriptional event in every cohort. "
  "The serum supplement swap changed 1,790 of 18,837 genes in bone marrow cells; chronic "
  "interferon gamma changed 1,722 of 12,577 in adipose cells; serial passage changed 605 and "
  "1,866 genes in the two cohorts that sampled it. The premise of this study, that the "
  "culture environment is a perturbation of a magnitude comparable to the one under "
  "investigation, is therefore not a theoretical concern.")
P("Across the three medium comparisons the decomposition behaved as it should. Taking the "
  "median enrichment over the genome-wide rate of change, the culture-specific up-regulated "
  "class was enriched 5.38-fold, culture-shared down-regulated 3.30-fold, culture-specific "
  "down-regulated 2.42-fold and culture-shared up-regulated 2.10-fold, whereas the "
  "reprogramming-specific up-regulated class was enriched 0.77-fold, that is, below the "
  "background rate. In the bone marrow cohort at passage 4 to 5 the figures were 34.0% of "
  "culture-shared down-regulated genes differentially expressed (3.57-fold, p = 1.9e-45) "
  "against 9.3% of reprogramming-specific up-regulated genes (0.98-fold, p = 0.60) on a "
  "background of 9.5%; in the skin cohort, 7.44-fold for culture-specific up-regulated genes "
  "(p = 2.0e-08) against 0.55-fold for reprogramming-specific up-regulated genes (p = 0.97). "
  "Absolute fold changes agreed: in the bone marrow medium contrast the median was 0.691 for "
  "culture-responsive classes against 0.372 for reprogramming-specific classes and 0.301 for "
  "unclassified genes (Wilcoxon p = 5.2e-42).")
P("The matched DNA methylation cohort gave a weaker but concordant signal. Of the promoters "
  "tested, 736 of 16,214 were differentially methylated between platelet lysate and serum. "
  "Culture-shared down-regulated genes were the only class clearly enriched (1.90-fold, "
  "p = 7.2e-04); the remaining classes sat between 1.2 and 1.4-fold. Promoter methylation "
  "therefore carries a modest echo of the culture effect, which is expected given that CpG "
  "island promoters are largely unmethylated in both states and most of the dynamic range "
  "lies at distal elements that this assay does not resolve well.")
NOTE("the sample annotation of GSE194295 is internally inconsistent: Sample_title and "
     "Sample_characteristics assign the serum and platelet lysate labels to opposite groups. "
     "We used the Sample_title assignment, because only that one gives the expected negative "
     "correlation between the promoter methylation change and the matched expression change "
     "in GSE194298 (rho = -0.072; the alternative gives +0.072). State this in the manuscript "
     "or contact the depositing authors.")
P("Two findings qualify the picture, and both matter. First, the reprogramming-specific "
  "down-regulated class was consistently and mildly enriched in the medium contrasts, with a "
  "median of 1.76-fold. These are largely matrix and adhesion genes, which do respond to "
  "substrate and medium; the separation is good but not absolute and we do not claim that it "
  "is.")
P("Second, and more seriously, serial passage behaves differently from a medium change. In "
  "the adipose cohort the reprogramming-specific up-regulated class was the most strongly "
  "enriched of all classes in the late-passage against early-passage contrast (2.08-fold, "
  "p = 3.3e-42), and in the bone marrow cohort it was enriched 1.70-fold. The direction is "
  "informative: 84.3% of the reprogramming-specific up-regulated genes that change with "
  "passage go down at late passage, with a class mean log2 fold change of -0.479. These "
  "genes are the DNA replication, nucleosome assembly and cell cycle module identified "
  "earlier, and they are high in rapidly dividing early-passage stromal cells as well as in "
  "hiPSCs. A substantial part of what the culture-matched control leaves behind as "
  "pluripotency-specific induction is therefore a proliferation signature, not a pluripotency "
  "signature. A culture-matched control at a single passage cannot remove this; controlling "
  "it requires matching proliferation rate, for example by including a rapidly dividing "
  "early-passage somatic arm. We regard this as the most important remaining limitation of "
  "the design.")
P("Finally, the direction of individual fold changes did not transfer between datasets, with "
  "rank correlations near zero. This is informative rather than discouraging: which genes "
  "respond to a culture change is reproducible, but how they respond depends on the specific "
  "media being compared and the tissue of origin. A published culture signature therefore "
  "cannot be regressed out of a new experiment. The control has to be run in the experiment "
  "itself, which is the practical recommendation of this study.")
P("One further test did not succeed, and we report it because it bears on how the "
  "decomposition should be used. We asked whether a composite pluripotency score built only "
  "from reprogramming-specific genes is more robust to a culture change than one built from "
  "the whole two-group signature. Calibrating both scores on GSE242158, where the somatic to "
  "pluripotent range is about 2 score units, and then applying them to GSE194298, the pure "
  "medium change moved the conventional score by 12.6% of that range (p = 0.43) and the "
  "decomposed score by 23.2% (p = 0.039); passage alone moved both by about 22%. The "
  "decomposition therefore improves which genes are called pluripotency-associated, but it "
  "does not by itself produce a composite score that resists culture perturbation, and we "
  "make no such claim.")

H("A proliferation-independent core retains the reprogramming signal", 2)
P("The serial passage result above raised the possibility that the reprogramming-specific "
  "up-regulated class is partly a proliferation signature, since pluripotent cells divide "
  "far faster than expanded stromal cells. We tested this directly in GSE60608, which "
  "compares an immortalised human bone marrow MSC line in exponential growth against the "
  "same line in serum-starvation-induced quiescence and after reactivation (Figure 9a). "
  "Proliferation does move these genes, but less than it moves the culture classes. Against "
  "a background differential-expression rate of 11.8%, the reprogramming-specific up-"
  "regulated class was enriched 1.31-fold (p = 1.9e-05) and the down-regulated class "
  "1.46-fold, while the culture-shared down-regulated class was enriched 2.65-fold, the "
  "culture-specific down-regulated class 2.24-fold and the two up-regulated culture classes "
  "1.86 and 1.89-fold. In a direct proliferation contrast the reprogramming-specific class "
  "is therefore the least proliferation-responsive of the classes that change, which argues "
  "that the serial passage enrichment reflects the senescence and secretory programme of "
  "late-passage stromal cells rather than cell cycle rate alone.")
P("We nonetheless defined a conservative proliferation-independent core by removing every "
  "gene called differentially expressed in the proliferation or reactivation contrasts of "
  "GSE60608, which left 1,186 of 1,549 up-regulated and 868 of 1,086 down-regulated "
  "reprogramming-specific genes. This core was then tested in two cohorts that did not "
  "define it (Figure 9b). In proliferating against seven-day contact-inhibited human dermal "
  "fibroblasts (GSE117444), the full class was enriched 1.77-fold (p = 1.9e-28) and the core "
  "was 1.09-fold and not significant (p = 0.14), so the core is proliferation-independent in "
  "a different cell type arrested by a different mechanism. In the serial passage contrast "
  "of GSE291956 the enrichment fell from 2.08-fold to 1.57-fold but did not disappear "
  "(p = 5.4e-10), consistent with late passage carrying more than a change in division rate; "
  "the reprogramming-specific down-regulated core fell to 0.76-fold, below background.")
P("Removing these genes did not weaken the reprogramming signal. In GSE310818 the core "
  "reproduced the full class almost exactly, from -1.06 in fibroblasts to +1.10 in "
  "established iPSC against -1.09 and +1.09 for the full class, with an identical Spearman "
  "correlation with stage of +0.809 (Figure 9c). The pluripotency-specific programme "
  "reported here is therefore not an artefact of proliferation rate, and the core gene list "
  "is provided for investigators who prefer the conservative definition.")

H("Promoter and enhancer methylation in bone marrow MSCs supports the classification", 2)
P("All of the evidence above is transcriptional. We therefore asked whether the classes "
  "differ epigenetically, using GSE139085, which profiles Illumina 450K methylation and "
  "Illumina expression on the same panel of human cell lines, including bone marrow MSCs "
  "(n = 3), two further somatic types, two iPSC series and human embryonic stem cells. This "
  "is the only public resource we found that provides a methylation comparison with bone "
  "marrow MSCs, the cell type of the present study, as the somatic comparator. Probes were "
  "assigned to genes through the platform manifest and averaged within gene, separately for "
  "promoter probes (TSS200, TSS1500, first exon and 5\u2032 UTR; 20,960 genes) and for probes "
  "annotated as enhancers (10,540 genes).")
P("Reprogramming to iPSC was accompanied by global de novo methylation in this cohort, with "
  "mean promoter beta rising from 0.310 in bone marrow MSCs to 0.385 in iPSC and mean "
  "enhancer beta from 0.571 to 0.699. Against that background the classes separated clearly "
  "(Figure 8b, c). Genes down-regulated in iPSC gained methylation faster than average "
  "(culture-shared down, mean promoter delta-beta +0.137; reprogramming-specific down, "
  "+0.136; against +0.077 for genes that do not change). Genes up-regulated in iPSC resisted "
  "it: the reprogramming-specific up-regulated class had a mean promoter delta-beta of "
  "+0.005 and the culture-specific up-regulated class -0.028, both far below the "
  "unchanged-gene background (Wilcoxon p = 3.6e-38 and p = 1.7e-10). The same pattern held "
  "at enhancers. Across all genes, promoter methylation change correlated negatively with "
  "the array log2 fold change, as expected (Spearman rho = -0.150, p = 2.4e-81), and the "
  "methylation change computed against embryonic stem cells rather than iPSC agreed closely "
  "with it (rho = +0.920 at promoters, +0.954 at enhancers), so the signal is a property of "
  "the pluripotent state and not of the reprogramming procedure.")
P("The expression arm of the same series provides a third platform and, importantly, the "
  "correct somatic cell type (Figure 8a). The reprogramming-specific up-regulated score "
  "separated iPSC from bone marrow MSCs by +0.69 (p = 3.5e-06) and the down-regulated score "
  "by -0.83 (p = 0.003). The culture-specific up-regulated score again moved the other way "
  "(-0.25, p = 0.015). Human embryonic stem cells, which were never reprogrammed, scored as "
  "high as the iPSC lines on the reprogramming-specific classes (+0.27 against +0.30), "
  "confirming that this class marks the pluripotent state itself rather than a residue of "
  "the reprogramming process.")
P("One caveat applies to the methylation arm as it applied to the expression cohorts. "
  "GSE139085 compares cell types maintained in their own media, so it too lacks a "
  "culture-matched control; it tests whether the classes differ epigenetically, not whether "
  "the assignment of individual genes is correct.")

H("Single-cell projection resolves the order in which the two programmes activate", 2)
P("To determine whether the two programmes are temporally as well as statistically separable, "
  "we projected the signatures onto GSE242423, a densely sampled single-cell time course of "
  "human fibroblast reprogramming comprising days 0, 2, 4, 6, 8, 10, 12 and 14 and an "
  "established iPSC line. After quality filtering, 139,178 cells were scored against "
  "expression-matched control gene sets.")
P("Both programmes activated progressively along the time course, but not in step "
  "(Figure 4d). Expressed on a scale where the day 0 mean is 0 and the established iPSC mean "
  "is 1, the culture-shared programme reached 0.551 at day 10 while the reprogramming-specific "
  "programme reached 0.395, a lead of 0.156 (95% confidence interval 0.153 to 0.158 by "
  "resampling of cells). The lead persisted at day 12 (0.685 against 0.579) and day 14 (0.906 "
  "against 0.831) and was small but consistent at earlier time points. The environmental "
  "programme is therefore engaged before the pluripotency programme, which is what would be "
  "expected if it reflects adaptation to the reprogramming medium rather than acquisition of "
  "identity.")
P("Cell-to-cell heterogeneity in the reprogramming-specific score increased from a standard "
  "deviation of 0.67 at day 0 to a maximum of 1.89 at day 12, and the distribution became "
  "visibly bimodal between days 10 and 14 before collapsing to 0.60 in the established iPSC "
  "line (Figure 4e). Day 12 is the point of maximal divergence between cells that will "
  "and will not complete reprogramming, and no bulk measurement can resolve it.")
P("Finally, the two programmes were strongly correlated across cells within every "
  "intermediate time point, with Spearman rho rising from 0.645 at day 0 to 0.933 at day 12, "
  "and then fell to 0.251 in the established iPSC line (Figure 4f). The culture and "
  "pluripotency programmes are coupled throughout the transition and decouple only once "
  "pluripotency is stably established. This explains why a two-group comparison of parental "
  "cells against finished iPSC lines cannot separate them, and why the culture-matched "
  "control is required.")
P("A two-dimensional embedding of 9,000 cells subsampled evenly across the nine time "
  "points makes the structure explicit (Figure 4a). Cells form a continuous trajectory from "
  "the day 0 fibroblast arm through the intermediate days to the established iPSC "
  "compartment. Projecting the two signatures onto the same embedding shows that both are "
  "graded along this trajectory (Figure 4b, 4c), with the culture-shared programme reaching "
  "high values slightly earlier along the path, consistent with the quantitative lead "
  "reported above.")
P("Finally, we asked whether the pluripotency-specific core behaves as a coherent module at "
  "single-cell resolution, which the 14 arrays are far too few to test. Correlating the 160 "
  "most strongly changed reprogramming-specific genes across the 9,000 cells gave a network "
  "of 72 connected genes and 544 edges above an absolute correlation of 0.25 (Figure 5). "
  "Louvain clustering recovered three modules. The first contains 24 up-regulated genes and "
  "one down-regulated gene and is led by DPPA4, L1TD1, EPCAM, SEMA6A, NANOG, DNMT3B and "
  "LIN28A: the epithelial and pluripotency module. The second and third are predominantly "
  "down-regulated, with 16 of 18 and 27 of 29 genes repressed, and are led by LGALS1, CD44, "
  "NR2F2, GLIPR1 and NT5E, and by FN1, COL3A1, TGFBI, COL12A1, PRRX1 and INHBA respectively: "
  "an adhesion and inflammation module and a collagen and matrix module. The separation of "
  "the mesenchymal programme into two distinct co-expression modules is visible only at "
  "single-cell resolution and suggests that matrix production and surface adhesion are "
  "dismantled as separable events rather than as one block.")
NOTE("POU5F1 clusters with the collagen module rather than with the pluripotency module in "
     "this network. GSE242423 uses an inducible OSKM cassette, so the POU5F1 signal there "
     "includes transgene transcripts and should not be interpreted as endogenous locus "
     "behaviour. Either keep this sentence or drop POU5F1 from the network entirely.")
NOTE("GSE242423 samples one library per time point, so the resampling intervals above "
     "describe cell-level sampling and not biological replication. This is stated in the "
     "Limitations section and should not be softened.")
d.add_page_break()

H("Signalling pathway activity separates cleanly, and one pathway is cancelled by the two-group design", 2)
P("To ask which signalling pathways respond to each step, we inferred pathway activity from "
  "footprint gene sets with PROGENy, scoring each array independently and then taking group "
  "means (Figure 3a). Fourteen pathways were scored. Ten were lower in hiPSCs than in baseline "
  "MSCs, led by androgen (-2.46 z), hypoxia (-2.43), JAK-STAT (-2.42), NF-kB (-2.39) and TNF-a "
  "(-2.38), all significant after correction. Two were higher: MAPK (+1.64) and estrogen "
  "(+1.50).")
P("Decomposing each pathway into its culture component and its pluripotency component "
  "separated them into three groups. Androgen, hypoxia and JAK-STAT responded roughly equally "
  "to both steps and are therefore partly environmental. NF-kB, TNF-a, VEGF and p53 were "
  "driven almost entirely by pluripotency, with culture components of -0.55, -0.55, -0.06 and "
  "-0.23 against pluripotency components of -1.84, -1.83, -2.02 and -1.57. Trail moved the "
  "other way, with a culture component of -1.44 against a pluripotency component of -0.52, "
  "and is essentially an environmental response.")
P("The most consequential result concerns WNT, TGF-beta and PI3K, which move in opposite "
  "directions at the two steps. WNT activity was -0.37 in baseline MSCs, rose to +1.03 under "
  "the alternative culture condition and fell to -1.10 in hiPSCs. The culture step therefore "
  "contributes +1.40 and the pluripotency step -2.13, and the two partially cancel: in the "
  "conventional MSC against hiPSC comparison WNT shows a total change of only -0.73 and does "
  "not reach significance (adjusted p = 0.074), despite a pluripotency effect that is among "
  "the largest in the dataset. TGF-beta behaves the same way, with +1.12 from culture and "
  "-2.36 from pluripotency, leaving a total of -1.24, and PI3K with +1.53 and -1.85 leaving "
  "-0.32. This is the inverse of the problem described above: the two-group design does not "
  "only inflate signals that are environmental, it can also suppress genuine pluripotency "
  "signals when the two components oppose one another. A pathway can be strongly regulated by "
  "reprogramming and still appear unchanged.")

H("Transcription factor activity assigns distinct regulators to the two steps", 2)
P("Transcription factor activity was inferred from DoRothEA regulons of confidence A to C by "
  "fitting a univariate linear model of the limma moderated t statistic on the regulon mode "
  "of regulation, the equivalent of the decoupleR univariate linear model method (Figure 3b). "
  "The analysis is modestly powered and only eight regulators reached an adjusted p below "
  "0.1 in either decomposed contrast; we report these and do not interpret the remainder.")
P("Two regulators were specific to the culture change: IRF4, with an activity score of +6.12 "
  "in the MEM against MSC contrast (adjusted p = 7.1e-06) against +1.21 in the "
  "culture-matched pluripotency contrast, and BACH1, with +5.39 (adjusted p = 6.7e-04) "
  "against -0.49. Both are stress- and inflammation-responsive regulators, consistent with "
  "the interleukin and platelet-granule pathways that dominate the culture-shared "
  "down-regulated class. Conversely, RFX5 was specific to pluripotency, with +6.04 in the "
  "culture-matched contrast (adjusted p = 7.3e-03) and -0.01 in the culture contrast. MYC "
  "(+3.28), NF-kB1 (+3.49) and HBP1 (-3.54) were also pluripotency-specific, whereas CREB1 "
  "and RXRA responded mainly to the culture change (+3.37 and +3.34) with little residual "
  "pluripotency component (+1.84 and -0.14). Notably, RXRA would appear as a strong "
  "reprogramming regulator in a two-group design (+3.43 for hiPSC against MSC) but is "
  "entirely explained by the culture change.")

H("Reactome pathway enrichment refines the gene-level picture", 2)
P("Reactome over-representation across 1,296 testable pathways (Figure 3c) recovered 216 "
  "significant pathways in the reprogramming-specific up-regulated class, 93 in the "
  "reprogramming-specific down-regulated class, 30 in the culture-shared down-regulated class "
  "and one each in the culture-shared and culture-specific up-regulated classes. The leading "
  "terms in the reprogramming-specific up-regulated class were DNA Replication (76 of 181 "
  "pathway genes, 5.2-fold, FDR = 6.1e-33), Cell Cycle Checkpoints (93 of 287, 4.0-fold, "
  "FDR = 2.8e-30) and Assembly of the ORC complex at the origin of replication (41 of 63, "
  "8.1-fold, FDR = 1.3e-27).")
P("Three further terms in that class, Meiotic recombination, DNA methylation and HCMV Late "
  "Events, require a caveat that we state explicitly because it is easily mistaken for "
  "biology. In Reactome these pathways are populated largely by the replication-dependent "
  "histone cluster: 79%, 97% and 83% respectively of the overlapping genes are histone genes. "
  "The 1,549 reprogramming-specific up-regulated genes include 45 histone genes. These terms "
  "therefore report the same nucleosome assembly signal already described and should not be "
  "read as evidence of meiotic, methylation or viral programmes.")
P("The reprogramming-specific down-regulated class was dominated by matrix biology: "
  "Extracellular matrix organization (57 of 297, 3.4-fold, FDR = 3.0e-13), Syndecan "
  "interactions (14 of 27, 9.2-fold, FDR = 1.9e-08), Non-integrin membrane-ECM interactions "
  "(19 of 59, 5.7-fold, FDR = 1.1e-07) and Collagen formation (21 of 89, 4.2-fold, "
  "FDR = 3.4e-06). The culture-shared down-regulated class was enriched for a partly "
  "overlapping but distinct set: ECM proteoglycans (14 of 76, 8.1-fold, FDR = 9.5e-07), "
  "Interleukin-4 and Interleukin-13 signaling (14 of 108, 5.7-fold, FDR = 6.6e-05), Signaling "
  "by Interleukins (27 of 467, 2.6-fold, FDR = 1.5e-03), Platelet degranulation (12 of 128, "
  "4.1-fold, FDR = 5.0e-03) and Response to elevated platelet cytosolic Ca2+ (12 of 133, "
  "4.0-fold, FDR = 6.4e-03). The appearance of two platelet granule pathways among the genes "
  "that respond to the culture change is an internal consistency check, since one of the "
  "alternative conditions is a platelet lysate supplement.")
d.add_page_break()

# ================= DISCUSSION =================
H("Discussion")
P("The central result of this study is methodological as much as biological: in a "
  "conventional comparison between parental MSCs and the hiPSC lines derived from them, "
  "roughly one gene in six of the differentially expressed set responds to the change of "
  "culture environment rather than to the acquisition of pluripotency, and the two effects "
  "are aligned rather than orthogonal (r = 0.52). Because the two-group design confounds "
  "them perfectly, no analysis of that design, however sophisticated, can recover the "
  "distinction. A culture-matched somatic control does recover it, and the control is "
  "inexpensive: it requires no additional donors, no additional reprogramming and no new "
  "assay, only that the parental cells be profiled under a second culture condition.")
P("Applying the control leaves a pluripotency-specific core that is strikingly coherent. "
  "Up-regulated genes converge on nucleosome assembly, protein-DNA complex assembly and DNA "
  "replication, while down-regulated genes converge on extracellular matrix organisation, "
  "cell-substrate adhesion and migration. At the level of individual genes this is a "
  "mesenchymal-to-epithelial transition, with ESRP1, MAL2, CDH1 and EPCAM induced and ZEB1, "
  "SNAI2, PRRX1, POSTN and LOX repressed, running in parallel with a chromatin assembly "
  "programme. The requirement for a mesenchymal-to-epithelial transition in fibroblast "
  "reprogramming is well established; what the culture-matched control adds is the "
  "demonstration that in a mesenchymal starting cell this transition is specific to "
  "pluripotency and is not a by-product of the medium change, and that it is tightly coupled "
  "to nucleosome assembly rather than being a separate adhesion phenotype.")
P("The reassignment of HMGA2 deserves particular comment because it inverts an interpretation "
  "that we ourselves previously favoured. HMGA2 has an extensive literature in mesenchymal "
  "stromal cell proliferation, expansion and senescence, and it is routinely reported as "
  "associated with reprogramming. In this dataset its response to the culture change exceeded "
  "its response to reprogramming, it was marginally lower in hiPSCs than in the "
  "culture-matched control, and its maximum across all 14 arrays fell in a non-pluripotent "
  "condition. A two-group design would have reported HMGA2 as a reprogramming gene. The same "
  "logic applies, more mildly, to IGF2BP1, IGF2BP3 and NNAT, each of which retains the "
  "majority of its apparent induction in the absence of pluripotency. These genes are not "
  "irrelevant; they are environmentally responsive, and attributing their behaviour to "
  "pluripotency misassigns the cause.")
P("The single-cell projection adds a temporal dimension that the bulk design cannot provide. "
  "The culture-shared programme activates ahead of the pluripotency programme, consistent "
  "with adaptation to the reprogramming medium preceding identity change; the two remain "
  "strongly coupled across cells throughout the transition, which is precisely why a "
  "comparison of endpoints cannot separate them; and they decouple only once pluripotency is "
  "stable. The peak of cell-to-cell heterogeneity at day 12 marks the point at which the "
  "population divides into cells that complete the transition and cells that do not.")
P("The pathway-level analysis exposes a second and less obvious failure mode of the "
  "two-group design. Where the culture step and the pluripotency step move a pathway in "
  "opposite directions, their contributions partially cancel, and a pathway that is strongly "
  "regulated by reprogramming can appear nearly unchanged. WNT is the clearest example here: "
  "a pluripotency component of -2.13 is masked by a culture component of +1.40, leaving a "
  "total of -0.73 that does not reach significance. TGF-beta and PI3K behave similarly. "
  "Attention to confounded designs usually focuses on false positives; this result shows that "
  "the same confound also generates false negatives, and that the false negatives fall on "
  "pathways, WNT and TGF-beta among them, that are central to the reprogramming literature.")
P("Transcription factor inference reinforces the same separation at the regulator level. "
  "IRF4 and BACH1 track the culture change, RFX5 and MYC track pluripotency, and RXRA, which "
  "would appear as a strong reprogramming regulator in a two-group comparison, is entirely "
  "accounted for by the culture change. We note that this analysis is modestly powered and we "
  "restrict interpretation to the eight regulators that survive correction.")
P("The strongest evidence that the decomposition is real comes from the cohorts in which "
  "only the culture condition changes. Across three mesenchymal tissues and three different media "
  "comparisons, the genes we called culture-responsive are two to five times more likely "
  "than chance to respond, while the genes we called reprogramming-specific respond at or "
  "below the background rate. Independent cohorts therefore validate the two halves of the "
  "claim from opposite directions: GSE242158 shows that the reprogramming-specific signature "
  "tracks the acquisition of pluripotency, and the five culture cohorts show that it does "
  "not respond to a change of culture environment. Neither kind of cohort alone could have "
  "tested both.")
P("The passage contrasts are the exception, and we think they identify the real remaining "
  "weakness of the culture-matched design rather than of the decomposition. Pluripotent "
  "cells divide far faster than expanded stromal cells, and the DNA replication and "
  "nucleosome assembly module that dominates the reprogramming-specific up-regulated class "
  "is as much a signature of rapid division as of pluripotency. A culture-matched control "
  "sampled at one passage does not control for this. The natural extension of the design is "
  "a proliferation-matched arm, for instance rapidly dividing early-passage somatic cells, "
  "and we recommend it alongside the culture-matched control. We were able to address this "
  "partly with public data. In a direct proliferation contrast in bone marrow MSCs the "
  "reprogramming-specific classes were the least affected of the classes that change, and a "
  "proliferation-independent core of 1,186 up-regulated and 868 down-regulated genes "
  "reproduced the reprogramming trajectory exactly while losing its enrichment in a "
  "contact-inhibition contrast. Proliferation therefore contributes to the class but does "
  "not account for it, and the residual passage enrichment is more consistent with the "
  "senescence programme of late-passage stromal cells than with division rate.")
P("More broadly, the external validation illustrates a gap in the public record. We scored "
  "the signature across the reprogramming cohorts available in the Gene Expression Omnibus "
  "and found none that includes a culture-matched somatic control. The axis itself validates "
  "in independent data, but the decomposition cannot be tested anywhere else, because the "
  "necessary arm has not been collected. We suggest that it should be, and that the cost of "
  "collecting it is trivial relative to the interpretive error it prevents.")

H("Limitations")
BUL("No functional experiment was performed. The classification is supported by internal "
    "consistency, by ten independent public cohorts and by a matched DNA methylation layer, "
    "but the assignment of any individual gene to the pluripotency-specific or the "
    "culture-responsive class is an inference from expression data and is not established by "
    "perturbation. Genes named here, including ESRP1, CDH1 and HMGA2, should be read as "
    "classified rather than as validated.")
BUL("Four donors contribute to each arm and the hPL condition is represented by two donors "
    "only. The study is adequately powered for the large effects reported here and is not "
    "powered to detect small ones.")
BUL("The consensus intra-donor correlation was -0.028, so the nominally paired design "
    "provided no variance reduction and the analysis is effectively unpaired. We make no "
    "claim of donor matching.")
BUL("Three MSC populations derive from lipoaspirate and one from bone marrow. Tissue of "
    "origin is therefore partially confounded with donor, although it is balanced across the "
    "four conditions.")
BUL("One array, MEM4, shows elevated pluripotency markers and may represent partial "
    "reprogramming or carry-over. Conclusions are unchanged by its exclusion, but the "
    "culture it derives from should be re-examined.")
BUL("The analysis is transcriptional. No functional experiment in this study tests whether "
    "the mesenchymal-to-epithelial and chromatin assembly programmes are necessary for "
    "reprogramming in this system.")
BUL("The external cohort GSE242158 validates the trajectory but cannot test the "
    "specificity decomposition, because it has no culture-matched control.")
BUL("GSE242423 provides one library per time point, so the single-cell confidence intervals "
    "reflect sampling of cells within a library and not biological replication. It also "
    "starts from fibroblasts rather than MSCs.")
BUL("Serial passage changes the reprogramming-specific up-regulated class more than any "
    "other class, so part of that class is a proliferation rather than a pluripotency "
    "signature. The design controls for culture but not for division rate.")
BUL("The decomposition improves gene-level specificity but does not yield a composite "
    "score that is more robust to culture perturbation than the conventional signature.")
BUL("The direction of individual culture fold changes does not transfer between "
    "datasets, so the gene classes identify which genes are culture-sensitive but not how "
    "they will respond to a different medium comparison.")
BUL("Transcription factor activity inference is based on 14 arrays and only eight "
    "regulators reach an adjusted p below 0.1. The inference is suggestive, not definitive.")
BUL("The culture-matched control isolates the environmental component of the particular "
    "culture change sampled here. It does not guarantee that every environmental difference "
    "between MSC and pluripotent culture is captured.")

H("Conclusions")
P("A culture-matched somatic control separates two transcriptional programmes that the "
  "standard two-group reprogramming design confounds. In human MSC to hiPSC reprogramming, "
  "15.8% of the apparent signature is attributable to the culture change, and the "
  "pluripotency-specific remainder is a coupled mesenchymal-to-epithelial transition and "
  "chromatin assembly programme. Genes including HMGA2, IGF2BP1 and IGF2BP3 are "
  "reclassified as culture responders. In an independent single-cell time course the "
  "environmental programme activates ahead of the pluripotency programme and the two decouple "
  "only once pluripotency is established. The confound acts in both directions: it inflates "
  "environmental signals and, where the two steps oppose one another as they do for WNT, "
  "TGF-beta and PI3K, it suppresses genuine ones. We recommend that a culture-matched somatic "
  "control be adopted as standard in reprogramming transcriptomics.")
d.add_page_break()

# ================= DECLARATIONS =================
H("Declarations")
LEAD("Ethics approval and consent to participate. ", "")
NOTE("insert the approval body, protocol number and consent statement for the MSC donors.")
LEAD("Consent for publication. ", "Not applicable.")
LEAD("Availability of data and materials. ",
 "The 14 raw CEL files, the RMA-normalised expression matrix of 19,287 genes by 14 samples, "
 "the full differential expression tables for all four contrasts, the gene classification "
 "table, the Gene Ontology enrichment results and the complete analysis code are available "
 "at the repository below. Publicly available data analysed in this study, all obtained "
 "from the Gene Expression Omnibus, are GSE242158, GSE310818 and GSE242423 (reprogramming "
 "trajectories), GSE194298, GSE341711 and GSE291956 (culture perturbations without "
 "reprogramming), GSE194295 and GSE139085 (DNA methylation), and GSE60608 and GSE117444 "
 "(proliferation controls).")
NOTE("deposit the CEL files in GEO before submission and insert the accession here. All 14 "
     "arrays must be deposited, including MEM and hPL. Reviewers compare the Methods against "
     "the deposited series, and a mismatch in sample count is a predictable desk-stage "
     "problem.")
LEAD("Competing interests. ", "The authors declare no competing interests.")
LEAD("Funding. ", "")
NOTE("insert funding sources and grant numbers.")
LEAD("Authors' contributions. ", "")
NOTE("insert contributions for the reframed study.")
LEAD("Acknowledgements. ", "")
d.add_page_break()

# ================= FIGURE LEGENDS =================
H("Figure legends")
FIGS = [
 ("Figure 1", "Figure1",
  "Study design and validity of the culture-matched control. (a) Principal component "
  "analysis of the 2,000 most variable genes across the 14 Clariom S arrays; PC1 accounts "
  "for 68.4% and PC2 for 15.7% of the variance. (b) Spearman correlation between arrays on "
  "the same genes, with hierarchical clustering. (c) Pluripotency score per array, the mean "
  "gene-wise z-score across POU5F1, NANOG, SOX2, LIN28A, DNMT3B, L1TD1, ZFP42 and SALL4; bars "
  "are group means. (d) RMA expression of selected markers. Core pluripotency genes are "
  "confined to the hiPSC lines, whereas IGF2BP1, IGF2BP3, NNAT and HMGA2 respond to the "
  "culture change alone. The single elevated MEM array in (c) and (d) is MEM4."),
 ("Figure 2", "Figure2",
  "Decomposition of the apparent reprogramming signature. (a) Log2 fold change for hiPSC "
  "against MSC plotted against log2 fold change for MEM against MSC, for all 19,287 genes, "
  "coloured by assigned class. The dashed diagonal marks equal response to the two "
  "perturbations. Across all genes r = 0.52. (b) Number of genes in each class. (c) Gene "
  "Ontology biological process terms over-represented in three classes, by hypergeometric "
  "test with Benjamini-Hochberg correction within class; bar length is fold enrichment and "
  "fill is the adjusted p value."),
 ("Figure 3", "Figure3",
  "Pathway and transcription factor activity decomposed into the two steps. (a) PROGENy "
  "signalling pathway activity, showing the culture component (MEM against MSC) and the "
  "pluripotency component (hiPSC against MEM); pathways are ordered by total change. WNT, "
  "TGF-beta and PI3K move in opposite directions at the two steps. (b) Transcription factor "
  "activity from DoRothEA regulons of confidence A to C, for the eight regulators reaching "
  "an adjusted p below 0.1 in either decomposed contrast. (c) Reactome pathways "
  "over-represented in three gene classes; point size is the number of class genes in the "
  "pathway and colour is fold enrichment."),
 ("Figure 4", "Figure4",
  "Single-cell projection onto the GSE242423 reprogramming time course. (a) Two-dimensional "
  "force-directed embedding of 9,000 cells subsampled evenly across the nine time points, "
  "built from a 15-nearest-neighbour graph on the first 30 principal components of 2,000 "
  "highly variable genes, coloured by day. (b, c) The same embedding coloured by the "
  "reprogramming-specific and culture-shared programme scores; colour is squished at the 2nd "
  "and 98th percentiles. (d) Mean programme activation across all 139,178 cells, rescaled so "
  "that day 0 is 0 and the established iPSC line is 1. (e) Distribution of the "
  "reprogramming-specific score per time point; white points are medians. (f) Spearman "
  "correlation between the two programmes across cells within each time point."),
 ("Figure 5", "R13_network",
  "Single-cell co-expression network of the pluripotency-specific core. The 160 most "
  "strongly changed reprogramming-specific genes were correlated across the 9,000 subsampled "
  "cells of GSE242423; 120 genes passed a 2% detection filter and 72 retained at least one "
  "edge above an absolute Pearson correlation of 0.25. Node size is weighted degree, colour "
  "is the direction of change in the array data, and the 22 most connected genes are "
  "labelled. Louvain clustering recovers three modules: a pluripotency module led by DPPA4, "
  "L1TD1, EPCAM, NANOG, DNMT3B and LIN28A, and two mesenchymal modules led by LGALS1, CD44 "
  "and NR2F2 and by FN1, COL3A1, TGFBI and PRRX1."),
 ("Figure 6", "Figure6",
  "Two independent bulk reprogramming trajectories. (a) Class scores across GSE310818, a "
  "time course of two donors sampled at the fibroblast state, days 6, 16 and 24 of "
  "reprogramming and as established iPSC, with three replicates per stage; points are means "
  "and bars are standard errors. The reprogramming-specific and culture-shared classes rise "
  "with the trajectory while the culture-specific class does not and ends below its "
  "starting value. (b) Lead of the culture-shared programme over the reprogramming-specific "
  "programme, after rescaling each so that the fibroblast state is 0 and established iPSC is "
  "1, in each donor. (c) Class scores across the 47 samples of GSE242158, grouped by "
  "reprogramming stage; the culture-shared score separates the groups as well as the "
  "reprogramming-specific score because this cohort contains no culture-matched control."),
 ("Figure 7", "Figure7",
  "The decomposition tested in five independent culture perturbations, none involving "
  "reprogramming: platelet lysate against serum in bone marrow stromal cells (GSE194298), "
  "autologous serum against platelet lysate in skin stromal cells (GSE341711), chronic "
  "interferon gamma in adipose stromal cells (GSE291956), serial passage in two of those "
  "cohorts, and the matched promoter DNA methylation arm of the bone marrow cohort "
  "(GSE194295). Bars show enrichment of each gene class over the genome-wide rate of "
  "differential change in that contrast; the dashed line is the genome-wide rate and "
  "asterisks mark hypergeometric p values below 0.05, 1e-04 and 1e-10. Culture-responsive "
  "classes are enriched in every medium comparison while the reprogramming-specific "
  "up-regulated class sits at or below background; the two passage contrasts are the "
  "exception and are discussed in the text."),
 ("Figure 8", "Figure8",
  "Expression and DNA methylation in bone marrow MSCs (GSE139085). (a) Class scores across "
  "the expression arm, which includes bone marrow MSCs, two further somatic types, two iPSC "
  "series and human embryonic stem cells. The reprogramming-specific class separates "
  "pluripotent from somatic samples and scores as high in embryonic stem cells, which were "
  "never reprogrammed, as in iPSC; the culture-specific class moves in the opposite "
  "direction. (b, c) Change in promoter and enhancer methylation between iPSC and bone "
  "marrow MSCs, by gene class; the dashed line is the mean of genes that do not change, "
  "against a background of global de novo methylation. Genes up-regulated in iPSC resist "
  "that wave and genes down-regulated in iPSC gain methylation faster than average."),
 ("Figure 9", "Figure9",
  "Proliferation is not the explanation. (a) Enrichment of each gene class among genes "
  "differentially expressed between proliferating and quiescent human bone marrow MSCs "
  "(GSE60608); the dashed line is the genome-wide rate and asterisks mark p below 0.05, 1e-04 "
  "and 1e-10. The reprogramming-specific classes are the least proliferation-responsive of "
  "the classes that change. (b) Enrichment of the reprogramming-specific up-regulated class "
  "before and after removing proliferation-responsive genes, in two cohorts that did not "
  "define the core. (c) Class scores along the GSE310818 trajectory for the full class and "
  "for the proliferation-independent core."),
]
SUPP = [
 ("Supplementary Figure 1", "R3_culture_vs_reprogramming",
  "Fold-change scatter with selected genes labelled, as in Figure 2a without class colouring."),
 ("Supplementary Figure 2", "R6_GO_by_class",
  "Gene Ontology enrichment across all six classes."),
 ("Supplementary Figure 3", "R12_sc_embedding",
  "Single-cell embedding at larger scale, including the difference between the two programme "
  "scores per cell."),
 ("Supplementary Figure 4", "R8b_sc_violin",
  "Reprogramming-specific score per cell at each time point, at larger scale."),
]
for name, _f, cap in FIGS + SUPP:
    p = d.add_paragraph(); a = p.add_run(name + ". "); a.bold = True; p.add_run(cap)
d.add_page_break()

# ================= FIGURES =================
import os
from docx.shared import Mm
H("Figures")
for name, f, _c in FIGS + SUPP:
    path = "/mnt/project-files/analysis/figures/%s.png" % f
    if not os.path.exists(path): continue
    pp = d.add_paragraph(); pp.alignment = C
    pp.add_run().add_picture(path, width=Mm(165))
    q = d.add_paragraph(); q.alignment = C
    r = q.add_run(name); r.bold = True; r.font.size = Pt(9)

d.save("/mnt/project-files/manuscript/MSC-hiPSC_manuscript_v2.docx")
print("saved")
