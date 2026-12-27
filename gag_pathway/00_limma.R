# Differential expression for the 14 Clariom S arrays and the gene classes used by the later scripts.
# Input: RMA expression matrix (gene symbols x 14 arrays). Output: work/limma_contrasts.csv, work/limma_classes.csv
library(limma)
x <- as.matrix(read.csv(gzfile("inputs/expression_matrix_rma_symbols.csv.gz"), row.names = 1, check.names = FALSE))
group <- ifelse(grepl("IPSC", colnames(x)), "iPSC", sub("[0-9-].*", "", colnames(x)))
group <- factor(group, levels = c("MSC", "MEM", "hPL", "iPSC"))
print(table(group))
design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)
cm <- makeContrasts(iPSC_vs_MSC = iPSC - MSC, MEM_vs_MSC = MEM - MSC, hPL_vs_MSC = hPL - MSC,
                    iPSC_vs_MEM = iPSC - MEM, levels = design)
# Donor (3, 4, 5, 7) as a random block. The estimated correlation is close to zero.
donor <- sub("^[^0-9]*([0-9]).*", "\\1", colnames(x))
dc <- duplicateCorrelation(x, design, block = donor)
cat("donor correlation", dc$consensus.correlation, "\n")
fit <- eBayes(contrasts.fit(lmFit(x, design, block = donor, correlation = dc$consensus.correlation), cm), trend = TRUE, robust = TRUE)
tables <- lapply(colnames(cm), function(k) {
  t <- topTable(fit, coef = k, number = Inf, sort.by = "none")
  data.frame(t, gene = rownames(x), contrast = k)
})
names(tables) <- colnames(cm)
write.csv(do.call(rbind, tables), "work/limma_contrasts.csv", row.names = FALSE)

call <- function(t) sign(t$logFC) * (t$adj.P.Val < 0.05 & abs(t$logFC) > 1)
i <- call(tables$iPSC_vs_MSC); m <- call(tables$MEM_vs_MSC); im <- call(tables$iPSC_vs_MEM)
class <- rep("not DE", nrow(x))
class[i != 0 & im != 0 & m == 0] <- "reprogramming-specific"
write.csv(data.frame(gene = rownames(x), class = class, direction = i), "work/limma_classes.csv", row.names = FALSE)
print(table(class, i))
