# Sensitivity analyses for GSE223924 (healthy vs periodontitis gingiva; peri-implantitis excluded)
# Assembled on 2026-12-12 from code that was run interactively. These analyses were done AFTER the main
# pre-specified result (analysis_GSE223924_CTSS.R, limma-voom) had been seen. The main analysis is unchanged.
# Prerequisite: geo_data/GSE223924/GSE223924_raw_count.csv.gz (downloaded by analysis_GSE223924_CTSS.R).
# NOTE: not re-run end to end after assembly; run it block by block the first time.

suppressPackageStartupMessages({ library(GEOquery); library(limma); library(edgeR) })
dir.create("figures", showWarnings = FALSE)

gse <- getGEO("GSE223924", GSEMatrix = TRUE, getGPL = FALSE); p <- pData(gse[[1]])
xx  <- read.csv(gzfile("geo_data/GSE223924/GSE223924_raw_count.csv.gz"), check.names = FALSE)
cnt <- rowsum(as.matrix(xx[, -1]), group = xx[[1]])
p$sample <- sub(".*\\[(.*)\\]\\s*$", "\\1", p$title)
st   <- p$`subject status:ch1`[match(colnames(cnt), p$sample)]
keep <- st %in% c("Healthy control", "Periodontitis")
cn   <- cnt[, keep]
grp  <- factor(ifelse(st[keep] == "Periodontitis", "Perio", "Healthy"), levels = c("Healthy", "Perio"))
genes <- c("CTSS", "MMP12", "MMP13")

## 1. Raw counts, library size and CPM per sample --------------------------------------------
y <- calcNormFactors(DGEList(cn))
tab <- data.frame(sample = colnames(cn), group = grp,
                  lib_M = round(y$samples$lib.size / 1e6, 1),
                  round(t(cn[genes, ])), round(t(cpm(y)[genes, ]), 1))
print(tab[order(tab$group), ], row.names = FALSE)
write.csv(tab, "figures/GSE223924_per_sample_counts_cpm.csv", row.names = FALSE)
print(wilcox.test(tab$lib_M ~ tab$group, exact = FALSE)$p.value)   # library size vs group

## 2. Leave-one-out (each of the 20 samples removed once) -------------------------------------
lfc <- function(m, g) {
  d <- model.matrix(~ g); yy <- DGEList(m); yy <- yy[filterByExpr(yy, d), , keep.lib.sizes = FALSE]
  yy <- calcNormFactors(yy); fit <- eBayes(lmFit(voom(yy, d), d))
  topTable(fit, coef = 2, number = Inf)[genes, c("logFC", "P.Value")]
}
loo <- do.call(rbind, lapply(seq_len(ncol(cn)), function(i)
  data.frame(dropped = colnames(cn)[i], gene = genes, lfc(cn[, -i], droplevels(grp[-i])))))
print(aggregate(logFC ~ gene, loo, range)); print(aggregate(P.Value ~ gene, loo, max))
write.csv(loo, "figures/GSE223924_leave_one_out.csv", row.names = FALSE)

## 3. Alternative method: edgeR quasi-likelihood ------------------------------------------------
d <- model.matrix(~ grp); yq <- DGEList(cn); yq <- yq[filterByExpr(yq, d), , keep.lib.sizes = FALSE]
yq <- calcNormFactors(yq); fq <- glmQLFit(estimateDisp(yq, d), d)
print(topTags(glmQLFTest(fq, coef = 2), n = Inf)$table[genes, c("logFC", "PValue")])

## 4. Per-sample expression plot (log2(CPM + 1)) -----------------------------------------------
png("figures/GSE223924_perSample_log2CPM1.png", 1800, 700, res = 200)
par(mfrow = c(1, 3)); lc <- log2(cpm(y) + 1)
for (g in genes) stripchart(lc[g, ] ~ grp, vertical = TRUE, method = "jitter", pch = 16, main = g, ylab = "log2(CPM + 1)")
dev.off()

## 5. Enrichment test check (matrisome among significant genes in GSE10334) --------------------
print(fisher.test(matrix(c(101, 854, 829, 19041), 2)))

sessionInfo()
