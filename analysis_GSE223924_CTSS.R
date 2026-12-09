# Confirmatory analysis of CTSS in GSE223924 (pre-specified hypothesis)
library(GEOquery); library(limma); library(edgeR)

# metadata
gse <- getGEO("GSE223924", GSEMatrix = TRUE, getGPL = FALSE)
p <- pData(gse[[1]])

# raw counts (supplementary file)
options(timeout = 600)
dir.create("geo_data/GSE223924", recursive = TRUE, showWarnings = FALSE)
u <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE223nnn/GSE223924/suppl/GSE223924_raw_count.csv.gz"
f <- "geo_data/GSE223924/GSE223924_raw_count.csv.gz"
if (!file.exists(f)) download.file(u, f, mode = "wb")
xx <- read.csv(gzfile(f), check.names = FALSE)

# count matrix and sample-group matching
cnt <- rowsum(as.matrix(xx[, -1]), group = xx[[1]])
p$sample <- sub(".*\\[(.*)\\]\\s*$", "\\1", p$title)
stopifnot(all(colnames(cnt) %in% p$sample))
grp_raw <- p$`subject status:ch1`[match(colnames(cnt), p$sample)]

# periodontitis vs healthy; peri-implantitis excluded
keep <- grp_raw %in% c("Healthy control", "Periodontitis")
grp  <- factor(ifelse(grp_raw[keep] == "Periodontitis", "Perio", "Healthy"),
               levels = c("Healthy", "Perio"))

# limma-voom
y <- DGEList(counts = cnt[, keep])
design <- model.matrix(~ grp)
y <- y[filterByExpr(y, design), , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)
v   <- voom(y, design, plot = FALSE)
fit <- eBayes(lmFit(v, design))
res <- topTable(fit, coef = "grpPerio", number = Inf, confint = TRUE, sort.by = "none")

# pre-specified hypothesis: CTSS
print(res["CTSS", ])

dir.create("figures", showWarnings = FALSE)
write.csv(res, "figures/GSE223924_limma_voom_all_genes.csv")
png("figures/GSE223924_MDS.png", 900, 700)
plotMDS(v, col = as.integer(grp) + 1, labels = colnames(v)); dev.off()

# exploratory only (not pre-specified)
print(res[intersect(c("MMP12", "MMP13"), rownames(res)), ])