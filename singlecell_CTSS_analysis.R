# Single-cell analysis of CTSS in the integrated gingival atlas (CELLxGENE h5ad)
# Assembled on 2026-12-12 from code that was run interactively (2026-12-10 to 2026-12-12).
# Descriptive and hypothesis-generating; see plan_singlecell_CTSS_addendum*.txt in this repository.
# Run in a FRESH R session. The raw-count step needs about 8-10 GB of free RAM.
# NOTE: the whole file was not re-run end to end after assembly; run it block by block the first time.

suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(edgeR); library(limma)
  library(GEOquery); library(ggplot2); library(dplyr)
})

f <- "C:/Users/PAVILION PLUS/Downloads/36dc2cf2-c46e-40f9-a764-78ca40485490.h5ad"  # edit path
g <- "ENSG00000163131"                                                              # CTSS (Ensembl)
dir.create("figures", showWarnings = FALSE)

## 1. Metadata and normalised CTSS expression ------------------------------------------------
obj <- schard::h5ad2seurat(f)                      # 35369 genes x 105918 cells
md  <- obj@meta.data
yn  <- tryCatch(GetAssayData(obj, layer = "data"), error = function(e) GetAssayData(obj, slot = "data"))
md$ctss <- as.numeric(yn[g, ])                     # log(1 + CP10K)
md$lin  <- expm1(md$ctss)
rm(obj, yn); gc()

## 2. Patient identifiers for GSE164241 (Williams et al.) --------------------------------------
# Atlas "donor_id" is the GEO sample id. Samples with a letter suffix (PD161/PD161b; PD164/PD164b/PD164c)
# have identical sex and age in Table S1 of the source paper and are treated as one patient.
gse <- getGEO("GSE164241", GSEMatrix = TRUE, getGPL = FALSE)
pd  <- do.call(rbind, lapply(gse, function(s) data.frame(geo = s$geo_accession, title = s$title)))
tt  <- setNames(pd$title, pd$geo)
md$gsm     <- sub(".*_(GSM[0-9]+)$", "\\1", md$donor_id)
md$patient <- ifelse(md$GSE == "164241", sub("[a-z]$", "", tt[md$gsm]), md$donor_id)
saveRDS(md, "atlas_metadata_with_patient.rds")

## 3. Descriptive: where is CTSS expressed? ----------------------------------------------------
sub0 <- md[md$disease %in% c("normal", "periodontitis"), ]
res_desc <- do.call(rbind, lapply(split(sub0, sub0$cell_type), function(z)
  data.frame(cell_type = z$cell_type[1], n_cells = nrow(z),
             pct_expressing = round(100 * mean(z$ctss > 0), 1), mean_expr = round(mean(z$ctss), 3))))
print(res_desc[order(-res_desc$pct_expressing), ], row.names = FALSE)
write.csv(res_desc, "figures/singlecell_CTSS_by_celltype_descriptive.csv", row.names = FALSE)

share <- sort(tapply(sub0$lin, sub0$cell_type, sum) / sum(sub0$lin), decreasing = TRUE)
print(round(100 * share, 1))     # share of total CTSS expression per cell type (pooled cells; descriptive only)

## 3b. Dot plot (two studies used for pseudobulk) ---------------------------------------------
sub2 <- md[md$disease %in% c("normal", "periodontitis") & md$GSE %in% c("164241", "152042"), ]
sm <- sub2 %>% group_by(cell_type, disease) %>%
  summarise(n = n(), pct = 100 * mean(ctss > 0), mean_expr = mean(ctss), .groups = "drop") %>% filter(n >= 50)
ord <- sm %>% group_by(cell_type) %>% summarise(m = mean(pct)) %>% arrange(m) %>% pull(cell_type)
sm$cell_type <- factor(sm$cell_type, levels = ord)
p1 <- ggplot(sm, aes(disease, cell_type, size = pct, colour = mean_expr)) + geom_point() +
  scale_size(range = c(1, 8), name = "% cells expressing") +
  scale_colour_viridis_c(name = "mean log(1+CP10K)") +
  labs(x = NULL, y = NULL, title = "CTSS expression by cell type") + theme_bw(base_size = 11)
ggsave("figures/Fig_CTSS_dotplot.png", p1, width = 7, height = 7, dpi = 300)

## 4. Raw counts (separate read to save memory) ------------------------------------------------
obj_raw <- schard::h5ad2seurat(f, use.raw = TRUE, load.obsm = FALSE)
cnt <- tryCatch(GetAssayData(obj_raw, layer = "counts"), error = function(e) GetAssayData(obj_raw, slot = "counts"))
rm(obj_raw); gc()
stopifnot(identical(colnames(cnt), rownames(md)), all(cnt@x[1:1000] == round(cnt@x[1:1000])))

## 5. Pseudobulk builder (unit_col = "patient" is the main analysis; "donor_id" = originally planned sample level)
build_pb <- function(unit_col) {
  keep <- md$disease %in% c("normal", "periodontitis") & md$GSE %in% c("164241", "152042")
  m2   <- md[keep, ]; cn <- cnt[, rownames(m2)]
  key  <- paste(m2[[unit_col]], m2$cell_type, sep = "||"); fk <- factor(key)
  M    <- sparseMatrix(i = seq_along(fk), j = as.integer(fk), x = 1, dims = c(length(fk), nlevels(fk)),
                       dimnames = list(rownames(m2), levels(fk)))
  pb   <- cn %*% M
  info <- unique(data.frame(key = key, donor = m2[[unit_col]], cell_type = m2$cell_type,
                            disease = m2$disease, study = m2$GSE))
  info$n_cells <- as.integer(table(key)[info$key]); rownames(info) <- info$key
  list(pb = pb, info = info[colnames(pb), ])
}

run_pb <- function(pb, info) {
  elig  <- sapply(split(info, info$cell_type), function(z) { z <- z[z$n_cells >= 10, ]
           all(table(factor(z$disease, levels = c("normal", "periodontitis"))) >= 3) })
  types <- names(elig)[elig]
  res <- do.call(rbind, lapply(types, function(ct) {
    z <- info[info$cell_type == ct & info$n_cells >= 10, ]
    z$disease <- factor(z$disease, levels = c("normal", "periodontitis")); z$study <- droplevels(factor(z$study))
    des <- if (nlevels(z$study) > 1) model.matrix(~ disease + study, z) else model.matrix(~ disease, z)
    if (ncol(des) > 2 && qr(des)$rank < ncol(des)) des <- model.matrix(~ disease, z)
    y <- DGEList(counts = as.matrix(pb[, rownames(z)])); k <- filterByExpr(y, des)
    out <- data.frame(cell_type = ct, n_normal = sum(z$disease == "normal"), n_perio = sum(z$disease == "periodontitis"),
                      logFC = NA, CI.L = NA, CI.R = NA, P.Value = NA)
    if (!g %in% rownames(y)[k]) return(out)
    y <- calcNormFactors(y[k, , keep.lib.sizes = FALSE]); fit <- eBayes(lmFit(voom(y, des), des))
    tt <- topTable(fit, coef = "diseaseperiodontitis", number = Inf, confint = TRUE)[g, ]
    out[, c("logFC", "CI.L", "CI.R", "P.Value")] <- tt[, c("logFC", "CI.L", "CI.R", "P.Value")]; out }))
  res$adj.P.BH <- p.adjust(res$P.Value, "BH"); res[order(res$P.Value), ]
}

pbp <- build_pb("patient")          # main analysis: patient level (15 normal, 7 periodontitis)
pbs <- build_pb("donor_id")         # originally planned: sample level (not independent; reported for transparency)
res_patient <- run_pb(pbp$pb, pbp$info); print(res_patient, row.names = FALSE)
res_sample  <- run_pb(pbs$pb, pbs$info); print(res_sample,  row.names = FALSE)
write.csv(res_patient, "figures/singlecell_CTSS_pseudobulk_patient_level.csv", row.names = FALSE)
write.csv(res_sample,  "figures/singlecell_CTSS_pseudobulk_sample_level.csv",  row.names = FALSE)

## 6. Forest plot (patient level) --------------------------------------------------------------
r <- res_patient[!is.na(res_patient$logFC), ]
r$cell_type <- factor(r$cell_type, levels = r$cell_type[order(r$logFC)])
r$grp <- ifelse(r$P.Value < 0.05, "nominal P < 0.05", "n.s.")
p2 <- ggplot(r, aes(logFC, cell_type, colour = grp)) + geom_vline(xintercept = 0, linetype = "dashed") +
  geom_linerange(aes(xmin = CI.L, xmax = CI.R)) + geom_point(size = 2.5) +
  scale_colour_manual(values = c("nominal P < 0.05" = "#E67E22", "n.s." = "grey40"), name = NULL) +
  labs(x = "CTSS log2FC (periodontitis vs normal), patient-level pseudobulk", y = NULL) + theme_bw(base_size = 11)
ggsave("figures/Fig_CTSS_forest_patient.png", p2, width = 7, height = 6, dpi = 300)

## 7. Cell-type composition in GSE164241 at patient level (exploratory, uncorrected) ------------
w  <- md[md$GSE == "164241" & md$disease %in% c("normal", "periodontitis"), ]
pr <- prop.table(table(w$patient, w$cell_type), 1) * 100
dz <- unique(w[, c("patient", "disease")]); dz <- dz[match(rownames(pr), dz$patient), ]
print(table(dz$disease))
cts <- c("neutrophil", "plasma cell", "macrophage", "conventional dendritic cell")
for (ct in cts) cat(ct, ": Wilcoxon P =", signif(wilcox.test(pr[, ct] ~ dz$disease, exact = FALSE)$p.value, 3), "\n")
print(round(sapply(cts, function(ct) tapply(pr[, ct], dz$disease, median)), 2))
comp <- do.call(rbind, lapply(cts, function(ct)
  data.frame(cell_type = ct, patient = rownames(pr), pct = as.numeric(pr[, ct]), disease = dz$disease)))
p3 <- ggplot(comp, aes(disease, pct)) + geom_boxplot(outlier.shape = NA) + geom_jitter(width = 0.12, height = 0) +
  facet_wrap(~cell_type, scales = "free_y") + labs(x = NULL, y = "% of cells per patient (GSE164241)") + theme_bw(base_size = 11)
ggsave("figures/Fig_celltype_proportions_patient.png", p3, width = 7, height = 5, dpi = 300)

sessionInfo()
