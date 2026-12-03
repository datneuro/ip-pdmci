# A. Packages and paths ----
suppressPackageStartupMessages({
  library(readxl)
  library(limma)
  library(edgeR)
})

args <- commandArgs(FALSE)
file_arg <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
SCRIPTS <- if (length(file_arg) > 0) dirname(normalizePath(file_arg)) else getwd()
VERSION <- dirname(SCRIPTS)
PROJECT <- dirname(VERSION)
DB <- file.path(PROJECT, "DATABASE_ALL")
MASTER <- file.path(DB, "IP-Master_v3_2026-11-10.xlsx")
# snRNA input: donor x cell-type pseudobulk written by 04a_snrna_preprocess.py (pseudobulk step).
SNPB <- file.path(VERSION, "output", "snRNA_rebuild", "pseudobulk_independent")
COUNTS <- file.path(SNPB, "counts_harmony.tsv.gz")
META <- file.path(SNPB, "meta_harmony.tsv")
TAB <- file.path(VERSION, "output", "tables")
# Optional overrides of the input/output locations
if (nzchar(Sys.getenv("SN_COUNTS"))) COUNTS <- Sys.getenv("SN_COUNTS")
if (nzchar(Sys.getenv("SN_META"))) META <- Sys.getenv("SN_META")
if (nzchar(Sys.getenv("SN_TAB"))) TAB <- Sys.getenv("SN_TAB")
dir.create(TAB, recursive = TRUE, showWarnings = FALSE)

# B. Data ----
cnt <- as.matrix(read.delim(COUNTS, row.names = 1, check.names = FALSE))
rs <- function(s) as.data.frame(read_excel(MASTER, sheet = s, guess_max = 1e5))
me <- read.delim(META, check.names = FALSE)
dn <- rs("SN_DONORS")
me <- me[match(colnames(cnt), me$sample), ]
for (v in c("sex", "AoD", "PMI")) me[[v]] <- dn[[v]][match(me$donor, dn$donor)]
me$age <- me$AoD

GROUPS <- c("Control", "PD", "DLB", "PDD")
IPG <- c("PSMB8", "PSMB9", "PSMB10")
CG <- c("PSMB5", "PSMB6", "PSMB7")
CTS <- c("Excitatory neuron", "Inhibitory neuron", "Astrocyte", "Microglia", "Oligodendrocyte", "OPC", "Endothelial")
CONTRASTS <- list(c("Control", "PDD"), c("PD", "PDD"), c("Control", "PD"))

# C. Fit per cell type ----
fit_ct <- function(ct) {
  MM <- me[me$celltype == ct & me$n_cells >= 20, ]
  MM$grp <- factor(MM$group, levels = GROUPS)
  Yall <- cnt[, MM$sample]
  # the six pre-specified proteasome subunit genes are always retained
  keep <- filterByExpr(DGEList(Yall), model.matrix(~grp + sex, MM)) | rownames(Yall) %in% c(IPG, CG)
  Y0 <- Yall[keep, ]
  nf <- calcNormFactors(DGEList(Y0), "TMM")$samples
  agg <- rbind(IP_index = colSums(Yall[IPG, ]), Constitutive_index = colSums(Yall[CG, ]))

  res <- list()
  gw <- list()
  for (cn in CONTRASTS) {
    k <- which(MM$grp %in% cn)
    s <- droplevels(MM[k, ])
    s$imp <- as.integer(s$grp == cn[2])
    Y <- rbind(Y0[, k], agg[, k, drop = FALSE])
    d <- suppressWarnings(DGEList(Y, lib.size = nf$lib.size[k], norm.factors = nf$norm.factors[k]))
    des <- model.matrix(~imp + sex + age + PMI, s)
    v <- voomWithQualityWeights(d, des, plot = FALSE)
    tt <- topTable(eBayes(lmFit(v, des), robust = TRUE), coef = "imp", number = Inf, sort.by = "none", confint = TRUE)
    tt$fdr_transcriptome <- p.adjust(tt$P.Value, "BH")
    lab <- paste(cn[2], "vs", cn[1])

    feats <- intersect(c("IP_index", "Constitutive_index", IPG, CG), rownames(tt))
    res[[lab]] <- data.frame(
      celltype = ct, contrast = lab, feature = feats,
      tt[feats, c("logFC", "CI.L", "CI.R", "P.Value", "fdr_transcriptome")],
      n_donors = nrow(s), n_features = nrow(tt), row.names = NULL
    )
    if (ct == "Excitatory neuron" && cn[2] == "PDD") {
      gw[[lab]] <- data.frame(contrast = lab, feature = rownames(tt), tt[, c("logFC", "P.Value", "fdr_transcriptome")])
    }
  }
  list(res = do.call(rbind, res), gw = do.call(rbind, gw))
}

L <- lapply(CTS, fit_ct)
R <- do.call(rbind, lapply(L, `[[`, "res"))

# FDR across the 14 pre-specified cell-type comparisons (IP index; PDD vs HC, PDD vs PD)
k <- R$feature == "IP_index" & R$contrast %in% c("PDD vs Control", "PDD vs PD")
R$fdr_celltypes <- NA_real_
R$fdr_celltypes[k] <- p.adjust(R$P.Value[k], "BH")

write.table(R, file.path(TAB, "04b_celltype_index.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(L[[1]]$gw, file.path(TAB, "04b_excitatory_genomewide.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

writeLines(c(format(Sys.time()), capture.output(sessionInfo())), file.path(TAB, "04b_snrna_celltypes_done.txt"))
message("04b done: ", TAB)
