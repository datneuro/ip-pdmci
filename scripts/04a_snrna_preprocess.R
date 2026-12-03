# A. Packages and config ----
suppressPackageStartupMessages({ library(SoupX); library(Matrix); library(Seurat) })
a <- commandArgs(trailingOnly = TRUE)
RAW_DIR <- a[1]; CLUST_TSV <- a[2]; OUT_DIR <- a[3]
wk <- if (length(a) >= 5) as.integer(a[4:5]) else c(0L, 1L)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
clu_all <- read.delim(CLUST_TSV, stringsAsFactors = FALSE)
gsms <- sort(unique(clu_all$gsm))
gsms <- gsms[(seq_along(gsms) - 1) %% wk[2] == wk[1]]
for (gsm in gsms) {
  od <- file.path(OUT_DIR, gsm)
  if (file.exists(file.path(od, "matrix.mtx.gz"))) next
  mdir <- list.dirs(file.path(RAW_DIR, gsm), recursive = TRUE)
  mdir <- mdir[file.exists(file.path(mdir, "matrix.mtx.gz"))][1]
  tod <- Read10X(mdir)
  clu <- clu_all[clu_all$gsm == gsm, ]
  bc <- sub("^.*_", "", clu$cell)
  keep <- bc %in% colnames(tod); clu <- clu[keep, ]; bc <- bc[keep]
  toc <- tod[, bc, drop = FALSE]
  sc <- SoupChannel(tod, toc)
  sc <- setClusters(sc, setNames(as.character(clu$leiden), bc))
  ok <- TRUE
  sc <- tryCatch(autoEstCont(sc, doPlot = FALSE, forceAccept = TRUE), error = function(e) { ok <<- FALSE; e })
  if (!ok) {
    # fallback if automatic estimation fails (not needed for any GSE178146 sample)
    sc <- SoupChannel(tod, toc); sc <- setClusters(sc, setNames(as.character(clu$leiden), bc))
    sc <- setContaminationFraction(sc, 0.05, forceAccept = TRUE)
  }
  adj <- adjustCounts(sc, roundToInt = FALSE)
  dir.create(od, showWarnings = FALSE)
  writeMM(as(adj, "CsparseMatrix"), file.path(od, "matrix.mtx"))
  system2("gzip", c("-f", shQuote(file.path(od, "matrix.mtx"))))
  writeLines(rownames(adj), gzfile(file.path(od, "genes.tsv.gz")))
  writeLines(colnames(adj), gzfile(file.path(od, "barcodes.tsv.gz")))
  cat(sprintf("  %s rho=%.3f cells=%d\n", gsm, mean(sc$metaData$rho), ncol(adj)))
}
cat("worker done\n")
