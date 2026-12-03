# A. Packages and config ----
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

RUN_BRMS <- !("--no-brms" %in% commandArgs(TRUE))


# B. Load data ----
write_tab <- function(x, name) {
  write.table(x, file.path(TAB, name), sep = "\t", row.names = FALSE, quote = FALSE)
}

read_sheet <- function(sheet) {
  as.data.frame(read_excel(MASTER, sheet = sheet, guess_max = 100000))
}


cnt <- as.matrix(read.delim(COUNTS, row.names = 1, check.names = FALSE))
me <- read.delim(META, check.names = FALSE)
donors <- read_sheet("SN_DONORS")
gs <- read_sheet("SN_GENE_SETS")
sets <- split(gs$gene, gs$gene_set)

me <- me[match(colnames(cnt), me$sample), ]

for (v in c("sex", "AoD", "PMI", "aCG_aSN")) {
  me[[v]] <- donors[[v]][match(me$donor, donors$donor)]
}

me$age <- me$AoD

lib <- colSums(cnt)
cpm <- t(t(cnt) / lib) * 1e6

# C. Markers and neurons ----
MARKERS <- list(
  Microglia = c("CSF1R", "P2RY12", "CX3CR1", "C1QA", "C1QB", "DOCK8"),
  Endothelial = c("CLDN5", "FLT1", "PECAM1", "VWF"),
  Astrocyte = c("AQP4", "GFAP", "SLC1A2", "ALDH1L1"),
  Oligodendrocyte = c("PLP1", "MBP", "MOG", "MOBP", "ST18"),
  OPC = c("PDGFRA", "CSPG4", "VCAN", "OLIG1")
)
MARKERS <- lapply(MARKERS, function(g) intersect(g, rownames(cnt)))

TG <- c("PSMB8", "PSMB9", "PSMB10", "PSMB5", "PSMB6", "PSMB7")

# Expression filter; the six pre-specified proteasome subunit genes are always retained
filt <- function(Y, design) {
  filterByExpr(DGEList(Y), design) | rownames(Y) %in% TG
}
GROUPS <- c("Control", "PD", "DLB", "PDD")

EX <- me[me$celltype == "Excitatory neuron" & me$n_cells >= 20, ]
EX$grp <- factor(EX$group, levels = GROUPS)


# D. Ambient RNA checks ----
profile_of <- function(celltype, donor) {
  s <- me$sample[me$celltype == celltype & me$donor == donor & me$n_cells >= 20]

  if (length(s)) {
    return(cpm[, s])
  }

  s <- me$sample[me$celltype == celltype & me$n_cells >= 20]
  rowSums(cnt[, s]) / sum(cnt[, s]) * 1e6
}

voom_fit <- function(Y, s, fo, coef) {
  des <- model.matrix(fo, s)
  v <- voomWithQualityWeights(calcNormFactors(DGEList(Y), "TMM"), des, plot = FALSE)
  f <- eBayes(lmFit(v, des), robust = TRUE)
  tt <- topTable(f, coef = coef, number = Inf, sort.by = "none", confint = TRUE)

  tt[intersect(TG, rownames(tt)), c("logFC", "CI.L", "CI.R", "P.Value")]
}


AMB <- NULL
EXP <- matrix(0, nrow(cnt), nrow(EX), dimnames = list(rownames(cnt), EX$sample))

for (i in seq_len(nrow(EX))) {
  s <- EX$sample[i]
  dn <- EX$donor[i]
  row <- list()

  for (ct in names(MARKERS)) {
    P <- profile_of(ct, dn)
    g <- MARKERS[[ct]]
    c_T <- median(cpm[g, s] / pmax(P[g], 1e-9))

    row[[paste0("c_", ct)]] <- c_T
    row[[paste0("expPSMB9_", ct)]] <- c_T * P["PSMB9"]
    EXP[, s] <- EXP[, s] + c_T * P
  }

  AMB <- rbind(
    AMB,
    data.frame(
      donor = dn,
      group = EX$group[i],
      n_nuclei = EX$n_cells[i],
      lib = lib[s],
      PSMB8 = cnt["PSMB8", s],
      PSMB9 = cnt["PSMB9", s],
      PSMB6 = cnt["PSMB6", s],
      PSMB9_per1000 = 1000 * cnt["PSMB9", s] / EX$n_cells[i],
      PSMB8_per1000 = 1000 * cnt["PSMB8", s] / EX$n_cells[i],
      PSMB9_cpm = cpm["PSMB9", s],
      mg_score = mean(log2(cpm[MARKERS$Microglia, s] + 1)),
      as.data.frame(row),
      expPSMB9_total = EXP["PSMB9", s],
      frac_PSMB9_explained = EXP["PSMB9", s] / max(cpm["PSMB9", s], 1e-9),
      expPSMB8_total = EXP["PSMB8", s],
      frac_PSMB8_explained = EXP["PSMB8", s] / max(cpm["PSMB8", s], 1e-9)
    )
  )
}

AMB$mg_frac <- sapply(AMB$donor, function(dn) {
  a <- me[me$donor == dn, ]
  sum(a$n_cells[a$celltype == "Microglia"]) / sum(a$n_cells)
})

write_tab(AMB, "04_ambient_donor.tsv")

keep <- filt(cnt[, EX$sample], model.matrix(~grp + sex, EX))
Y0 <- cnt[keep, EX$sample]
Ydec <- round(pmax(Y0 - t(t(EXP[rownames(Y0), ]) * lib[EX$sample] / 1e6), 0))

EX$mg_score <- AMB$mg_score[match(EX$donor, AMB$donor)]
EX$lognuc <- log(EX$n_cells)

CON2 <- list("PDD vs PD" = c("PD", "PDD"), "PDD vs Control" = c("Control", "PDD"))

SPEC <- list(
  "a_main" = character(0),
  "b_+mg_score" = "mg_score",
  "c_+log_n_nuclei" = "lognuc",
  "e_+mg_score+log_n_nuclei" = c("mg_score", "lognuc")
)

RAMB <- NULL

for (cn in names(CON2)) {
  for (mdl in c("M0", "M2")) {
    r <- which(EX$grp %in% CON2[[cn]])
    s <- droplevels(EX[r, ])
    s$imp <- as.integer(s$grp == "PDD")
    base <- if (mdl == "M0") c("imp", "sex") else c("imp", "sex", "age", "PMI")

    for (sp in names(SPEC)) {
      tt <- voom_fit(Y0[, r], s, reformulate(c(base, SPEC[[sp]])), "imp")
      RAMB <- rbind(RAMB, data.frame(contrast = cn, model = mdl, spec = sp, gene = rownames(tt), tt, row.names = NULL))
    }

    tt <- voom_fit(Ydec[, r], s, reformulate(base), "imp")
    RAMB <- rbind(RAMB, data.frame(contrast = cn, model = mdl, spec = "d_ambient_subtracted", gene = rownames(tt), tt, row.names = NULL))
  }
}

write_tab(RAMB, "04_ambient_models.tsv")

MG <- me[me$celltype == "Microglia" & me$n_cells >= 20, ]
MG$grp <- factor(MG$group, levels = GROUPS)
Ym <- cnt[, MG$sample]
Ym <- Ym[filt(Ym, model.matrix(~grp + sex, MG)), ]

QMG <- NULL

for (cn in names(CON2)) {
  for (mdl in c("M0", "M2")) {
    r <- which(MG$grp %in% CON2[[cn]])
    s <- droplevels(MG[r, ])
    s$imp <- as.integer(s$grp == "PDD")
    fo <- if (mdl == "M0") ~imp + sex else ~imp + sex + age + PMI

    tt <- voom_fit(Ym[, r], s, fo, "imp")
    QMG <- rbind(QMG, data.frame(contrast = cn, model = mdl, gene = rownames(tt), tt, row.names = NULL))
  }
}

write_tab(QMG, "04_microglia_psmb.tsv")

r <- which(EX$grp %in% c("PD", "PDD"))
LAMB <- NULL

for (dn in EX$donor[r]) {
  r2 <- r[EX$donor[r] != dn]
  s <- droplevels(EX[r2, ])
  s$imp <- as.integer(s$grp == "PDD")

  for (sp in c("a_main", "b_+mg_score")) {
    fo <- reformulate(c("imp", "sex", "age", "PMI", SPEC[[sp]]))
    tt <- voom_fit(Y0[, r2], s, fo, "imp")

    LAMB <- rbind(
      LAMB,
      data.frame(
        dropped = dn,
        group = as.character(EX$group[EX$donor == dn]),
        spec = sp,
        PSMB9 = tt["PSMB9", "logFC"],
        p9 = tt["PSMB9", "P.Value"],
        PSMB8 = tt["PSMB8", "logFC"],
        p8 = tt["PSMB8", "P.Value"]
      )
    )
  }
}

write_tab(LAMB, "04_ambient_loo.tsv")
message("ambient checks done")


# E. Immunoproteasome index ----
nf <- calcNormFactors(DGEList(Y0), "TMM")$samples
IPG <- c("PSMB8", "PSMB9", "PSMB10")
CG <- c("PSMB5", "PSMB6", "PSMB7")

agg <- rbind(
  IP_index = colSums(cnt[IPG, EX$sample]),
  Constitutive_index = colSums(cnt[CG, EX$sample])
)

dec <- sapply(seq_len(nrow(EX)), function(i) {
  s <- EX$sample[i]
  e <- EXP[, s]

  c(
    IP_index = sum(round(pmax(cnt[IPG, s] - e[IPG] * lib[s] / 1e6, 0))),
    Constitutive_index = sum(round(pmax(cnt[CG, s] - e[CG] * lib[s] / 1e6, 0)))
  )
})
colnames(dec) <- EX$sample

index_fit <- function(cols, fo, coef, add = agg) {
  s <- EX[cols, ]
  ok <- complete.cases(s[, all.vars(fo)])
  s <- droplevels(s[ok, ])
  cols <- cols[ok]

  Y <- rbind(Y0[, cols], add[, cols, drop = FALSE])
  d <- suppressWarnings(DGEList(Y, lib.size = nf$lib.size[cols], norm.factors = nf$norm.factors[cols]))
  des <- model.matrix(fo, s)
  v <- voomWithQualityWeights(d, des, plot = FALSE)
  f <- eBayes(lmFit(v, des), robust = TRUE)
  tt <- topTable(f, coef = coef, number = Inf, sort.by = "none", confint = TRUE)

  out <- tt[c(rownames(add), "PSMB8", "PSMB9", "PSMB6"), c("logFC", "CI.L", "CI.R", "P.Value")]
  out$feature <- rownames(out)
  out$n <- nrow(s)
  out
}

RIX <- NULL

add_index <- function(contrast, spec, cols, fo, add = agg) {
  o <- index_fit(cols, fo, "imp", add)
  o$contrast <- contrast
  o$spec <- spec
  RIX <<- rbind(RIX, o)
}

pick <- function(g) {
  which(EX$grp %in% g)
}

for (cn in list(c("Control", "PDD"), c("Control", "PD"), c("PD", "PDD"))) {
  k <- pick(cn)
  EX$imp <- as.integer(EX$grp == cn[2])
  label <- paste(cn[2], "vs", cn[1])

  add_index(label, "M2 main (sex, age, PMI)", k, ~imp + sex + age + PMI)
  add_index(label, "M0 (sex)", k, ~imp + sex)

  if (identical(cn, c("PD", "PDD"))) {
    add_index(label, "M3 + regional alpha-synuclein", k, ~imp + sex + age + PMI + aCG_aSN)
    add_index(label, "M2 + microglial marker score", k, ~imp + sex + age + PMI + mg_score)
    add_index(label, "M2 + log nuclei", k, ~imp + sex + age + PMI + lognuc)
    add_index(label, "M2 + microglial score + log nuclei", k, ~imp + sex + age + PMI + mg_score + lognuc)
    add_index(label, "M2, expected non-neuronal counts subtracted", k, ~imp + sex + age + PMI, add = dec)
  }
}

k <- pick(c("PD", "PDD", "DLB"))
EX$imp <- as.integer(EX$grp != "PD")

add_index("PDD+DLB vs PD", "M2 main (sex, age, PMI)", k, ~imp + sex + age + PMI)
add_index("PDD+DLB vs PD", "M0 (sex)", k, ~imp + sex)
add_index("PDD+DLB vs PD", "M3 + regional alpha-synuclein", k, ~imp + sex + age + PMI + aCG_aSN)

EX$imp <- as.integer(EX$grp == "PDD")
k <- pick(c("PD", "PDD"))
LIX <- NULL

for (drop in k) {
  for (sp in c("M2", "M2 + microglia")) {
    fo <- if (sp == "M2") ~imp + sex + age + PMI else ~imp + sex + age + PMI + mg_score
    o <- index_fit(setdiff(k, drop), fo, "imp")["IP_index", ]

    LIX <- rbind(LIX, data.frame(dropped = EX$donor[drop], spec = sp, logFC = o$logFC, p = o$P.Value))
  }
}

write_tab(RIX, "04_ip_index.tsv")
write_tab(LIX, "04_ip_index_loo.tsv")

DIX <- data.frame(
  donor = EX$donor,
  group = EX$group,
  IP_counts = agg["IP_index", ],
  lib = nf$lib.size * nf$norm.factors
)
DIX$IP_cpm <- 1e6 * DIX$IP_counts / DIX$lib

write_tab(DIX, "04_ip_index_donor.tsv")
message("immunoproteasome index done")


# F. Gene-set grid ----
CON5 <- list(
  "PD vs Control" = c("Control", "PD"),
  "DLB vs Control" = c("Control", "DLB"),
  "PDD vs Control" = c("Control", "PDD"),
  "PDD vs PD" = c("PD", "PDD"),
  "PDD vs DLB" = c("DLB", "PDD")
)

grid <- NULL
genes <- NULL

for (ct in c("Excitatory neuron", "Inhibitory neuron")) {
  k <- me$celltype == ct & me$n_cells >= 20
  MM <- me[k, ]
  Y <- cnt[, k, drop = FALSE]
  MM$grp <- factor(MM$group, levels = GROUPS)
  Y <- Y[filt(Y, model.matrix(~grp + sex, MM)), ]

  for (cn in names(CON5)) {
    r <- which(MM$grp %in% CON5[[cn]])
    s <- droplevels(MM[r, ])
    s$grp <- relevel(s$grp, CON5[[cn]][1])
    des <- model.matrix(~grp + sex, s)
    cf <- paste0("grp", CON5[[cn]][2])

    v <- voomWithQualityWeights(calcNormFactors(DGEList(Y[, r]), "TMM"), des, plot = FALSE)
    idx <- ids2indices(sets, rownames(v), remove.empty = TRUE)

    for (igc in list(NA, 0.01)) {
      cr <- camera(v, idx, des, contrast = cf, inter.gene.cor = igc)

      grid <- rbind(
        grid,
        data.frame(
          celltype = ct,
          contrast = cn,
          gene_set = rownames(cr),
          n_genes = cr$NGenes,
          direction = cr$Direction,
          p = cr$PValue,
          igc = ifelse(is.na(igc), "estimated", "0.01"),
          corr = if ("Correlation" %in% names(cr)) cr$Correlation else 0.01
        )
      )
    }

    if (ct == "Excitatory neuron" && cn == "PDD vs Control") {
      f <- eBayes(lmFit(v, des), robust = TRUE)
      tt <- topTable(f, coef = cf, number = Inf, sort.by = "none")
      se <- sqrt(f$s2.post) * f$stdev.unscaled[, cf]
      G <- intersect(c("B2M", "GBP2", "HLA-B", "NLRC5", "PSMB8", "PSMB9"), rownames(tt))

      genes <- data.frame(dataset = "DS1 ACC", gene = G, logFC = tt[G, "logFC"], se = se[G], p = tt[G, "P.Value"])
    }
  }
}

grid$fdr <- ave(grid$p, grid$igc, FUN = function(x) p.adjust(x, "BH"))

write_tab(grid, "04_gene_set_grid.tsv")
write_tab(genes, "04_mhc_genes.tsv")
message("gene-set grid done")


# G. Within-Lewy contrasts ----
WL <- list()

add_wl <- function(...) {
  WL[[length(WL) + 1]] <<- data.frame(...)
}

camera_fit <- function(Y, des, coef, igc = 0.01) {
  v <- voomWithQualityWeights(calcNormFactors(DGEList(Y), "TMM"), des, plot = FALSE)
  f <- eBayes(lmFit(v, des), robust = TRUE)
  tt <- topTable(f, coef = coef, number = Inf, sort.by = "none", confint = TRUE)
  idx <- ids2indices(sets, rownames(v), remove.empty = TRUE)
  cr <- camera(v, idx, des, contrast = coef, inter.gene.cor = igc)

  list(tt = tt, cr = cr, se = sqrt(f$s2.post) * f$stdev.unscaled[, coef])
}

WSPEC <- list("(i) PDD+DLB vs PD" = c("PD", "PDD", "DLB"), "(ii) PDD vs PD" = c("PD", "PDD"))
WMOD <- list(M0 = ~imp + sex, M2 = ~imp + sex + age + PMI, M3 = ~imp + sex + age + PMI + aCG_aSN)
MODULES <- c("immunoproteasome_catalytic", "mhc_class_I", "constitutive_proteasome")

within_lewy <- function(ct, tag) {
  k <- me$celltype == ct & me$n_cells >= 20
  MM <- me[k, ]
  Y <- cnt[, k, drop = FALSE]
  MM$grp <- factor(MM$group, levels = GROUPS)
  Y <- Y[filt(Y, model.matrix(~grp + sex, MM)), ]

  for (sp in names(WSPEC)) {
    r <- which(MM$grp %in% WSPEC[[sp]])
    s <- droplevels(MM[r, ])
    s$imp <- as.integer(s$grp != "PD")

    for (mdl in names(WMOD)) {
      fo <- WMOD[[mdl]]
      ok <- complete.cases(s[, all.vars(fo)])
      s2 <- s[ok, ]
      Y2 <- Y[, r[ok], drop = FALSE]
      des <- model.matrix(fo, s2)

      for (igc in c(0.01, NA)) {
        o <- camera_fit(Y2, des, "imp", igc)

        if (!is.na(igc)) {
          # run with or without PSMB10 (PSMB10: 6 counts in 6/28 donors, not tested separately; S8)
          # for (g in c("PSMB8", "PSMB9", "PSMB10", "PSMB5", "PSMB6", "PSMB7")) {
          for (g in c("PSMB8", "PSMB9", "PSMB5", "PSMB6", "PSMB7")) {
            if (g %in% rownames(o$tt)) {
              add_wl(
                celltype = tag, spec = sp, model = mdl, n = nrow(s2), n_imp = sum(s2$imp), feature = g,
                logFC = o$tt[g, "logFC"], se = o$se[g], lo = o$tt[g, "CI.L"], hi = o$tt[g, "CI.R"],
                p = o$tt[g, "P.Value"], igc = ""
              )
            }
          }
        }

        for (m in MODULES) {
          if (m %in% rownames(o$cr)) {
            add_wl(
              celltype = tag, spec = sp, model = mdl, n = nrow(s2), n_imp = sum(s2$imp), feature = m,
              logFC = NA, se = NA, lo = NA, hi = NA, p = o$cr[m, "PValue"],
              igc = ifelse(is.na(igc), "estimated", "0.01")
            )
          }
        }
      }
    }
  }

  list(MM = MM, Y = Y)
}

ex <- within_lewy("Excitatory neuron", "excitatory")
invisible(within_lewy("Inhibitory neuron", "inhibitory"))

write_tab(do.call(rbind, WL), "04_within_lewy.tsv")

LWL <- list()

for (sp in names(WSPEC)) {
  r <- which(ex$MM$grp %in% WSPEC[[sp]])

  for (dn in ex$MM$donor[r]) {
    r2 <- r[ex$MM$donor[r] != dn]
    s <- droplevels(ex$MM[r2, ])
    s$imp <- as.integer(s$grp != "PD")
    o <- camera_fit(ex$Y[, r2, drop = FALSE], model.matrix(~imp + sex, s), "imp")

    LWL[[length(LWL) + 1]] <- data.frame(
      spec = sp,
      dropped = dn,
      group = as.character(ex$MM$grp[ex$MM$donor == dn][1]),
      PSMB9 = o$tt["PSMB9", "logFC"],
      p9 = o$tt["PSMB9", "P.Value"],
      PSMB8 = o$tt["PSMB8", "logFC"],
      p8 = o$tt["PSMB8", "P.Value"],
      IP = o$cr["immunoproteasome_catalytic", "PValue"],
      CONST = o$cr["constitutive_proteasome", "PValue"]
    )
  }
}

write_tab(do.call(rbind, LWL), "04_within_lewy_loo.tsv")
message("within-Lewy contrasts done")


# H. Negative-binomial Bayes ----
if (RUN_BRMS) {
  suppressPackageStartupMessages({
    library(brms)
    library(bayestestR)
    library(posterior)
  })

  options(mc.cores = 4)

  k <- me$celltype == "Excitatory neuron" & me$n_cells >= 20
  MM <- me[k, ]
  Y <- cnt[, k, drop = FALSE]
  MM$grp <- factor(MM$group, levels = GROUPS)

  keep_nb <- filt(Y, model.matrix(~grp + sex, MM))
  dg <- calcNormFactors(DGEList(Y[keep_nb, ]), "TMM")

  MM$off <- log(dg$samples$lib.size * dg$samples$norm.factors)
  MM$off <- MM$off - mean(MM$off)

  zs <- function(x) {
    (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
  }

  MM$age_z <- zs(MM$AoD)
  MM$pmi_z <- zs(MM$PMI)
  MM$asyn_z <- zs(MM$aCG_aSN)

  NB_GENES <- c("PSMB8", "PSMB9", "PSMB5", "PSMB6", "PSMB7")

  NB_SPECS <- list(
    list(ref = "PD", tag = "PDD vs PD", mdl = "M0", f = "y ~ imp + sex + offset(off)"),
    list(ref = "PD", tag = "PDD vs PD", mdl = "M2", f = "y ~ imp + sex + age_z + pmi_z + offset(off)"),
    list(ref = "PD", tag = "PDD vs PD", mdl = "M3", f = "y ~ imp + sex + age_z + pmi_z + asyn_z + offset(off)"),
    list(ref = "Control", tag = "PDD vs Control", mdl = "M0", f = "y ~ imp + sex + offset(off)"),
    list(ref = "Control", tag = "PDD vs Control", mdl = "M2", f = "y ~ imp + sex + age_z + pmi_z + offset(off)")
  )

  NB_PRIOR <- c(
    set_prior("normal(0, 1.5)", class = "b"),
    set_prior("gamma(2, 0.1)", class = "shape")
  )

  fits <- list()
  NB <- NULL

  for (sp in NB_SPECS) {
    for (g in NB_GENES) {
      s <- MM[MM$grp %in% c(sp$ref, "PDD"), ]
      s$imp <- as.integer(s$grp == "PDD")
      s$y <- as.integer(Y[g, match(s$sample, colnames(Y))])
      s <- s[complete.cases(s[, all.vars(as.formula(sp$f))[-1]]), ]
      key <- paste(sp$tag, sp$mdl)

      if (is.null(fits[[key]])) {
        fits[[key]] <- brm(
          as.formula(sp$f),
          data = s,
          family = negbinomial(),
          prior = NB_PRIOR,
          seed = 20260923,
          chains = 4,
          iter = 6000,
          warmup = 1000,
          refresh = 0,
          silent = 2,
          backend = "rstan",
          control = list(adapt_delta = 0.99)
        )
        f <- fits[[key]]
      } else {
        f <- update(fits[[key]], newdata = s, recompile = FALSE, refresh = 0, silent = 2, seed = 20260923)
      }

      x <- as_draws_df(f)$b_imp / log(2)
      h <- hdi(x, ci = 0.95)
      cv <- summarise_draws(as_draws(f), default_convergence_measures())
      target <- cv[cv$variable == "b_imp", ]
      divergent <- sum(subset(nuts_params(f), Parameter == "divergent__")$Value)
      max_rhat <- max(cv$rhat, na.rm = TRUE)

      NB <- rbind(
        NB,
        data.frame(
          contrast = sp$tag,
          model = sp$mdl,
          n = nrow(s),
          gene = g,
          log2FC = median(x),
          hdi_low = h$CI_low,
          hdi_high = h$CI_high,
          pd = as.numeric(p_direction(x)),
          divergent = divergent,
          rhat = max_rhat,
          ess_bulk = target$ess_bulk,
          ess_tail = target$ess_tail,
          pass = divergent == 0 & max_rhat <= 1.01 & target$ess_bulk > 1e4 & target$ess_tail > 1e4
        )
      )

      message(key, " ", g, " done")
    }
  }

  write_tab(NB, "04_nb_bayes.tsv")
}

# I. Session log ----
writeLines(
  c(format(Sys.time()), paste("brms step:", RUN_BRMS), capture.output(sessionInfo())),
  file.path(TAB, "04_snrna_done.txt")
)

message("done: ", TAB)
