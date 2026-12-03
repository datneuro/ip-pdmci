# A. Packages and config ----
suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(readr)
  library(tibble)
  library(clinfun)
  library(pROC)
  library(jsonlite)
})

args <- commandArgs(FALSE)
file_arg <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
SCRIPTS <- if (length(file_arg) > 0) dirname(normalizePath(file_arg)) else getwd()
VERSION <- dirname(SCRIPTS)
PROJECT <- dirname(VERSION)

MASTER <- file.path(PROJECT, "DATABASE_ALL", "IP-Master_v3_2026-11-10.xlsx")
TAB <- file.path(VERSION, "output", "tables")
dir.create(TAB, recursive = TRUE, showWarnings = FALSE)

NPERM <- 100000
NBOOT <- 1000
SEED <- 2026


# B. Load data and Definition ----
A <- read_excel(MASTER, sheet = "ANALYSIS", guess_max = 100000) %>%
  as.data.frame()

D <- A %>% filter(in_primary == 1)
PT <- D %>% filter(group != "Control")
DM <- A %>% filter(in_dementia == 1)

G3 <- c("Control", "PD-NC", "PD-MCI")
MARK <- c("GFAP", "NfL", "UCHL1", "Tau", "BDNF")
DOMS <- c("Attention", "Language", "Visuospatial", "Memory", "Frontal")

ALLZ <- c(
  "Digit_span_Forward_z",
  "Digit_span_Backward_z",
  "Naming_K_BNT_z",
  "Rey_CFT_copy_score_z",
  "SVLT_Delayed_recall_z",
  "SVLT_recognition_score_z",
  "RCFT_delayed_recall_z",
  "RCFT_recognition_score_z",
  "COWAT_animal_z",
  "COWAT_phonemic_total_score_z",
  "StroopTest_Colorreading_correct_z"
)

S <- list()


save_tab <- function(x, name) {
  write_tsv(x, file.path(TAB, name), na = "")
}

tidy <- function(x) {
  if (is.numeric(x)) round(x, 10) else x
}

values <- function(df, var, grp) {
  df %>%
    filter(group == grp, !is.na(.data[[var]])) %>%
    pull(!!var) %>%
    tidy()
}

group_values <- function(df, var, groups = G3) {
  map(groups, ~ values(df, var, .x))
}

complete <- function(df, vars) {
  df %>%
    select(all_of(unique(vars))) %>%
    drop_na() %>%
    mutate(across(everything(), tidy))
}


JT_DONE <- list()

jt <- function(groups, key = NULL) {
  if (!is.null(key) && !is.null(JT_DONE[[key]])) {
    return(JT_DONE[[key]])
  }

  x <- unlist(groups)
  g <- rep(seq_along(groups), lengths(groups))

  set.seed(SEED)
  r <- jonckheere.test(x, g, alternative = "two.sided", nperm = NPERM)
  out <- list(stat = unname(r$statistic), p = r$p.value)

  if (!is.null(key)) {
    JT_DONE[[key]] <<- out
  }

  out
}

mw <- function(a, b) {
  suppressWarnings(wilcox.test(b, a)$p.value)
}

hl <- function(a, b) {
  w <- suppressWarnings(wilcox.test(b, a, conf.int = TRUE))

  list(est = unname(w$estimate), lo = w$conf.int[1], hi = w$conf.int[2])
}

bw_ci <- function(r, n, k = 0) {
  se <- sqrt((1 + r^2 / 2) / (n - 3 - k))

  tanh(atanh(r) + c(-1, 1) * qnorm(0.975) * se)
}

sp <- function(df, x, y) {
  t <- complete(df, c(x, y))
  r <- suppressWarnings(cor.test(t[[x]], t[[y]], method = "spearman", exact = FALSE))

  rho <- unname(r$estimate)
  ci <- bw_ci(rho, nrow(t))

  list(rho = rho, p = r$p.value, n = nrow(t), lo = ci[1], hi = ci[2])
}

psp <- function(df, x, y, covs = c("Age", "male")) {
  t <- complete(df, c(x, y, covs))
  n <- nrow(t)
  k <- length(covs)

  if (n < 12) {
    return(list(rho = NA_real_, p = NA_real_, n = n, lo = NA_real_, hi = NA_real_))
  }

  rx <- rank(t[[x]])
  ry <- rank(t[[y]])

  if (k > 0) {
    X <- t %>% select(all_of(covs))
    rx <- resid(lm(rx ~ ., data = X))
    ry <- resid(lm(ry ~ ., data = X))
  }

  r <- cor(rx, ry)
  tt <- r * sqrt((n - 2 - k) / (1 - r^2))

  ci <- bw_ci(r, n, k)

  list(rho = r, p = 2 * pt(-abs(tt), n - 2 - k), n = n, lo = ci[1], hi = ci[2])
}

grp_test <- function(df, y, g1, g2, covs = c("Age", "male")) {
  s <- df %>%
    filter(group %in% c(g1, g2)) %>%
    complete(c(y, "group", covs)) %>%
    mutate(
      g = as.integer(group == g2),
      r_ = rank(.data[[y]]) / n()
    )

  f <- lm(reformulate(c("g", covs), "r_"), data = s)
  co <- summary(f)$coefficients

  list(b = co["g", 1], p = co["g", 4], n = nrow(s))
}


# C. Rank-based linear Regression ----
rankreg <- function(df, y, x, covs = c("Age", "male")) {
  t <- complete(df, c(y, x, covs))

  if (nrow(t) < 12 || n_distinct(t[[x]]) < 2) {
    return(list(n = nrow(t), b = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_))
  }

  t <- t %>% mutate(r_ = rank(.data[[y]]) / n())

  f <- lm(reformulate(c(x, covs), "r_"), data = t)
  co <- summary(f)$coefficients
  ci <- confint(f)

  list(n = nrow(t), b = co[x, 1], lo = ci[x, 1], hi = ci[x, 2], p = co[x, 4])
}

med_iqr <- function(x, type = 7, nd = 1) {
  x <- x[!is.na(x)]

  if (length(x) == 0) {
    return("—")
  }

  q <- quantile(x, c(0.5, 0.25, 0.75), type = type, names = FALSE)

  sprintf("%.*f [%.*f–%.*f]", nd, q[1], nd, q[2], nd, q[3])
}

q3 <- function(x) {
  quantile(x, c(0.5, 0.25, 0.75), type = 7, names = FALSE)
}


# D. Adjusted group tests ----
r_row <- function(part, var, test, stat, p, n) {
  tibble(part = part, var = var, test = test, stat = stat, p = p, n = n)
}

PAIRS <- list(c("Control", "PD-NC"), c("Control", "PD-MCI"), c("PD-NC", "PD-MCI"))

group_tests <- map_dfr(c("IPI", MARK), function(y) {
  g <- group_values(D, y)
  r <- jt(g, y)

  bind_rows(
    r_row("groups", y, "JT", r$stat, r$p, sum(lengths(g))),
    map_dfr(PAIRS, function(pair) {
      r <- grp_test(D, y, pair[1], pair[2])
      r_row("groups", y, paste(pair[1], "vs", pair[2]), r$b, r$p, r$n)
    })
  )
})

pooled <- D %>%
  mutate(group = if_else(group == "Control", "Control", "PD"))

ipi_tests <- map_dfr(
  list(
    list("Control vs PD (pooled)", pooled, "Control", "PD", c("Age", "male")),
    list("PD-NC vs PD-MCI (+edu)", D, "PD-NC", "PD-MCI", c("Age", "male", "edu")),
    list("PD-NC vs PD-MCI (+UPDRS-III)", D, "PD-NC", "PD-MCI", c("Age", "male", "UPDRS_III"))
  ),
  function(spec) {
    r <- grp_test(spec[[2]], "IPI", spec[[3]], spec[[4]], spec[[5]])
    r_row("groups", "IPI", spec[[1]], r$b, r$p, r$n)
  }
)

save_tab(bind_rows(group_tests, ipi_tests), "01_adjusted_tests.tsv")
message("adjusted tests done")

# E. Robustness ----
PT <- PT %>% mutate(mci = as.integer(group == "PD-MCI"))

rob_row <- function(set, r, r0 = NULL) {
  tibble(
    set = set,
    n = r$n,
    b_same_n = if (is.null(r0)) NA_real_ else r0$b,
    p_same_n = if (is.null(r0)) NA_real_ else r0$p,
    b = r$b,
    lo = r$lo,
    hi = r$hi,
    p = r$p
  )
}

base_rob <- rob_row("age + sex", rankreg(PT, "IPI", "mci"))

ADJ <- list(
  list("education", "edu"),
  list("UPDRS-III", "UPDRS_III"),
  list("Hoehn–Yahr", "HY_stage"),
  list("LEDD", "LEDD_at_enrol"),
  list("disease duration", "Disease_duration_y"),
  list("GDS", "GDS"),
  list("diabetes", "DM"),
  list("statin", "statin"),
  list("lymphocyte % + monocyte %", c("lymph_pct", "mono_pct")),
  list("NLR", "NLR"),
  list("WBC", "WBC"),
  list("CRP ≥1 mg/L", "CRP_ge1")
)

covariate_rob <- map_dfr(ADJ, function(spec) {
  sub <- PT %>% drop_na(all_of(spec[[2]]))
  covs <- c("Age", "male", spec[[2]])

  rob_row(
    paste("+", spec[[1]]),
    r = rankreg(sub, "IPI", "mci", covs),
    r0 = rankreg(sub, "IPI", "mci")
  )
})

with_counts <- PT %>% filter(!is.na(WBC))

blood_groups <- map_dfr(
  c("WBC", "neut_pct", "lymph_pct", "mono_pct", "NLR", "MLR", "lymph_abs", "mono_abs", "CRP_ge1"),
  function(v) {
    rob_row(sprintf("blood count %s: PD-MCI vs PD-NC", v), rankreg(with_counts, v, "mci"))
  }
)

save_tab(bind_rows(base_rob, covariate_rob, blood_groups), "01_robustness.tsv")
message("robustness done")


# F. Group comparisons (Table 2) ----
T2 <- map_dfr(c("IPI", MARK), function(mk) {
  g <- group_values(D, mk)
  r <- jt(g, mk)
  q <- map(g, q3)

  tibble(
    marker = mk,
    n_HC = length(g[[1]]),
    n_NC = length(g[[2]]),
    n_MCI = length(g[[3]]),
    med_HC = q[[1]][1],
    q1_HC = q[[1]][2],
    q3_HC = q[[1]][3],
    med_NC = q[[2]][1],
    q1_NC = q[[2]][2],
    q3_NC = q[[2]][3],
    med_MCI = q[[3]][1],
    q1_MCI = q[[3]][2],
    q3_MCI = q[[3]][3],
    jt_stat = r$stat,
    jt_p = r$p,
    p_HC_PD = mw(g[[1]], c(g[[2]], g[[3]])),
    p_HC_NC = mw(g[[1]], g[[2]]),
    p_HC_MCI = mw(g[[1]], g[[3]]),
    p_NC_MCI = mw(g[[2]], g[[3]])
  )
})

save_tab(T2, "01_table2_unadjusted.tsv")

ipi <- group_values(D, "IPI")
hc_ipi <- ipi[[1]]
nc_ipi <- ipi[[2]]
mci_ipi <- ipi[[3]]
pd_ipi <- c(nc_ipi, mci_ipi)

S$HL <- list(
  MCI_vs_NC = hl(nc_ipi, mci_ipi),
  PD_vs_HC = hl(hc_ipi, pd_ipi),
  MCI_vs_HC = hl(hc_ipi, mci_ipi),
  NC_vs_HC = hl(hc_ipi, nc_ipi)
)

# G. Correlations ----

zd <- paste0("z_", DOMS)

cor_row <- function(df, family, x, y) {
  r <- sp(df, x, y)
  a <- psp(df, x, y)

  tibble(
    family = family,
    variable = y,
    rho = r$rho,
    lo = r$lo,
    hi = r$hi,
    p = r$p,
    n = r$n,
    rho_adj = a$rho,
    lo_adj = a$lo,
    hi_adj = a$hi,
    p_adj = a$p,
    n_adj = a$n
  )
}

holm_within <- function(p, keep) {
  p.adjust(if_else(keep, p, NA_real_), "holm")
}

COR <- bind_rows(
  map_dfr(c("z_composite", zd), ~ cor_row(PT, "Cognition", "IPI", .x)),
  map_dfr(MARK, ~ cor_row(PT, "Plasma", "IPI", .x)),
  map_dfr(c("HY_stage", "UPDRS_III"), ~ cor_row(PT, "Motor", "IPI", .x))
) %>%
  mutate(
    holm_family = case_when(
      variable %in% zd ~ "domains",
      family == "Plasma" ~ "plasma",
      TRUE ~ NA_character_
    )
  ) %>%
  group_by(holm_family) %>%
  mutate(
    p_holm = holm_within(p, !is.na(holm_family)),
    p_adj_holm = holm_within(p_adj, !is.na(holm_family))
  ) %>%
  ungroup() %>%
  select(-holm_family)

lodo_row <- function(label, score) {
  df <- tibble(IPI = PT$IPI, score = score, Age = PT$Age, male = PT$male)
  cor_row(df, "LODO", "IPI", "score") %>% mutate(variable = label)
}

LODO <- bind_rows(
  map_dfr(zd, function(d) {
    lodo_row(paste("without", sub("^z_", "", d)), rowMeans(PT[, setdiff(zd, d)], na.rm = TRUE))
  }),
  lodo_row("test-weighted mean", rowMeans(PT[, ALLZ], na.rm = TRUE))
)

save_tab(bind_rows(COR, LODO), "01_correlations.tsv")
message("table 2 and correlations done")

# H. AUC ----
roc_block <- function(df, g0, g1, models, label) {
  s <- df %>%
    filter(group %in% c(g0, g1)) %>%
    complete(c("group", unique(unlist(models)))) %>%
    mutate(y = as.integer(group %in% g1)) %>%
    as.data.frame()

  fits <- map(models, ~ rms::lrm(reformulate(.x, "y"), data = s, x = TRUE, y = TRUE))
  rocs <- map(fits, ~ roc(s$y, predict(.x, type = "fitted"), levels = c(0, 1), direction = "<", quiet = TRUE))

  table <- imap_dfr(models, function(vars, name) {
    ro <- rocs[[name]]
    ci <- as.numeric(ci.auc(ro, method = "delong"))

    set.seed(SEED)
    v <- rms::validate(fits[[name]], method = "boot", B = NBOOT)

    tibble(
      block = label,
      model = name,
      n = nrow(s),
      n_pos = sum(s$y),
      n_neg = sum(s$y == 0),
      auc = as.numeric(ro$auc),
      lo = ci[1],
      hi = ci[3],
      auc_corr = 0.5 + v["Dxy", "index.corrected"] / 2,
      auc_optimism = v["Dxy", "optimism"] / 2,
      slope_corr = v["Slope", "index.corrected"],
      intercept_corr = v["Intercept", "index.corrected"],
      brier = v["B", "index.orig"],
      brier_corr = v["B", "index.corrected"],
      r2 = v["R2", "index.orig"],
      r2_corr = v["R2", "index.corrected"],
      n_boot_usable = v["Dxy", "n"],
      llf = -fits[[name]]$deviance[length(fits[[name]]$deviance)] / 2,
      k = length(vars)
    )
  })

  list(table = table, fits = fits, rocs = rocs)
}


IMG <- c("SBR_Caudate", "MRI_Hippocampus")

M53 <- list(
  "IPI" = "IPI",
  "GFAP + NfL" = c("GFAP", "NfL"),
  "IPI + GFAP + NfL" = c("IPI", "GFAP", "NfL"),
  "Imaging" = IMG,
  "Imaging + IPI" = c(IMG, "IPI"),
  "Imaging + GFAP + NfL" = c(IMG, "GFAP", "NfL"),
  "Imaging + IPI + GFAP + NfL" = c(IMG, "IPI", "GFAP", "NfL")
)

MHC <- list(
  "IPI" = "IPI",
  "GFAP + NfL" = c("GFAP", "NfL"),
  "IPI + GFAP + NfL" = c("IPI", "GFAP", "NfL")
)

R53 <- roc_block(D, "PD-NC", "PD-MCI", M53, "PD-MCI vs PD-NC (common sample)")
RHC <- roc_block(D, "Control", "PD-MCI", MHC, "PD-MCI vs HC")

lr_row <- function(block, a, b) {
  t <- rms::lrtest(block$fits[[a]], block$fits[[b]])$stats

  tibble(
    block = block$table$block[1],
    comparison = paste(a, "->", b),
    chisq = unname(t["L.R. Chisq"]),
    df = unname(t["d.f."]),
    p = unname(t["P"])
  )
}

LR <- bind_rows(
  lr_row(R53, "GFAP + NfL", "IPI + GFAP + NfL"),
  lr_row(R53, "Imaging", "Imaging + IPI"),
  lr_row(R53, "Imaging + GFAP + NfL", "Imaging + IPI + GFAP + NfL"),
  lr_row(RHC, "GFAP + NfL", "IPI + GFAP + NfL")
)

save_tab(bind_rows(R53$table, RHC$table), "01_roc.tsv")
save_tab(LR, "01_roc_lr.tsv")

curve_rows <- function(block, tag) {
  imap_dfr(block$rocs, function(ro, name) {
    tibble(
      block = tag,
      model = name,
      fpr = 1 - ro$specificities,
      tpr = ro$sensitivities
    ) %>%
      arrange(fpr, tpr)
  })
}

save_tab(bind_rows(curve_rows(R53, "common"), curve_rows(RHC, "HC")), "01_roc_curves.tsv")
message("ROC done")

# I. Dementia ----
dm_ipi <- DM %>% filter(!is.na(IPI)) %>% pull(IPI)

S$dementia <- list(
  n = length(dm_ipi),
  by_grp = as.list(table(DM$dx_detail)),
  median = median(dm_ipi),
  q1 = q3(dm_ipi)[2],
  q3 = q3(dm_ipi)[3],
  p_vs_HC = mw(hc_ipi, dm_ipi),
  p_vs_NC = mw(nc_ipi, dm_ipi),
  p_vs_MCI = mw(mci_ipi, dm_ipi)
)

message("dementia done")

# J. Brain regions correlation ----
FEAT <- grep("^(ctx_|sub_|dat_)", names(PT), value = TRUE)

BR <- expand_grid(variable = c("z_composite", "IPI", MARK), region = FEAT) %>%
  mutate(r = map2(variable, region, ~ psp(PT, .x, .y))) %>%
  mutate(
    rho = map_dbl(r, "rho"),
    lo = map_dbl(r, "lo"),
    hi = map_dbl(r, "hi"),
    p = map_dbl(r, "p"),
    n = map_int(r, "n"),
    kind = if_else(grepl("^ctx_", region), "cortex", "subcortex")
  ) %>%
  select(-r) %>%
  group_by(variable, kind) %>%
  mutate(q = p.adjust(p, "BH")) %>%
  ungroup() %>%
  select(-kind)

save_tab(BR, "01_brain_regional.tsv")

# K. Global atrophy adjustment ----
S$ipi_composite_global_atrophy <- psp(PT, "IPI", "z_composite", "global_BrainSegVol_to_eTIV")
S$ipi_composite_same_n_unadj <- psp(
  PT %>% filter(!is.na(global_BrainSegVol_to_eTIV)),
  "IPI",
  "z_composite",
  character(0)
)

CTX <- grep("^ctx_", FEAT, value = TRUE)
S$n_mri <- sum(!is.na(PT[[CTX[1]]]))
S$n_dat <- sum(!is.na(PT$dat_ant_caudate))
S$n_ctx_regions <- length(CTX)

message("brain associations done")

# L. Subunit consistency ----
L3 <- c("l_PSMB8", "l_PSMB9", "l_PSMB10")

SCOPES <- list(
  "all (HC + PD)" = D,
  "PD only" = PT,
  "HC only" = D %>% filter(group == "Control")
)

SC <- imap_dfr(SCOPES, function(fr, scope) {
  pair_rows <- map_dfr(combn(L3, 2, simplify = FALSE), function(pr) {
    r <- sp(fr, pr[1], pr[2])

    tibble(
      scope = scope,
      pair = paste0(sub("^l_", "", pr[1]), "–", sub("^l_", "", pr[2])),
      rho = r$rho,
      lo = r$lo,
      hi = r$hi,
      p = r$p,
      n = r$n
    )
  })

  zz <- complete(fr, L3) %>%
    scale() %>%
    as.data.frame()

  a <- suppressMessages(psych::alpha(zz))

  bind_rows(
    pair_rows,
    tibble(
      scope = scope,
      pair = "Cronbach α (standardised)",
      rho = a$total$std.alpha,
      lo = as.numeric(a$feldt$lower.ci),
      hi = as.numeric(a$feldt$upper.ci),
      p = NA_real_,
      n = nrow(zz)
    )
  )
})

save_tab(SC, "01_ipi_subunit_consistency.tsv")

SG <- map_dfr(c(L3, "IPI"), function(y) {
  g <- group_values(D, y)
  r <- jt(g, y)
  a <- grp_test(D, y, "PD-NC", "PD-MCI", c("Age", "male", "edu"))

  tibble(
    feature = sub("^l_", "", y),
    HC = med_iqr(g[[1]], nd = 2),
    PD_NC = med_iqr(g[[2]], nd = 2),
    PD_MCI = med_iqr(g[[3]], nd = 2),
    jt_stat = r$stat,
    jt_p = r$p,
    p_HC_NC = mw(g[[1]], g[[2]]),
    p_HC_MCI = mw(g[[1]], g[[3]]),
    p_NC_MCI = mw(g[[2]], g[[3]]),
    p_NC_MCI_adj_age_sex_edu = a$p,
    n = paste(lengths(g), collapse = "/")
  )
})

save_tab(SG, "01_ipi_subunit_groups.tsv")

# M. Sample sizes ----
NN <- D %>%
  mutate(
    has_plasma = !is.na(GFAP) & !is.na(NfL),
    has_pet = !is.na(SBR_Caudate),
    has_mri = !is.na(MRI_Hippocampus)
  ) %>%
  group_by(G = factor(group, levels = G3)) %>%
  summarise(
    IPI = sum(!is.na(IPI)),
    plasma = sum(has_plasma),
    `FP-CIT` = sum(has_pet),
    MRI = sum(has_mri),
    `plasma+FP-CIT+MRI` = sum(has_plasma & has_pet & has_mri),
    .groups = "drop"
  )

save_tab(NN, "01_sample_sizes.tsv")


# N. Summary and session log ----
S$methods <- list(
  jt = sprintf("clinfun::jonckheere.test, two-sided, %d permutations", NPERM),
  mann_whitney_hl = paste(
    "wilcox.test (exact when both groups < 50 and no ties; else normal approximation with continuity correction);",
    "Hodges-Lehmann shift and CI from conf.int = TRUE"
  ),
  spearman = "cor.test(method = 'spearman', exact = FALSE): t approximation; 95% CI by Fisher z with Bonett-Wright (2000) variance (1 + rho^2 / 2) / (n - 3 - k)",
  cronbach = "psych::alpha on standardised log2 subunits: std.alpha with Feldt 95% CI",
  partial_spearman = "Pearson correlation of rank residuals after lm on covariates; t test with n - 2 - k df",
  rank_regression = "lm on rank(outcome) / n with covariates; 95% CI from confint (t distribution)",
  roc = sprintf(
    "rms::lrm logistic; pROC AUC with DeLong 95%% CI; rms::validate optimism bootstrap (%d resamples) for AUC (0.5 + Dxy / 2), calibration slope, intercept, Brier and R2; LR test by rms::lrtest",
    NBOOT
  ),
  r_version = R.version.string,
  packages = map_chr(
    set_names(c("clinfun", "pROC", "rms", "psych", "readxl", "dplyr")),
    ~ as.character(packageVersion(.x))
  )
)

write_json(
  S,
  file.path(TAB, "01_summary.json"),
  auto_unbox = TRUE,
  digits = NA,
  pretty = TRUE,
  na = "null"
)

writeLines(
  c(format(Sys.time()), capture.output(sessionInfo())),
  file.path(TAB, "01_stats_done.txt")
)

message("done: ", TAB)
