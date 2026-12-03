# A. Packages and config ----
suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(readr)
  library(tibble)
})

args <- commandArgs(FALSE)
file_arg <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
SCRIPTS <- if (length(file_arg) > 0) dirname(normalizePath(file_arg)) else getwd()
VERSION <- dirname(SCRIPTS)
PROJECT <- dirname(VERSION)

MASTER <- file.path(PROJECT, "DATABASE_ALL", "IP-Master_v3_2026-11-10.xlsx")
TAB <- file.path(VERSION, "output", "tables")
dir.create(TAB, recursive = TRUE, showWarnings = FALSE)


# B. Load ad Def ----
A <- read_excel(MASTER, sheet = "ANALYSIS", guess_max = 100000) %>%
  as.data.frame()

D <- A %>% filter(in_primary == 1)
PT <- D %>% filter(group != "Control")

G3 <- c("Control", "PD-NC", "PD-MCI")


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

mw <- function(a, b) {
  suppressWarnings(wilcox.test(b, a)$p.value)
}

med_iqr <- function(x, type = 7, nd = 1) {
  x <- x[!is.na(x)]

  if (length(x) == 0) {
    return("—")
  }

  q <- quantile(x, c(0.5, 0.25, 0.75), type = type, names = FALSE)

  sprintf("%.*f [%.*f–%.*f]", nd, q[1], nd, q[2], nd, q[3])
}

npct <- function(k, n) {
  if (n == 0) {
    return("—")
  }

  sprintf("%d/%d (%.0f%%)", k, n, 100 * k / n)
}

fisher_p <- function(k1, n1, k2, n2) {
  fisher.test(matrix(c(k1, n1 - k1, k2, n2 - k2), 2, byrow = TRUE))$p.value
}

count_yes <- function(df, var, groups) {
  map_int(groups, ~ sum(values(df, var, .x) == 1))
}

count_known <- function(df, var, groups) {
  map_int(groups, ~ length(values(df, var, .x)))
}


PAIRS <- c("HC vs PD-NC", "HC vs PD-MCI", "PD-NC vs PD-MCI")

vs_hc_cont <- function(g, label) {
  x <- unlist(g)
  grp <- factor(rep(G3, lengths(g)), levels = G3)

  kw <- kruskal.test(x, grp)$p.value

  invisible(capture.output(
    dt <- dunn.test::dunn.test(
      x, grp,
      method = "holm", altp = TRUE, kw = FALSE, table = FALSE
    ),
    type = "message"
  ))

  key <- c(
    "HC vs PD-NC" = "Control - PD-NC",
    "HC vs PD-MCI" = "Control - PD-MCI",
    "PD-NC vs PD-MCI" = "PD-MCI - PD-NC"
  )
  idx <- match(key, dt$comparisons)

  tibble(
    variable = label,
    overall_test = "Kruskal-Wallis",
    p_overall = kw,
    comparison = c(PAIRS, "HC vs PD (pooled)"),
    pairwise_test = c(rep("Dunn", 3), "Mann-Whitney"),
    z = c(dt$Z[idx], NA_real_),
    p_raw = c(dt$altP[idx], mw(g[[1]], c(g[[2]], g[[3]]))),
    p_holm = c(dt$altP.adjusted[idx], NA_real_)
  )
}

vs_hc_sex <- function(k, n, label) {
  overall <- fisher.test(cbind(k, n - k))$p.value

  raw <- c(
    fisher_p(k[1], n[1], k[2], n[2]),
    fisher_p(k[1], n[1], k[3], n[3]),
    fisher_p(k[2], n[2], k[3], n[3])
  )

  tibble(
    variable = label,
    overall_test = "Fisher exact (2 x 3)",
    p_overall = overall,
    comparison = c(PAIRS, "HC vs PD (pooled)"),
    pairwise_test = "Fisher exact",
    z = NA_real_,
    p_raw = c(raw, fisher_p(k[1], n[1], k[2] + k[3], n[2] + n[3])),
    p_holm = c(p.adjust(raw, "holm"), NA_real_)
  )
}

t1_row <- function(variable, cells, p, test) {
  tibble(
    variable = variable,
    HC = cells[1],
    PD_NC = cells[2],
    PD_MCI = cells[3],
    p = p,
    test = test
  )
}


# C. Table 1 ----
age <- group_values(D, "Age")
male_k <- count_yes(D, "male", G3)
male_n <- count_known(D, "male", G3)
denovo_k <- count_yes(PT, "denovo", G3[2:3])
denovo_n <- count_known(PT, "denovo", G3[2:3])

treated <- map(G3[2:3], function(x) {
  PT %>%
    filter(group == x, denovo %in% 0, !is.na(LEDD_at_enrol)) %>%
    pull(LEDD_at_enrol)
})

hy <- group_values(PT, "HY_stage", G3[2:3])

T1 <- bind_rows(
  t1_row("Age, years", map_chr(age, med_iqr), mw(age[[2]], age[[3]]), "a"),
  t1_row(
    "Male, n (%)",
    map2_chr(male_k, male_n, npct),
    fisher_p(male_k[2], male_n[2], male_k[3], male_n[3]),
    "b"
  ),
  map_dfr(
    list(
      c("edu", "Education, years"),
      c("Disease_duration_y", "Disease duration, years")
    ),
    function(v) {
      g <- group_values(PT, v[1], G3[2:3])
      t1_row(v[2], c("—", map_chr(g, med_iqr)), mw(g[[1]], g[[2]]), "a")
    }
  ),
  t1_row(
    "De novo (drug-naive) at blood sampling, n (%)",
    c("—", map2_chr(denovo_k, denovo_n, npct)),
    fisher_p(denovo_k[1], denovo_n[1], denovo_k[2], denovo_n[2]),
    "b"
  ),
  t1_row(
    "LEDD in treated patients, mg/day",
    c("—", map_chr(treated, med_iqr)),
    mw(treated[[1]], treated[[2]]),
    "a"
  ),
  t1_row(
    "Hoehn–Yahr stage",
    c("—", map_chr(hy, med_iqr, type = 1)),
    mw(hy[[1]], hy[[2]]),
    "a (observed-value quartiles)"
  ),
  map_dfr(
    list(
      c("UPDRS_III", "UPDRS-III"),
      c("UPDRS_total", "MDS-UPDRS total"),
      c("K_MMSE", "K-MMSE"),
      c("K_MoCA", "K-MoCA"),
      c("CDR", "CDR"),
      c("K_IADL", "K-IADL")
    ),
    function(v) {
      g <- group_values(D, v[1])
      hc_cell <- if (v[1] %in% c("UPDRS_III", "UPDRS_total")) med_iqr(g[[1]]) else "—"

      t1_row(v[2], c(hc_cell, med_iqr(g[[2]]), med_iqr(g[[3]])), mw(g[[2]], g[[3]]), "a")
    }
  ),
  t1_row(
    "n",
    as.character(map_int(G3, ~ sum(D$group == .x))),
    NA_real_,
    sprintf(
      "UPDRS-III and MDS-UPDRS total recorded in %d HC; treated n = %d/%d",
      length(values(D, "UPDRS_III", "Control")),
      length(treated[[1]]),
      length(treated[[2]])
    )
  )
)

VS_HC <- bind_rows(
  vs_hc_cont(age, "Age, years"),
  vs_hc_sex(male_k, male_n, "Male, n (%)"),
  vs_hc_cont(group_values(D, "UPDRS_III"), "UPDRS-III"),
  vs_hc_cont(group_values(D, "UPDRS_total"), "MDS-UPDRS total")
)

# Holm-adjusted p vs HC as extra Table 1 columns (blank for PD-only rows)
vs_wide <- VS_HC %>%
  filter(comparison %in% PAIRS[1:2]) %>%
  select(variable, p_overall, comparison, p_holm) %>%
  pivot_wider(names_from = comparison, values_from = p_holm) %>%
  rename(p_HC_vs_PDNC = `HC vs PD-NC`, p_HC_vs_PDMCI = `HC vs PD-MCI`)

T1 <- T1 %>% left_join(vs_wide, by = "variable")

save_tab(T1, "00_table1.tsv")
save_tab(VS_HC, "00_table1_vs_HC.tsv")
message("table 1 done")


# D. Covariates (Table S7) ----
COV <- tribble(
  ~v, ~label, ~type,
  "GDS", "GDS score", "c",
  "depression_hx", "History of depression", "b",
  "DM", "Diabetes", "b",
  "statin", "Statin use", "b",
  "HTN", "Hypertension", "b",
  "WBC", "WBC, ×10³/µL", "c",
  "neut_pct", "Neutrophils, %", "c",
  "lymph_pct", "Lymphocytes, %", "c",
  "mono_pct", "Monocytes, %", "c",
  "NLR", "Neutrophil-to-lymphocyte ratio", "c",
  "CRP", "CRP, mg/L", "c",
  "CRP_ge1", "CRP ≥1 mg/L", "b",
  "lab_minus_blood_days", "Days between blood count and PBMC sampling", "c"
)

CV <- pmap_dfr(COV, function(v, label, type) {
  a <- values(PT, v, "PD-NC")
  b <- values(PT, v, "PD-MCI")

  if (type == "b") {
    ka <- sum(a == 1)
    kb <- sum(b == 1)

    cells <- c(npct(ka, length(a)), npct(kb, length(b)))
    p <- fisher_p(ka, length(a), kb, length(b))
  } else {
    nd <- if (v %in% c("NLR", "CRP")) 2 else 1

    cells <- c(med_iqr(a, nd = nd), med_iqr(b, nd = nd))
    p <- mw(a, b)
  }

  tibble(
    variable = label,
    PD_NC = cells[1],
    PD_MCI = cells[2],
    p = p,
    n_NC = length(a),
    n_MCI = length(b)
  )
})

save_tab(CV, "00_covariates_PD.tsv")

# E. Session log ----
writeLines(
  c(format(Sys.time()), capture.output(sessionInfo())),
  file.path(TAB, "00_demographics_done.txt")
)

message("done: ", TAB)
