# A. Packages and config ----
suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(readr)
  library(tibble)
  library(brms)
  library(rstan)
  library(bayestestR)
  library(posterior)
})

args <- commandArgs(FALSE)
file_arg <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
SCRIPTS <- if (length(file_arg) > 0) dirname(normalizePath(file_arg)) else getwd()
VERSION <- dirname(SCRIPTS)
PROJECT <- dirname(VERSION)

MASTER <- file.path(PROJECT, "DATABASE_ALL", "IP-Master_v3_2026-11-10.xlsx")
TAB <- file.path(VERSION, "output", "tables")
CACHE <- file.path(VERSION, "output", "bayes_cache")
dir.create(TAB, recursive = TRUE, showWarnings = FALSE)
dir.create(CACHE, recursive = TRUE, showWarnings = FALSE)

SEED <- 20260923
CHAINS <- 4
ITER <- 6000
WARMUP <- 1000
ADAPT <- 0.99
ROPE <- 0.1
ESS_MIN <- 10000

options(mc.cores = 4)
rstan_options(auto_write = FALSE)


# B. Helpers ----
z <- function(x) {
  (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
}

describe <- function(x, model, quantity) {
  h <- hdi(x, ci = 0.95)
  rope_pct <- rope(x, range = c(-ROPE, ROPE), ci = 1)$ROPE_Percentage

  tibble(
    model = model,
    quantity = quantity,
    median = median(x),
    hdi_low = h$CI_low,
    hdi_high = h$CI_high,
    pd = as.numeric(p_direction(x)),
    rope_pct = 100 * as.numeric(rope_pct)
  )
}

check <- function(f, model, pars, n) {
  cv <- summarise_draws(as_draws_df(f), default_convergence_measures())
  target <- cv %>% filter(variable %in% pars)

  divergent <- nuts_params(f) %>%
    filter(Parameter == "divergent__") %>%
    pull(Value) %>%
    sum()

  max_rhat <- max(cv$rhat, na.rm = TRUE)

  tibble(
    model = model,
    n = n,
    divergent = divergent,
    max_rhat = max_rhat,
    min_ess_bulk = min(target$ess_bulk),
    min_ess_tail = min(target$ess_tail),
    pass = divergent == 0 &
      max_rhat <= 1.01 &
      min(target$ess_bulk) >= ESS_MIN &
      min(target$ess_tail) >= ESS_MIN
  )
}

fit_until_ok <- function(formula, data, pars, label) {
  for (attempt in 1:3) {
    n_iter <- WARMUP + (ITER - WARMUP) * 2^(attempt - 1)
    cache <- file.path(CACHE, paste0(gsub("[^A-Za-z0-9]+", "_", label), "_", n_iter))

    f <- brm(
      formula,
      data = data,
      prior = set_prior("normal(0, 1.5)", class = "b"),
      family = student(),
      seed = SEED,
      chains = CHAINS,
      iter = n_iter,
      warmup = WARMUP,
      refresh = 0,
      silent = 2,
      backend = "rstan",
      file = cache,
      file_refit = "on_change",
      control = list(
        adapt_delta = if (attempt == 1) ADAPT else 0.999,
        max_treedepth = 13
      )
    )

    if (isTRUE(check(f, label, pars, nrow(data))$pass)) {
      return(f)
    }

    message("more draws needed for ", label)
  }

  stop("convergence criteria not met: ", label)
}


# C. Load data ----
d <- read_excel(MASTER, sheet = "ANALYSIS", guess_max = 100000) %>%
  filter(in_primary == 1) %>%
  select(key, group, IPI, Age, male) %>%
  mutate(
    G = factor(
      recode(group, "PD-NC" = "PDNC", "PD-MCI" = "PDMCI"),
      levels = c("Control", "PDNC", "PDMCI")
    ),
    PD = as.integer(G != "Control"),
    IP_z = z(IPI),
    age_z = z(Age)
  ) %>%
  drop_na(IP_z, age_z, male)

# D. M1: IPI ~ group ----
RESULTS <- list()
QC <- list()

keep <- function(result, qc) {
  RESULTS[[length(RESULTS) + 1]] <<- result
  QC[[length(QC) + 1]] <<- qc

  write_tsv(bind_rows(RESULTS), file.path(TAB, "03_bayes_results.tsv"))
  write_tsv(bind_rows(QC), file.path(TAB, "03_bayes_qc.tsv"))
}

GROUP_PARS <- c("b_GPDNC", "b_GPDMCI")

label <- "M1 IPI ~ group | primary"
f <- fit_until_ok(IP_z ~ G + age_z + male, d, GROUP_PARS, label)
dr <- as_draws_df(f)

keep(
  bind_rows(
    describe(dr$b_GPDNC, label, "PD-NC - Control"),
    describe(dr$b_GPDMCI, label, "PD-MCI - Control"),
    describe(dr$b_GPDMCI - dr$b_GPDNC, label, "PD-MCI - PD-NC")
  ),
  check(f, label, GROUP_PARS, nrow(d))
)

message(label, " done (n = ", nrow(d), ")")

# E. M1b: pooled PD ----
label <- "M1b IPI ~ pooled PD | primary"
f <- fit_until_ok(IP_z ~ PD + age_z + male, d, "b_PD", label)

keep(
  describe(as_draws_df(f)$b_PD, label, "PD - Control"),
  check(f, label, "b_PD", nrow(d))
)

# F. Session log ----
writeLines(
  c(format(Sys.time()), capture.output(sessionInfo())),
  file.path(TAB, "03_bayes_done.txt")
)

message("done: ", TAB)
