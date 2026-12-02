#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# FFCWS multiverse: early poverty / adversity -> child epigenetic clocks
#
# Data: ICPSR 31622 public use. DS0001 (All Years) + DS0008 (Biomarker).
# Run from anywhere:  Rscript R/02_ffcws_multiverse.R  [n_perm] [seed] [out_dir] [design] [sample]
#   sample: all (default; complete cases per specification) or complete (one fixed sample: children with every
#           exposure, covariate, cell estimate and control observed and a clock at both ages)
#   defaults: 200 permutations, seed 20260928, ~/Desktop/Epigenetics_Multiverse/output, design "main"
#   design: main = 14 poverty / hardship / adversity exposures, no extra control (the original multiverse)
#           mv1  = poverty + economic hardship exposures; control node: none / childhood adversity (ACE share)
#           mv2  = childhood adversity exposures (ACE share, physical abuse, emotional abuse, neglect);
#                  control node: none / mean income-to-needs 0-9 / share of waves in poverty 0-9
#   Permutation k uses seed + k, so seeds for separate runs should differ by more than n_perm.
#
# Decision nodes (every combination is fit):
#   clock      14 clock variables (9 base + 5 PC-adjusted)
#   wave       age 9 (K5) or age 15 (K6) saliva
#   exposure   14 poverty / hardship / adversity definitions, birth to Y9
#   covars     minimal / + race / + perinatal
#   cells      none / saliva panel / EpiDISH
#   technical  pooled + array FE / pooled + batch FE / 450K only / EPIC only
#
# All exposures are oriented so higher = more adversity, then z-scored.
# Clocks are z-scored within wave x array, so betas are in SD per SD.
# Age at saliva collection is in every model (age-acceleration via FWL).
#
# DRAFT. Not yet handled: survey weights, multiple imputation, HC SEs,
# nonlinear age. See TODO at bottom.
#
# v2 (2026-09-29), coding changes after the variable audit (see CODEBOOK.md):
#   - Y1 hardship includes M2H19J-L (moved in, shelter, medical care), matching Y3-Y9
#   - child shaken: code 7 ("yes, but not in the past year") = 1, since at Y3/Y5 that is
#     still within birth-to-9
#   - maternal substance use (1.0%) and partner violence (1.8%) dropped: too rare to estimate
#   - adversity composite = proportion of the 4 remaining items endorsed (>= 3 observed),
#     replacing the 6-item count that treated missing items as 0
#   - poverty ratios between -0.01 and 0 (8 families at Y9; zero/negative income) set to 0,
#     not treated as missing codes
#   - n_perm, seed and output folder are command-line arguments; outputs default to the data folder
# v2.1 (2026-09-30): scripts rebuilt in Epigenetics_Multiverse/R after the original folder was
#   removed; permutation tests also run per clock (clock, wave x clock, construct x clock,
#   exposure x clock). Existing groups are unchanged for a given seed.
# v3 (2026-10-06): design argument (main / mv1 / mv2); 8-category ACE measures; a control node
#   (none / ACE share in mv1; none / mean income-to-needs / share of waves poor in mv2) with
#   permutation groups split by control. design = main reproduces v2.1 exactly.
# v3.1 (2026-10-06): streamlined outputs: multiverse_results.csv, summary_by_group.csv,
#   specification_curve_test.csv, run_info.txt, figures/ (B + I via 03_figures.R). The permutation null,
#   per-clock / per-exposure summaries and the variance table are no longer written (variance still printed).
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(parallel)
})

args   <- commandArgs(trailingOnly = TRUE)
N_PERM <- if (length(args) >= 1) as.integer(args[1]) else 200L
SEED   <- if (length(args) >= 2) as.integer(args[2]) else 20260928L
CORES  <- max(1L, detectCores() - 2L)

root    <- Sys.getenv("FFCWS_MV_ROOT", "~/Desktop/Epigenetics_Multiverse")                # data, scripts and outputs
proj    <- root
icpsr   <- file.path(root, "ICPSR_31622")
out_dir <- if (length(args) >= 3) args[3] else file.path(root, "output")
DESIGN  <- if (length(args) >= 4) args[4] else "main"
SAMPLE  <- if (length(args) >= 5) args[5] else "all"
stopifnot(SAMPLE %in% c("all", "complete"))
stopifnot(DESIGN %in% c("main", "mv1", "mv2"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
writeLines(c(sprintf("n_perm: %d", N_PERM), sprintf("seed: %d (permutation k uses seed + k)", SEED), sprintf("design: %s", DESIGN), sprintf("sample: %s", SAMPLE),
             sprintf("started: %s", format(Sys.time())), sprintf("R: %s", R.version.string)),
           file.path(out_dir, "run_info.txt"))

# ---- 1. Load and merge -------------------------------------------------------

load_icpsr <- function(ds) {
  e <- new.env()
  nm <- load(file.path(icpsr, ds, sprintf("31622-%s-Data.rda", sub("DS", "", ds))), envir = e)
  as.data.table(e[[nm]])
}
a <- load_icpsr("DS0001")
b <- load_icpsr("DS0008")
a[, IDNUM := as.character(IDNUM)]
b[, IDNUM := as.character(IDNUM)]

# ICPSR factors carry the numeric code in the label, e.g. "(1) 1 yes".
# Return the numeric code, with FFCWS missing codes (< 0) set to NA.
num <- function(x) {
  if (is.factor(x)) x <- as.numeric(sub("^\\((-?\\d+)\\).*", "\\1", as.character(x)))
  x <- as.numeric(x)
  x[x < 0] <- NA
  x
}
yes12   <- function(x) { x <- num(x); fifelse(x == 1, 1, fifelse(x == 2, 0, NA_real_)) }  # 1 yes / 2 no
rowmean_min <- function(m, k) { r <- rowMeans(m, na.rm = TRUE); r[rowSums(!is.na(m)) < k] <- NA; r }
any_min     <- function(m, k) { r <- as.numeric(apply(m, 1, function(v) any(v == 1, na.rm = TRUE)))
                                r[rowSums(!is.na(m)) < k] <- NA; r }

# ---- 2. Exposures (birth to Y9) -----------------------------------------------

d <- a[, .(IDNUM)]

# Poverty ratios: tiny negatives (-0.01 to 0) are zero or negative income, not missing codes
pov_num <- function(x) { x <- as.numeric(x); x[x > -0.01 & x < 0] <- 0; x[x < 0] <- NA; x }
pov <- sapply(c("CM1INPOV", "CM2POVCO", "CM3POVCO", "CM4POVCO", "CM5POVCO"), function(v) pov_num(a[[v]]))
neglog <- function(r) -log(pmax(r, 0.05))           # higher = poorer; floor avoids log(0)

d[, pov_birth      := neglog(pov[, 1])]
d[, pov_birth_bin  := as.numeric(pov[, 1] < 1)]
d[, deep_pov_birth := as.numeric(pov[, 1] < 0.5)]
d[, pov_mean_0to9  := neglog(rowmean_min(pov, 3))]
d[, pov_prop_0to9  := rowmean_min(1 * (pov < 1), 3)]
d[, pov_early_0to3 := neglog(rowmean_min(pov[, 1:3], 2))]
d[, pov_mid_5to9   := neglog(rowmean_min(pov[, 4:5], 2))]

# Material hardship: share of items endorsed per wave
hard_items <- list(
  y1 = paste0("M2H19", LETTERS[1:12]),              # J-L (moved in, shelter, medical care) match items at Y3-Y9
  y3 = paste0("M3I23", LETTERS[c(1:8)]),            # I, J = coping (clothes, overtime), not hardship
  y5 = paste0("M4I23", LETTERS[c(1:11, 14)]),       # L, M = coping; O = count of days
  y9 = paste0("M5F23", LETTERS[1:11])               # L = count of days
)
hard <- sapply(hard_items, function(v) rowmean_min(sapply(v, function(i) yes12(a[[i]])), ceiling(length(v) / 2)))
d[, hardship_y9      := hard[, "y9"]]
d[, hardship_cum_1to9 := rowmean_min(hard, 3)]

# Adversity components, birth to Y9 (each 0/1)
fath_jail <- any_min(sapply(c("CM2FFEVJAIL", "CM3FFEVJAIL", "CM4FFEVJAIL", "CM5FFEVJAIL"), function(v) num(a[[v]])), 1)
mat_dep   <- any_min(sapply(c("CM2MD_CASE_CON", "CM3MD_CASE_CON", "CM4MD_CASE_CON", "CM5MD_CASE_CON"), function(v) num(a[[v]])), 1)
# Maternal substance use (CM3ALC_CASE, CM3DRUG_CASE; 1.0%) and partner violence (M3D7I ... M5D20I; 1.8%)
# were dropped in v2: too rare in the clock sample (19 and 32 exposed children) to estimate.
cps       <- num(a$P4J1)
# PCG ever shook child: P3/P4 code 0 = never; P5 code 8 = never; 1-6 = times in past year;
# 7 = yes, but not in the past year (still within birth to Y9, so counted as exposed)
shake_code <- function(x) { x <- num(x); fifelse(x %in% 1:7, 1, fifelse(x %in% c(0, 8), 0, NA_real_)) }
shook     <- any_min(cbind(shake_code(a$P3J3), shake_code(a$P4G3), shake_code(a$P5Q1C)), 1)
# Composite: share of observed items endorsed (need >= 3 of 4), so a missing item is not counted as 0
adv <- cbind(fath_jail, mat_dep, cps, shook)
d[, adversity_prop_0to9 := rowmean_min(adv, 3)]

# The four adversity components, each as its own exposure (0/1, birth to Y9)
d[, `:=`(adv_father_incarc = fath_jail, adv_mat_depression = mat_dep, adv_cps_contact = cps, adv_child_shaken = shook)]

# ---- 2b. Childhood adversity (ACE-style), birth to Y9 (v3, 2026-10-06) ---------------
# Eight categories, each 1 if it happened at any wave (0 if observed at >= 1 wave and never), NA if never observed.
# CTS-PC frequency items (P3J*/P4G* at Y3/Y5: 0 never, 1-6 times in past year, 7 yes but not past year;
# P5Q1* at Y9: 1-6, 7, 8 never) count as yes for codes 1-7.
cts  <- function(v) { x <- num(a[[v]]); fifelse(x %in% 1:7, 1, fifelse(x %in% c(0, 8), 0, NA_real_)) }
ofs  <- function(v) { x <- num(a[[v]]); fifelse(x %in% 1:2, 1, fifelse(x == 3, 0, NA_real_)) }   # often/sometimes/never
ace_phys   <- any_min(sapply(c("P3J3", "P3J4", "P4G3", "P4G4", "P5Q1C", "P5Q1D"), cts), 1)    # shook; hit with belt/hard object
ace_emot   <- any_min(sapply(c("P3J8", "P3J9", "P3J14", "P4G8", "P4G9", "P4G14", "P5Q1H", "P5Q1I", "P5Q1N"), cts), 1)  # swore; threatened to send away; called dumb/lazy
ace_negl   <- any_min(sapply(c(paste0("P3J", 15:18), paste0("P4G", 15:18)), cts), 1)          # home alone; couldn't show love / ensure food / get to doctor (Y3, Y5 only)
ace_dv     <- any_min(sapply(c("M2D6H", "M2D6I", "M2D8H", "M2D8I", "M2E8H", "M2E8I",             # mother slapped/kicked or hit with fist/object
                               "M3D7H", "M3D7I", "M3D9H", "M3D9I", "M3E23H", "M3E23I",          # by father (current or last month of relationship)
                               "M4D7H", "M4D7I", "M4D9H", "M4D9I", "M4E23H", "M4E23I",          # or current partner, often or sometimes
                               "M5C6H", "M5C6I", "M5D20H", "M5D20I"), ofs), 1)
ace_subst  <- any_min(cbind(sapply(c("CM3ALC_CASE", "CM3DRUG_CASE"), function(v) num(a[[v]])),
                            sapply(c("P3J19", "P4G19"), cts)), 1)                               # maternal dependence; too drunk/high to care for child
rel        <- sapply(paste0("CM", 1:5, "RELF"), function(v) num(a[[v]]))
ace_sep    <- any_min(ifelse(is.na(rel), NA, as.numeric(!rel %in% 1:2)), 1)                     # parents not married/cohabiting at any wave
ACE <- cbind(phys = ace_phys, emot = ace_emot, negl = ace_negl, dv = ace_dv, depr = mat_dep, subst = ace_subst,
             incarc = fath_jail, sep = ace_sep)
d[, `:=`(ace_share_0to9 = rowmean_min(ACE, 6), ace_physical_abuse = ace_phys, ace_emotional_abuse = ace_emot,
         ace_neglect = ace_negl)]

if (DESIGN != "main") {
  has_clock <- d$IDNUM %in% b$IDNUM[!is.na(b$K5MK_HORVATH) | !is.na(b$K5ME_HORVATH) | !is.na(b$K6MK_HORVATH) | !is.na(b$K6ME_HORVATH)]
  cat("ACE categories in the clock sample (exposed / observed):\n")
  for (k in colnames(ACE)) cat(sprintf("  %-7s %4d / %4d (%.1f%%)\n", k, sum(ACE[has_clock, k] == 1, na.rm = TRUE),
                                       sum(!is.na(ACE[has_clock, k])), 100 * mean(ACE[has_clock, k], na.rm = TRUE)))
  cat(sprintf("  ACE share: n = %d, mean %.3f\n", sum(!is.na(d$ace_share_0to9[has_clock])), mean(d$ace_share_0to9[has_clock], na.rm = TRUE)))
}

# Control variables (not shuffled in the permutation test; they stay with the child like other covariates)
d[, `:=`(ctrl_ace_share = ace_share_0to9, ctrl_pov_mean = pov_mean_0to9, ctrl_pov_share = pov_prop_0to9)]

CONSTRUCT <- c(pov_birth = "poverty", pov_birth_bin = "poverty", deep_pov_birth = "poverty",
               pov_mean_0to9 = "poverty", pov_prop_0to9 = "poverty", pov_early_0to3 = "poverty",
               pov_mid_5to9 = "poverty",
               hardship_y9 = "hardship", hardship_cum_1to9 = "hardship",
               adversity_prop_0to9 = "adversity", adv_father_incarc = "adversity",
               adv_mat_depression = "adversity", adv_cps_contact = "adversity",
               adv_child_shaken = "adversity",
               ace_share_0to9 = "ace", ace_physical_abuse = "ace", ace_emotional_abuse = "ace", ace_neglect = "ace")
EXPOSURES <- switch(DESIGN,
  main = names(CONSTRUCT)[CONSTRUCT %in% c("poverty", "hardship", "adversity")],
  mv1  = names(CONSTRUCT)[CONSTRUCT %in% c("poverty", "hardship")],
  mv2  = names(CONSTRUCT)[CONSTRUCT == "ace"])
CONTROLS <- switch(DESIGN,
  main = list(no_ctrl = character(0)),
  mv1  = list(no_ctrl = character(0), ace_ctrl = "ctrl_ace_share"),
  mv2  = list(no_ctrl = character(0), povmean_ctrl = "ctrl_pov_mean", povshare_ctrl = "ctrl_pov_share"))

# ---- 3. Covariates -----------------------------------------------------------

d[, sex_girl   := as.numeric(num(a$CM1BSEX) == 2)]
d[num(a$CM1BSEX) == 3, sex_girl := NA]              # multiple births: drop
d[, race       := factor(num(a$CM1ETHRACE), 1:4, c("white", "black", "hispanic", "other"))]
d[, mom_age    := num(a$CM1AGE)]
d[, prenat_smk := as.numeric(num(a$M1G4) %in% 1:3)]
d[is.na(num(a$M1G4)), prenat_smk := NA]
d[, lbw        := num(a$CM1LBW)]

COVSETS <- list(
  minimal   = c("sex_girl"),
  race      = c("sex_girl", "race"),
  perinatal = c("sex_girl", "race", "mom_age", "prenat_smk", "lbw")
)

# ---- 4. Clocks: long format, one row per child x wave --------------------------

CLOCKS <- c("HORVATH", "SKINBLOOD", "PEDBE", "HANNUM", "BIO4HASTATIC", "PHENOAGE", "GRIM",
            "POAM38", "POAM45", "PCHORVATH1", "PCHORVATH2", "PCHANNUM", "PCPHENOAGE", "PCGRIM")
# Clock families: report and test separately; they are not interchangeable outcomes.
FAMILY <- c(HORVATH = "1st gen", SKINBLOOD = "1st gen", HANNUM = "1st gen", BIO4HASTATIC = "1st gen",
            PCHORVATH1 = "1st gen", PCHORVATH2 = "1st gen", PCHANNUM = "1st gen",
            PEDBE = "pediatric", PHENOAGE = "2nd gen", PCPHENOAGE = "2nd gen",
            GRIM = "2nd gen", PCGRIM = "2nd gen", POAM38 = "pace", POAM45 = "pace")
TECH  <- c("AGE", "BATCH", "EPITHELIAL", "EPI", "FIB")

ARRAYS <- c(MK = "450K", ME = "EPIC")
clock_long <- rbindlist(lapply(c("K5", "K6"), function(k) {
  rbindlist(lapply(names(ARRAYS), function(ak) {
    arr  <- ARRAYS[[ak]]
    cols <- paste0(k, ak, "_", c(CLOCKS, TECH))
    x <- b[, c("IDNUM", cols), with = FALSE]
    setnames(x, cols, c(CLOCKS, TECH))
    x <- x[!is.na(HORVATH)]
    x[, `:=`(wave = fifelse(k == "K5", "age9", "age15"), array = arr)]
    x
  }))
}))
clock_long[, BATCH := factor(BATCH)]
# z-score each clock within wave x array (clocks differ in scale across arrays)
clock_long[, (CLOCKS) := lapply(.SD, function(v) as.numeric(scale(v))), by = .(wave, array), .SDcols = CLOCKS]

dat <- merge(clock_long, d, by = "IDNUM", all.x = TRUE)
if (SAMPLE == "complete") {        # one fixed group of children for every specification (v3.2, 2026-11-12)
  need <- unique(c(EXPOSURES, unlist(COVSETS), "EPITHELIAL", "EPI", "FIB", "AGE", "BATCH", unlist(CONTROLS)))
  ok   <- dat[, .(ok = all(complete.cases(.SD)) & uniqueN(wave) == 2), by = IDNUM, .SDcols = need]
  dat  <- dat[IDNUM %in% ok[ok == TRUE, IDNUM]]
  cat(sprintf("Fixed complete-data sample: %d children (%d on 450K, %d on EPIC)\n", uniqueN(dat$IDNUM),
              dat[array == "450K", uniqueN(IDNUM)], dat[array == "EPIC", uniqueN(IDNUM)]))
}
# z-score exposures in the clock sample, per wave
dat[, (EXPOSURES) := lapply(.SD, function(v) as.numeric(scale(v))), by = wave, .SDcols = EXPOSURES]

cat(sprintf("Clock rows: %d (age9 %d, age15 %d); unique children %d\n",
            nrow(dat), dat[wave == "age9", .N], dat[wave == "age15", .N], uniqueN(dat$IDNUM)))

# ---- 5. Specification grid ---------------------------------------------------

CELLS <- list(none = character(0), saliva = "EPITHELIAL", epidish = c("EPI", "FIB"))
TECHS <- c("pooled_arrayFE", "pooled_batchFE", "450K_only", "EPIC_only")

grid <- CJ(clock = CLOCKS, wave = c("age9", "age15"), exposure = EXPOSURES,
           covars = names(COVSETS), cells = names(CELLS), technical = TECHS, control = names(CONTROLS), sorted = FALSE)
grid[, `:=`(family = FAMILY[clock], construct = CONSTRUCT[exposure])]
cat(sprintf("Specifications: %d\n", nrow(grid)))

# ---- 6. Fast OLS -------------------------------------------------------------

ols <- function(y, X) {
  q <- qr(X)
  if (q$rank < ncol(X)) return(c(NA, NA, NA))
  bhat <- qr.coef(q, y)
  res  <- y - X %*% bhat
  df   <- nrow(X) - ncol(X)
  s2   <- sum(res^2) / df
  se   <- sqrt(s2 * diag(chol2inv(q$qr))[2])
  c(bhat[2], se, df)
}

build <- function(g) {
  sub <- dat[wave == g$wave]
  if (g$technical == "450K_only") sub <- sub[array == "450K"]
  if (g$technical == "EPIC_only") sub <- sub[array == "EPIC"]
  rhs <- c(g$exposure, "AGE", COVSETS[[g$covars]], CELLS[[g$cells]], CONTROLS[[g$control]])
  if (g$technical == "pooled_arrayFE") rhs <- c(rhs, "array")
  if (g$technical == "pooled_batchFE") rhs <- c(rhs, "BATCH")      # batch is nested in array
  keep <- complete.cases(sub[, c(g$clock, rhs), with = FALSE])
  sub  <- droplevels(sub[keep])                                    # unused batch levels -> rank deficiency
  X <- model.matrix(reformulate(rhs), data = sub)                  # exposure is column 2
  list(y = sub[[g$clock]], X = X, n = nrow(sub))
}

fit_grid <- function() {
  t(vapply(seq_len(nrow(grid)), function(i) { dm <- build(grid[i]); c(ols(dm$y, dm$X), dm$n) }, numeric(4)))
}

t0 <- Sys.time()
res <- fit_grid()
grid[, `:=`(beta = res[, 1], se = res[, 2], df = res[, 3], n = res[, 4])]
grid[, `:=`(t = beta / se, p = 2 * pt(-abs(beta / se), df),
            lo = beta - 1.96 * se, hi = beta + 1.96 * se)]
cat(sprintf("Fit %d models in %.1f s\n", nrow(grid), as.numeric(Sys.time() - t0, units = "secs")))

fwrite(grid, file.path(out_dir, "multiverse_results.csv"))

# ---- 7. Summaries ------------------------------------------------------------
# Every summary and test is produced pooled across waves and separately for age 9 and age 15.
# Group labels: keys not in a grouping are "all". When a grouping includes clock, family is
# filled from the clock (as construct is filled from the exposure), so rows stay readable.

stats_of <- function(y) y[, .(n_specs = .N, median_beta = median(b, na.rm = TRUE),
                              share_pos = mean(b > 0, na.rm = TRUE),
                              share_sig_pos = mean(p < .05 & b > 0, na.rm = TRUE),
                              share_sig_neg = mean(p < .05 & b < 0, na.rm = TRUE))]
# Groupings summarised and permutation-tested. Keys not in a grouping are set to "all".
KEYS <- c("wave", "construct", "exposure", "family", "clock", "control")
GROUPINGS <- list(character(0), "family", "wave", c("wave", "family"),
                  "construct", c("construct", "family"), c("wave", "construct", "family"),
                  "exposure", c("exposure", "family"),
                  "clock", c("wave", "clock"), c("construct", "clock"), c("exposure", "clock"))
if (length(CONTROLS) > 1)                       # with vs without the control, for every main split
  GROUPINGS <- c(GROUPINGS, list("control", c("control", "family"), c("control", "wave", "family"),
                                 c("control", "construct", "family"), c("control", "exposure", "family"),
                                 c("control", "clock")))
group_stats <- function(x) {                    # x: wave, construct, exposure, family, clock, control, b, p
  rbindlist(lapply(GROUPINGS, function(g) {
    r <- if (length(g)) x[, stats_of(.SD), by = g] else x[, stats_of(.SD)]
    for (k in setdiff(KEYS, g)) set(r, j = k, value = "all")
    setcolorder(r, KEYS)
  }), use.names = TRUE)
}
fill_keys <- function(r) {
  r[exposure != "all", construct := CONSTRUCT[exposure]]
  r[clock != "all", family := FAMILY[clock]]
  r
}

obs <- fill_keys(group_stats(grid[, .(wave, construct, exposure, family, clock, control, b = beta, p)]))
fwrite(obs, file.path(out_dir, "summary_by_group.csv"))
print(obs[exposure == "all" & clock == "all" & wave == "all" & control == "all"][order(construct, -median_beta)])

# Which decisions drive the spread? Share of variance in beta explained by each node,
# pooled and within each wave.
eta2_of <- function(g, f) {
  a <- anova(lm(f, data = g))
  data.table(node = rownames(a), eta2 = a$`Sum Sq` / sum(a$`Sum Sq`))
}
ctl  <- if (length(CONTROLS) > 1) " + control" else ""
eta2 <- rbind(
  eta2_of(grid, as.formula(paste("beta ~ clock + wave + exposure + covars + cells + technical", ctl)))[, wave := "all"],
  rbindlist(lapply(c("age9", "age15"), function(w)
    eta2_of(grid[wave == w], as.formula(paste("beta ~ clock + exposure + covars + cells + technical", ctl)))[, wave := w])))
print(dcast(eta2, node ~ wave, value.var = "eta2"))

# ---- 8. Specification curve inference (permutation) ---------------------------
# Null: shuffle the exposure block across children (within wave), refit every spec,
# record median beta and share of significant same-sign results for every group.
# Compare to observed. Simpler than Simonsohn et al.'s under-the-null bootstrap; see TODO.

perm_stats <- function(seed) {
  set.seed(seed)
  sh <- copy(dat)
  for (w in c("age9", "age15")) {
    idx  <- sh$wave == w
    ids  <- unique(sh$IDNUM[idx])
    map  <- setNames(sample(ids), ids)                      # child -> donor child
    expo <- d[match(map[sh$IDNUM[idx]], IDNUM), ..EXPOSURES]
    expo <- expo[, lapply(.SD, function(v) as.numeric(scale(v)))]
    sh[idx, (EXPOSURES) := expo]
  }
  dat_bak <- dat; dat <<- sh
  on.exit(dat <<- dat_bak)
  r <- fit_grid()
  out <- group_stats(data.table(wave = grid$wave, construct = grid$construct, exposure = grid$exposure,
                                family = grid$family, clock = grid$clock, control = grid$control,
                                b = r[, 1], p = 2 * pt(-abs(r[, 1] / r[, 2]), r[, 3])))
  fill_keys(out)[, perm := seed][]
}

if (N_PERM > 0) {
  t0 <- Sys.time()
  perm <- rbindlist(mclapply(SEED + seq_len(N_PERM), perm_stats, mc.cores = CORES))
  m <- merge(perm, obs[, c(KEYS, "median_beta", "share_sig_pos", "share_sig_neg"), with = FALSE],
             by = KEYS, suffixes = c("_null", "_obs"))
  test <- m[, .(obs_median        = median_beta_obs[1],
                p_median          = (1 + sum(abs(median_beta_null) >= abs(median_beta_obs[1]))) / (N_PERM + 1),
                obs_share_sig_pos = share_sig_pos_obs[1],
                p_share_sig_pos   = (1 + sum(share_sig_pos_null >= share_sig_pos_obs[1])) / (N_PERM + 1),
                obs_share_sig_neg = share_sig_neg_obs[1],
                p_share_sig_neg   = (1 + sum(share_sig_neg_null >= share_sig_neg_obs[1])) / (N_PERM + 1)),
            by = KEYS]
  fwrite(test[, n_perm := N_PERM], file.path(out_dir, "specification_curve_test.csv"))
  cat(sprintf("Permutations: %d in %.1f min\n", N_PERM, as.numeric(Sys.time() - t0, units = "mins")))
  print(test[exposure == "all" & clock == "all" & wave == "all" & control == "all"])
}

# ---- 9. Figures ----------------------------------------------------------------
# B (main figure, by clock family) and I (each clock without / with the control): R/04_figures.R

if (N_PERM > 0) source(file.path(proj, "R", "03_figures.R")) else
  cat("Figures skipped: they need permutation p-values (run with n_perm > 0)\n")

cat("Outputs written to", normalizePath(out_dir), "\n")

# ---- TODO --------------------------------------------------------------------
# 1. Survey weights (P5NATWT / P6NATWT, replicate weights) as a decision node.
# 2. Multiple imputation vs complete case as a decision node (needs mice).
# 3. HC3 standard errors; cluster by IDNUM if stacking waves.
# 4. Simonsohn et al. (2020) bootstrap under the null instead of exposure permutation.
# 5. Longitudinal models: stack age9 + age15 with child random intercepts (lme4)
#    to test change in acceleration; add Y15 poverty (CP6POVCO) as a recency exposure.
# 6. Telomere branch: K5_ADJTL, K6_TL (log-transform per documentation).
