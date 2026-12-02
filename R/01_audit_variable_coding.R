#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Audit of variable coding for the FFCWS multiverse and replication scripts.
# Run: Rscript R/01_audit_variable_coding.R > output/variable_coding_audit.txt
#
# For every raw variable used, prints its label and every value with its count
# and the numeric code the scripts extract (flags values the parser cannot read).
# Then rebuilds each derived variable independently and cross-tabs it against
# its raw inputs, restricted to children with any clock where noted.
# Companion to CODEBOOK.md. Reads data only; writes nothing. (Rebuilt 2026-09-30 from the v1 copy + recorded v2 edits.)
# ---------------------------------------------------------------------------

suppressPackageStartupMessages(library(data.table))
root  <- Sys.getenv("FFCWS_MV_ROOT", "~/Desktop/Epigenetics_Multiverse")
icpsr <- file.path(root, "ICPSR_31622")
load_icpsr <- function(ds) { e <- new.env(); nm <- load(file.path(icpsr, ds, sprintf("31622-%s-Data.rda", sub("DS", "", ds))), envir = e); as.data.table(e[[nm]]) }
a <- load_icpsr("DS0001"); b <- load_icpsr("DS0008")
a[, IDNUM := as.character(IDNUM)]; b[, IDNUM := as.character(IDNUM)]
b <- b[match(a$IDNUM, b$IDNUM)]                       # align rows by ID (files are not in the same order)
stopifnot(identical(a$IDNUM, b$IDNUM))

# Same rule as the analysis scripts: code in leading "(n)", negatives -> NA
num <- function(x) { if (is.factor(x)) x <- as.numeric(sub("^\\((-?\\d+)\\).*", "\\1", as.character(x))); x <- as.numeric(x); x[x < 0] <- NA; x }
lab <- function(v) { l <- attr(a, "variable.labels")[v]; if (is.null(l) || is.na(l)) "" else l }
hdr <- function(s) cat("\n", strrep("=", 78), "\n", s, "\n", strrep("=", 78), "\n", sep = "")

any_clock <- !is.na(b$K5MK_HORVATH) | !is.na(b$K5ME_HORVATH) | !is.na(b$K6MK_HORVATH) | !is.na(b$K6ME_HORVATH)
cat("Children:", nrow(a), " with any clock:", sum(any_clock), "\n")

# ---- 1. Raw variables --------------------------------------------------------------
RAW <- c(
  # poverty (income-to-poverty ratio), birth, 1, 3, 5, 9
  "CM1INPOV", "CM2POVCO", "CM3POVCO", "CM4POVCO", "CM5POVCO",
  # material hardship items (1 yes / 2 no)
  paste0("M2H19", LETTERS[1:12]), paste0("M3I23", LETTERS[1:10]), paste0("M4I23", LETTERS[1:14]), paste0("M5F23", LETTERS[1:11]),
  # adversity components
  paste0("CM", 2:5, "FFEVJAIL"), paste0("CM", 2:5, "MD_CASE_CON"), "CM3ALC_CASE", "CM3DRUG_CASE",
  "M3D7I", "M4D7I", "M4E23I", "M5C6I", "M5D20I", "P4J1", "P3J3", "P4G3", "P5Q1C",
  # covariates (multiverse)
  "CM1BSEX", "CM1ETHRACE", "CM1AGE", "M1G4", "CM1LBW",
  # covariates (replications only)
  "CK6ETHRACE", "CM1EDU", "CF1EDU", "CM1RELF", "CM1HHINC", "K5F1L", "P5H23", "CH5CBMI")

hdr("1. RAW VARIABLES: label, values, parsed code (all 4,898 children)")
for (v in RAW) {
  x <- a[[v]]
  cat(sprintf("\n-- %s  [%s]  %s\n", v, class(x)[1], lab(v)))
  if (is.factor(x)) {
    t <- table(x, useNA = "ifany"); t <- t[t > 0]
    code <- num(factor(names(t), levels = names(t)))
    unparsed <- !grepl("^\\(-?\\d+\\)", names(t)) & !is.na(names(t))
    print(data.table(value = names(t), n = as.integer(t), code_used = code,
                     flag = fifelse(unparsed, "UNPARSED", "")), row.names = FALSE)
  } else {
    cat(sprintf("   numeric: n valid (>=0) = %d; negative codes = %d; NA = %d; range of valid = %s\n",
                sum(x >= 0, na.rm = TRUE), sum(x < 0, na.rm = TRUE), sum(is.na(x)),
                paste(signif(range(x[x >= 0], na.rm = TRUE), 4), collapse = " to ")))
    print(table(negative_code = x[x < 0 & !is.na(x)]))
  }
}

# ---- 2. Derived variables, rebuilt and cross-tabbed ------------------------------------
hdr("2. DERIVED VARIABLES (rebuilt here; cross-tabs vs raw inputs)")
ct <- function(...) print(table(..., useNA = "ifany"))
yes12 <- function(x) { x <- num(x); fifelse(x == 1, 1, fifelse(x == 2, 0, NA_real_)) }
rowmean_min <- function(m, k) { r <- rowMeans(m, na.rm = TRUE); r[rowSums(!is.na(m)) < k] <- NA; r }
any_min <- function(m, k) { r <- as.numeric(apply(m, 1, function(v) any(v == 1, na.rm = TRUE))); r[rowSums(!is.na(m)) < k] <- NA; r }
neglog <- function(r) -log(pmax(r, 0.05))
desc <- function(nm, x) cat(sprintf("%-22s n=%4d (clock sample %4d)  mean=%.3f  sd=%.3f  min=%.3f  max=%.3f\n", nm,
                                    sum(!is.na(x)), sum(!is.na(x[any_clock])), mean(x, na.rm = TRUE), sd(x, na.rm = TRUE),
                                    min(x, na.rm = TRUE), max(x, na.rm = TRUE)))

pov_num <- function(x) { x <- as.numeric(x); x[x > -0.01 & x < 0] <- 0; x[x < 0] <- NA; x }   # v2: tiny negatives = 0
pov <- sapply(c("CM1INPOV", "CM2POVCO", "CM3POVCO", "CM4POVCO", "CM5POVCO"), function(v) pov_num(a[[v]]))
cat("\n-- Poverty ratio waves observed per child (0-5):\n"); ct(rowSums(!is.na(pov)))
cat("   Ratios at 0 (floored to 0.05 before -log):", sum(pov == 0, na.rm = TRUE), "  below 0.05:", sum(pov < .05, na.rm = TRUE), "\n")
D <- data.table(
  pov_birth = neglog(pov[, 1]), pov_birth_bin = as.numeric(pov[, 1] < 1), deep_pov_birth = as.numeric(pov[, 1] < .5),
  pov_mean_0to9 = neglog(rowmean_min(pov, 3)), pov_prop_0to9 = rowmean_min(1 * (pov < 1), 3),
  pov_early_0to3 = neglog(rowmean_min(pov[, 1:3], 2)), pov_mid_5to9 = neglog(rowmean_min(pov[, 4:5], 2)))
cat("\n-- pov_birth_bin vs CM1INPOV bands:\n"); ct(cut(pov[, 1], c(-Inf, .5, 1, 2, Inf), right = FALSE), D$pov_birth_bin)
cat("\n-- Sign check: cor(pov_birth, CM1INPOV) should be strongly negative:", round(cor(D$pov_birth, pov[, 1], use = "pair"), 3), "\n")

hard_items <- list(y1 = paste0("M2H19", LETTERS[1:12]), y3 = paste0("M3I23", LETTERS[1:8]),
                   y5 = paste0("M4I23", LETTERS[c(1:11, 14)]), y9 = paste0("M5F23", LETTERS[1:11]))
cat("\n-- Hardship items used per wave (min items observed = half, rounded up):\n"); print(sapply(hard_items, paste, collapse = " "))
cat("   Not used: M3I23I-J, M4I23L-M (coping), M4I23O, M5F23L (day counts)\n")
hard <- sapply(hard_items, function(v) rowmean_min(sapply(v, function(i) yes12(a[[i]])), ceiling(length(v) / 2)))
D[, hardship_y9 := hard[, "y9"]][, hardship_cum_1to9 := rowmean_min(hard, 3)]
cat("   Waves of hardship observed per child:\n"); ct(rowSums(!is.na(hard)))

jail <- sapply(paste0("CM", 2:5, "FFEVJAIL"), function(v) num(a[[v]]))
dep  <- sapply(paste0("CM", 2:5, "MD_CASE_CON"), function(v) num(a[[v]]))
sub  <- sapply(c("CM3ALC_CASE", "CM3DRUG_CASE"), function(v) num(a[[v]]))
ipv  <- sapply(c("M3D7I", "M4D7I", "M4E23I", "M5C6I", "M5D20I"), function(v) { x <- num(a[[v]]); fifelse(x %in% 1:2, 1, fifelse(x == 3, 0, NA_real_)) })
shk  <- function(x) { x <- num(x); fifelse(x %in% 1:7, 1, fifelse(x %in% c(0, 8), 0, NA_real_)) }   # v2: 7 (not past year) = 1
shake <- cbind(P3J3 = shk(a$P3J3), P4G3 = shk(a$P4G3), P5Q1C = shk(a$P5Q1C))
D[, `:=`(adv_father_incarc = any_min(jail, 1), adv_mat_depression = any_min(dep, 1), adv_mat_substance = any_min(sub, 1),
         adv_partner_violence = any_min(ipv, 1), adv_cps_contact = num(a$P4J1), adv_child_shaken = any_min(shake, 1))]
adv <- as.matrix(D[, .(adv_father_incarc, adv_mat_depression, adv_mat_substance, adv_partner_violence, adv_cps_contact, adv_child_shaken)])
# v2 composite: share of the 4 retained items endorsed, >= 3 observed (substance use and partner violence
# are still built above for the audit but are no longer analysis exposures)
D[, adversity_prop_0to9 := rowmean_min(adv[, c("adv_father_incarc", "adv_mat_depression", "adv_cps_contact", "adv_child_shaken")], 3)]

cat("\n-- Father incarceration: waves observed x derived\n"); ct(rowSums(!is.na(jail)), D$adv_father_incarc)
cat("\n-- Shaking recode, raw code -> 0/1 (v2: code 7 = 'yes, not past year' -> 1):\n")
for (v in c("P3J3", "P4G3", "P5Q1C")) { cat(v, "\n"); ct(raw = num(a[[v]]), coded = shk(a[[v]])) }
cat("\n-- Partner violence recode (1 often, 2 sometimes -> 1; 3 never -> 0):\n")
for (v in colnames(ipv)) { cat(v, "\n"); ct(raw = num(a[[v]]), coded = ipv[, v]) }
cat("\n-- Retained adversity items observed per child (proportion needs >= 3 of 4):\n"); ct(rowSums(!is.na(adv[, c(1, 2, 5, 6)])))

cat("\n-- Summary of every derived exposure (all children; n in clock sample in brackets):\n")
for (v in names(D)) desc(v, D[[v]])
cat("\n-- Exposed cases in the clock sample for binary exposures:\n")
for (v in c("pov_birth_bin", "deep_pov_birth", colnames(adv)))
  cat(sprintf("%-22s %4d of %4d (%.1f%%)\n", v, sum(D[[v]][any_clock] == 1, na.rm = TRUE), sum(!is.na(D[[v]][any_clock])), 100 * mean(D[[v]][any_clock], na.rm = TRUE)))

cat("\n-- Correlations among exposures (clock sample, pairwise):\n")
print(round(cor(D[any_clock], use = "pairwise"), 2))

hdr("3. COVARIATES")
cat("-- sex_girl from CM1BSEX (3 = multiple birth -> NA):\n"); ct(num(a$CM1BSEX))
cat("-- prenat_smk from M1G4 (1-3 any smoking -> 1, 4 none -> 0):\n"); ct(raw = num(a$M1G4), coded = fifelse(num(a$M1G4) %in% 1:3, 1, fifelse(num(a$M1G4) == 4, 0, NA_real_)))
cat("-- lbw = CM1LBW (0/1):\n"); ct(num(a$CM1LBW))
cat("-- race = CM1ETHRACE (1 white, 2 black, 3 hispanic, 4 other):\n"); ct(num(a$CM1ETHRACE))
cat("-- mom_age = CM1AGE:\n"); print(summary(num(a$CM1AGE)))
cat("-- married0 = CM1RELF == 1 (Assari):\n"); ct(num(a$CM1RELF))
cat("-- child race CK6ETHRACE (Wang):\n"); ct(num(a$CK6ETHRACE))
cat("-- CH5CBMI (Del Toro BMI):\n"); print(summary(num(a$CH5CBMI)))
cat("-- P5H23 puberty (1 much earlier ... 5 much later; used as numeric):\n"); ct(num(a$P5H23))

hdr("4. CLOCK FILE (DS0008)")
for (k in c("K5", "K6")) for (ar in c("MK", "ME")) {
  h <- b[[paste0(k, ar, "_HORVATH")]]; ag <- b[[paste0(k, ar, "_AGE")]]; bt <- b[[paste0(k, ar, "_BATCH")]]
  cat(sprintf("%s%s: n=%d  age %.2f-%.2f (mean %.2f)  batches %s\n", k, ar, sum(!is.na(h)), min(ag, na.rm = TRUE), max(ag, na.rm = TRUE),
              mean(ag, na.rm = TRUE), paste(sort(unique(bt)), collapse = ",")))
}
cat("Children on 450K at one age and EPIC at the other:",
    sum((!is.na(b$K5MK_HORVATH) & !is.na(b$K6ME_HORVATH)) | (!is.na(b$K5ME_HORVATH) & !is.na(b$K6MK_HORVATH))), "\n")
cat("Negative values (kept, they are real): PHENOAGE", sum(b$K5ME_PHENOAGE < 0 | b$K6ME_PHENOAGE < 0 | b$K5MK_PHENOAGE < 0 | b$K6MK_PHENOAGE < 0, na.rm = TRUE), "\n")
