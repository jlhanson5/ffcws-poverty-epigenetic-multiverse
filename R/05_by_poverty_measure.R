#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# One poverty measure held fixed, every other fork varied (poverty multiverse, mv1).
# Reads saved results only; no refitting.
# Rscript R/05_by_poverty_measure.R [out_dir]   (default output/mv1_poverty)
#
# Writes to <out_dir>/figures_by_poverty_measure/ (outside figures/, which 03_figures.R wipes):
#   P0_all_measures_overview.png    one column per poverty measure (all clocks pooled within each)
#   P1_..P9_<measure>.png           classic spec curve for one measure: one column per clock family;
#                                   dashboard rows = clock, adversity control, age, covariates, cells, array/batch
# Column headers: median, share significant, permutation p for the median (500 permutations, from
# specification_curve_test.csv; exposure x family groups).
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
proj <- Sys.getenv("FFCWS_MV_ROOT", "~/Desktop/Epigenetics_Multiverse")
a  <- commandArgs(trailingOnly = TRUE)
od <- if (length(a)) a[1] else file.path(proj, "output", "mv1_poverty")
fig <- file.path(od, "figures_by_poverty_measure"); figH <- file.path(od, "heatmaps_by_age"); dir.create(figH, showWarnings = FALSE); dir.create(fig, showWarnings = FALSE, recursive = TRUE)
source(file.path(proj, "R", "helper_labels.R"))

FAM_SHORT <- c(pace = "Pace", "2nd gen" = "2nd gen", pediatric = "Pediatric", "1st gen" = "1st gen")
SIG_COLS  <- c("Significant +" = "#B2182B", "Not significant" = "grey75", "Significant -" = "#2166AC")
res <- fread(file.path(od, "multiverse_results.csv"))[!is.na(beta)]
res[, `:=`(sig = factor(fifelse(p < .05, fifelse(beta > 0, "Significant +", "Significant -"), "Not significant"), names(SIG_COLS)),
           fam = factor(FAM_SHORT[family], FAM_SHORT))]
perm <- fread(file.path(od, "specification_curve_test.csv"))
EXPOS <- intersect(names(EXPO_LAB), unique(res$exposure))

YLAB <- "Effect of poverty on clock (std. beta)"
CAPTION <- paste("Positive = more poverty goes with older / faster epigenetic aging. Std. beta per SD of exposure, in clock SDs.",
                 "\nIncome-to-needs ratios are reversed so higher = poorer. Dashed line = median; perm p from 500 permutations.")
theme_g <- function(base = 12) theme_minimal(base_size = base) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"), plot.title.position = "plot",
        plot.caption = element_text(colour = "grey40", hjust = 0), strip.text = element_text(face = "bold"), legend.position = "top")

dash_of <- function(x, nodes, cols) {
  dd <- rbindlist(lapply(nodes, function(nd)
    cbind(x[, .(rank, sig, node = NODE_LAB[[nd]], choice = unname(choice_levels(nd)[as.character(get(nd))]))], x[, cols, with = FALSE])))
  dd[, `:=`(node = factor(node, NODE_LAB[nodes]),
            choice = factor(choice, unique(unlist(lapply(nodes, function(nd) { cl <- choice_levels(nd); rev(unname(cl[names(cl) %in% unique(as.character(x[[nd]]))])) })))))]
  ggplot(dd, aes(rank, choice, colour = sig)) + geom_point(shape = "|", size = 3) +
    facet_grid(rows = vars(node), cols = vars(!!!rlang::syms(cols)), scales = "free", space = "free_y", switch = "y") +
    scale_colour_manual(values = SIG_COLS, guide = "none") +
    labs(x = "All models, ranked from most negative to most positive effect", y = NULL) + theme_g(10) +
    theme(axis.text.x = element_blank(), panel.grid = element_blank(), strip.placement = "outside",
          strip.text.y.left = element_text(angle = 0, hjust = 1), strip.text.x = element_blank(), panel.spacing.x = grid::unit(10, "pt"))
}
split_curve <- function(x, col, nodes, title, file, w, h, top_h = 10, strip_size = NULL) {
  x <- copy(x)[order(beta)][, rank := seq_len(.N), by = col]
  med <- x[, .(med = median(beta)), by = col]
  top <- ggplot(x[, .panel := " "], aes(rank, beta, colour = sig)) + geom_hline(yintercept = 0) +
    geom_linerange(aes(ymin = lo, ymax = hi), alpha = .12) + geom_point(size = .5) +
    geom_hline(data = med, aes(yintercept = med), linetype = "dashed", colour = "grey25", linewidth = .4) +
    facet_grid(rows = vars(.panel), cols = vars(!!!rlang::syms(col)), scales = "free_x", switch = "y") +
    scale_colour_manual(values = SIG_COLS, name = NULL) + guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
    labs(x = NULL, y = YLAB, title = title, caption = CAPTION) + theme_g() +
    theme(axis.text.x = element_blank(), strip.text.y = element_blank(), strip.placement = "outside",
          panel.grid.major.x = element_blank(), panel.spacing.x = grid::unit(10, "pt"))
  if (!is.null(strip_size)) top <- top + theme(strip.text = element_text(size = strip_size, face = "bold"))
  g1 <- ggplotGrob(top); g2 <- ggplotGrob(dash_of(x, nodes, col))
  g1$heights[unique(g1$layout$t[grepl("^panel", g1$layout$name)])] <- grid::unit(top_h, "null")
  for (dev in c("png", "pdf")) {
    if (dev == "png") png(file.path(fig, paste0(file, ".png")), width = w, height = h, units = "in", res = 200)
    else pdf(file.path(fig, paste0(file, ".pdf")), width = w, height = h)
    grid::grid.draw(rbind(g1, g2, size = "max")); invisible(dev.off())
  }
}
stat_lab <- function(d, p) sprintf("median %+.3f\n%.0f%% sig + | %.0f%% sig -\nperm p = %s", median(d$beta),
  100 * mean(d$sig == "Significant +"), 100 * mean(d$sig == "Significant -"), if (length(p) == 1) sprintf("%.3f", p) else "n/a")
p_of <- function(ex, fm = "all") perm[wave == "all" & exposure == ex & family == fm & clock == "all" & control == "all", p_median]

SHORT2 <- c(pov_birth = "Poverty ratio\nat birth", pov_birth_bin = "Below poverty\nat birth", deep_pov_birth = "Below 50% poverty\nat birth",
            pov_mean_0to9 = "Mean poverty\nratio 0-9", pov_prop_0to9 = "Share of waves\npoor 0-9", pov_early_0to3 = "Poverty ratio\n0-3",
            pov_mid_5to9 = "Poverty ratio\n5-9", hardship_y9 = "Hardship\nat 9", hardship_cum_1to9 = "Cumulative\nhardship 1-9")
# ---- P0: overview, one column per poverty measure (all clocks) -----------------------------
x0 <- copy(res)[, hdr := paste0(SHORT2[[exposure[1]]], "\n", stat_lab(.SD, p_of(exposure[1]))), by = exposure]
x0[, hdr := factor(hdr, unique(x0[order(factor(exposure, EXPOS)), hdr]))]
split_curve(x0, "hdr", c("family", "control", "wave", "covars", "cells", "technical"),
            "Effect of poverty on epigenetic clocks, one column per poverty measure (all 14 clocks, both ages)",
            "P0_all_measures_overview", w = 20, h = 10, strip_size = 8.5)
cat("  P0_all_measures_overview\n")

# ---- P1-P9: one measure fixed, columns = clock family -----------------------------------------
summ <- list()
for (k in seq_along(EXPOS)) {
  ex <- EXPOS[k]; xk <- res[exposure == ex]
  xk[, hdr := paste0(fam[1], "\n", stat_lab(.SD, p_of(ex, family[1]))), by = family]
  xk[, hdr := factor(hdr, unique(xk[order(fam), hdr]))]
  f <- sprintf("P%d_%s", k, ex)
  split_curve(xk, "hdr", c("clock", "control", "wave", "covars", "cells", "technical"),
              sprintf("Poverty measure held fixed: %s (%s models; every other fork varied)", EXPO_LAB[[ex]], format(nrow(xk), big.mark = ",")),
              f, w = 14, h = 12)
  summ[[ex]] <- xk[, .(measure = EXPO_LAB[[ex]], median = round(median(beta), 3), pct_sig_pos = round(100 * mean(sig == "Significant +")),
                       pct_sig_neg = round(100 * mean(sig == "Significant -")), perm_p = round(p_of(ex, family[1]), 3)), by = fam]
  cat(" ", f, "\n")
}
S <- dcast(rbindlist(summ), measure ~ fam, value.var = c("median", "perm_p"))
S <- S[order(factor(measure, EXPO_LAB[EXPOS]))]
fwrite(S, file.path(fig, "summary_by_measure_and_family.csv")); print(S)
cat("Figures in", normalizePath(fig), "\n")

# ---- H: median effect for every clock x poverty measure (all 9 measures; candidate Figure 3) ----------
FAM_ORDER <- c("pace", "2nd gen", "pediatric", "1st gen")
CLOCK_ORDER <- intersect(names(CLOCK_LAB), unique(res$clock))
SHORT3 <- c(pov_birth = "Ratio\nat birth", pov_birth_bin = "Below poverty\nat birth", deep_pov_birth = "Below 50%\nat birth",
            pov_mean_0to9 = "Mean ratio\n0-9", pov_prop_0to9 = "Share of\nwaves poor 0-9", pov_early_0to3 = "Ratio\n0-3",
            pov_mid_5to9 = "Ratio\n5-9", hardship_y9 = "Hardship\nat 9", hardship_cum_1to9 = "Cumulative\nhardship 1-9")
heat <- function(x, file, title, nspec, lim = NULL, diff = FALSE) {
  hm <- x[, .(med = median(beta), sig = mean(p < .05)), by = .(clock, exposure, construct, fam)]
  if (diff) {   # age 15 minus age 9
    hm <- x[, .(med = median(beta[wave == "age15"]) - median(beta[wave == "age9"]),
                sig = mean(p[wave == "age15"] < .05) - mean(p[wave == "age9"] < .05)), by = .(clock, exposure, construct, fam)]
  }
  hm[, `:=`(clock = factor(CLOCK_LAB[clock], rev(CLOCK_LAB[CLOCK_ORDER])), exposure = factor(exposure, EXPOS),
            cons = factor(fifelse(construct == "poverty", "Income-to-needs", "Material hardship"), c("Income-to-needs", "Material hardship")))]
  if (is.null(lim)) lim <- max(abs(hm$med))
  lab <- if (diff) sprintf("%+.3f\n%+.0f pts", hm$med, 100 * hm$sig) else sprintf("%+.3f\n%.0f%%", hm$med, 100 * hm$sig)
  ph <- ggplot(hm, aes(exposure, clock, fill = med)) + geom_tile(colour = "white", linewidth = .6) +
    geom_text(aes(label = lab), size = 2.8, lineheight = .9) +
    facet_grid(rows = vars(fam), cols = vars(cons), scales = "free", space = "free", switch = "y") +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-lim, lim), oob = scales::squish,
                         name = if (diff) "Age 15 minus\nage 9" else "Median\nstd. beta") +
    scale_x_discrete(labels = SHORT3, position = "top") +
    labs(x = NULL, y = NULL, title = title,
         subtitle = if (diff) "Each cell: change in median std. beta from age 9 to age 15, and change in % of models with p < .05 (percentage points)"
                    else sprintf("Each cell: median std. beta over %d specifications (%s), and %% of them with p < .05",
                                 # count per cell computed from the data (was hard-coded 288 / 144, double the true count; fixed 2026-11-20)
                                 x[, .N, by = .(clock, exposure)][, unique(N)],
                                 if (uniqueN(x$wave) > 1) "age x covariates x cells x array x ACE control" else "covariates x cells x array x ACE control"),
         caption = "Positive = more poverty goes with older / faster epigenetic aging. Income-to-needs ratios reversed so higher = poorer.") +
    theme_g(11) + theme(panel.grid = element_blank(), strip.placement = "outside", strip.text.y.left = element_text(angle = 0),
                        legend.position = "right", panel.spacing.x = grid::unit(12, "pt"))
  ggsave(file.path(figH, paste0(file, ".png")), ph, width = 13, height = 9.5, dpi = 200, bg = "white")
  ggsave(file.path(figH, paste0(file, ".pdf")), ph, width = 13, height = 9.5)
  cat(" ", file, "\n"); invisible(hm)
}
LIM <- max(abs(res[, median(beta), by = .(clock, exposure, wave)]$V1))   # shared colour scale across the age heatmaps
heat(res, "H3_both_ages", "Ages 9 and 15 combined: median effect of poverty for every epigenetic clock and poverty measure", 288, lim = LIM)
heat(res[wave == "age9"],  "H1_age9",  "Age 9: median effect of poverty for every epigenetic clock and poverty measure", 144, lim = LIM)
heat(res[wave == "age15"], "H2_age15", "Age 15: median effect of poverty for every epigenetic clock and poverty measure", 144, lim = LIM)
hd <- heat(res, "H4_change_age9_to_15", "Change from age 9 to age 15 in the effect of poverty", 288, lim = .06, diff = TRUE)
cat("Largest age differences (age 15 - age 9):\n"); print(hd[order(-abs(med))][1:12, .(clock, exposure, diff = round(med, 3), sig_pts = round(100 * sig))])
w <- res[, .(m = median(beta)), by = .(fam, wave, construct)]; print(dcast(w, fam + construct ~ wave, value.var = "m")[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)])
