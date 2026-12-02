#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# What drives variability in results once the poverty measure is held fixed? (poverty multiverse, mv1)
# Reads saved results only; no refitting.
# Rscript R/06_variability_one_measure.R [out_dir]   (default output/mv1_poverty)
#
# Writes to <out_dir>/figures_by_poverty_measure/:
#   V_variance_decomposition.png   share of variance in the 2,016 betas per measure explained by each fork and
#                                  two-way interaction (ANOVA sums of squares; the design is fully crossed/balanced)
#   S1..S9_<measure>_single.png    single-panel classic spec curve per measure (all 14 clocks in one curve)
#   variance_decomposition.csv
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
proj <- Sys.getenv("FFCWS_MV_ROOT", "~/Desktop/Epigenetics_Multiverse")
a  <- commandArgs(trailingOnly = TRUE)
od <- if (length(a)) a[1] else file.path(proj, "output", "mv1_poverty")
fig <- file.path(od, "figures_by_poverty_measure"); dir.create(fig, showWarnings = FALSE, recursive = TRUE)
source(file.path(proj, "R", "helper_labels.R"))

SIG_COLS <- c("Significant +" = "#B2182B", "Not significant" = "grey75", "Significant -" = "#2166AC")
res <- fread(file.path(od, "multiverse_results.csv"))[!is.na(beta)]
res[, sig := factor(fifelse(p < .05, fifelse(beta > 0, "Significant +", "Significant -"), "Not significant"), names(SIG_COLS))]
perm  <- fread(file.path(od, "specification_curve_test.csv"))
EXPOS <- intersect(names(EXPO_LAB), unique(res$exposure))
FORKS <- c("clock", "covars", "technical", "wave", "cells", "control")
theme_g <- function(base = 12) theme_minimal(base_size = base) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"), plot.title.position = "plot",
        plot.caption = element_text(colour = "grey40", hjust = 0), strip.text = element_text(face = "bold"), legend.position = "top")

SHORT2 <- c(pov_birth = "Poverty ratio\nat birth", pov_birth_bin = "Below poverty\nat birth", deep_pov_birth = "Below 50%\npoverty at birth",
            pov_mean_0to9 = "Mean poverty\nratio 0-9", pov_prop_0to9 = "Share of waves\npoor 0-9", pov_early_0to3 = "Poverty ratio\n0-3",
            pov_mid_5to9 = "Poverty ratio\n5-9", hardship_y9 = "Hardship\nat 9", hardship_cum_1to9 = "Cumulative\nhardship 1-9")
# ---- Variance decomposition -----------------------------------------------------------------
term_lab <- function(t) vapply(strsplit(t, ":"), function(z) paste(NODE_LAB[z], collapse = " x "), "")
vd <- rbindlist(lapply(EXPOS, function(ex) {
  x <- res[exposure == ex]; for (v in FORKS) x[[v]] <- factor(x[[v]])
  an <- anova(lm(reformulate(sprintf("(%s)^2", paste(FORKS, collapse = "+")), "beta"), data = x))
  d <- data.table(term = trimws(rownames(an)), ss = an[["Sum Sq"]])
  d[term == "Residuals", term := "higher-order"]
  d[, .(exposure = ex, term, share = 100 * ss / sum(ss))]
}))
vd[, label := fifelse(term == "higher-order", "Higher-order interactions", term_lab(term))]
fwrite(vd[, .(exposure, measure = EXPO_LAB[exposure], term = label, share = round(share, 2))],
       file.path(fig, "variance_decomposition.csv"))
keep <- vd[, .(mx = max(share)), by = label][mx >= 2, label]
vp <- vd[label %in% keep]
vp[, label := factor(label, rev(vp[exposure == "pov_mean_0to9"][order(-share), label]))]
vp[, measure := factor(exposure, EXPOS)]
pv <- ggplot(vp, aes(measure, label, fill = share)) + geom_tile(colour = "white", linewidth = .6) +
  geom_text(aes(label = sprintf("%.0f", share), colour = share > 45), size = 3.4) +
  scale_fill_gradient(low = "#F4F6F8", high = "#1F4E79", limits = c(0, 100), name = "% of variance") +
  scale_colour_manual(values = c(`FALSE` = "grey15", `TRUE` = "white"), guide = "none") +
  scale_x_discrete(labels = SHORT2, position = "top") +
  labs(x = NULL, y = NULL, title = "What drives variation in the effect once the poverty measure is fixed?",
       subtitle = "Percent of variance in the 2,016 standardized betas for each measure explained by each fork (ANOVA sums of squares)",
       caption = "Terms shown if they explain >= 2% for at least one measure; columns sum to 100 with the smaller terms. x = interaction.") +
  theme_g(11) + theme(panel.grid = element_blank(), legend.position = "right", axis.text.y = element_text(size = 10.5))
ggsave(file.path(fig, "V_variance_decomposition.png"), pv, width = 12, height = 5.6, dpi = 200, bg = "white")
ggsave(file.path(fig, "V_variance_decomposition.pdf"), pv, width = 12, height = 5.6)
cat("  V_variance_decomposition\n")

# ---- Single-panel spec curves ----------------------------------------------------------------
single <- function(ex, k) {
  x <- res[exposure == ex][order(beta)][, rank := .I]
  pall <- perm[wave == "all" & exposure == ex & family == "all" & clock == "all" & control == "all", p_median]
  sub <- sprintf("%s models | median %+.3f | %.0f%% significant + | %.0f%% significant -",
                 format(nrow(x), big.mark = ","), median(x$beta), 100 * mean(x$sig == "Significant +"), 100 * mean(x$sig == "Significant -"))
  top <- ggplot(x[, .panel := " "], aes(rank, beta, colour = sig)) + geom_hline(yintercept = 0) +
    geom_linerange(aes(ymin = lo, ymax = hi), alpha = .1) + geom_point(size = .5) +
    geom_hline(yintercept = median(x$beta), linetype = "dashed", colour = "grey25", linewidth = .4) +
    scale_colour_manual(values = SIG_COLS, name = NULL) + guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
    scale_x_continuous(expand = expansion(mult = .01)) +
    facet_grid(rows = vars(.panel), switch = "y") +
    labs(x = NULL, y = "Effect of poverty on clock\n(std. beta, 95% CI)", title = sprintf("Poverty measure held fixed: %s", EXPO_LAB[[ex]]),
         subtitle = sub) + theme_g() + theme(axis.text.x = element_blank(), panel.grid.major.x = element_blank(), strip.text.y = element_blank(), strip.placement = "outside")
  dd <- rbindlist(lapply(FORKS, function(nd) {
    cl <- choice_levels(nd); cl <- cl[names(cl) %in% unique(x[[nd]])]
    x[, .(rank, sig, node = NODE_LAB[[nd]], choice = unname(cl[as.character(get(nd))]), ord = match(get(nd), names(cl)), nd = nd)]
  }))
  lev <- unlist(lapply(FORKS, function(nd) { cl <- choice_levels(nd); rev(unname(cl[names(cl) %in% unique(x[[nd]])])) }))
  dd[, `:=`(node = factor(node, NODE_LAB[FORKS]), choice = factor(choice, unique(lev)))]
  bot <- ggplot(dd, aes(rank, choice, colour = sig)) + geom_point(shape = "|", size = 3) +
    facet_grid(rows = vars(node), scales = "free_y", space = "free_y", switch = "y") +
    scale_colour_manual(values = SIG_COLS, guide = "none") + scale_x_continuous(expand = expansion(mult = .01)) +
    labs(x = "All models, ranked from most negative to most positive effect", y = NULL,
         caption = paste("Positive = more poverty goes with older / faster epigenetic aging. Std. beta per SD of exposure, in clock SDs.",
                         "\nIncome-to-needs ratios reversed so higher = poorer. Dashed line = median. Dashboard rows ordered by how much",
                         "\nvariance each fork explains (see V_variance_decomposition).")) +
    theme_g(10) + theme(axis.text.x = element_blank(), panel.grid = element_blank(), strip.placement = "outside",
                        strip.text.y.left = element_text(angle = 0, hjust = 1))
  g1 <- ggplotGrob(top); g2 <- ggplotGrob(bot)
  g1$heights[unique(g1$layout$t[grepl("^panel", g1$layout$name)])] <- grid::unit(9, "null")
  f <- file.path(fig, sprintf("S%d_%s_single", k, ex))
  for (dev in c("png", "pdf")) {
    if (dev == "png") png(paste0(f, ".png"), width = 11, height = 11, units = "in", res = 200) else pdf(paste0(f, ".pdf"), width = 11, height = 11)
    grid::grid.draw(rbind(g1, g2, size = "max")); invisible(dev.off())
  }
  cat(" ", basename(f), "\n")
}
for (k in seq_along(EXPOS)) single(EXPOS[k], k)

print(dcast(vd[label %in% keep, .(measure = EXPO_LAB[exposure], label, share = round(share))], label ~ measure, value.var = "share"))
