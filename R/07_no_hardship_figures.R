#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Poverty multiverse WITHOUT the two material-hardship measures: the 7 income-to-needs measures only
# (14 clocks x 7 measures x 2 ages x 3 covariate sets x 3 cell options x 4 array options x 2 controls = 14,112 models).
# Reads saved results only; no refitting. Permutation p-values are the income-to-needs ("poverty" construct)
# groups already in specification_curve_test.csv (500 permutations), so nothing is re-permuted.
# Rscript R/07_no_hardship_figures.R [out_dir]   (default output/mv1_poverty)
#
# Writes to <out_dir>/figures_no_hardship/:
#   NH1_by_clock_family            classic layout, one column per clock family
#   NH2_single_panel_all           one curve, all 14,112 models
#   NH3a..d_single_<family>        one curve per clock family
#   NH4a..d_<family>_by_control    each clock without and with the ACE control
#   NH5_median_by_clock_measure    heatmap: median effect for every clock x income-to-needs measure
#   NH6_variance_decomposition     what drives variation in the betas (ANOVA shares), all clocks and within family
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
proj <- Sys.getenv("FFCWS_MV_ROOT", "~/Desktop/Epigenetics_Multiverse")
a  <- commandArgs(trailingOnly = TRUE)
od <- if (length(a)) a[1] else file.path(proj, "output", "mv1_poverty")
fig <- file.path(od, "figures_no_hardship"); dir.create(fig, showWarnings = FALSE, recursive = TRUE)
source(file.path(proj, "R", "helper_labels.R"))

FAM_ORDER <- c("pace", "2nd gen", "pediatric", "1st gen")
FAM_SHORT <- c(pace = "Pace", "2nd gen" = "2nd gen", pediatric = "Pediatric", "1st gen" = "1st gen")
SIG_COLS  <- c("Significant +" = "#B2182B", "Not significant" = "grey75", "Significant -" = "#2166AC")
res <- fread(file.path(od, "multiverse_results.csv"))[!is.na(beta) & construct == "poverty"]
res[, `:=`(sig = factor(fifelse(p < .05, fifelse(beta > 0, "Significant +", "Significant -"), "Not significant"), names(SIG_COLS)),
           fam = factor(FAM_SHORT[family], FAM_SHORT))]
perm <- fread(file.path(od, "specification_curve_test.csv"))[construct == "poverty" & exposure == "all"]
pp <- function(fm = "all", cl = "all", ctl = "all", wv = "all") perm[wave == wv & family == fm & clock == cl & control == ctl, p_median]
CLOCK_ORDER <- intersect(names(CLOCK_LAB), unique(res$clock))
EXPOS <- intersect(names(EXPO_LAB), unique(res$exposure))
cat(sprintf("Income-to-needs only: %s models (%d measures)\n", format(nrow(res), big.mark = ","), length(EXPOS)))

YLAB <- "Effect of poverty on clock (std. beta)"
CAPTION <- paste("Income-to-needs measures only (material hardship removed). Positive = more poverty goes with older / faster epigenetic aging.",
                 "\nStd. beta per SD of exposure, in clock SDs; ratios reversed so higher = poorer. Dashed line = median; perm p from 500 permutations.")
theme_g <- function(base = 12) theme_minimal(base_size = base) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"), plot.title.position = "plot",
        plot.caption = element_text(colour = "grey40", hjust = 0), strip.text = element_text(face = "bold"), legend.position = "top")
lev_of <- function(x, nodes) unique(unlist(lapply(nodes, function(nd) { cl <- choice_levels(nd); rev(unname(cl[names(cl) %in% unique(as.character(x[[nd]]))])) })))
stat_lab <- function(d, p) sprintf("median %+.3f\n%.0f%% sig + | %.0f%% sig -%s", median(d$beta), 100 * mean(d$sig == "Significant +"),
                                   100 * mean(d$sig == "Significant -"), if (length(p) == 1) sprintf("\nperm p = %.3f", p) else "")
save2 <- function(g, file, w, h) for (dev in c("png", "pdf")) {
  if (dev == "png") png(file.path(fig, paste0(file, ".png")), width = w, height = h, units = "in", res = 200)
  else pdf(file.path(fig, paste0(file, ".pdf")), width = w, height = h)
  grid::grid.draw(g); invisible(dev.off()) }

# Classic layout; col = NULL gives a single panel
spec_fig <- function(x, nodes, title, file, w, h, col = NULL, subtitle = NULL, strip_size = NULL, top_h = 9) {
  x <- copy(x); if (is.null(col)) { x[, .col := " "]; col <- ".col" }
  x <- x[order(beta)][, rank := seq_len(.N), by = col]
  med <- x[, .(med = median(beta)), by = col]
  top <- ggplot(x[, .panel := " "], aes(rank, beta, colour = sig)) + geom_hline(yintercept = 0) +
    geom_linerange(aes(ymin = lo, ymax = hi), alpha = .08) + geom_point(size = .45) +
    geom_hline(data = med, aes(yintercept = med), linetype = "dashed", colour = "grey25", linewidth = .4) +
    facet_grid(rows = vars(.panel), cols = vars(!!!rlang::syms(col)), scales = "free_x", switch = "y") +
    scale_colour_manual(values = SIG_COLS, name = NULL) + guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
    scale_x_continuous(expand = expansion(mult = .01)) +
    labs(x = NULL, y = YLAB, title = title, subtitle = subtitle) + theme_g() +
    theme(axis.text.x = element_blank(), strip.text.y = element_blank(), strip.placement = "outside",
          panel.grid.major.x = element_blank(), panel.spacing.x = grid::unit(10, "pt"))
  if (col == ".col") top <- top + theme(strip.text.x = element_blank())
  if (!is.null(strip_size)) top <- top + theme(strip.text = element_text(size = strip_size, face = "bold"))
  dd <- rbindlist(lapply(nodes, function(nd) { cl <- choice_levels(nd)
    cbind(x[, .(rank, sig, node = NODE_LAB[[nd]], choice = unname(cl[as.character(get(nd))]))], x[, col, with = FALSE]) }))
  dd[, `:=`(node = factor(node, NODE_LAB[nodes]), choice = factor(choice, lev_of(x, nodes)))]
  bot <- ggplot(dd, aes(rank, choice, colour = sig)) + geom_point(shape = "|", size = 3) +
    facet_grid(rows = vars(node), cols = vars(!!!rlang::syms(col)), scales = "free", space = "free_y", switch = "y") +
    scale_colour_manual(values = SIG_COLS, guide = "none") + scale_x_continuous(expand = expansion(mult = .01)) +
    labs(x = "All models, ranked from most negative to most positive effect", y = NULL, caption = CAPTION) + theme_g(10) +
    theme(axis.text.x = element_blank(), panel.grid = element_blank(), strip.placement = "outside",
          strip.text.y.left = element_text(angle = 0, hjust = 1), strip.text.x = element_blank(), panel.spacing.x = grid::unit(10, "pt"))
  g1 <- ggplotGrob(top); g2 <- ggplotGrob(bot)
  g1$heights[unique(g1$layout$t[grepl("^panel", g1$layout$name)])] <- grid::unit(top_h, "null")
  save2(rbind(g1, g2, size = "max"), file, w, h); cat(" ", file, "\n")
}
one_line <- function(d, p) sprintf("%s models | median %+.3f | %.0f%% significant + | %.0f%% significant -%s", format(nrow(d), big.mark = ","),
  median(d$beta), 100 * mean(d$sig == "Significant +"), 100 * mean(d$sig == "Significant -"), if (length(p) == 1) sprintf(" | perm p = %.3f", p) else "")

# ---- NH1: by clock family -----------------------------------------------------------------------
x1 <- copy(res)[, hdr := paste0(fam[1], "\n", stat_lab(.SD, pp(family[1]))), by = family]
x1[, hdr := factor(hdr, unique(x1[order(fam), hdr]))]
spec_fig(x1, c("exposure", "control", "wave", "covars", "cells", "technical"),
         "Effect of income poverty on epigenetic clocks, by clock family (hardship removed; both ages)",
         "NH1_by_clock_family", w = 14, h = 10, col = "hdr")

# ---- NH2: single panel, everything -------------------------------------------------------------
spec_fig(res, c("clock", "exposure", "covars", "technical", "wave", "cells", "control"),
         "Effect of income poverty on epigenetic clocks: all specifications in one curve (hardship removed)",
         "NH2_single_panel_all", w = 12, h = 14, subtitle = one_line(res, pp()))

# ---- NH3: single panel per family ------------------------------------------------------------------
for (k in seq_along(FAM_ORDER)) {
  fm <- FAM_ORDER[k]; xk <- res[family == fm]
  nodes <- c(if (uniqueN(xk$clock) > 1) "clock", "exposure", "covars", "technical", "wave", "cells", "control")
  spec_fig(xk, nodes, sprintf("%s clocks: effect of income poverty, all specifications in one curve (hardship removed)", FAM_SHORT[[fm]]),
           sprintf("NH3%s_single_%s", letters[k], gsub(" ", "_", fm)), w = 11, h = if (uniqueN(xk$clock) > 3) 12 else 10.5,
           subtitle = one_line(xk, pp(fm)))
}

# ---- NH4: each clock without / with the ACE control ----------------------------------------------
for (k in seq_along(FAM_ORDER)) {
  fm <- FAM_ORDER[k]; xi <- res[family == fm]
  xi[, hdr := paste0(CLOCK_LAB[[clock[1]]], "\n", CTRL_SHORT[[control[1]]], "\n", stat_lab(.SD, NULL)), by = .(clock, control)]
  xi[, hdr := factor(hdr, unique(xi[order(factor(clock, CLOCK_ORDER), factor(control, c("no_ctrl", "ace_ctrl"))), hdr]))]
  sub <- paste("Perm p for each clock (both control settings pooled):",
               paste(sprintf("%s %.3f", CLOCK_LAB[unique(xi$clock)], sapply(unique(xi$clock), function(cl) pp(fm, cl))), collapse = "; "))
  spec_fig(xi, c("exposure", "wave", "covars", "cells", "technical"),
           sprintf("%s clocks: effect of income poverty without and with the ACE control (hardship removed)", FAM_SHORT[[fm]]),
           sprintf("NH4%s_%s_by_control", letters[k], gsub(" ", "_", fm)), w = max(10, 1.7 * uniqueN(xi$hdr) + 3.5), h = 10,
           col = "hdr", subtitle = sub, strip_size = 9)
}

# ---- NH5: median effect, clock x measure ----------------------------------------------------------
SHORT2 <- c(pov_birth = "Ratio\nat birth", pov_birth_bin = "Below poverty\nat birth", deep_pov_birth = "Below 50%\nat birth",
            pov_mean_0to9 = "Mean ratio\n0-9", pov_prop_0to9 = "Share of\nwaves poor 0-9", pov_early_0to3 = "Ratio\n0-3", pov_mid_5to9 = "Ratio\n5-9")
hm <- res[, .(med = median(beta), sig = mean(p < .05)), by = .(clock, exposure, fam)]
hm[, `:=`(clock = factor(CLOCK_LAB[clock], rev(CLOCK_LAB[CLOCK_ORDER])), exposure = factor(exposure, EXPOS))]
lim <- max(abs(hm$med))
p5 <- ggplot(hm, aes(exposure, clock, fill = med)) + geom_tile(colour = "white", linewidth = .6) +
  geom_text(aes(label = sprintf("%+.3f\n%.0f%%", med, 100 * sig)), size = 2.9, lineheight = .9) +
  facet_grid(rows = vars(fam), scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-lim, lim), name = "Median\nstd. beta") +
  scale_x_discrete(labels = SHORT2, position = "top") +
  labs(x = NULL, y = NULL, title = "Median effect of income poverty for every clock and poverty measure (hardship removed)",
       subtitle = "Each cell: median std. beta over 288 specifications (age x covariates x cells x array x control), and % of them with p < .05",
       caption = "Positive = more poverty goes with older / faster epigenetic aging. Income-to-needs ratios reversed so higher = poorer.") +
  theme_g(11) + theme(panel.grid = element_blank(), strip.placement = "outside", strip.text.y.left = element_text(angle = 0), legend.position = "right")
ggsave(file.path(fig, "NH5_median_by_clock_measure.png"), p5, width = 11, height = 9, dpi = 200, bg = "white")
ggsave(file.path(fig, "NH5_median_by_clock_measure.pdf"), p5, width = 11, height = 9); cat("  NH5_median_by_clock_measure\n")

# ---- NH6: variance decomposition, all clocks and within each family ---------------------------
FORKS <- c("clock", "exposure", "covars", "technical", "wave", "cells", "control")
decomp <- function(x, lab) {
  f <- FORKS[sapply(FORKS, function(v) uniqueN(x[[v]]) > 1)]; x <- copy(x); for (v in f) x[[v]] <- factor(x[[v]])
  an <- anova(lm(reformulate(sprintf("(%s)^2", paste(f, collapse = "+")), "beta"), data = x))
  d <- data.table(term = trimws(rownames(an)), ss = an[["Sum Sq"]]); d[term == "Residuals", term := "higher-order"]
  d[, .(set = lab, term, share = 100 * ss / sum(ss))]
}
vd <- rbind(decomp(res, "All 14 clocks"), rbindlist(lapply(FAM_ORDER, function(fm) decomp(res[family == fm], paste(FAM_SHORT[[fm]], "clocks")))))
vd[, label := fifelse(term == "higher-order", "Higher-order interactions",
                      vapply(strsplit(term, ":"), function(z) paste(NODE_LAB[z], collapse = " x "), ""))]
fwrite(vd[, .(set, term = label, share = round(share, 2))], file.path(fig, "NH6_variance_decomposition.csv"))
keep <- vd[, .(mx = max(share)), by = label][mx >= 2, label]
vp <- vd[label %in% keep]
ordr <- vp[, .(m = max(share)), by = label][order(m), label]
vp[, `:=`(label = factor(label, ordr), set = factor(set, unique(vd$set)))]
p6 <- ggplot(vp, aes(set, label, fill = share)) + geom_tile(colour = "white", linewidth = .6) +
  geom_text(aes(label = sprintf("%.0f", share), colour = share > 45), size = 3.6) +
  scale_fill_gradient(low = "#F4F6F8", high = "#1F4E79", limits = c(0, 100), name = "% of variance") +
  scale_colour_manual(values = c(`FALSE` = "grey15", `TRUE` = "white"), guide = "none") + scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, title = "What drives variation in the effect of income poverty? (hardship removed)",
       subtitle = "Percent of variance in the standardized betas explained by each fork and two-way interaction (ANOVA sums of squares)",
       caption = "Terms shown if they explain >= 2% in at least one column; each column sums to 100 with the smaller terms. x = interaction.") +
  theme_g(11) + theme(panel.grid = element_blank(), legend.position = "right", axis.text = element_text(size = 10.5))
ggsave(file.path(fig, "NH6_variance_decomposition.png"), p6, width = 10.5, height = 6.5, dpi = 200, bg = "white")
ggsave(file.path(fig, "NH6_variance_decomposition.pdf"), p6, width = 10.5, height = 6.5); cat("  NH6_variance_decomposition\n")
print(dcast(vp[, .(label, set, share = round(share))], label ~ set, value.var = "share")[order(-`All 14 clocks`)])
cat("Figures in", normalizePath(fig), "\n")
