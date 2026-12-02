#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Figures for one multiverse run (reads saved results only; no refitting).
# Rscript R/04_figures.R [out_dir]     (when sourced from 02_ffcws_multiverse.R, its out_dir is used)
#
# Writes to <out_dir>/figures/:
#   B_by_clock_family.png                  MAIN FIGURE: classic specification curve, one column per clock family
#   I1_pace_clocks_by_control.png ...      each clock without and with the control, one figure per clock family
#   (I1 pace, I2 2nd gen, I3 pediatric, I4 1st gen; only for designs with a control node)
#
# Layout (Jamie's choice, formerly gallery design A2): ranked betas with 95% CIs coloured by significance on
# top; a dashboard below with one row per analytic choice; each column header carries the median, share
# significant and permutation p for that group. Streamlined 2026-10-06 from 05_figure_gallery.R (sections B, I).
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })

proj <- Sys.getenv("FFCWS_MV_ROOT", "~/Desktop/Epigenetics_Multiverse")
od   <- if (exists("out_dir")) out_dir else { a <- commandArgs(trailingOnly = TRUE)
          if (length(a)) a[1] else file.path(proj, "output") }
fig  <- file.path(od, "figures")
unlink(fig, recursive = TRUE)                     # rebuilt from scratch
dir.create(fig, showWarnings = FALSE, recursive = TRUE)
source(file.path(proj, "R", "helper_labels.R"))   # CLOCK_LAB, EXPO_LAB, CHOICE_LAB, NODE_LAB, CTRL_SHORT, choice_levels()

# ---- Data -------------------------------------------------------------------------
FAM_ORDER <- c("pace", "2nd gen", "pediatric", "1st gen")
FAM_SHORT <- c(pace = "Pace", "2nd gen" = "2nd gen", pediatric = "Pediatric", "1st gen" = "1st gen")
SIG_COLS  <- c("Significant +" = "#B2182B", "Not significant" = "grey75", "Significant -" = "#2166AC")

res <- fread(file.path(od, "multiverse_results.csv"))[!is.na(beta)]
if (!"control" %in% names(res)) res[, control := "no_ctrl"]
CTRL_ORDER  <- intersect(names(choice_levels("control")), unique(res$control))
CLOCK_ORDER <- intersect(names(CLOCK_LAB), unique(res$clock))
res[, `:=`(sig = factor(fifelse(p < .05, fifelse(beta > 0, "Significant +", "Significant -"), "Not significant"), names(SIG_COLS)),
           fam = factor(FAM_SHORT[family], FAM_SHORT))]

perm <- fread(file.path(od, "specification_curve_test.csv"))
if (!"clock" %in% names(perm)) perm[, clock := "all"]
if (!"control" %in% names(perm)) perm[, control := "all"]

EXPO_WORD <- if (all(res$construct == "ace")) "childhood adversity" else "poverty"
YLAB      <- sprintf("Effect of %s on clock (std. beta)", EXPO_WORD)
CAPTION   <- sprintf("Positive = more %s goes with older / faster epigenetic aging. Std. beta per SD of exposure, in clock SDs. Dashed line = median.", EXPO_WORD)
# Dashboard rows: the exposure construct when there is more than one, otherwise the specific exposures
EXPO_NODE <- if (uniqueN(res$construct) > 1) "construct" else "exposure"
with_ctrl <- function(nodes) if (length(CTRL_ORDER) > 1) append(nodes, "control", after = 1) else nodes

theme_g <- function(base = 12) theme_minimal(base_size = base) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"),
        plot.title.position = "plot", plot.caption = element_text(colour = "grey40", hjust = 0),
        strip.text = element_text(face = "bold"), legend.position = "top")

# ---- Classic layout -------------------------------------------------------------------
dash_of <- function(x, nodes, cols) {
  # One row per choice, labelled and ordered as in helper_labels.R (first level at the top of each block)
  dd <- rbindlist(lapply(nodes, function(nd)
    cbind(x[, .(rank, sig, node = NODE_LAB[[nd]], choice = unname(choice_levels(nd)[as.character(get(nd))]))],
          x[, cols, with = FALSE])))
  dd[, `:=`(node = factor(node, NODE_LAB[nodes]),
            choice = factor(choice, unique(unlist(lapply(nodes, function(nd) rev(unname(choice_levels(nd))))))))]
  ggplot(dd, aes(rank, choice, colour = sig)) + geom_point(shape = "|", size = 3) +
    facet_grid(rows = vars(node), cols = vars(!!!rlang::syms(cols)), scales = "free", space = "free_y", switch = "y") +
    scale_colour_manual(values = SIG_COLS, guide = "none") +
    labs(x = "All models, ranked from most negative to most positive effect", y = NULL) + theme_g(10) +
    theme(axis.text.x = element_blank(), panel.grid = element_blank(), strip.placement = "outside",
          strip.text.y.left = element_text(angle = 0, hjust = 1), strip.text.x = element_blank(),
          panel.spacing.x = grid::unit(10, "pt"))
}

# One column per level of `col` (a factor in display order); rank is recomputed within each column
split_curve <- function(x, col, nodes, title, file, w, h, top_h = 10, strip_size = NULL) {
  x <- copy(x)[order(beta)][, rank := seq_len(.N), by = col]
  med <- x[, .(med = median(beta)), by = col]
  top <- ggplot(x[, .panel := " "], aes(rank, beta, colour = sig)) + geom_hline(yintercept = 0) +
    geom_linerange(aes(ymin = lo, ymax = hi), alpha = .08) + geom_point(size = .4) +
    geom_hline(data = med, aes(yintercept = med), linetype = "dashed", colour = "grey25", linewidth = .4) +
    facet_grid(rows = vars(.panel), cols = vars(!!!rlang::syms(col)), scales = "free_x", switch = "y") +
    scale_colour_manual(values = SIG_COLS, name = NULL) + guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
    labs(x = NULL, y = YLAB, title = title, caption = CAPTION) + theme_g() +
    theme(axis.text.x = element_blank(), strip.text.y = element_blank(), strip.placement = "outside",
          panel.grid.major.x = element_blank(), panel.spacing.x = grid::unit(10, "pt"))
  if (!is.null(strip_size)) top <- top + theme(strip.text = element_text(size = strip_size, face = "bold"))
  g1 <- ggplotGrob(top); g2 <- ggplotGrob(dash_of(x, nodes, col))
  g1$heights[unique(g1$layout$t[grepl("^panel", g1$layout$name)])] <- grid::unit(top_h, "null")
  png(file.path(fig, file), width = w, height = h, units = "in", res = 150)
  grid::grid.draw(rbind(g1, g2, size = "max")); invisible(dev.off())
}
stat_lab <- function(d, p) sprintf("median %+.3f\n%.0f%% sig + | %.0f%% sig -\nperm p = %.3f", median(d$beta),
                                   100 * mean(d$sig == "Significant +"), 100 * mean(d$sig == "Significant -"), p)
p_of <- function(fm = "all", cl = "all", ctl = "all")           # permutation p for the median, groups pooled over the rest
  perm[wave == "all" & construct == "all" & exposure == "all" & family == fm & clock == cl & control == ctl, p_median]

# ---- B. Main figure: one column per clock family ---------------------------------------------
xb <- copy(res)[, hdr := paste0(fam, "\n", stat_lab(.SD, p_of(fm = family[1]))), by = family]
xb[, hdr := factor(hdr, unique(xb[order(fam), hdr]))]
split_curve(xb, "hdr", with_ctrl(c(EXPO_NODE, "wave", "covars", "cells", "technical")),
            sprintf("Effect of %s on epigenetic clocks, by clock family (both ages)", EXPO_WORD),
            "B_by_clock_family.png", w = 14, h = if (EXPO_NODE == "exposure") 10 else 9)
cat("  B_by_clock_family.png\n")

# ---- I. Each clock without and with the control, one figure per clock family ----------------------
if (length(CTRL_ORDER) > 1) {
  for (k in seq_along(FAM_ORDER)) {
    fm <- FAM_ORDER[k]
    xi <- res[family == fm]
    if (!nrow(xi)) next
    xi[, hdr := paste0(CLOCK_LAB[[clock[1]]], "\n", CTRL_SHORT[[control[1]]], "\n",
                       stat_lab(.SD, p_of(fm = family[1], cl = .BY$clock, ctl = .BY$control))), by = .(clock, control)]
    xi[, hdr := factor(hdr, unique(xi[order(factor(clock, CLOCK_ORDER), factor(control, CTRL_ORDER)), hdr]))]
    f <- sprintf("I%d_%s_clocks_by_control.png", k, gsub(" ", "_", fm))
    split_curve(xi, "hdr", c("exposure", "wave", "covars", "cells", "technical"),
                sprintf("%s clocks: effect of %s without and with the control (both ages)", FAM_SHORT[[fm]], EXPO_WORD),
                f, w = max(10, 1.7 * uniqueN(xi$hdr) + 3.5), h = 10, strip_size = 9)
    cat(" ", f, "\n")
  }
}
cat("Figures in", normalizePath(fig), "\n")
