#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Side-by-side specification curves: complete cases per specification (output/mv1_poverty) vs one fixed
# complete-data sample (output/mv1_poverty_complete; 02_ffcws_multiverse.R ... mv1 complete).
# Rscript R/04_compare_samples.R  -> output/mv1_poverty_complete/figures/compare_samples_by_family.png (+ .pdf)
# Also prints the median effect per clock under each sample.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
proj <- Sys.getenv("FFCWS_MV_ROOT", "~/Desktop/Epigenetics_Multiverse"); O <- file.path(proj, "output")
source(file.path(proj, "R", "helper_labels.R"))
SIG_COLS <- c("Significant +" = "#B2182B", "Not significant" = "grey75", "Significant -" = "#2166AC")
FAM_ORDER <- c("pace", "2nd gen", "pediatric", "1st gen")
FAM_SHORT <- c(pace = "Pace of aging", "2nd gen" = "2nd generation", pediatric = "Pediatric", "1st gen" = "1st generation")

load_one <- function(dir, lab) {
  r <- fread(file.path(O, dir, "multiverse_results.csv"))
  t <- fread(file.path(O, dir, "specification_curve_test.csv"))
  p <- t[wave == "all" & construct == "all" & exposure == "all" & clock == "all" & control == "all" & family != "all", .(family, p_median)]
  r <- merge(r, p, by = "family")
  r[, `:=`(sample = lab, sig = factor(fifelse(p < .05, fifelse(beta > 0, "Significant +", "Significant -"), "Not significant"), names(SIG_COLS)))]
}
R <- rbind(load_one("mv1_poverty", "Complete cases per specification"),
           load_one("mv1_poverty_complete", "Fixed complete-data sample"))
nlab <- R[, .(nl = sprintf("N = %s", if (min(n) == max(n)) format(max(n), big.mark = ",") else
                            sprintf("%s-%s", format(min(n), big.mark = ","), format(max(n), big.mark = ",")))), by = .(sample, technical)]
R[, sample := factor(sample, c("Complete cases per specification", "Fixed complete-data sample"))]
R[, fam := factor(FAM_SHORT[family], FAM_SHORT)]
R <- R[order(beta)][, rank := seq_len(.N), by = .(sample, fam)]
H <- R[, .(lab = sprintf("median %+.3f\n%.0f%% sig + | %.0f%% sig -\nperm p = %.3f", median(beta), 100 * mean(sig == "Significant +"),
                         100 * mean(sig == "Significant -"), p_median[1]), med = median(beta)), by = .(sample, fam)]
Nl <- R[technical == "pooled_arrayFE", .(nl = if (min(n) == max(n)) sprintf("N = %s per model", format(max(n), big.mark = ","))
                                              else sprintf("N = %s-%s", format(min(n), big.mark = ","), format(max(n), big.mark = ","))), by = sample]
R <- merge(R, Nl, by = "sample"); R[, row := factor(paste0(sample, "\n(pooled arrays: ", nl, ")"))]
R[, row := factor(row, unique(R[order(sample), row]))]; H <- merge(H, unique(R[, .(sample, row)]), by = "sample")

yl <- range(c(R$lo, R$hi))
p <- ggplot(R, aes(rank, beta, colour = sig)) +
  geom_hline(yintercept = 0, colour = "grey40") +
  geom_linerange(aes(ymin = lo, ymax = hi), alpha = .08) + geom_point(size = .35) +
  geom_hline(data = H, aes(yintercept = med), linetype = "dashed", colour = "grey25", linewidth = .4) +
  geom_text(data = H, aes(x = 1, y = yl[2], label = lab), inherit.aes = FALSE, hjust = 0, vjust = 1, size = 2.7, lineheight = .95, colour = "grey15") +
  facet_grid(row ~ fam, scales = "free_x") + coord_cartesian(ylim = yl) +
  scale_colour_manual(values = SIG_COLS, name = NULL) + guides(colour = guide_legend(override.aes = list(size = 3))) +
  labs(x = "Specifications ranked by effect (within panel)", y = "Effect of poverty on clock (std. beta, 95% CI)",
       title = "Specification curves: complete cases per model vs one fixed complete-data sample",
       caption = paste("Fixed sample: children with every poverty measure, covariate, cell estimate and the ACE share observed, and a clock at both ages;",
                       "\nthe 450K-only and EPIC-only options are subsets of it. Dashed line = median; permutation p (500 permutations) for the median.")) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_blank(), panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        strip.text.x = element_text(face = "bold"), strip.text.y = element_text(angle = 0, hjust = 0, face = "bold"),
        legend.position = "top", plot.title = element_text(face = "bold"), plot.title.position = "plot",
        plot.caption = element_text(hjust = 0, colour = "grey40"))
f <- file.path(O, "mv1_poverty_complete", "figures"); dir.create(f, showWarnings = FALSE, recursive = TRUE)
ggsave(file.path(f, "compare_samples_by_family.png"), p, width = 13, height = 6.6, dpi = 300, bg = "white")
ggsave(file.path(f, "compare_samples_by_family.pdf"), p, width = 13, height = 6.6)

cmp <- dcast(R[, .(m = median(beta), sp = mean(sig == "Significant +"), sn = mean(sig == "Significant -")), by = .(sample, clock)],
             clock ~ sample, value.var = c("m", "sp", "sn"))
setnames(cmp, c("clock", "med_all", "med_fixed", "sigpos_all", "sigpos_fixed", "signeg_all", "signeg_fixed"))
cmp[, clock := CLOCK_LAB[clock]]
print(cmp[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)][order(-med_all)])
cat("Wrote", file.path(f, "compare_samples_by_family.png"), "\n")
