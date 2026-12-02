# ---------------------------------------------------------------------------
# Display labels and orderings shared by 04_spec_curve_plots.R and 05_figure_gallery.R.
# Order of each vector = display order (clocks grouped by family, exposures by construct).
# ---------------------------------------------------------------------------

CLOCK_LAB  <- c(POAM45 = "DunedinPACE", POAM38 = "DunedinPoAm", GRIM = "GrimAge", PCGRIM = "GrimAge (PC)",
                PHENOAGE = "PhenoAge", PCPHENOAGE = "PhenoAge (PC)", PEDBE = "PedBE", HORVATH = "Horvath",
                PCHORVATH1 = "Horvath (PC)", PCHORVATH2 = "Skin-blood (PC)", SKINBLOOD = "Skin-blood",
                HANNUM = "Hannum", PCHANNUM = "Hannum (PC)", BIO4HASTATIC = "Hannum (weighted)")
EXPO_LAB <- c(pov_birth = "Poverty ratio at birth", pov_birth_bin = "Below poverty at birth",
              deep_pov_birth = "Below 50% poverty at birth", pov_mean_0to9 = "Mean poverty ratio 0-9",
              pov_prop_0to9 = "Share of waves in poverty 0-9", pov_early_0to3 = "Poverty ratio 0-3",
              pov_mid_5to9 = "Poverty ratio 5-9", hardship_y9 = "Hardship at 9",
              hardship_cum_1to9 = "Cumulative hardship 1-9", adversity_prop_0to9 = "Adversity share 0-9",
              adv_father_incarc = "Father ever incarcerated", adv_mat_depression = "Maternal depression",
              adv_cps_contact = "CPS contact 0-5", adv_child_shaken = "Child shaken",
              ace_share_0to9 = "ACE share 0-9 (8 categories)", ace_physical_abuse = "Physical abuse 0-9",
              ace_emotional_abuse = "Emotional abuse 0-9", ace_neglect = "Neglect 0-5")
CHOICE_LAB <- c(age9 = "Age 9", age15 = "Age 15", pooled_arrayFE = "Both arrays + array term",
                pooled_batchFE = "Both arrays + batch terms", "450K_only" = "450K array only", EPIC_only = "EPIC array only",
                none = "No cell adjustment", saliva = "Saliva cell panel", epidish = "EpiDISH cells",
                minimal = "Sex only", race = "+ race", perinatal = "+ race + perinatal",
                pace = "Pace", "2nd gen" = "2nd gen", pediatric = "Pediatric", "1st gen" = "1st gen",
                poverty = "Income poverty", hardship = "Material hardship", adversity = "Adversity",
                ace = "Childhood adversity (ACE)",
                no_ctrl = "No control", ace_ctrl = "+ childhood adversity (ACE share)",
                povmean_ctrl = "+ mean income-to-needs 0-9", povshare_ctrl = "+ share of waves in poverty 0-9")
NODE_LAB <- c(family = "Clock family", clock = "Clock", wave = "Age", construct = "Exposure construct",
              exposure = "Exposure", covars = "Covariates", cells = "Cell adjustment", technical = "Array / batch",
              control = "Control")

# Display labels for one decision node, in display order (first = top of a dashboard block)
choice_levels <- function(node) switch(node,
  clock = CLOCK_LAB, exposure = EXPO_LAB,
  family = CHOICE_LAB[c("pace", "2nd gen", "pediatric", "1st gen")],
  construct = CHOICE_LAB[c("poverty", "hardship", "adversity", "ace")],
  control = CHOICE_LAB[c("no_ctrl", "ace_ctrl", "povmean_ctrl", "povshare_ctrl")],
  wave = CHOICE_LAB[c("age9", "age15")], covars = CHOICE_LAB[c("minimal", "race", "perinatal")],
  cells = CHOICE_LAB[c("none", "saliva", "epidish")],
  technical = CHOICE_LAB[c("pooled_arrayFE", "pooled_batchFE", "450K_only", "EPIC_only")])

# Short control labels for narrow column headers
CTRL_SHORT <- c(no_ctrl = "No control", ace_ctrl = "+ ACE control", povmean_ctrl = "+ income-to-needs",
                povshare_ctrl = "+ share of years poor")
