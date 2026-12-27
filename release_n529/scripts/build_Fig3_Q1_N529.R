#!/usr/bin/env Rscript
# Q1-grade Figure 3 (N=529) — patched directly from VIP PRO v21 Fig3_mixture_sar.R
# The original six-panel mixture/ring-SAR/docking layout is retained. Primary
# E1S effects are read from the canonical N=529 model table and the measured
# combined 2/3-OH-phenanthrene assay remains one point. q_bmc2_60 is audited
# and written to a mapping table, but remains outside the original Q1 layout.

ROOT <- "/Users/GiapHa/Obsidian/obsidian-vault/80_PROJECTS/DryLab-Pipeline1/Paper-PAH"
TAB_N529 <- file.path(ROOT, "output/ees_stopship_20260718/figure_tables")
OUT_DIR <- file.path(ROOT, "02_EVIDENCE_UPGRADE_20260812/18_VIP_PRO_MASTER_REBUILD_20261227/Q1_R_FIGURES_N529")
REBUILD_DIR <- file.path(ROOT, "02_EVIDENCE_UPGRADE_20260812/18_VIP_PRO_MASTER_REBUILD_20261227")
MAIN_OUT <- file.path(REBUILD_DIR, "09_REBUILT_FIGURES")
MODEL_FILE <- file.path(ROOT, "output/ees_stopship_20260718/manuscript_facing_single_biomarker_models.csv")
Q60_FILE <- file.path(ROOT, "02_EVIDENCE_UPGRADE_20260812/10_V8_PUBLIC_DATA_REBUILD_20260928/results/16_bmc2_measured_6x10_scope.tsv")
V21_SCRIPT <- file.path(ROOT, "PAH_vip_pro_ML/06_figures_v2/v21/scripts/Fig3_mixture_sar.R")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(MAIN_OUT, showWarnings = FALSE, recursive = TRUE)

Sys.setenv(PAH_TABLE_DIR = TAB_N529, PAH_FIGURE_OUT = OUT_DIR)
source(file.path(ROOT, "PAH_vip_pro_ML/06_figures_v2/v21/scripts/_style_v21.R"))
suppressMessages({ library(ggrepel) })

RED <- "#C6301C"
d <- fread(file.path(TAB_N529, "PAH_ring_structure_activity.csv"))
d[, ring_f := factor(ring)][, lbl := gsub("hydroxy", "OH-", ligand)]

## ---- canonical primary rows and q_bmc2_60 mapping audit ------------------
expected <- c("1-OHNa", "3-OHFlu", "2-OHFlu", "1-OHPhe", "2/3-OHPhe", "1-OHPyr")
ring_by_label <- c("1-OHNa" = 2, "3-OHFlu" = 3, "2-OHFlu" = 3,
                   "1-OHPhe" = 3, "2/3-OHPhe" = 3, "1-OHPyr" = 4)
display_by_label <- c("1-OHNa" = "1-OH-naphthalene", "3-OHFlu" = "3-OH-fluorene",
                      "2-OHFlu" = "2-OH-fluorene", "1-OHPhe" = "1-OH-phenanthrene",
                      "2/3-OHPhe" = "2/3-OH-phenanthrene", "1-OHPyr" = "1-OH-pyrene")
models <- fread(MODEL_FILE)
primary <- models[weight_role == "primary" & model_block == "six_single_biomarker_models" &
                  grepl("estrone sulfate", tolower(outcome))]
if (nrow(primary) != 6L || !setequal(primary$exposure_label, expected)) {
  stop("Expected six canonical primary E1S rows")
}
primary <- primary[match(expected, exposure_label)]
if (anyNA(primary$exposure_label) || any(primary$n != 529L) || anyDuplicated(primary$exposure_label)) {
  stop("Figure 3 primary rows are not six unique N=529 rows")
}

q60_map <- c("1-OH-naphthalene" = "1-OHNa", "3-OH-fluorene" = "3-OHFlu",
             "2-OH-fluorene" = "2-OHFlu", "1-OH-phenanthrene" = "1-OHPhe",
             "2/3-OH-phenanthrene" = "2/3-OHPhe", "1-OH-pyrene" = "1-OHPyr")
q60 <- fread(Q60_FILE)[outcome == "E1S"]
if (nrow(q60) != 6L || any(q60$n != 529L)) stop("E1S q60 audit must have six N=529 rows")
q60[, figure_label := unname(q60_map[exposure])]
if (anyNA(q60$figure_label) || !setequal(q60$figure_label, expected)) stop("Incomplete q60 exposure mapping")
q60 <- q60[order(match(figure_label, expected))]
q60_map_out <- q60[, .(outcome, exposure, figure_label, n, q_bmc2_60,
                       q_linearized_60, q_bmc2_48, q_linearized_48,
                       source_file = sub(paste0("^", ROOT, "/"), "", Q60_FILE))]
fwrite(q60_map_out, file.path(OUT_DIR, "Figure_3_Q60_MAPPING.tsv"), sep = "\t", quote = FALSE)
fwrite(q60_map_out, file.path(MAIN_OUT, "Figure_3_Q60_MAPPING.tsv"), sep = "\t", quote = FALSE)

## ---- a: mixture contrasts (secondary complete-case N=524, unweighted) ----
mix <- data.table(
  contrast = c("All-six PAH joint index", "3-4 ring (phen/pyr) sub-mixture", "Phenanthrene-only"),
  pct = c(1.50492730503407, 11.6, 9.3),
  p = c(0.808775411224693, 0.047, 0.024)
)
mix[, contrast := factor(contrast, levels = rev(contrast))]
mix[, sig := p < 0.05]
pA <- ggplot(mix, aes(pct, contrast, color = sig)) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey55") +
  geom_segment(aes(x = 0, xend = pct, yend = contrast), linewidth = 1.1) +
  geom_point(size = 5) +
  geom_text(aes(label = sprintf(" %+.1f%% (p=%.3g)", pct, p)), hjust = 0, size = 2.7, color = "grey30") +
  scale_color_manual(values = c("TRUE" = unname(EVID["human"]), "FALSE" = "#B9C2CC"), guide = "none") +
  scale_x_continuous(limits = c(-2, 22), expand = expansion(mult = c(.02, .02))) +
  labs(x = "qgcomp joint effect on E1S (% / quantile; N=524)", y = NULL) + theme_v20()

## ---- b: WQS component weights (N=524) ----
wq <- fread(file.path(TAB_N529, "PAH_wqs_weights_canonical.csv"))[!is.na(mean_weight)][order(mean_weight)]
wq[, abbrev := factor(abbrev, levels = abbrev)]
wq[, lead := abbrev %in% c("1-OHPyr", "2/3-OHPhe", "1-OHPhe")]
pB <- ggplot(wq, aes(mean_weight, abbrev, fill = lead)) +
  geom_col(width = .62, color = "white") +
  geom_text(aes(label = sprintf(" %.2f", mean_weight)), hjust = 0, size = 2.7, color = "grey30") +
  scale_fill_manual(values = c("TRUE" = unname(EVID["human"]), "FALSE" = "#B9C2CC"), guide = "none") +
  scale_x_continuous(limits = c(0, .36), expand = expansion(mult = c(0, .02))) +
  labs(x = "WQS component weight toward E1S (N=524)", y = NULL) + theme_v20()

## ---- c: BKMR PIP (N=524) ----
bk <- fread(file.path(TAB_N529, "PAH_bkmr_pip_canonical.csv"))[!is.na(PIP)][order(PIP)]
bk[, abbrev := factor(abbrev, levels = abbrev)]
bk[, lead := abbrev %in% c("1-OHPhe", "2/3-OHPhe", "1-OHPyr")]
pC <- ggplot(bk, aes(PIP, abbrev, color = lead)) +
  geom_segment(aes(x = 0, xend = PIP, yend = abbrev), linewidth = 1) +
  geom_point(size = 4.2) +
  geom_text(aes(label = sprintf(" %.3f", PIP)), hjust = 0, size = 2.7, color = "grey30") +
  scale_color_manual(values = c("TRUE" = unname(EVID["human"]), "FALSE" = "#B9C2CC"), guide = "none") +
  scale_x_continuous(limits = c(0, max(bk$PIP) * 1.25), expand = expansion(mult = c(0, .02))) +
  labs(x = "BKMR posterior inclusion probability (N=524)", y = NULL) + theme_v20()

## ---- d: ring-effect scaling using canonical N=529 measured biomarkers (6 unique points) ----
epi_n529 <- primary[, .(
  lbl = unname(display_by_label[exposure_label]),
  ring = unname(ring_by_label[exposure_label]),
  epi_E1S_pct = pct_change_per_iqr
)]
epi_n529[, ring_f := factor(ring)]
pD <- ggplot(epi_n529, aes(ring, epi_E1S_pct, fill = ring_f)) +
  geom_hline(yintercept = 0, linetype = 2, color = "grey55") +
  geom_smooth(aes(group = 1), method = "lm", se = TRUE, color = "#333333", fill = "grey85", linewidth = .7, alpha = .4) +
  geom_point(shape = 21, size = 5.8, color = "white", stroke = 1.1) +
  ggrepel::geom_text_repel(aes(label = lbl), size = 2.65, color = "grey25",
                           seed = 42, max.overlaps = 20, box.padding = .45, point.padding = .25) +
  scale_fill_manual(values = RING, guide = "none") +
  scale_x_continuous(breaks = 2:4, limits = c(1.8, 4.25)) +
  scale_y_continuous(limits = c(-25, 42)) +
  labs(x = "parent aromatic ring number", y = "E1S effect (% / IQR; N=529)") + theme_v20()

## ---- e: docking affinity size-control (neutral probes in OATP1B1 8HNH) ----
pE <- ggplot(d, aes(ring, affinity_8HNH)) +
  geom_point(aes(fill = ring_f, size = heavy_atoms), shape = 21, color = "white", stroke = 1) +
  geom_point(data = d[role == "CTRL_pos_substrate"], shape = 23, size = 6, fill = SUBSTRATE, color = "white", stroke = 1.2) +
  ggrepel::geom_text_repel(aes(label = lbl), size = 2.45, color = "grey30",
                           seed = 11, max.overlaps = 20, box.padding = .38) +
  scale_fill_manual(values = RING, guide = "none") +
  scale_size(range = c(3, 8), name = "heavy atoms") +
  scale_x_continuous(breaks = 2:5, limits = c(1.8, 5.25)) +
  labs(x = "aromatic ring number", y = "Vina affinity (kcal/mol)") + theme_v20() +
  theme(legend.position = c(.84, .78), legend.key.size = unit(8, "pt"),
        legend.title = element_text(size = 7.2), legend.text = element_text(size = 6.8),
        legend.background = element_rect(fill = alpha("white", .75), color = NA))

## ---- f: E1S-site co-occupancy (fixed top margin & non-overlapping E1S site label) ----
dd <- d[role != "CTRL_pos_substrate" & !is.na(centroid_dist_to_E1S_A)][order(-centroid_dist_to_E1S_A)]
dd[, lbl := factor(lbl, levels = lbl)]
py_y <- which(levels(dd$lbl) == "1-OH-pyrene")
pF <- ggplot(dd, aes(centroid_dist_to_E1S_A, lbl, fill = ring_f)) +
  geom_col(width = .66, color = "white") +
  geom_text(aes(label = sprintf(" %.1f \u00C5", centroid_dist_to_E1S_A)), hjust = -0.08, size = 2.8, color = "grey25") +
  geom_vline(xintercept = 0, color = SUBSTRATE, linewidth = 1.1) +
  annotate("rect", xmin = -.12, xmax = 2.15, ymin = py_y - .46, ymax = py_y + .46, color = RED, fill = NA, linewidth = .9) +
  annotate("text", x = 2.28, y = py_y, label = "closest to E1S", color = RED, hjust = 0, vjust = 0.5, size = 2.7, fontface = "bold") +
  annotate("text", x = 0.12, y = py_y + 0.78, label = "E1S substrate reference (0 \u00C5)", color = SUBSTRATE, hjust = 0, size = 2.55, fontface = "italic") +
  scale_fill_manual(values = RING, guide = "none") +
  scale_x_continuous(limits = c(-0.2, 6.6), expand = expansion(mult = c(.02, .05))) +
  scale_y_discrete(expand = expansion(add = c(0.6, 1.15))) +
  labs(x = "pose centroid distance to docked E1S (\u00C5)", y = NULL) + theme_v20()

fig <- (pA + pB + pC) / (pD + pE + pF) +
  plot_layout(heights = c(0.9, 1.05)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.background = element_rect(fill = "white", color = NA),
        plot.tag = element_text(face = "bold", size = 15))

ggsave(file.path(OUT_DIR, "Figure_3_Q1_N529.png"), fig, width = 19, height = 12, dpi = 300, bg = "white", limitsize = FALSE)
ggsave(file.path(OUT_DIR, "Figure_3_Q1_N529.pdf"), fig, width = 19, height = 12, device = pdf, bg = "white", limitsize = FALSE)
ggsave(file.path(MAIN_OUT, "Figure_3_Mixture_RingSAR_N529.png"), fig, width = 19, height = 12, dpi = 300, bg = "white", limitsize = FALSE)
ggsave(file.path(MAIN_OUT, "Figure_3_Mixture_RingSAR_N529.pdf"), fig, width = 19, height = 12, device = pdf, bg = "white", limitsize = FALSE)

## ---- source map -----------------------------------------------------------
rel <- function(x) sub(paste0("^", ROOT, "/"), "", x)
source_map <- data.table(
  figure = "Figure 3",
  panel = c("A", "B", "C", "D", "E", "F", "AUDIT_q60"),
  source_file = c(
    paste(rel(file.path(TAB_N529, "PAH_qgcomp_mixture_canonical.csv")), rel(V21_SCRIPT), sep = " ; "),
    rel(file.path(TAB_N529, "PAH_wqs_weights_canonical.csv")),
    rel(file.path(TAB_N529, "PAH_bkmr_pip_canonical.csv")),
    rel(MODEL_FILE), rel(file.path(TAB_N529, "PAH_ring_structure_activity.csv")),
    rel(file.path(TAB_N529, "PAH_ring_structure_activity.csv")), rel(Q60_FILE)
  ),
  rows_or_variables = c(
    "retained v21 three contrasts; all-six canonical qgcomp row; secondary complete-case N=524",
    "WQS positive weights; secondary complete-case N=524",
    "BKMR PIP; secondary complete-case N=524",
    "six primary E1S rows; pct_change_per_iqr; one measured 2/3-OHPhe row; N=529",
    "all retained ring-structure rows; affinity_8HNH; neutral probes plus E1S substrate control",
    "neutral docking rows; centroid_dist_to_E1S_A; E1S substrate reference at 0 A",
    "outcome=E1S; six exposure rows; q_bmc2_60; all n=529; audit only, not plotted in Q1 Figure 3"
  ),
  status = c("RETAINED_V21_SECONDARY", "RETAINED_V21_SECONDARY", "RETAINED_V21_SECONDARY",
             "VERIFIED_N529", "RETAINED_DOCKING", "RETAINED_DOCKING", "VERIFIED_MAPPING_ONLY"),
  claim_ceiling = c(
    "Method-specific mixture contrast; no mixture causality",
    "Method-specific component weighting; no causal ranking",
    "Method-specific inclusion probability; no causal ranking",
    "Survey-weighted association in one common N=529 domain",
    "Neutral-probe structural compatibility context only",
    "Neutral-probe structural compatibility context only",
    "Full-screen multiplicity transparency; no main-panel claim"
  )
)
fwrite(source_map, file.path(OUT_DIR, "Figure_3_SOURCE_MAP.tsv"), sep = "\t", quote = FALSE)
fwrite(source_map, file.path(MAIN_OUT, "Figure_3_SOURCE_MAP.tsv"), sep = "\t", quote = FALSE)

audit_note <- c(
  "# Figure 3 Q1/N=529 audit",
  "",
  paste0("Reference layout: ", rel(V21_SCRIPT)),
  "The main output retains the original six v21 panels A-F.",
  "Primary measured E1S effects are read from manuscript_facing_single_biomarker_models.csv and checked for six unique analytes with n=529.",
  "The combined 2/3-OHPhe assay remains one measured row and one plotted point.",
  "q_bmc2_60 is audited in Figure_3_Q60_MAPPING.tsv. It belongs to the full 6 x 10 screen and is not added to the original Q1 Figure 3 layout.",
  "No new scientific claim is introduced. Docking remains neutral-probe structural compatibility context.",
  "The manuscript DOCX was not read or modified by this build."
)
writeLines(audit_note, file.path(MAIN_OUT, "Figure_3_Q1_N529_AUDIT.md"))
writeLines(audit_note, file.path(OUT_DIR, "Figure_3_Q1_N529_AUDIT.md"))
cat(">> WROTE Q1 Figure 3 PNG/PDF, main Figure 3 PNG/PDF, q60 mapping and source maps\n")
