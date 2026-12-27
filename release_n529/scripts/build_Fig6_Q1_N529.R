#!/usr/bin/env Rscript
# Q1-grade Figure 6 (N=529) — patched directly from VIP PRO v21 Fig6_docking_2arm.R
# Fixes:
#  1) Uses /Users/GiapHa/Obsidian/obsidian-vault paths.
#  2) Renders with cairo_pdf / ragg (or quartz) so 17β-estradiol and Å display cleanly.
#  3) Nudges 1.8 Å label slightly away from the x=2 dashed line in panel L.
#  4) No intrusive red audit banner at bottom (claim boundary stays in Figure Legend).

ROOT <- "/Users/GiapHa/Obsidian/obsidian-vault/80_PROJECTS/DryLab-Pipeline1/Paper-PAH"
TAB_N529 <- file.path(ROOT, "output/ees_stopship_20260718/figure_tables")
OUT_DIR <- file.path(ROOT, "02_EVIDENCE_UPGRADE_20260812/18_VIP_PRO_MASTER_REBUILD_20261227/Q1_R_FIGURES_N529")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

Sys.setenv(PAH_TABLE_DIR = TAB_N529, PAH_FIGURE_OUT = OUT_DIR)
source(file.path(ROOT, "PAH_vip_pro_ML/06_figures_v2/v21/scripts/_style_v21.R"))
suppressMessages({ library(png); library(grid); library(patchwork); library(ggplot2) })

MDRES  <- file.path(ROOT, "PAH_vip_pro_ML/results/mechanism_deepening")
POSE_U <- file.path(ROOT, "PAH_vip_pro_ML/06_figures_v2/v21/figures/_assets/docking_poses")
POSE_S <- file.path(ROOT, "PAH_vip_pro_ML/03_computational_pipeline/docking_sult1e1/poses_render")

pose_panel <- function(dir, file, letter, title, sub){
  f <- file.path(dir, file)
  img <- if (file.exists(f)) rasterGrob(readPNG(f), interpolate = TRUE) else nullGrob()
  ggplot() + annotation_custom(img) + coord_cartesian(clip = "off") + theme_void() +
    labs(title = letter, subtitle = paste0(title, "\n", sub)) +
    theme(plot.title = element_text(face = "bold", size = 15),
          plot.subtitle = element_text(size = 8.2, color = "grey25", lineheight = .95, margin = margin(b = 3)),
          plot.background = element_rect(fill = "white", color = "grey85"),
          plot.margin = margin(4, 4, 4, 4))
}

fingerprint <- function(csv, liglev, title){
  ix <- fread(file = csv)
  ix[, res := paste0(resn, resid)]
  ix[, ligf := factor(ligand, levels = rev(liglev))]
  freq <- ix[, .(n = uniqueN(ligand), arom = any(resn %in% c("PHE", "TYR", "TRP", "HIS"))), by = res]
  resord <- freq[order(-arom, -n)]$res
  ix[, res := factor(res, levels = resord)]
  lab_cols <- ifelse(resord %in% freq[arom == TRUE]$res, "#C2410C", "grey35")
  ggplot(ix, aes(res, ligf)) +
    geom_tile(aes(fill = min_dist), color = "white", linewidth = .9) +
    geom_point(data = ix[hbond == 1], shape = 21, size = 3, fill = "white", color = "black", stroke = .7) +
    scale_fill_gradient(low = "#1A6091", high = "#CFE0EF", name = "min contact\ndistance (\u00C5)", limits = c(2.7, 5), breaks = c(3, 4, 5)) +
    scale_x_discrete(drop = FALSE) +
    labs(title = title, x = NULL, y = NULL) +
    theme_v20() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8.5, color = lab_cols),
          axis.text.y = element_text(size = 9.5), legend.position = "right", legend.key.width = unit(8, "pt"),
          plot.title = element_text(face = "bold", size = 11), panel.grid = element_blank())
}

## ============ OATP1B1 substrate-pocket context ============
uU <- data.frame(
  lig    = c("estrone-3-sulfate", "1-hydroxypyrene", "2-hydroxyphenanthrene", "1-naphthol", "benzo[a]pyrene"),
  ptitle = c("estrone-3-sulfate  (steroid)", "1-OH-pyrene  (4-ring)", "2-OH-phenanthrene\n(component of NHANES 2/3-OHPhe)", "1-naphthol  (2-ring)", "benzo[a]pyrene  (5-ring)"),
  role   = c("E1S substrate (reference)", "lead metabolite", "lead metabolite", "two-ring comparator", "unsubstituted PAH reference"),
  aff    = c(-9.18, -7.97, -7.03, -6.02, -9.82),
  cen    = c(0.0, 1.3, 2.9, 5.5, 2.3),
  stringsAsFactors = FALSE
)
uposes <- lapply(seq_len(nrow(uU)), function(i)
  pose_panel(POSE_U, paste0("pose_", uU$lig[i], ".png"), LETTERS[i], uU$ptitle[i],
             sprintf("%s | Vina %.2f kcal/mol | %.1f \u00C5 to E1S site", uU$role[i], uU$aff[i], uU$cen[i])))
uptake_row <- wrap_plots(uposes, nrow = 1)
uptake_fp  <- fingerprint(file.path(POSE_U, "PAH_docking_interactions.csv"),
  c("estrone-3-sulfate", "1-hydroxypyrene", "2-hydroxyphenanthrene", "1-naphthol", "benzo[a]pyrene"),
  "F  OATP1B1 binding-pocket residue contacts (\u22645 \u00C5; white dot = candidate H-bond; orange labels = aromatic pi-contact)")

## ============ SULT1E1 estradiol-site context ============
sS <- data.frame(
  lig    = c("estradiol", "1-hydroxypyrene", "2-hydroxyphenanthrene", "1-naphthol"),
  ptitle = c("estradiol  (substrate ref)", "1-OH-pyrene  (4-ring)", "2-OH-phenanthrene\n(component of NHANES 2/3-OHPhe)", "1-naphthol  (2-ring)"),
  role   = c("co-crystal substrate (redock 0.79 \u00C5)", "lead metabolite", "lead metabolite", "two-ring comparator"),
  aff    = c(-9.65, -9.22, -8.54, -6.39),
  cen    = c(0.79, 1.59, 1.48, 4.24),
  stringsAsFactors = FALSE
)
sposes <- lapply(seq_len(nrow(sS)), function(i)
  pose_panel(POSE_S, paste0("pose_", sS$lig[i], ".png"), LETTERS[6 + i], sS$ptitle[i],
             sprintf("%s | Vina %.2f kcal/mol | %.1f \u00C5 to E2 site", sS$role[i], sS$aff[i], sS$cen[i])))
prod_row <- wrap_plots(sposes, nrow = 1)
prod_fp  <- fingerprint(file.path(POSE_S, "SULT1E1_docking_interactions.csv"),
  c("estradiol", "1-hydroxypyrene", "2-hydroxyphenanthrene", "1-naphthol"),
  "K  SULT1E1 substrate-pocket residue contacts (\u22645 \u00C5; white dot = candidate H-bond; orange labels = aromatic pi-contact)")

## ---- L: modeled proximity to the SULT1E1 estradiol reference site ----
md3 <- fread(file = file.path(MDRES, "MD03_sult1e1_docking.csv"))
md3[, cls := fcase(
  ligand %in% c("estrone", "estradiol"), "estrogen substrate (ref)",
  ligand == "estrone-3-sulfate", "E1S (sulfated product)",
  ligand == "1-naphthol", "2-ring structural comparator",
  ligand == "benzo[a]pyrene", "5-ring reference",
  default = "OH-PAH lead metabolite"
)]
md3[, nm := gsub("hydroxy", "OH-", ligand)]
md3 <- md3[order(-centroid_dist_to_estradiol_A)]
md3[, nm := factor(nm, levels = nm)]
md3[, lbl_x := ifelse(abs(centroid_dist_to_estradiol_A - 1.8) < 0.15, centroid_dist_to_estradiol_A + 0.30, centroid_dist_to_estradiol_A + 0.18)]
clc <- c(
  "estrogen substrate (ref)" = unname(EVID["human"]),
  "OH-PAH lead metabolite" = unname(EVID["nominated"]),
  "E1S (sulfated product)" = unname(EVID["support"]),
  "2-ring structural comparator" = unname(EVID["missing"]),
  "5-ring reference" = "#8C97A3"
)
prod_occ <- ggplot(md3, aes(centroid_dist_to_estradiol_A, nm, color = cls)) +
  annotate("rect", xmin = 0, xmax = 2, ymin = -Inf, ymax = Inf, fill = "#F1EEF7") +
  geom_vline(xintercept = 2, linetype = 2, color = SUBSTRATE) +
  geom_segment(aes(x = 0, xend = centroid_dist_to_estradiol_A, yend = nm), linewidth = 1) +
  geom_point(aes(size = -affinity_kcal)) +
  geom_text(aes(x = lbl_x, label = sprintf("%.1f \u00C5", centroid_dist_to_estradiol_A)), hjust = 0, size = 2.9, color = "grey25") +
  scale_color_manual(values = clc, name = NULL) +
  scale_size(range = c(3, 7), guide = "none") +
  scale_x_continuous(limits = c(0, 6.4), expand = expansion(mult = c(.01, .02))) +
  labs(title = "L  Top-pose proximity to the SULT1E1 estradiol reference site",
       subtitle = "Centroid distances summarize modeled neutral-probe geometry for structural prioritization",
       x = "pose centroid distance to the 17\u03B2-estradiol reference position (\u00C5)", y = NULL) +
  theme_v20() +
  theme(legend.position = "right", legend.text = element_text(size = 7.6), legend.key.height = unit(10, "pt"),
        plot.title = element_text(face = "bold", size = 11), plot.subtitle = element_text(size = 8, color = "grey35"),
        axis.text.y = element_text(size = 8.5))

sheet <- (uptake_row / uptake_fp / prod_row / (prod_fp | prod_occ)) +
  plot_layout(heights = c(1, 0.60, 1, 0.72)) +
  plot_annotation(
    title = "OH-PAH pose geometry in OATP1B1 and SULT1E1 substrate pockets",
    subtitle = paste0(
      "Top-ranked neutral-probe poses relative to the OATP1B1 E1S region (A\u2013F) and the SULT1E1 estradiol reference site (G\u2013L). ",
      "Residue contacts and centroid distances indicate structural compatibility only and do not establish transport, inhibition, or flux."),
    theme = theme(plot.title = element_text(face = "bold", size = 15),
                  plot.subtitle = element_text(size = 8.8, color = "grey35"))
  )

if (requireNamespace("ragg", quietly = TRUE)) {
  ggsave(file.path(OUT_DIR, "Figure_6_Q1_N529.png"), sheet, width = 22, height = 19, dpi = 300, device = ragg::agg_png, bg = "white", limitsize = FALSE)
} else {
  ggsave(file.path(OUT_DIR, "Figure_6_Q1_N529.png"), sheet, width = 22, height = 19, dpi = 300, bg = "white", limitsize = FALSE)
}
ggsave(file.path(OUT_DIR, "Figure_6_Q1_N529.pdf"), sheet, width = 22, height = 19, device = cairo_pdf, bg = "white", limitsize = FALSE)
cat(">> WROTE Figure_6_Q1_N529.png and .pdf\n")
