#!/usr/bin/env Rscript
# PAH v21 FIGURE 3 - Mixture + structure-activity: why phenanthrene/pyrene (Q1 letter-only, dense).
# a mixture contrasts (joint null vs phen/pyr sub-axis) | b WQS weights | c BKMR PIP
# d ring-effect scaling | e docking affinity size-control | f E1S-site co-occupancy (red-frame pyrene)
source("/Users/GiapHa/Library/Mobile Documents/iCloud~md~obsidian/Documents/obsidian-vault/80_PROJECTS/DryLab-Pipeline1/Paper-PAH/PAH_vip_pro_ML/06_figures_v2/v21/scripts/_style_v21.R")
suppressMessages({library(ggrepel)})
RED <- "#C6301C"
d <- fread(file.path(V20_TAB,"PAH_ring_structure_activity.csv"))
d[, ring_f := factor(ring)][, lbl := gsub("hydroxy","OH-",ligand)]

## ---- a: mixture contrasts (all-6 joint null vs phen/pyr sub-axis positive) ----
mix <- data.table(contrast=c("All-six PAH joint index","3-4 ring (phen/pyr) sub-mixture","Phenanthrene-only"),
                  pct=c(1.5, 11.6, 9.3), p=c(0.81, 0.047, 0.024))
mix[, contrast := factor(contrast, levels=rev(contrast))]
mix[, sig := p<0.05]
pA <- ggplot(mix, aes(pct, contrast, color=sig)) +
  geom_vline(xintercept=0, linetype=2, color="grey55") +
  geom_segment(aes(x=0,xend=pct,yend=contrast), linewidth=1.1) +
  geom_point(size=5) +
  geom_text(aes(label=sprintf(" %+.1f%% (p=%.3g)", pct, p)), hjust=0, size=2.7, color="grey30") +
  scale_color_manual(values=c("TRUE"=unname(EVID["human"]),"FALSE"="#B9C2CC"), guide="none") +
  scale_x_continuous(limits=c(-2,22), expand=expansion(mult=c(.02,.02))) +
  labs(x="qgcomp joint effect on E1S (% / quantile)", y=NULL) + theme_v20()

## ---- b: WQS component weights ----
wq <- fread(file.path(V20_TAB,"PAH_wqs_weights_canonical.csv"))[!is.na(mean_weight)][order(mean_weight)]
wq[, abbrev := factor(abbrev, levels=abbrev)]; wq[, lead := abbrev %in% c("1-OHPyr","2/3-OHPhe","1-OHPhe")]
pB <- ggplot(wq, aes(mean_weight, abbrev, fill=lead)) +
  geom_col(width=.62, color="white") +
  geom_text(aes(label=sprintf(" %.2f", mean_weight)), hjust=0, size=2.7, color="grey30") +
  scale_fill_manual(values=c("TRUE"=unname(EVID["human"]),"FALSE"="#B9C2CC"), guide="none") +
  scale_x_continuous(limits=c(0,.36), expand=expansion(mult=c(0,.02))) +
  labs(x="WQS component weight toward E1S", y=NULL) + theme_v20()

## ---- c: BKMR PIP ----
bk <- fread(file.path(V20_TAB,"PAH_bkmr_pip_canonical.csv"))[!is.na(PIP)][order(PIP)]
bk[, abbrev := factor(abbrev, levels=abbrev)]; bk[, lead := abbrev %in% c("1-OHPhe","2/3-OHPhe","1-OHPyr")]
pC <- ggplot(bk, aes(PIP, abbrev, color=lead)) +
  geom_segment(aes(x=0, xend=PIP, yend=abbrev), linewidth=1) + geom_point(size=4.2) +
  geom_text(aes(label=sprintf(" %.3f", PIP)), hjust=0, size=2.7, color="grey30") +
  scale_color_manual(values=c("TRUE"=unname(EVID["human"]),"FALSE"="#B9C2CC"), guide="none") +
  scale_x_continuous(limits=c(0, max(bk$PIP)*1.25), expand=expansion(mult=c(0,.02))) +
  labs(x="BKMR posterior inclusion probability", y=NULL) + theme_v20()

## ---- d: ring-effect scaling ----
epi <- d[!is.na(epi_E1S_pct) & role!="CTRL_pos_substrate" & role!="TEST_truePAH_ref"]
pD <- ggplot(epi, aes(ring, epi_E1S_pct, fill=ring_f)) +
  geom_hline(yintercept=0, linetype=2, color="grey55") +
  geom_smooth(aes(group=1), method="lm", se=TRUE, color="#333", fill="grey85", linewidth=.7, alpha=.4) +
  geom_point(shape=21, size=6, color="white", stroke=1.1) +
  ggrepel::geom_text_repel(aes(label=lbl), size=2.6, color="grey30", max.overlaps=20, box.padding=.4) +
  scale_fill_manual(values=RING, guide="none") + scale_x_continuous(breaks=2:4) +
  labs(x="aromatic ring number", y="E1S effect (% / IQR)") + theme_v20()

## ---- e: docking affinity size-control ----
le <- d[!is.na(ligand_efficiency), sprintf("%.2f",range(ligand_efficiency))]
pE <- ggplot(d, aes(ring, affinity_8HNH)) +
  geom_point(aes(fill=ring_f, size=heavy_atoms), shape=21, color="white", stroke=1) +
  geom_point(data=d[role=="CTRL_pos_substrate"], shape=23, size=6, fill=SUBSTRATE, color="white", stroke=1.2) +
  ggrepel::geom_text_repel(aes(label=lbl), size=2.4, color="grey35", max.overlaps=20, box.padding=.35) +
  scale_fill_manual(values=RING, guide="none") + scale_size(range=c(3,8), name="heavy atoms") + scale_x_continuous(breaks=2:5) +
  labs(x="aromatic ring number", y="Vina affinity (kcal/mol)") + theme_v20() +
  theme(legend.position=c(.85,.78), legend.key.size=unit(8,"pt"), legend.title=element_text(size=7), legend.text=element_text(size=6.5))

## ---- f: E1S-site co-occupancy (red-frame the closest = pyrene) ----
dd <- d[role!="CTRL_pos_substrate" & !is.na(centroid_dist_to_E1S_A)][order(-centroid_dist_to_E1S_A)]
dd[, lbl := factor(lbl, levels=lbl)]
py_y <- which(levels(dd$lbl)=="1-OH-pyrene")
pF <- ggplot(dd, aes(centroid_dist_to_E1S_A, lbl, fill=ring_f)) +
  geom_col(width=.68, color="white") +
  geom_text(aes(label=sprintf(" %.1f A", centroid_dist_to_E1S_A)), hjust=-0.1, size=2.8, color="grey30") +
  geom_vline(xintercept=0, color=SUBSTRATE, linewidth=1.1) +
  annotate("text", x=0.15, y=1, label="E1S substrate site", color=SUBSTRATE, hjust=0, size=2.6, fontface="italic") +
  annotate("rect", xmin=-.15, xmax=2.1, ymin=py_y-.5, ymax=py_y+.5, color=RED, fill=NA, linewidth=.9) +
  annotate("text", x=1.4, y=py_y+.5, label="closest to E1S", color=RED, vjust=-0.4, size=2.4, fontface="bold") +
  scale_fill_manual(values=RING, guide="none") + scale_x_continuous(expand=expansion(mult=c(0,.2))) +
  labs(x="pose centroid distance to docked E1S (A)", y=NULL) + theme_v20()

fig <- (pA + pB + pC) / (pD + pE + pF) + plot_layout(heights=c(0.9,1)) + plot_annotation(tag_levels="a") &
  theme(plot.background=element_rect(fill="white",color=NA), plot.tag=element_text(face="bold", size=15))
pah20_save(fig, "Fig3_mixture_sar", 19, 12)
