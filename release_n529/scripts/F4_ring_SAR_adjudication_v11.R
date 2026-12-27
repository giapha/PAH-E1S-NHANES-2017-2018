#!/usr/bin/env Rscript
# PAH-v2 F4 - RING structure-activity (adjudication): does OH-PAH ring number drive E1S via OATP1B1
# substrate-cavity co-occupancy? Dense, colorful, Q1. Honest: raw affinity is size-confounded; the
# interpretable signals are pocket-overlap-with-E1S + docking<->epi concordance.
# RE-RUN: Rscript F4_ring_SAR_adjudication_v11.R
suppressMessages({library(ggplot2);library(data.table);library(patchwork);library(cowplot);library(ggrepel);library(scales)})
B <- "/Users/GiapHa/Library/Mobile Documents/iCloud~md~obsidian/Documents/obsidian-vault/80_PROJECTS/DryLab-Pipeline1/Paper-PAH/PAH_vip_pro_ML"
OUT <- file.path(B,"06_figures_v2/v11_adjudication"); dir.create(OUT,showWarnings=FALSE,recursive=TRUE)
d <- fread(file.path(B,"results/tables/PAH_ring_structure_activity.csv"))
d[, ring_f := factor(ring, levels=c(2,3,4,5))]
# vivid ring palette: cool (2-ring) -> warm (5-ring); E1S substrate distinct purple
RING_PAL <- c("2"="#2C7FB8","3"="#1FB6A6","4"="#FB8C00","5"="#D7301F")
SUB_COL <- "#6A51A3"
lab <- function(x) gsub("hydroxy","OH-",x)
d[, lbl := lab(ligand)]
theme_f <- function() theme_cowplot(12) + theme(
  plot.background=element_rect(fill="white",color=NA),
  panel.background=element_rect(fill="#FCFCFE",color=NA),
  panel.grid.major=element_line(color="#ECECF4",linewidth=.4),
  plot.title=element_text(face="bold",size=12.5),
  plot.subtitle=element_blank(),
  legend.position="none")
sz <- 5.5

## A - epidemiology: E1S effect by ring (biomarkers only)
da <- d[!is.na(epi_E1S_pct)]
pA <- ggplot(da, aes(ring, epi_E1S_pct, fill=ring_f)) +
  geom_hline(yintercept=0, linetype=2, color="grey55") +
  geom_smooth(aes(group=1), method="lm", se=TRUE, color="#222222", fill="grey80", linewidth=.7, alpha=.35) +
  geom_point(shape=21, size=sz+1.5, color="white", stroke=1.1) +
  geom_text_repel(aes(label=lbl), size=3, color="grey20", box.padding=.5, max.overlaps=20) +
  scale_fill_manual(values=RING_PAL) +
  scale_x_continuous(breaks=2:4) +
  labs(title="a  Epidemiology: E1S rises with PAH ring number",
       subtitle="serum E1S % per IQR (NHANES men); 2-ring opposes, 4-ring strongest",
       x="aromatic ring number", y="E1S effect (% per IQR)") + theme_f()

## B - docking affinity by ring (all ligands) - flag size-confound
pB <- ggplot(d, aes(ring, affinity_8HNH)) +
  geom_point(aes(fill=ring_f, size=heavy_atoms), shape=21, color="white", stroke=1) +
  geom_point(data=d[ligand=="estrone-3-sulfate"], shape=23, size=sz+1, fill=SUB_COL, color="white", stroke=1.2) +
  geom_text_repel(aes(label=lbl), size=2.8, color="grey25", max.overlaps=20, box.padding=.45) +
  scale_fill_manual(values=RING_PAL) + scale_size(range=c(3,9)) +
  scale_x_continuous(breaks=2:5) +
  labs(title="b  Docking affinity tracks ring number",
       subtitle="OATP1B1 8HNH; point size = heavy atoms (affinity is partly size-driven)",
       x="aromatic ring number", y="Vina affinity (kcal/mol)") + theme_f()

## C - ligand efficiency (size-control) - the honest panel
dc <- d[!is.na(ring)]
pC <- ggplot(dc, aes(ring, ligand_efficiency, fill=ring_f)) +
  geom_smooth(aes(group=1), method="lm", se=TRUE, color="#B00020", fill="#F4C7C3", linewidth=.7, alpha=.4) +
  geom_point(shape=21, size=sz, color="white", stroke=1) +
  scale_fill_manual(values=RING_PAL) + scale_x_continuous(breaks=2:5) +
  labs(title="c  Ligand efficiency does NOT rise with ring",
       subtitle="size-normalised (-affinity / heavy-atom) is flat/declining -> affinity gain = size, not selectivity",
       x="aromatic ring number", y="ligand efficiency") + theme_f()

## D - pose overlap with E1S substrate site (the real signal)
dd <- d[ligand!="simeprevir" & !is.na(centroid_dist_to_E1S_A)]
pD <- ggplot(dd, aes(reorder(lbl, -centroid_dist_to_E1S_A), centroid_dist_to_E1S_A, fill=ring_f)) +
  geom_col(width=.7, color="white") +
  geom_text(aes(label=sprintf("%.1f A", centroid_dist_to_E1S_A)), hjust=-0.15, size=3, color="grey25") +
  geom_hline(yintercept=0, color=SUB_COL, linewidth=1.1) +
  annotate("text", x=1, y=0.3, label="E1S substrate site", color=SUB_COL, hjust=0, size=3, fontface="italic") +
  scale_fill_manual(values=RING_PAL) + coord_flip(clip="off") +
  scale_y_continuous(expand=expansion(mult=c(0,.18))) +
  labs(title="d  E1S-site distance",
       subtitle="centroid distance of top pose to docked E1S; smaller values indicate co-occupancy, not inhibition",
       x=NULL, y="distance to E1S pose (A)") + theme_f()

## E - docking <-> epidemiology concordance
de <- d[!is.na(epi_E1S_pct)]
rho <- round(cor(de$affinity_8HNH, de$epi_E1S_pct, method="spearman"),2)
pE <- ggplot(de, aes(affinity_8HNH, epi_E1S_pct, fill=ring_f)) +
  geom_hline(yintercept=0, linetype=2, color="grey60") +
  geom_smooth(aes(group=1), method="lm", se=TRUE, color="#222", fill="grey80", linewidth=.7, alpha=.3) +
  geom_point(shape=21, size=sz+1.5, color="white", stroke=1.1) +
  geom_text_repel(aes(label=lbl), size=3, color="grey20", max.overlaps=20, box.padding=.5) +
  annotate("label", x=-Inf, y=Inf, hjust=-0.05, vjust=1.1,
           label=sprintf("Spearman rho = %.2f", rho), fill="#FFF3E0", color="#B45309", size=3.4, label.size=0, fontface="bold") +
  scale_fill_manual(values=RING_PAL) +
  labs(title="e  Structure predicts the epidemiology",
       subtitle="better docking -> larger E1S effect; the distal 2-ring naphthol is also the epi reversal",
       x="Vina affinity (kcal/mol)", y="E1S effect (% per IQR)") + theme_f()

## legend strip (rings)
leg <- ggplot(data.frame(r=factor(c(2,3,4,5)),x=1:4), aes(x,1,fill=r)) + geom_point(shape=21,size=7,color="white") +
  scale_fill_manual(values=RING_PAL, name="aromatic rings", labels=c("2 (naphthalene)","3 (phen/fluorene)","4 (pyrene)","5 (B[a]P ref)")) +
  theme_void() + theme(legend.position="bottom", legend.title=element_text(face="bold",size=10), legend.text=element_text(size=9))
legb <- cowplot::get_legend(leg)

design <- "
AABB
CCDD
EEFF
"
fig <- (pA + pB + pC + pD + pE + patchwork::wrap_elements(legb)) +
  plot_layout(design=design) &
  theme(plot.background=element_rect(fill="white",color=NA))
ggsave(file.path(OUT,"F4_ring_SAR_v11.png"), fig, width=14, height=11.5, dpi=300, bg="white")
ggsave(file.path(OUT,"F4_ring_SAR_v11.pdf"), fig, width=14, height=11.5, bg="white")
cat(">> WROTE", file.path(OUT,"F4_ring_SAR_v11.png"), "\n")
