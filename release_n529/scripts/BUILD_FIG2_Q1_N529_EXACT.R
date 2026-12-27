#!/usr/bin/env Rscript
# Standalone exact N=529 Figure 2 rebuild. The retained layout is v21 Figure 2,
# with current stop-ship canonical tables and explicit one-decimal labels.
# If PAH_TABLE_DIR is unset, stage the retained canonical tables into tempdir()
# and derive the six-row primary forest from manuscript_facing_single_biomarker_models.csv.
ROOT_Q1 <- "/Users/GiapHa/Obsidian/obsidian-vault/80_PROJECTS/DryLab-Pipeline1/Paper-PAH"
if (!nzchar(Sys.getenv("PAH_TABLE_DIR"))) {
  canonical <- file.path(ROOT_Q1, "output/ees_stopship_20260718/figure_tables")
  stage <- file.path(tempdir(), "PAH_Q1_N529_tables")
  dir.create(stage, recursive = TRUE, showWarnings = FALSE)
  keep <- c("PAH_endocrine_axis_scan_canonical.csv", "PAH_hepatic_substrate_selectivity.csv",
            "PAH_SLCO1B1_rs4149056_pleiotropy.csv", "PAH_discovery_E1S_weight_sensitivity_WTSSTS2Y.csv",
            "PAH_replication_2013_2016_active_hormones.csv", "PAH_E1S_lipid_scan_canonical.csv")
  file.copy(file.path(canonical, keep), stage, overwrite = TRUE)
  mf <- read.csv(file.path(ROOT_Q1, "output/ees_stopship_20260718/manuscript_facing_single_biomarker_models.csv"),
                 stringsAsFactors = FALSE)
  mf <- mf[mf$weight_role == "primary", , drop = FALSE]
  long <- c("1-OHNa"="1-OH-naphthalene", "3-OHFlu"="3-OH-fluorene", "2-OHFlu"="2-OH-fluorene",
            "1-OHPhe"="1-OH-phenanthrene", "2/3-OHPhe"="2/3-OH-phenanthrene", "1-OHPyr"="1-OH-pyrene")
  out <- data.frame(analyte = unname(long[mf$exposure_label]),
                    ring = as.integer(c("1-OHNa"=2, "3-OHFlu"=3, "2-OHFlu"=3,
                                        "1-OHPhe"=3, "2/3-OHPhe"=3, "1-OHPyr"=4)[mf$exposure_label]),
                    weight = "WTSA2YR", role = "primary", n = mf$n, df = mf$design_df,
                    beta = mf$beta_per_ln_unit, se = mf$std_error, iqr = mf$iqr_ln_exposure,
                    pct = mf$pct_change_per_iqr, lo = mf$pct_change_ci_low,
                    hi = mf$pct_change_ci_high, t = mf$t_value, p = mf$p_raw,
                    fdr = mf$p_bh_within_block)
  write.csv(out, file.path(stage, "PAH_discovery_E1S_forest_canonical.csv"), row.names = FALSE)
  Sys.setenv(PAH_TABLE_DIR = stage, PAH_GENETICS_TABLE_DIR = stage)
}
if (!nzchar(Sys.getenv("PAH_FIGURE_OUT"))) {
  Sys.setenv(PAH_FIGURE_OUT = file.path(ROOT_Q1,
    "02_EVIDENCE_UPGRADE_20260812/18_VIP_PRO_MASTER_REBUILD_20261227/Q1_R_FIGURES_N529"))
}
# PAH v21 FIGURE 2 - E1S-focused outcome pattern and bounded context.
# a endocrine outcome map | b hepatic comparators | c functional-variant context
# d planned alternate-weight sensitivity | e independent-cycle active-hormone context | f lipid comparators
source("/Users/GiapHa/Obsidian/obsidian-vault/80_PROJECTS/DryLab-Pipeline1/Paper-PAH/PAH_vip_pro_ML/06_figures_v2/v21/scripts/_style_v21.R")
suppressMessages({library(ggrepel)})
RED <- "#C6301C"
GEN_TAB <- Sys.getenv(
  "PAH_GENETICS_TABLE_DIR",
  unset = "/Users/GiapHa/Library/Mobile Documents/iCloud~md~obsidian/Documents/obsidian-vault/80_PROJECTS/DryLab-Pipeline1/Paper-PAH/PAH_vip_pro_ML/results/tables"
)

## ---- a: endocrine outcome map (1-OH-pyrene) ----
en <- fread(file.path(V20_TAB,"PAH_endocrine_axis_scan_canonical.csv"))[pah=="1-OH-pyrene"]
en[, mlp := -log10(p)]
en[, short := fcase(
  endpoint=="Estrone sulfate (E1S)","E1S", endpoint=="E1S/E1 ratio (reservoir index)","E1S/E1",
  endpoint=="E1S/E2 (reservoir : active estrogen)","E1S/E2", endpoint=="Estrone (E1)","E1",
  endpoint=="E1/E2 (parent : active estrogen)","E1/E2", endpoint=="Estradiol (E2, active)","E2 (active)",
  endpoint=="Androstenedione","Androstenedione", endpoint=="17-OH-progesterone","17-OHP",
  endpoint=="Progesterone","Progesterone", endpoint=="SHBG","SHBG", endpoint=="FSH","FSH",
  endpoint=="LH","LH", endpoint=="AMH","AMH", default=endpoint)]
en[, grp := fcase(short %in% c("E1S","E1S/E1","E1S/E2"),"sulfate reservoir (E1S)",
  short %in% c("E1","E1/E2"),"parent estrogen (E1)", short=="E2 (active)","active estrogen (E2)",
  short %in% c("Androstenedione","17-OHP","Progesterone"),"androgen / steroidogenesis",
  short %in% c("FSH","LH"),"gonadotropin (HPG)", default="binding / gonadal")]
grpcol <- c("sulfate reservoir (E1S)"=unname(EVID["human"]),"parent estrogen (E1)"="#3C93C2",
  "active estrogen (E2)"="#8C97A3","androgen / steroidogenesis"="#C6A15B",
  "gonadotropin (HPG)"="#9B8EC4","binding / gonadal"="#7FA491")
pA <- ggplot(en, aes(pct, mlp)) +
  annotate("rect", xmin=-Inf,xmax=Inf,ymin=-Inf,ymax=-log10(.05), fill="#F3F4F7") +
  geom_hline(yintercept=-log10(.05), linetype=2, color="grey55") +
  geom_vline(xintercept=0, linetype=3, color="grey70") +
  annotate("rect", xmin=18.5, xmax=32.5, ymin=2.6, ymax=4.5, color=RED, fill=NA, linewidth=.9) +
  annotate("text", x=25.5, y=4.5, label="E1S-focused pattern", color=RED, vjust=-0.4, size=2.6, fontface="bold") +
  geom_point(aes(color=grp), size=3.9) +
  geom_text_repel(aes(label=short, color=grp), size=2.7, fontface="bold", seed=7, max.overlaps=20, min.segment.length=0, box.padding=.45, point.padding=.2) +
  annotate("text", x=Inf, y=-log10(.05), label="p = 0.05  ", hjust=1, vjust=-.5, size=2.6, color="grey55") +
  scale_color_manual(values=grpcol, name=NULL) +
  scale_x_continuous(expand=expansion(mult=c(.10,.12))) + scale_y_continuous(expand=expansion(mult=c(.04,.14))) +
  labs(x="% change per IQR", y="-log10 p") + theme_v20() +
  theme(legend.position=c(.015,.70), legend.text=element_text(size=7.3), legend.key.height=unit(10,"pt"),
        legend.background=element_rect(fill=alpha("white",.7),color=NA))

## ---- b: hepatic comparator outcomes ----
he <- fread(file.path(V20_TAB,"PAH_hepatic_substrate_selectivity.csv"))
hemap <- c("E1S (sulfate conjugate)"="E1S","Estrone E1 (unconjugated)"="E1 (unconjugated)",
  "Total bilirubin (OATP1B1 substrate)"="Total bilirubin","GGT"="GGT","Alkaline phosphatase"="ALP","ALT"="ALT","AST"="AST")
he[, short := hemap[label]]
he[, kind := fcase(grepl("E1S",label),"serum E1S", grepl("Estrone E1",label),"serum E1", default="hepatic comparators")]
he[, short := factor(short, levels=rev(c("E1S","E1 (unconjugated)","Total bilirubin","GGT","ALP","ALT","AST")))]
kcol <- c("serum E1S"=unname(EVID["human"]),"serum E1"="#3C93C2","hepatic comparators"="#8C97A3")
pB <- ggplot(he, aes(pct, short, color=kind)) +
  geom_vline(xintercept=0, linetype=2, color="grey55") +
  geom_errorbarh(aes(xmin=lo, xmax=hi), height=.24, linewidth=1) +
  geom_point(size=4) +
  geom_text(aes(x=hi, label=sprintf(" %+.1f%%", pct)), hjust=0, size=2.9, color="grey30") +
  scale_color_manual(values=kcol, name=NULL) + scale_x_continuous(expand=expansion(mult=c(.06,.30))) +
  labs(x="% change per IQR", y=NULL) + theme_v20() +
  theme(legend.position=c(.55,.34), legend.text=element_text(size=7.3), legend.background=element_rect(fill=alpha("white",.7),color=NA))

## ---- c: published rs4149056 functional-variant context ----
pl <- fread(file.path(GEN_TAB,"PAH_SLCO1B1_rs4149056_pleiotropy.csv"))
pl[, mlp := -log10(as.numeric(min_pvalue))]
labm <- c(STEROID="steroid sulfates",LIPID="serum lipids",BILIRUBIN="bilirubin",STATIN_PK="statin response")
pl2 <- pl[category %in% names(labm)]
topg <- pl2[pl2[, .I[which.max(mlp)], by=category]$V1]
topg[, fam := labm[category]]
topg[, pah := c(
  "steroid sulfates"="PAH E1S +27.9% (N=529)",
  "serum lipids"="direct PAH-lipid intervals cross 0",
  "bilirubin"="PAH-bilirubin interval crosses 0",
  "statin response"="not assessed for PAH"
)[fam]]
topg[, match := fam=="steroid sulfates"]
setorder(topg, mlp); topg[, fam := factor(fam, levels=fam)]
topg[, rlab := sprintf("  p=%s   %s", formatC(as.numeric(min_pvalue),format="e",digits=0), pah)]
mcol <- c("TRUE"=unname(EVID["human"]),"FALSE"="#B9C2CC")
pC <- ggplot(topg, aes(mlp, fam)) +
  geom_segment(aes(x=0,xend=mlp,yend=fam,color=match), linewidth=1.5) +
  geom_point(aes(color=match), size=5.5) +
  geom_text(aes(label=rlab, color=match), hjust=0, nudge_x=5, size=2.55) +
  scale_color_manual(values=mcol, guide="none") +
  scale_x_continuous(limits=c(0, max(topg$mlp)*2.05), expand=expansion(mult=c(.02,.0)), breaks=c(0,50,100,150,200,250)) +
  labs(x="published rs4149056 association (-log10 p)", y=NULL) + theme_v20()

## ---- d: the one planned alternate-weight sensitivity ----
pr <- fread(file.path(V20_TAB,"PAH_discovery_E1S_forest_canonical.csv"))[analyte %in% c("1-OH-pyrene","2/3-OH-phenanthrene")]
ws <- fread(file.path(V20_TAB,"PAH_discovery_E1S_weight_sensitivity_WTSSTS2Y.csv"))[analyte %in% c("1-OH-pyrene","2/3-OH-phenanthrene")]
wd <- rbind(
  pr[, .(analyte, design="Primary WTSA2YR", pct, lo, hi)],
  ws[, .(analyte, design="Sensitivity WTSSTS2Y", pct, lo, hi)]
)
wd[, analyte := factor(analyte, levels=c("1-OH-pyrene","2/3-OH-phenanthrene"))]
wd[, design := factor(design, levels=c("Primary WTSA2YR","Sensitivity WTSSTS2Y"))]
pD <- ggplot(wd, aes(pct, analyte, color=design)) +
  geom_vline(xintercept=0, linetype=2, color="grey60") +
  geom_errorbarh(aes(xmin=lo, xmax=hi), height=.20, linewidth=.9, position=position_dodge(width=.55)) +
  geom_point(size=3.8, position=position_dodge(width=.55)) +
  scale_color_manual(values=c("Primary WTSA2YR"=unname(EVID["human"]),"Sensitivity WTSSTS2Y"=unname(EVID["nominated"])), name=NULL) +
  scale_x_continuous(limits=c(0,55), breaks=seq(0,50,10)) +
  labs(x="% change in E1S per IQR (95% CI; N=529)", y=NULL) + theme_v20() +
  theme(legend.position=c(.65,.34), legend.text=element_text(size=7.4), legend.background=element_rect(fill=alpha("white",.7),color=NA))

## ---- e: independent-cycle active-hormone context ----
rp <- fread(file.path(V20_TAB,"PAH_replication_2013_2016_active_hormones.csv"))
rp[, outshort := c("Estradiol (active E2)"="Estradiol (E2, active)","Testosterone"="Testosterone","SHBG"="SHBG")[outcome]]
rp[, outshort := factor(outshort, levels=rev(c("Estradiol (E2, active)","Testosterone","SHBG")))]
rp[, leadf := factor(lead, levels=c("1-OH-pyrene","2/3-OH-phenanthrene"))]
pE <- ggplot(rp, aes(pct, outshort, color=leadf)) +
  geom_vline(xintercept=0, linetype=2, color="grey55") +
  geom_errorbarh(aes(xmin=lo,xmax=hi), height=.20, linewidth=.9, position=position_dodge(width=.55)) +
  geom_point(size=3.6, position=position_dodge(width=.55)) +
  scale_color_manual(values=c("1-OH-pyrene"=unname(RING["4"]),"2/3-OH-phenanthrene"=unname(RING["3"])), name=NULL) +
  scale_x_continuous(expand=expansion(mult=c(.08,.08))) +
  labs(x=sprintf("%% change per IQR (NHANES 2013-2016; endpoint N=%d-%d)", min(rp$n), max(rp$n)), y=NULL) + theme_v20() +
  theme(legend.position=c(.74,.52), legend.text=element_text(size=7.6), legend.background=element_rect(fill=alpha("white",.7),color=NA))

## ---- f: direct PAH-lipid comparator estimates ----
lp <- fread(file.path(V20_TAB,"PAH_E1S_lipid_scan_canonical.csv"))[block=="PAH->lipid (boundary)"]
lp[, lab := paste0(gsub("-OH-","-OH", predictor), " -> ", gsub(" cholesterol","", outcome))]
pF <- ggplot(lp, aes(effect, reorder(lab, effect))) +
  geom_vline(xintercept=0, linetype=2, color="grey55") +
  geom_errorbarh(aes(xmin=lo, xmax=hi), height=.22, color="#8C97A3", linewidth=.9) +
  geom_point(shape=21, size=4.6, fill="#B9C2CC", color="white", stroke=1) +
  scale_x_continuous(limits=c(-26,24), breaks=seq(-20,20,10)) +
  labs(x="mg/dL per PAH IQR (95% CI); lipid comparator estimates", y=NULL) +
  theme_v20() + theme(axis.text.y=element_text(size=8))

fig <- (pA + pB + pC + pD + pE + pF) + plot_layout(design="ABC\nDEF", heights=c(1,0.9)) + plot_annotation(tag_levels="a") &
  theme(plot.background=element_rect(fill="white",color=NA), plot.tag=element_text(face="bold", size=15))
pah20_save(fig, "Figure_2_Q1_N529", 19, 11.5)
