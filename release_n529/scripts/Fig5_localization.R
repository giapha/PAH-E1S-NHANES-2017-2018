#!/usr/bin/env Rscript
# PAH v20 FIGURE 5 - "Where does this happen?" hepatocyte localization + structural atlas (6 panels, dense).
# a liver scRNA UMAP cell types | b UMAP handling-module score | c 3D pose: 1-OH-pyrene overlaps E1S in OATP1B1 pocket (cryo-EM 8HNH)
# d module dotplot by cell type | e zonation gradient | f tissue-expression context | g HPA cell-type specificity
# All IN-SILICO / localization. Reads _assets UMAP + canonical scRNA tables + pose overlay PNG.
source("/Users/GiapHa/Library/Mobile Documents/iCloud~md~obsidian/Documents/obsidian-vault/80_PROJECTS/DryLab-Pipeline1/Paper-PAH/PAH_vip_pro_ML/06_figures_v2/v21/scripts/_style_v21.R")
suppressMessages({library(png); library(reshape2)})
AST <- Sys.getenv(
  "PAH_FIGURE_ASSET_DIR",
  unset = "/Users/GiapHa/Library/Mobile Documents/iCloud~md~obsidian/Documents/obsidian-vault/80_PROJECTS/DryLab-Pipeline1/Paper-PAH/PAH_vip_pro_ML/06_figures_v2/v21/figures/_assets"
)

## ---- a: liver UMAP coloured by cell type ----
um <- fread(file.path(AST,"PAH_scRNA_liver_umap_cells.csv"))
um[, cell_type := gsub("_"," ",cell_type)]
CT <- c("Hepatocytes"="#C6301C","Cholangiocytes"="#E1902B","LSEC Endothelial"="#1FB6A6",
        "Endothelial"="#1FB6A6","Kupffer Myeloid"="#2C7FB8","Kupffer"="#2C7FB8",
        "T NK"="#6A4FB3","B Plasma"="#8C97A3","Stellate"="#B26F2C","HSC"="#B26F2C")
um[, ct := ifelse(cell_type %in% names(CT), cell_type, "other")]
ctcen <- um[, .(UMAP1=median(UMAP1), UMAP2=median(UMAP2)), by=ct]
pA <- ggplot(um, aes(UMAP1, UMAP2, color=ct)) +
  geom_point(size=.35, alpha=.7) +
  ggrepel::geom_text_repel(data=ctcen, aes(label=ct), size=2.8, fontface="bold",
                           color="grey15", bg.color="white", bg.r=.12, max.overlaps=20) +
  scale_color_manual(values=c(CT, other="#D6DAE0"), guide="none") + evid_tag("support") +
  labs(x="UMAP-1", y="UMAP-2") + theme_v20() +
  theme(panel.grid=element_blank(), axis.text=element_blank(), axis.ticks=element_blank())

## ---- b: UMAP overlaid with candidate uptake/interconversion score ----
## The cell-level source does not contain ABCG2, so the score is deliberately
## limited to measured uptake and interconversion genes rather than using
## ABCC2 as a surrogate for sulfated-estrogen efflux.
hg <- c("SLCO1B1","SLCO1B3","SLCO2B1","SULT1E1","PAPSS2")
um[, mod_score := rowMeans(.SD), .SDcols=hg]
um2 <- um[order(mod_score)]
pB <- ggplot(um2, aes(UMAP1, UMAP2, color=mod_score)) +
  geom_point(size=.4, alpha=.85) +
  scale_color_gradientn(colours=SEQ_HOT, name="uptake +\ninterconversion\nscore") + evid_tag("support") +
  labs(x="UMAP-1", y="UMAP-2") + theme_v20() +
  theme(panel.grid=element_blank(), axis.text=element_blank(), axis.ticks=element_blank(),
        legend.position="right", legend.key.width=unit(7,"pt"), legend.key.height=unit(20,"pt"))

## ---- c: module dotplot (mean expr x frac positive) by cell type ----
mm <- melt(fread(file.path(V20_TAB,"PAH_scRNA_module_mean_by_celltype.csv")), id="cell_type",
           variable.name="gene", value.name="mean")
fp <- melt(fread(file.path(V20_TAB,"PAH_scRNA_module_fracpos_by_celltype.csv")), id="cell_type",
           variable.name="gene", value.name="frac")
dp <- merge(mm, fp, by=c("cell_type","gene"))
setDT(dp)[, cell_type := gsub("_"," ",cell_type)]
gl <- c("SLCO1B1","SLCO1B3","SLCO2B1","ABCG2","SULT1E1","STS","PAPSS2","NR1I2","NR1I3","SLC10A6")
ctl <- c("Hepatocytes","Cholangiocytes","LSEC","Endothelial","Kupffer","T NK","B Plasma")
dp <- dp[gene %in% gl]
dp[, gene := factor(gene, levels=gl)]
dp[, cell_type := factor(cell_type, levels=rev(unique(c(ctl, unique(dp$cell_type)))))]
pC <- ggplot(dp, aes(gene, cell_type)) +
  geom_point(aes(size=frac, color=mean)) +
  scale_size(range=c(.3,7), name="frac +", labels=percent) +
  scale_color_gradientn(colours=SEQ_HOT, name="mean\nexpr") + evid_tag("support") +
  labs(x=NULL, y=NULL) + theme_v20() +
  theme(axis.text.x=element_text(angle=45,hjust=1,size=8,face="bold"), legend.position="right",
        legend.box="horizontal", legend.key.width=unit(6,"pt"), legend.title=element_text(size=7), legend.text=element_text(size=6.5))

## ---- d: zonation gradient (periportal -> pericentral) ----
zt <- melt(fread(file.path(V20_TAB,"PAH_scRNA_module_by_zonation_tertile.csv")), id="zone_tertile",
           variable.name="gene", value.name="expr")
setDT(zt); zt <- zt[gene %in% c("SLCO1B1","SLCO1B3","SLCO2B1","SULT1E1","PAPSS2")]
zt[, zone := factor(zone_tertile, levels=c("periportal","mid","pericentral"))]
zt[, zn := as.integer(zone)]
zcol <- c(SLCO1B1="#2C7FB8",SLCO1B3="#C6301C",SLCO2B1="#1FB6A6",SULT1E1="#E1902B",PAPSS2="#6A4FB3")
zend <- zt[zone=="pericentral"]
pD <- ggplot(zt, aes(zn, expr, color=gene)) +
  geom_line(linewidth=1) + geom_point(size=2.6) +
  ggrepel::geom_text_repel(data=zend, aes(label=gene), size=2.7, fontface="bold", hjust=0, nudge_x=.08, direction="y", max.overlaps=20) +
  scale_color_manual(values=zcol, guide="none") +
  scale_x_continuous(breaks=1:3, labels=c("periportal","mid","pericentral"), expand=expansion(mult=c(.05,.28))) +
  evid_tag("support") +
  labs(x=NULL, y="mean module expression") + theme_v20() +
  theme(axis.text.x=element_text(size=8))

## ---- e: tissue-expression context for two E1S-capable transporters ----
RED <- "#C6301C"
soat <- data.table(gene=c("SLCO1B1 (OATP1B1; hepatic uptake)","SLC10A6 (SOAT; E1S-capable transporter)"), expr=c(3.217, 0.007))
soat[, gene := factor(gene, levels=gene)]
pE <- ggplot(soat, aes(expr, gene, fill=gene)) +
  geom_col(width=.5, color="white") +
  geom_text(aes(label=sprintf(" %.2f", expr)), hjust=0, size=3, color="grey30") +
  annotate("rect", xmin=-0.08, xmax=4.25, ymin=1.55, ymax=2.48, color="#8C97A3", fill=NA, linewidth=.8) +
  annotate("text", x=0.05, y=2.46, label="contrasting liver expression", color="#59636F", hjust=0, vjust=1.2, size=2.5, fontface="bold") +
  annotate("text", x=1.05, y=1.9, hjust=0, vjust=1, size=2.55, color="grey35", lineheight=.95,
           label="HPA localizes SOAT (SLC10A6) to\nlate spermatids, whereas SLCO1B1 is\nstrongly expressed in hepatocytes.") +
  scale_fill_manual(values=c("SLCO1B1 (OATP1B1; hepatic uptake)"=unname(EVID["human"]),"SLC10A6 (SOAT; E1S-capable transporter)"="#8C97A3"), guide="none") +
  scale_x_continuous(limits=c(0,4.5), expand=c(0,0)) +
  labs(x="human hepatocyte expression (log2, HepaRG GSE109565)", y=NULL) + theme_v20()

## ---- f: HPA cross-database hepatocyte specificity ----
hpa <- fread(file.path(V20_TAB,"PAH_HPA_singlecell_specificity.tsv"))
setDT(hpa); hpa <- hpa[gene %in% gl]
hpa[, hep := peak_celltype=="Hepatocytes"]
hpa <- hpa[order(nCPM)]; hpa[, gene := factor(gene, levels=gene)]
pF <- ggplot(hpa, aes(nCPM, gene, color=hep)) +
  geom_segment(aes(x=0, xend=nCPM, yend=gene), linewidth=.9) +
  geom_point(size=4) +
  geom_text(aes(label=paste0(" ", peak_celltype)), hjust=0, size=2.5, color="grey30") +
  scale_color_manual(values=c("TRUE"=unname(EVID["missing"]),"FALSE"="#8C97A3"),
                     labels=c("TRUE"="hepatocyte-peak","FALSE"="other cell peak"), name=NULL) +
  scale_x_continuous(limits=c(0,max(hpa$nCPM)*1.7), expand=c(0,0)) + evid_tag("support") +
  labs(x="HPA single-cell expression (nCPM)", y=NULL) + theme_v20() +
  theme(legend.position=c(.55,.18), legend.text=element_text(size=7.5), legend.background=element_rect(fill=alpha("white",.75),color=NA))

# reading-order (pure localization; docking is supplementary): a UMAP cells, b UMAP module, c dotplot, d zonation, e transporter context, f HPA
fig <- (pA + pB + pC + pD + pE + pF) + plot_layout(design="AAABBB\nCCCCCC\nDDEEFF", heights=c(1,0.85,1)) +
  plot_annotation(tag_levels="a") &
  theme(plot.background=element_rect(fill="white",color=NA), plot.tag=element_text(face="bold", size=15))
pah20_save(fig, "Fig5_localization", 18, 13)
