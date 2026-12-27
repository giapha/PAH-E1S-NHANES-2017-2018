# =====================================================================================
# MECHANISM-DEEPENING 01 — Cross-dataset directionality of the hepatocyte E1S-handling module
# Question: across public AhR/PAH hepatocyte transcriptomic datasets, which arm of the
# handling module moves, and in which direction — discriminating the two candidate mechanisms:
#   (1) reduced OATP uptake  -> expect SLCO1B1/1B3/2B1 DOWN
#   (2) altered E1/E1S interconversion -> inspect SULT1E1 and STS responses
# Reads the project's canonical GSE re-analysis tables (already computed), harmonizes log2FC,
# tags candidate process, builds a gene x dataset directionality matrix and cross-dataset summary.
# Reproducible: inputs are the locked canonical CSVs. Re-run: Rscript MD01_module_directionality_crossdataset.R
# =====================================================================================
suppressMessages({library(data.table); library(ggplot2)})
set.seed(2026)
B  <- "/Users/GiapHa/Library/Mobile Documents/iCloud~md~obsidian/Documents/obsidian-vault/80_PROJECTS/DryLab-Pipeline1/Paper-PAH/PAH_vip_pro_ML"
TB <- file.path(B, "results/tables"); OUT <- file.path(B, "results/mechanism_deepening")
FIG<- file.path(B, "06_figures_v2/mechanism_deepening"); dir.create(OUT, showWarnings=FALSE, recursive=TRUE); dir.create(FIG, showWarnings=FALSE, recursive=TRUE)

# ---- module definition: gene -> arm (human symbols; mouse mapped below) ----
role <- c(SLCO1B1="uptake", SLCO1B3="uptake", SLCO2B1="uptake",
          SLC10A6="reimport(SOAT)",
          SULT1E1="interconversion: sulfonation", STS="interconversion: desulfation",
          PAPSS1="cofactor", PAPSS2="cofactor",
          ABCC2="efflux", ABCG2="efflux", ABCC3="efflux",
          NR1I2="xenosensor(PXR)", NR1I3="xenosensor(CAR)",
          CYP1A1="AhR marker", CYP1B1="AhR marker", AHRR="AhR marker", NQO1="AhR marker")
mouse2human <- c(SLCO1B2="SLCO1B1", SLCO2B1="SLCO2B1")  # mouse Slco1b2 ~ human 1B1/1B3 clade

# ---- per-dataset extractor: return data.table(gene, log2FC) with the correct column ----
grab <- function(file, gene_col, lfc_col, filt=NULL){
  d <- fread(file.path(TB, file))
  if(!is.null(filt)) d <- d[eval(filt)]
  setnames(d, c(gene_col, lfc_col), c("gene","log2FC"))
  d <- d[, .(gene=toupper(as.character(gene)), log2FC=as.numeric(log2FC))]
  d[, gene := ifelse(gene %in% names(mouse2human), mouse2human[gene], gene)]
  d[!is.na(log2FC) & gene %in% names(role)]
}
DS <- list(
  "GSE127791 BaP (iPSC-hep, human)"  = grab("PAH_GSE127791_hepatocyte_BaP_module_canonical.csv","gene","log2FC", quote(grepl("BaP", contrast))),
  "GSE109565 AhR (HepaRG)"           = grab("PAH_GSE109565_AhR_canonical.csv","gene","log2FC"),
  "GSE146549 BaP (hepatocyte)"       = grab("PAH_GSE146549_BaP_canonical.csv","gene","log2FC"),
  "GSE117476 BaP (hepatocyte 72h)"   = grab("PAH_GSE117476_BaP_canonical.csv","gene","BaP_lfc"),
  "GSE171360 BaP dose (top)"         = grab("PAH_GSE171360_BaP_canonical.csv","gene","lfc_C5"),
  "GSE87519 TCDD (mouse liver,invivo)"= grab("PAH_GSE87519_invivo_tcdd_canonical.csv","gene","lfc_30ug")
)
long <- rbindlist(lapply(names(DS), function(n){ x<-DS[[n]]; if(nrow(x)) x[, dataset:=n]; x }), fill=TRUE)
long[, arm := role[gene]]
long <- long[!is.na(arm)]
fwrite(long, file.path(OUT, "MD01_module_directionality_long.csv"))

# ---- wide matrix gene x dataset ----
wide <- dcast(long, gene + arm ~ dataset, value.var="log2FC")
fwrite(wide, file.path(OUT, "MD01_module_directionality_matrix.csv"))

# ---- candidate-process cross-dataset summary: mean log2FC + sign consistency ----
armsum <- long[, .(n_obs=.N, n_datasets=uniqueN(dataset),
                   mean_log2FC=mean(log2FC), median_log2FC=median(log2FC),
                   frac_down=mean(log2FC< -0.1), frac_up=mean(log2FC> 0.1)),
               by=arm][order(mean_log2FC)]
fwrite(armsum, file.path(OUT, "MD01_arm_summary.csv"))
# gene-level cross-dataset direction
genesum <- long[, .(n=.N, mean_log2FC=mean(log2FC), consistent_dir=abs(mean(sign(log2FC[abs(log2FC)>0.1]))),
                    hint=ifelse(mean(log2FC)>0.1,"UP",ifelse(mean(log2FC)< -0.1,"DOWN","~flat"))), by=.(gene,arm)][order(arm,mean_log2FC)]
fwrite(genesum, file.path(OUT, "MD01_gene_summary.csv"))

cat("\n===== MECHANISM-DISCRIMINATING READOUT (cross-dataset) =====\n")
print(armsum)
cat("\nKey mechanism genes (mean log2FC across datasets):\n")
print(genesum[gene %in% c("SLCO1B1","SLCO1B3","SLCO2B1","SULT1E1","STS","ABCC2","ABCG2","CYP1A1")])

# ---- PANEL a: gene x dataset directionality heatmap (grouped by arm) ----
armorder <- c("uptake","reimport(SOAT)","interconversion: sulfonation","interconversion: desulfation","cofactor","efflux","xenosensor(PXR)","xenosensor(CAR)","AhR marker")
long[, arm := factor(arm, levels=armorder)]
long[, gene := factor(gene, levels=unique(genesum[order(match(arm,armorder), mean_log2FC)]$gene))]
cap <- function(x) pmax(pmin(x,3),-3)
pA <- ggplot(long, aes(dataset, gene, fill=cap(log2FC))) +
  geom_tile(color="white", linewidth=0.4) +
  geom_text(aes(label=sprintf("%+.1f",log2FC)), size=2.5, color="grey20") +
  facet_grid(arm~., scales="free_y", space="free_y", switch="y") +
  scale_fill_gradient2(low="#2166AC", mid="white", high="#B2182B", midpoint=0, limits=c(-3,3), name="log2FC\n(capped)") +
  labs(x=NULL, y=NULL, title="Hepatocyte E1S-handling module: direction across public AhR/PAH datasets",
       subtitle="OATP uptake genes tended downward, whereas SULT1E1 and STS responses varied across compounds and models") +
  theme_minimal(base_size=10) +
  theme(axis.text.x=element_text(angle=30, hjust=1, size=7.5), plot.margin=margin(10,10,10,10), strip.text.y.left=element_text(angle=0, hjust=1, size=8, face="bold"),
        strip.placement="outside", panel.grid=element_blank(), plot.title=element_text(face="bold", size=11),
        plot.subtitle=element_text(size=8.5, color="grey30"))
ggsave(file.path(FIG,"MD01a_module_directionality_heatmap.png"), pA, width=9, height=9, dpi=300, bg="white")

# ---- PANEL b: mean direction by candidate process ----
armsum[, arm := factor(arm, levels=rev(armorder))]
pB <- ggplot(armsum, aes(mean_log2FC, arm, fill=mean_log2FC>0)) +
  geom_col(width=0.7) + geom_vline(xintercept=0, color="grey40") +
  geom_text(aes(label=sprintf("%+.2f (n=%d ds)", mean_log2FC, n_datasets),
                hjust=ifelse(mean_log2FC>0,-0.1,1.1)), size=3) +
  scale_fill_manual(values=c("TRUE"="#B2182B","FALSE"="#2166AC"), guide="none") +
  scale_x_continuous(expand=expansion(mult=c(.35,.35))) +
  labs(x="mean log2FC across datasets", y=NULL,
       title="Expression direction by candidate E1S-handling process",
       subtitle="OATP genes tended downward; SULT1E1 and STS responses varied across compounds and models.") +
  theme_minimal(base_size=10) + theme(plot.title=element_text(face="bold",size=11), plot.subtitle=element_text(size=8.5,color="grey30"), panel.grid.major.y=element_blank())
ggsave(file.path(FIG,"MD01b_arm_direction_summary.png"), pB, width=9, height=5, dpi=300, bg="white")

cat("\nWROTE:\n  ", file.path(OUT,"MD01_module_directionality_long.csv"),
    "\n  ", file.path(OUT,"MD01_module_directionality_matrix.csv"),
    "\n  ", file.path(OUT,"MD01_arm_summary.csv"), "  ", file.path(OUT,"MD01_gene_summary.csv"),
    "\n  ", file.path(FIG,"MD01a_module_directionality_heatmap.png"),
    "\n  ", file.path(FIG,"MD01b_arm_direction_summary.png"), "\n")
