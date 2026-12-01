#!/usr/bin/env Rscript
# Rebuild Figure 5 and Supplementary Figure 8 from the saved transcriptomic statistics.
source("03_bulk_rna/rna_common.R")
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggridges)
  library(patchwork)
})
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=1L) stop("Usage: Rscript 04_figures/reproduce_transcriptomic_figures.R 04_figures/figure_panels.yaml")
cfg <- yaml::read_yaml(args[1L])
out <- cfg$output_dir
if (!file.exists(file.path(out,"COMPLETE"))) stop("Complete the RNA analysis before building figures.")
if (!cfg$star_measure %in% c("p","q_BH")) stop("Choose p or q_BH for the significance annotation.")
rna_cfg <- yaml::read_yaml(file.path(out,"rna_config.yaml"))
db_paths <- unlist(rna_cfg$gsea$gmt)
hashes <- read.csv(file.path(out,"input_sha256.csv"),colClasses="character")
# Use the same verified GMT files for inference and plotting.
for (path in db_paths) {
  expected <- hashes$sha256[hashes$file==basename(path)]
  if (length(expected)!=1L || digest::digest(file=path,algo="sha256")!=expected) stop("Changed gene-set file: ",path)
}
sets <- lapply(db_paths,read_gmt)
read_csv <- function(f) read.csv(file.path(out,f),stringsAsFactors=FALSE,check.names=FALSE)
features <- c("SPV","RAGV","LAGV")
data <- setNames(lapply(features,function(f) list(
  ranks=read_csv(paste0(f,"_ranked_genes.csv")),
  de=read_csv(paste0(f,"_gene_logFC.csv")),
  gsea=setNames(lapply(names(sets),function(db) read_csv(paste0(f,"_",db,"_GSEA.csv"))),names(sets)),
  scores=read_csv(paste0(f,"_ssGSEA_sample_scores.csv")),
  tests=read_csv(paste0(f,"_ssGSEA_wilcoxon.csv"))
)),features)
base <- theme_bw(base_size=9)+theme(plot.title=element_text(face="bold",size=10))
audit <- list()
for (db in names(sets)) {
  if (anyDuplicated(names(sets[[db]]))) stop("Duplicated GMT pathway identifiers.")
}

get_gsea <- function(feature,db,pathways) {
  if (length(pathways)==0L || anyDuplicated(pathways) || !all(pathways %in% names(sets[[db]]))) stop("Select valid ",db," pathway IDs for ",feature)
  gsea <- data[[feature]]$gsea[[db]]
  if (anyDuplicated(gsea$pathway)) stop("Duplicate GSEA statistics for ",feature," ",db)
  i <- match(pathways,gsea$pathway)
  if (anyNA(i)) stop("Pathway has no GSEA result: ",paste(pathways[is.na(i)],collapse=", "))
  result <- gsea[i,,drop=FALSE]
  audit[[paste(feature,db,sep="_")]] <<- data.frame(feature=feature,collection=db,result[c("pathway","NES","pval","padj")])
  result
}

plot_overlay <- function(feature,db,pathways) {
  result <- get_gsea(feature,db,pathways)
  x <- data[[feature]]$ranks
  # Preserve the saved rank order, including any tied moderated statistics.
  if (anyDuplicated(x$gene_id) || any(!is.finite(x$rank_stat))) stop("Invalid saved ranked statistics for ",feature)
  weight <- abs(x$rank_stat)
  d <- do.call(rbind,lapply(result$pathway,function(pathway) {
    hit <- x$gene_id %in% sets[[db]][[pathway]]
    nh <- sum(hit)
    norm <- sum(weight[hit])
    if (nh<2L || nh>=length(hit) || norm<=0) stop("Cannot draw the running score for ",pathway)
    inc <- ifelse(hit,weight/norm,-1/(length(hit)-nh))
    data.frame(rank=0:length(inc),ES=c(0,cumsum(inc)),pathway=pathway)
  }))
  d$pathway <- factor(d$pathway,levels=pathways)
  ggplot(d,aes(rank,ES,colour=pathway))+
    geom_hline(yintercept=0,linetype=2,colour="grey60")+geom_line(linewidth=.6)+
    scale_colour_brewer(palette="Dark2")+labs(title=paste(feature,db,"GSEA"),
      x="Rank in ordered dataset",y="Running enrichment score",colour=NULL)+base+
    theme(legend.position="bottom",legend.text=element_text(size=6))+
    guides(colour=guide_legend(ncol=1))
}

plot_ridge <- function(feature,db,pathways) {
  result <- get_gsea(feature,db,pathways)
  if (any(!is.finite(result$NES) | !is.finite(result$padj))) stop("Missing NES or adjusted P in a ridge panel.")
  de <- data[[feature]]$de
  d <- do.call(rbind,lapply(pathways,function(pathway) {
    vals <- de$logFC[match(intersect(sets[[db]][[pathway]],de$gene_id),de$gene_id)]
    if (sum(is.finite(vals))<3L) stop("Too few finite fold changes for ",pathway)
    data.frame(logFC=vals,pathway=pathway,padj=result$padj[match(pathway,result$pathway)])
  }))
  d$pathway <- factor(d$pathway,levels=rev(pathways))
  result$pathway <- factor(result$pathway,levels=levels(d$pathway))
  spread <- max(diff(range(d$logFC)),0.25)
  # The dots encode the pathway's signed NES and absolute NES separately.
  result$dot_x <- max(d$logFC)+.18*spread
  ggplot(d,aes(logFC,pathway,fill=-log10(pmax(padj,1e-300))))+
    geom_density_ridges(scale=.85,rel_min_height=.01,colour="grey35",linewidth=.25)+
    geom_vline(xintercept=0,linetype=2,colour="grey50")+
    geom_point(data=result,aes(dot_x,pathway,colour=NES,size=abs(NES)),inherit.aes=FALSE)+
    scale_fill_viridis_c(name="-log10 adjusted P")+
    scale_colour_gradient2(low="#4778AE",mid="grey92",high="#B75142",midpoint=0)+
    scale_size_continuous(name="Absolute NES",range=c(2,5))+
    labs(title=paste(feature,db,"pathway gene-level changes"),x="Gene log2 fold change (High vs Low)",y=NULL)+base+
    theme(legend.position="bottom",axis.text.y=element_text(size=6))
}

plot_immune <- function(feature,selection) {
  d <- data[[feature]]$scores
  tests <- data[[feature]]$tests
  if (is.null(selection) || !length(selection)) selection <- unique(d$signature)
  if (anyDuplicated(selection) || !setequal(selection,unique(d$signature)) || anyDuplicated(tests$signature)) {
    stop("Specify all saved TISIDB signatures exactly once for ",feature)
  }
  j <- match(selection,tests$signature)
  if (anyNA(j) || any(!is.finite(tests[[cfg$star_measure]][j]))) stop("Missing saved Wilcoxon results for ",feature)
  stat <- tests[j,,drop=FALSE]
  labels <- unlist(cfg$figure5$signature_display)
  group_name <- ifelse(selection %in% names(labels),unname(labels[selection]),selection)
  if (anyDuplicated(group_name)) stop("Duplicate display labels for ",feature)
  d$display <- factor(group_name[match(d$signature,selection)],levels=group_name)
  stat$display <- factor(group_name,levels=group_name)
  stat$y <- vapply(selection,function(s) max(d$score[d$signature==s]),numeric(1))+.07*max(diff(range(d$score)),.01)
  raw <- stat[[cfg$star_measure]]
  stat$star <- ifelse(raw<.001,"***",ifelse(raw<.01,"**",ifelse(raw<.05,"*","")))
  audit[[paste0(feature,"_immune")]] <<- data.frame(feature=feature,stat[c("signature","p","q_BH","star")])
  ggplot(d,aes(display,score,fill=group))+
    geom_boxplot(position=position_dodge(width=.72),outlier.shape=NA,width=.62,linewidth=.3)+
    geom_point(aes(colour=group),position=position_jitterdodge(jitter.width=.12,dodge.width=.72,seed=cfg$plot_seed),
      size=.55,alpha=.55,show.legend=FALSE)+
    geom_text(data=stat,aes(display,y,label=star),inherit.aes=FALSE,size=3)+
    scale_y_continuous(expand=expansion(mult=c(.05,.14)))+
    scale_fill_manual(values=c(Low="#D9A29B",High="#6F98B5"),labels=c(Low="Small",High="Large"))+
    scale_colour_manual(values=c(Low="#D9A29B",High="#6F98B5"))+
    labs(title=paste(feature,"TISIDB TIL ssGSEA"),x=NULL,y="ssGSEA score",fill=NULL,
         caption=paste("Stars use",if (cfg$star_measure=="p") "nominal two-sided P values" else "within-organ BH-adjusted q values"))+
    base+theme(axis.text.x=element_text(angle=60,hjust=1,size=6),legend.position="top")
}

# Create the manuscript panels in the order specified by the figure legends.
f <- cfg$figure5
s <- cfg$supplementary_figure8
pA <- plot_overlay("SPV","Hallmark",f$hallmark_gsea$SPV)
pB <- plot_immune("SPV",f$immune_signatures$SPV)
pC <- plot_overlay("RAGV","Hallmark",f$hallmark_gsea$RAGV)
pD <- plot_immune("RAGV",f$immune_signatures$RAGV)
pE <- plot_ridge("LAGV","Hallmark",f$hallmark_ridge$LAGV)
pF <- plot_immune("LAGV",f$immune_signatures$LAGV)
fig5 <- ((pA | pB) / (pC | pD) / (pE | pF)) + plot_layout(widths=c(1,2.25)) + plot_annotation(tag_levels="A")
sA <- plot_overlay("SPV","GO_BP",s$go_bp_gsea$SPV)
sB <- plot_overlay("RAGV","GO_BP",s$go_bp_gsea$RAGV)
sC <- plot_ridge("LAGV","GO_BP",s$go_bp_ridge$LAGV)
supp8 <- ((sA | sB) / sC) + plot_annotation(tag_levels="A")
dest <- cfg$figure_dir
private_output(dest)
# Save machine-readable annotations with editable vector and 300 dpi figures.
for (entry in list(list("Figure_5",fig5,21,14),list("Supplementary_Figure_8",supp8,13,10))) {
  ggsave(file.path(dest,paste0(entry[[1]],".pdf")),entry[[2]],width=entry[[3]],height=entry[[4]],device=if (capabilities("cairo")) cairo_pdf else "pdf")
  ggsave(file.path(dest,paste0(entry[[1]],".png")),entry[[2]],width=entry[[3]],height=entry[[4]],dpi=300,bg="white")
}
for (name in names(audit)) write_table(audit[[name]],file.path(dest,paste0(name,"_panel_values.csv")))
writeLines(capture.output(sessionInfo()),file.path(dest,"sessionInfo.txt"))
file.copy(args[1L],file.path(dest,"figure_config.yaml"))
writeLines("complete",file.path(dest,"COMPLETE"))
