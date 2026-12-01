#!/usr/bin/env Rscript
# Analyze organ-volume groups on an already harmonized, batch-corrected expression matrix.
source("03_bulk_rna/rna_common.R")
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=1L) stop("Usage: Rscript 03_bulk_rna/transcriptomics.R 03_bulk_rna/rna.yaml")
cfg <- yaml::read_yaml(args[1L])
if (isTRUE(cfg$strict_versions) && as.character(getRversion())!=cfg$r_version) stop("Use R ",cfg$r_version)
require_versions(cfg$versions,isTRUE(cfg$strict_versions))
features <- c("SPV","RAGV","LAGV")
meta <- read_manifest(cfg$samples,c("sample_id","cohort"))
x <- read_expression(cfg$expression)
if (anyDuplicated(meta$sample_id) || !setequal(colnames(x),meta$sample_id)) stop("Expression and sample metadata must match one-to-one.")
meta <- meta[match(colnames(x),meta$sample_id),,drop=FALSE]
rownames(meta) <- meta$sample_id
if (!is.null(cfg$expected_genes) && nrow(x)!=cfg$expected_genes) stop("Unexpected number of analyzed genes: ",nrow(x))
if (any(x<=-1)) stop("GSEA log2(x+1) requires all batch-corrected values to be greater than -1.")

# Match organ volumes to RNA samples, then split separately at each pooled median.
volumes <- read_manifest(cfg$grouping$volumes,c("sample_id",features))
if (anyDuplicated(volumes$sample_id) || !setequal(volumes$sample_id,meta$sample_id)) stop("Volume and RNA sample IDs must match one-to-one.")
volumes <- volumes[match(meta$sample_id,volumes$sample_id),,drop=FALSE]
values <- lapply(volumes[features],as.numeric)
if (any(vapply(values,function(v) any(!is.finite(v) | v<=0),logical(1)))) stop("Supply finite positive raw organ volumes in cm3.")
cutoff_audit <- data.frame(feature=features,cohort="ALL",
  cutoff_cm3=vapply(values,median,numeric(1)),large_operator=">",row.names=NULL)
groups <- do.call(rbind,lapply(features,function(feature) {
  large <- values[[feature]] > cutoff_audit$cutoff_cm3[match(feature,cutoff_audit$feature)]
  data.frame(sample_id=meta$sample_id,feature=feature,group=ifelse(large,"High","Low"))
}))
group_counts <- as.data.frame(with(merge(groups,meta,by="sample_id"),table(feature,cohort,group)))
if (any(table(factor(groups$feature,levels=features),factor(groups$group,levels=c("Low","High")))<3L)) stop("Each organ requires at least three samples per group.")

# Match human gene symbols exactly and keep both signature families in the primary ssGSEA normalization.
sets <- lapply(cfg$gsea$gmt,read_gmt)
if (!setequal(names(sets),c("Hallmark","GO_BP"))) stop("Supply Hallmark and GO_BP GMT collections.")
til <- read_gmt(cfg$immune$til_gmt)
companion <- read_gmt(cfg$immune$companion_gmt)
if (anyDuplicated(c(names(til),names(companion)))) stop("Immune signature names must be unique across both GMT files.")
if (!is.null(cfg$immune$expected_til) && length(til)!=cfg$immune$expected_til) stop("Unexpected TISIDB TIL set count.")
if (!is.null(cfg$immune$expected_companion) && length(companion)!=cfg$immune$expected_companion) stop("Unexpected companion set count.")
immune_sets <- c(til,companion)
matched <- lapply(immune_sets,intersect,y=rownames(x))
coverage <- data.frame(signature=names(immune_sets),family=rep(c("TISIDB_TIL","ImmuneFunction"),c(length(til),length(companion))),
                       total=lengths(immune_sets),matched=lengths(matched))
coverage$fraction <- coverage$matched/coverage$total
til_ok <- coverage$matched[seq_along(til)]>=cfg$immune$min_matched & coverage$fraction[seq_along(til)]>=cfg$immune$min_fraction
if (!all(til_ok) || any(coverage$matched<1L)) stop("Immune signature coverage failed: ",paste(coverage$signature[c(!til_ok,rep(FALSE,length(companion))) | coverage$matched<1L],collapse=", "))

out <- cfg$output
private_output(out)
audit_inputs(c(args[1L],cfg$expression,cfg$samples,cfg$grouping$volumes,unlist(cfg$gsea$gmt),cfg$immune$til_gmt,cfg$immune$companion_gmt),out)
file.copy(args[1L],file.path(out,"rna_config.yaml"))
write_table(groups,file.path(out,"group_assignments.csv"))
write_table(group_counts,file.path(out,"group_counts_by_cohort.csv"))
write_table(cutoff_audit,file.path(out,"group_cutoffs.csv"))
write_table(coverage,file.path(out,"immune_signature_coverage.csv"))
save <- function(data,name) write_table(data,file.path(out,name))

# Use single-worker deterministic runs and retry only pathways with invalid P or NES.
run_gsea <- function(stats,db) {
  options <- cfg$gsea
  permutations <- as.integer(unlist(options$permutations[[db]]))
  seeds <- as.integer(unlist(options$seeds[[db]]))
  if (length(permutations)!=length(seeds) || !length(seeds) || anyNA(c(permutations,seeds)) || any(permutations<1L)) stop("Invalid GSEA seeds or retries for ",db)
  run <- function(pathways,i) {
    set.seed(seeds[i])
    as.data.frame(fgsea::fgseaMultilevel(pathways=pathways,stats=stats,
      minSize=options$min_size,maxSize=options$max_size,gseaParam=1,scoreType="std",
      sampleSize=101,eps=0,nproc=1,nPermSimple=permutations[i]))
  }
  result <- run(sets[[db]],1L)
  if (!nrow(result)) stop("No eligible gene sets for ",db)
  expected <- options$expected_tests[[db]]
  if (!is.null(expected) && nrow(result)!=expected) stop("Unexpected number of tested ",db," sets: ",nrow(result))
  result$nPermSimple <- permutations[1L]
  result$seed <- seeds[1L]
  for (i in seq_along(seeds)[-1L]) {
    bad <- which(!is.finite(result$pval) | !is.finite(result$NES))
    if (!length(bad)) break
    retry <- run(sets[[db]][result$pathway[bad]],i)
    j <- match(result$pathway[bad],retry$pathway)
    if (anyNA(j)) stop("A previously eligible pathway disappeared on retry.")
    result[bad,names(retry)] <- retry[j,,drop=FALSE]
    result$nPermSimple[bad] <- permutations[i]
    result$seed[bad] <- seeds[i]
  }
  result$pval[!is.finite(result$NES)] <- NA_real_
  result$padj <- p.adjust(result$pval,method="BH",n=nrow(result))
  result$enriched_in <- ifelse(!is.finite(result$NES),NA_character_,ifelse(result$NES>0,"Large",ifelse(result$NES<0,"Small","None")))
  result$leadingEdge <- vapply(result$leadingEdge,paste,collapse=";",FUN.VALUE=character(1))
  result[order(result$padj,result$pval,result$pathway),,drop=FALSE]
}

score_immune <- function(mat) {
  s <- GSVA::gsva(mat,matched,method="ssgsea",kcdf="Gaussian",abs.ranking=FALSE,
    tau=0.25,ssgsea.norm=TRUE,min.sz=1,max.sz=Inf,parallel.sz=1,verbose=FALSE)
  if (!setequal(rownames(s),names(matched)) || !identical(colnames(s),colnames(mat)) || any(!is.finite(s))) stop("Unexpected GSVA output. Check signature coverage and score range.")
  s[names(til),,drop=FALSE]
}

compare_scores <- function(scores,group) {
  rows <- lapply(rownames(scores),function(s) {
    hi <- unname(scores[s,group=="High"])
    lo <- unname(scores[s,group=="Low"])
    p <- if (length(unique(c(hi,lo)))==1L) 1 else wilcox.test(hi,lo,alternative="two.sided",exact=FALSE,correct=FALSE)$p.value
    data.frame(signature=s,n_small=length(lo),n_large=length(hi),
      median_small=median(lo),median_large=median(hi),
      cliffs_delta=mean(sign(outer(hi,lo,"-"))),p=p)
  })
  d <- do.call(rbind,rows)
  d$q_BH <- p.adjust(d$p,method="BH")
  d
}

# Fit the cohort-adjusted model after a rank-based inverse normal transformation.
# Permutations retain the observed Low/High counts within each cohort.
immune_sensitivity <- function(scores,group,cohort,seed,nperm) {
  y <- vapply(seq_len(nrow(scores)),function(i) {
    v <- scores[i,]
    qnorm((rank(v,ties.method="average")-.5)/length(v))
  },numeric(ncol(scores)))
  high <- as.integer(group=="High")
  baseline <- if (length(unique(cohort))>1L) model.matrix(~factor(cohort)) else matrix(1,nrow=length(high),ncol=1)
  design <- cbind(baseline,High=high)
  if (qr(design)$rank<ncol(design) || nrow(design)<=ncol(design)) stop("Cohort-adjusted immune comparison is not identifiable.")
  fit <- lm.fit(design,y)
  inv <- solve(crossprod(design))
  h <- rowSums((design%*%inv)*design)
  if (any(h>=1)) stop("HC3 cannot be calculated with a unit-leverage observation.")
  weights <- drop(design%*%inv[,ncol(design)])/(1-h)
  beta <- fit$coefficients[ncol(design),]
  se <- sqrt(colSums((fit$residuals*weights)^2))
  p_hc3 <- ifelse(se>0,2*pt(-abs(beta/se),df=fit$df.residual),NA_real_)
  p_perm <- rep(NA_real_,length(beta))
  if (nperm>0) {
    blocks <- split(seq_along(high),cohort)
    q <- qr(baseline)
    residual_high <- qr.resid(q,high)
    denom <- sum(residual_high^2)
    residual_y <- qr.resid(q,y)
    exceed <- integer(length(beta))
    set.seed(seed)
    for (b in seq_len(nperm)) {
      p_high <- high
      for (j in blocks) p_high[j] <- high[j[sample.int(length(j))]]
      beta_null <- drop(crossprod(p_high,residual_y))/denom
      exceed <- exceed + (abs(beta_null)>=abs(beta)-1e-12)
    }
    p_perm <- (exceed+1)/(nperm+1)
  }
  data.frame(signature=rownames(scores),beta=beta,se_HC3=se,p_HC3=p_hc3,q_HC3=p.adjust(p_hc3,"BH"),
             p_permutation=p_perm,q_permutation=p.adjust(p_perm,"BH"),nperm=nperm,seed=seed)
}

# Calculate the two ssGSEA definitions once across the same patients.
primary <- score_immune(x)
sensitivity <- if (isTRUE(cfg$immune$run_sensitivity)) score_immune(log2(pmax(x,0)+1)) else NULL
gsea_x <- log2(x+1)
for (feature in features) {
  sub <- groups[groups$feature==feature,,drop=FALSE]
  group <- factor(sub$group[match(meta$sample_id,sub$sample_id)],levels=c("Low","High"))
  design <- model.matrix(~group)
  fit <- limma::eBayes(limma::lmFit(gsea_x,design),trend=TRUE,robust=TRUE)
  de <- limma::topTable(fit,coef="groupHigh",number=Inf,sort.by="none")
  de$gene_id <- rownames(de)
  if (nrow(de)!=nrow(x) || any(!is.finite(de$t))) stop("Incomplete moderated t statistics for ",feature)
  save(de,paste0(feature,"_limma.csv"))
  save(de[de$adj.P.Val<0.05 & abs(de$logFC)>=1,,drop=FALSE],paste0(feature,"_DEG_BH005_abslogFC1.csv"))
  ranks <- sort(setNames(de$t,de$gene_id),decreasing=TRUE,method="radix")
  save(data.frame(gene_id=names(ranks),rank_stat=unname(ranks)),paste0(feature,"_ranked_genes.csv"))
  save(de[c("gene_id","logFC")],paste0(feature,"_gene_logFC.csv"))
  for (db in names(sets)) save(run_gsea(ranks,db),paste0(feature,"_",db,"_GSEA.csv"))
  sample_scores <- data.frame(sample_id=rep(colnames(primary),each=nrow(primary)),
    signature=rep(rownames(primary),times=ncol(primary)),score=as.vector(primary),
    group=rep(group,each=nrow(primary)),feature=feature)
  save(sample_scores,paste0(feature,"_ssGSEA_sample_scores.csv"))
  save(compare_scores(primary,group),paste0(feature,"_ssGSEA_wilcoxon.csv"))
  if (!is.null(sensitivity)) {
    save(compare_scores(sensitivity,group),paste0(feature,"_ssGSEA_log2_nonnegative_sensitivity.csv"))
  }
  if (isTRUE(cfg$immune$run_cohort_sensitivity)) {
    save(immune_sensitivity(primary,group,meta$cohort,cfg$immune$permutation_seed,
                            cfg$immune$n_permutations),paste0(feature,"_ssGSEA_cohort_sensitivity.csv"))
  }
}
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
writeLines("complete",file.path(out,"COMPLETE"))
