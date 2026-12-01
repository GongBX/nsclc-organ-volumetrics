#!/usr/bin/env Rscript
# Filter an already harmonized log2(TPM+1) expression matrix and adjust cohort batches.
source("03_bulk_rna/rna_common.R")

filter_expression <- function(x, filter_source, min_fraction) {
  # A gene must exceed zero in strictly more than the specified fraction in every source.
  screens <- split(seq_along(filter_source), filter_source)
  keep <- lapply(screens, function(columns) {
    rowSums(x[,columns,drop=FALSE] > 0) > min_fraction * length(columns)
  })
  list(keep=Reduce("&",keep),
       audit=data.frame(source=names(screens),n_filter_samples=lengths(screens),
                        n_genes_passing=vapply(keep,sum,numeric(1)),row.names=NULL))
}

args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=1L) stop("Usage: Rscript 03_bulk_rna/filter_and_combat.R 03_bulk_rna/filter_combat.yaml")
cfg <- yaml::read_yaml(args[1L])
if (as.character(getRversion())!=cfg$r_version) stop("Use R ",cfg$r_version)
require_versions(cfg$versions)
x <- read_expression(cfg$expression,id_header="gene_id")
if (any(x<0)) stop("The harmonized pre-ComBat log2(TPM+1) values must be nonnegative.")
meta <- read_manifest(cfg$samples,c("sample_id","source","cohort","use_for_filter","include_in_analysis"))
if (!"histology" %in% names(meta)) stop("The manifest requires a histology column.")
if (anyDuplicated(meta$sample_id) || !setequal(meta$sample_id,colnames(x))) stop("Expression and manifest mismatched.")
meta <- meta[match(colnames(x),meta$sample_id),,drop=FALSE]
source_cohorts <- split(meta$cohort,meta$source)
if (any(vapply(source_cohorts,function(y) length(unique(y))!=1L,logical(1)))) stop("Each source must belong to one cohort.")
if (!all(meta$use_for_filter %in% c("0","1")) || !all(meta$include_in_analysis %in% c("0","1"))) stop("Manifest flags must be 0 or 1.")
filter_cols <- meta$use_for_filter=="1"
included <- meta$include_in_analysis=="1"
if (!all(meta$source %in% meta$source[filter_cols]) || !all(filter_cols[included])) stop("Record the full filtering population for each source, including the retained analysis samples.")
fraction <- cfg$min_positive_fraction
if (length(fraction)!=1L || !is.finite(fraction) || fraction<0 || fraction>=1) stop("Invalid positive expression fraction.")
selected <- meta[included,,drop=FALSE]
expected <- unlist(cfg$expected_cohort_counts)
if (length(expected)) {
  observed <- table(factor(selected$cohort,levels=names(expected)))
  if (!all(selected$cohort %in% names(expected)) || any(as.integer(observed)!=as.integer(expected))) stop("Unexpected analyzed cohort counts.")
}
if (anyNA(selected$histology) || any(!nzchar(trimws(selected$histology)))) stop("Histology is required for the included samples.")

# Filter on the source-specific populations before selecting the final CT–RNA samples.
filtered <- filter_expression(x[,filter_cols,drop=FALSE],meta$source[filter_cols],fraction)
z <- x[filtered$keep,included,drop=FALSE]
if (nrow(z)<2L || (!is.null(cfg$expected_genes) && nrow(z)!=cfg$expected_genes)) stop("Unexpected filtered gene count: ",nrow(z))
batch <- factor(selected$cohort)
histology <- factor(selected$histology)
if (nlevels(batch)<2L || any(table(batch)<2L)) stop("ComBat requires at least two cohorts with at least two samples each.")
design <- if (nlevels(histology)>1L) model.matrix(~histology) else matrix(1,nrow=nrow(selected),ncol=1)
joint <- cbind(model.matrix(~0+batch),design[,-1L,drop=FALSE])
if (qr(joint)$rank<ncol(joint)) stop("Histology and cohort are confounded.")
# Preserve histology in the parametric ComBat adjustment.
out <- cfg$output
private_output(out)
audit_inputs(c(args[1L],cfg$expression,cfg$samples),out)
corrected <- sva::ComBat(dat=z,batch=batch,mod=design,par.prior=TRUE,prior.plots=FALSE)
if (!all(is.finite(corrected))) stop("ComBat returned non-finite values.")
write_expression(corrected,file.path(out,"combat_expression.tsv"))
write_table(selected[c("sample_id","cohort","histology")],file.path(out,"rna_samples.csv"))
write_table(filtered$audit,file.path(out,"filter_audit.csv"))
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
writeLines("complete",file.path(out,"COMPLETE"))
