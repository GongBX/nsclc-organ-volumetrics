#!/usr/bin/env Rscript
# Install the R 4.3.1 / Bioconductor 3.18 dependencies used by the RNA scripts.
if (as.character(getRversion())!="4.3.1") stop("Use R 4.3.1 and the corresponding system build tools.")
cran <- Sys.getenv("NSCLC_CRAN_SNAPSHOT",unset="https://packagemanager.posit.co/cran/2024-05-01")
options(repos=c(CRAN=cran))
# The dated CRAN snapshot is a reproducible bootstrap choice for ancillary packages.
install.packages(c("BiocManager","yaml","digest","ggplot2","ggridges","patchwork","statmod","renv"))
BiocManager::install(version="3.18",ask=FALSE,update=FALSE)
BiocManager::install(c("sva","limma","fgsea","GSVA"),ask=FALSE,update=FALSE)
expected <- c(sva="3.50.0",limma="3.58.1",fgsea="1.28.0",GSVA="1.50.5")
source("03_bulk_rna/rna_common.R")
require_versions(expected)
# Save all installed versions so a validated deployment can be frozen or archived.
dir.create("outputs/environment",recursive=TRUE,showWarnings=FALSE)
write.csv(as.data.frame(installed.packages()[,c("Package","Version")]),
          "outputs/environment/r_packages.csv",row.names=FALSE)
writeLines(capture.output(sessionInfo()),"outputs/environment/sessionInfo.txt")
