# Read study inputs without silently repairing sample or gene identifiers.
read_manifest <- function(path, fields) {
  data <- read.csv(path, colClasses="character", check.names=FALSE, na.strings="")
  if (anyDuplicated(names(data)) || !all(fields %in% names(data)) || !nrow(data) ||
      anyNA(data[fields]) || any(vapply(data[fields], function(x) any(!nzchar(trimws(x)) | x != trimws(x)), logical(1)))) {
    stop("Invalid required fields in ", path, ": ", paste(fields, collapse=", "))
  }
  data
}

read_expression <- function(path, delimiter="\t", id_header=NULL) {
  tab <- read.table(path, header=FALSE, sep=delimiter, quote='"', comment.char="",
                    skip=1L, colClasses="character", check.names=FALSE, fill=FALSE)
  con <- if (endsWith(path, ".gz")) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con))
  header <- scan(text=readLines(con, n=1L), what="", sep=delimiter, quote='"', quiet=TRUE)
  # Legacy files written with row names can omit the leading gene ID header.
  if (length(header)==ncol(tab)-1L) header <- c("",header)
  if (length(header)!=ncol(tab) || (!is.null(id_header) && header[1L]!=id_header)) stop("Invalid expression header: ",path)
  ids <- tab[[1L]]
  samples <- header[-1L]
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids) ||
      anyNA(samples) || any(!nzchar(samples)) || anyDuplicated(samples) ||
      any(trimws(ids)!=ids) || any(trimws(samples)!=samples)) stop("Invalid or duplicated gene/sample IDs: ",path)
  x <- as.matrix(tab[-1L])
  suppressWarnings(storage.mode(x) <- "double")
  dimnames(x) <- list(ids,samples)
  if (!all(is.finite(x))) stop("Non-numeric or missing expression values: ",path)
  x
}

read_gmt <- function(path) {
  lines <- strsplit(readLines(path, warn=FALSE), "\t", fixed=TRUE)
  if (!length(lines) || any(lengths(lines)<3L)) stop("Invalid GMT: ",path)
  ids <- vapply(lines, function(x) x[[1L]], character(1))
  if (any(!nzchar(ids)) || anyDuplicated(ids)) stop("Invalid or duplicate set IDs: ",path)
  setNames(lapply(lines, function(x) unique(x[-c(1L,2L)][nzchar(x[-c(1L,2L)])])), ids)
}

write_table <- function(x,path) {
  write.csv(x,path,row.names=FALSE,na="NA")
}

write_expression <- function(x,path) {
  write.table(data.frame(gene_id=rownames(x),x,check.names=FALSE),path,sep="\t",quote=FALSE,row.names=FALSE)
}

audit_inputs <- function(paths,out,name="input_sha256.csv") {
  if (anyNA(paths) || any(!file.exists(paths))) stop("Missing input: ",paste(paths[is.na(paths) | !file.exists(paths)],collapse=", "))
  write_table(data.frame(file=basename(paths),sha256=vapply(paths,function(x) digest::digest(file=x,algo="sha256"),character(1),USE.NAMES=FALSE)),file.path(out,name))
}

require_versions <- function(versions, strict=TRUE) {
  for (pkg in names(versions)) {
    if (!requireNamespace(pkg,quietly=TRUE)) stop("Install required package: ",pkg)
    installed <- as.character(utils::packageVersion(pkg))
    if (strict && installed!=versions[[pkg]]) stop(pkg," version ",installed," differs from ",versions[[pkg]])
  }
}

private_output <- function(path) {
  dir.create(path,recursive=TRUE,showWarnings=FALSE)
  if (!dir.exists(path) || length(list.files(path,all.files=TRUE,no..=TRUE))) stop("Use a new or empty output directory: ",path)
  # Use separate run directories so a failed retry cannot be mistaken for a complete result.
  invisible(path)
}
