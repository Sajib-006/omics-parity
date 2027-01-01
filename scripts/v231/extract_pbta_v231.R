# v231: take the needed biospecimen columns out of a large .rds file. usage: Rscript extract_pbta_v231.R in.rds want.txt out_prefix
a <- commandArgs(TRUE); want <- readLines(a[2]); d <- readRDS(a[1]); info <- paste(paste(class(d), collapse = ","), paste(dim(d), collapse = " x "))
cn <- colnames(d); miss <- setdiff(want, cn); if (length(miss)) stop(length(miss), " biospecimens not in file, e.g. ", miss[1])
if (any(duplicated(cn[cn %in% want]))) stop("a wanted column appears twice")
# row ids: a leading text column if there is one, else the row names
if (is.data.frame(d) && (is.character(d[[1]]) || is.factor(d[[1]]))) { rows <- as.character(d[[1]]); info <- paste(info, "| row ids from column", cn[1]) } else { rows <- rownames(d); info <- paste(info, "| row ids from row names") }
if (length(rows) != nrow(d) || all(grepl("^[0-9]+$", head(rows, 100)))) stop("no row ids found; first columns: ", paste(head(cn), collapse = " "))
con <- file(paste0(a[3], ".bin"), "wb")
for (k in want) { v <- if (is.data.frame(d)) d[[k]] else d[, k]; if (!is.numeric(v)) stop("column ", k, " is not numeric"); writeBin(as.numeric(v), con, size = 4) }
close(con)
writeLines(want, paste0(a[3], ".cols")); writeLines(rows, paste0(a[3], ".rows")); writeLines(info, paste0(a[3], ".info")); invisible(file.create(paste0(a[3], ".ok")))
cat(info, "\n")
