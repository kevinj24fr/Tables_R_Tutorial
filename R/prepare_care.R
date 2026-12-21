# Builds the small files in Data/CARE from the public CARE glioblastoma data.
# Readers do not need to run this: the output is in the repository.
#
# Input folder (first argument):
#   x/       the 121 count matrices from GSE274546_RAW.tar (4 GB, GEO)
#   labels/  celltype_meta_data_2025_01_08.RDS from github.com/dravishays/GBM-CARE-WT (MIT License),
#            GSE274546_samples.txt: GEO sample records in text form
# Usage: Rscript R/prepare_care.R /path/to/folder

suppressMessages({library(Matrix); library(parallel)})
input <- commandArgs(TRUE)[1]
set.seed(42)
labels <- as.data.frame(readRDS(file.path(input, "labels", "celltype_meta_data_2025_01_08.RDS")))
labels$barcode <- sub(".*-([ACGT]{16}-[0-9]+)$", "\\1", labels$CellID)
types <- levels(labels$CellType)

# Stage of each tumor as recorded in GEO. Timepoint 1 is not always the primary tumor.
geo <- readLines(file.path(input, "labels", "GSE274546_samples.txt"))
title <- grep("^!Sample_title", geo, value = TRUE); source <- grep("^!Sample_source_name_ch1", geo, value = TRUE)
samples <- data.frame(Patient = sub(".*Patient ([0-9]+),.*", "P\\1", title),
                      Timepoint = sub(".*Timepoint ([0-9]).*", "T\\1", title), Stage = sub(".*, *", "", source))
samples$ID <- paste0(samples$Patient, samples$Timepoint)
stopifnot(nrow(samples) == 121, !anyDuplicated(samples$ID), setequal(samples$ID, labels$ID))

N_SUB <- 100
files <- list.files(file.path(input, "x"), full.names = TRUE)
read_one <- function(f) {
  id <- sub(".*_(P[0-9]+T[0-9]).*", "\\1", basename(f))
  x <- tryCatch(readRDS(f), error = function(e) NULL)
  if (is.null(x)) { t <- tempfile(); system2("gunzip", c("-c", shQuote(f)), stdout = t); x <- readRDS(t); unlink(t) }
  if (!inherits(x, "dgCMatrix")) x <- as(as(as.matrix(x), "CsparseMatrix"), "generalMatrix")
  a <- labels[labels$ID == id, ]
  x <- x[, match(a$barcode, sub(".*?([ACGT]{16}-[0-9]+)$", "\\1", colnames(x), perl = TRUE))]
  mal <- which(a$CellType == "Malignant")
  sub <- if (length(mal) >= N_SUB) sort(sample(mal, N_SUB)) else integer(0)
  list(id = id, sums = sapply(c("Malignant", "TAM"), function(k) Matrix::rowSums(x[, a$CellType == k, drop = FALSE])),
       sub = x[, sub, drop = FALSE])
}
RNGkind("L'Ecuyer-CMRG"); set.seed(42)
r <- mclapply(files, read_one, mc.cores = 4)
stopifnot(!any(sapply(r, inherits, "try-error")))
ids <- sapply(r, `[[`, "id")

composition <- as.data.frame.matrix(table(factor(labels$ID, samples$ID), labels$CellType))
write.csv(cbind(samples[, c("ID", "Patient", "Timepoint", "Stage")], composition), "Data/CARE/care_samples.csv", row.names = FALSE)

pseudobulk <- lapply(c(Malignant = "Malignant", TAM = "TAM"), function(k) {
  m <- sapply(r, function(q) q$sums[, k]); colnames(m) <- ids; m <- m[, samples$ID]
  m <- m[rowSums(m) >= 100, ]; storage.mode(m) <- "integer"; m
})
saveRDS(pseudobulk, "Data/CARE/care_pseudobulk.rds", compress = "xz")

# 100 malignant nuclei per tumor and the 2,000 genes with the highest counts
sub <- do.call(cbind, lapply(r, `[[`, "sub"))
tumor <- rep(ids, sapply(r, function(q) ncol(q$sub)))
top <- order(-Matrix::rowSums(sub))[1:2000]
counts <- sub[top, ]; library_size <- unname(Matrix::colSums(sub)); colnames(counts) <- NULL
saveRDS(list(counts = counts, tumor = tumor, library_size = library_size), "Data/CARE/care_malignant_nuclei.rds", compress = "xz")
print(file.info(list.files("Data/CARE", full.names = TRUE))["size"])
