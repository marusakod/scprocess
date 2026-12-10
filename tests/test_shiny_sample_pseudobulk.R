# Sample pseudobulks summed from sample x cluster pseudobulks must equal the sample
# pseudobulks BPCells computes directly, including on a disk-backed matrix.
suppressPackageStartupMessages({library(Matrix);library(BPCells);library(assertthat)})
expressions <- parse("scripts/shiny.R")
definition <- Filter(function(x) is.call(x) && identical(x[[1L]], as.name("<-")) &&
  identical(x[[2L]], as.name(".sum_pseudobulks_by_sample")), as.list(expressions))
stopifnot(length(definition)==1L)
eval(definition[[1L]])

# Sample IDs with mixed case, hyphens, underscores and digits, which sort differently by
# locale; BPCells' column order must be reproduced exactly.
sample_names <- c("siletti_2023_pons_10X1-2","siletti_2023_Pons_10X1-2","siletti_2023_pons_10X1_2",
  "b","A","a","s-1","s_1","s1","S1","s10","s2")
clusters <- c("cl2","cl10","cl1","cl3")
set.seed(7)
n_cells <- 600L
sample_id <- sample(sample_names, n_cells, replace = TRUE)
cluster <- sample(clusters, n_cells, replace = TRUE)
counts <- Matrix(matrix(rpois(80 * n_cells, 0.7), 80, n_cells,
  dimnames = list(paste0("g", 1:80), paste0("c", 1:n_cells))), sparse = TRUE)

check_equal <- function(mat) {
  pb_group     <- paste0(sample_id, ".", cluster)
  direct       <- BPCells::pseudobulk_matrix(mat, sample_id, method = "sum")
  group_sum    <- BPCells::pseudobulk_matrix(mat, pb_group, method = "sum")
  group_sample <- unique(data.frame(g = pb_group, s = sample_id))
  derived      <- .sum_pseudobulks_by_sample(group_sum, group_sample$s[match(colnames(group_sum), group_sample$g)])
  stopifnot(identical(dimnames(derived), dimnames(direct)),
    identical(storage.mode(derived), storage.mode(direct)),
    all(derived == direct))
  invisible(derived)
}

# in-memory sparse matrix
check_equal(as(counts, "IterableMatrix"))
# disk-backed matrix, as in the real build
dir_f <- tempfile("bpcells_pb_")
on.exit(unlink(dir_f, recursive = TRUE), add = TRUE)
BPCells::write_matrix_dir(as(counts, "IterableMatrix"), dir_f)
check_equal(BPCells::open_matrix_dir(dir_f))

# one sample, one cluster: a single column equal to the matrix row sums
one <- .sum_pseudobulks_by_sample(matrix(c(1, 2, 3, 4), 2, 2, dimnames = list(c("g1","g2"), c("s1.a","s1.b"))),
  c("s1", "s1"))
stopifnot(identical(dimnames(one), list(c("g1","g2"), "s1")), all(one == c(4, 6)))

# invalid input: wrong number of sample IDs, or a missing sample ID
bad_length <- tryCatch(.sum_pseudobulks_by_sample(matrix(1, 2, 2), "s1"), error = identity)
bad_na     <- tryCatch(.sum_pseudobulks_by_sample(matrix(1, 2, 2), c("s1", NA)), error = identity)
stopifnot(inherits(bad_length, "error"), inherits(bad_na, "error"))
message("SUCCESS: sample pseudobulks summed from cluster pseudobulks equal BPCells' direct sample pseudobulks")
