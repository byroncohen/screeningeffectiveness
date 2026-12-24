# Helpers for the run scripts: check the R setup, load networks.

# Stop if R is older than 4.2; install the Matrix package if it is missing.
check_setup <- function() {
  if (getRversion() < "4.2.0") stop("R 4.2 or newer is needed; this is R ", getRversion())
  if (!requireNamespace("Matrix", quietly = TRUE)) install.packages("Matrix")
  invisible(TRUE)
}

# The 10 networks: loaded from output/networks/networks.rds if present (identical on every machine),
# otherwise built from seeds 1001-1010 and saved.
# (Saved as sparse matrices, which take far less space than 1,000 x 1,000 dense ones.)
load_networks <- function(path = file.path("output", "networks", "networks.rds")) {
  if (file.exists(path)) return(readRDS(path))
  nets <- lapply(build_networks(), function(m) Matrix::Matrix(m, sparse = TRUE))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(nets, path)
  nets
}
