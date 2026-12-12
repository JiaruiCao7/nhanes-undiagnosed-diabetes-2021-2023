# Compare the new full-design calculation to the submitted study, by key.
args <- commandArgs(trailingOnly = TRUE)
new <- args[1]
read <- function(dir, file) read.csv(file.path(dir, paste0(file, ".csv")))
design <- read(new, "design")
stopifnot(design$design_n == 6750, design$design_df == 15,
          design$analysis_n == 5026, design$regression_n == 5014)
compare <- function(file, keys, cols) {
  old <- read("results/aim2", file)
  now <- read(new, file)
  x <- merge(old, now, by = keys)
  stopifnot(nrow(x) == nrow(old), nrow(x) == nrow(now))
  for (k in cols) {
    delta <- max(abs(x[[paste0(k, ".x")]] - x[[paste0(k, ".y")]]))
    cat(file, k, "max absolute difference", delta, "\n")
    stopifnot(delta < 1e-5)
  }
}
compare("prevalence_by_group", c("Characteristic","Category"), c("n","cases","pct","lcl","ucl"))
compare("regression_model","Term",c("aOR","lcl","ucl","p"))
compare("rao_scott_tests","Characteristic","p_RaoScott")
