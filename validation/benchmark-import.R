# Run from the repository root. Compare original-ID import against v0.8.0.
args <- commandArgs(trailingOnly = TRUE)
baseline <- if (length(args)) args[[1L]] else "84e1224"
git <- if (length(args) >= 2L) args[[2L]] else Sys.which("git")
stopifnot(nzchar(git))

old <- new.env(parent = globalenv())
new <- new.env(parent = globalenv())
git_output <- function(args) {
  out <- system2(git, args, stdout = TRUE)
  if (!is.null(attr(out, "status"))) stop("Git could not read the baseline.")
  out
}
files <- git_output(c("ls-tree", "-r", "--name-only", baseline, "R"))
stopifnot(length(files) > 0L)
for (path in files) {
  eval(parse(text = git_output(c("show", paste0(baseline, ":", path)))), envir = old)
}
for (path in list.files("R", full.names = TRUE)) sys.source(path, envir = new)

d <- tempfile("rsemverse-import-bench-")
dir.create(d)
genes <- seq_len(60000L)
for (i in seq_len(12L)) {
  tab <- data.frame(gene_id = paste0("g", genes), length = 1000, effective_length = 800,
                    expected_count = genes %% (100 * i), TPM = genes / i)
  data.table::fwrite(tab, file.path(d, sprintf("S%02d.genes.results", i)), sep = "\t")
}
run <- function(env) {
  baseline_heap <- gc(reset = TRUE)[, 2L]
  elapsed <- system.time(out <- suppressMessages(env$rsem_import(d, NULL)))[["elapsed"]]
  max_heap <- gc()[, 6L]
  # GC reports separate high-water marks for the two parts of the R heap.
  stats <- c(elapsed_seconds = elapsed, R_heap_high_water_delta_MiB = sum(max_heap - baseline_heap))
  list(stats = stats, values = lapply(out, as.matrix))
}
for (i in seq_len(3L)) {
  a <- run(old)
  b <- run(new)
  stopifnot(identical(a$values, b$values))
  print(rbind(baseline = a$stats, updated = b$stats))
  rm(a, b)
}
