#!/usr/bin/env Rscript
# Write data/final/clean/ copies of the SPN and corticostriatal surfaces without the z and level_f columns.
args <- commandArgs(trailingOnly = FALSE)
here <- sub("^--file=", "", args[grepl("^--file=", args)])
ROOT <- normalizePath(file.path(dirname(here), "..", ".."))
FINAL <- file.path(ROOT, "data", "final")
CLEAN <- file.path(FINAL, "clean"); dir.create(CLEAN, showWarnings = FALSE, recursive = TRUE)
for (f in c("MSN.updated.splines.rds", "cortico.updated.splines.rds")) {
  x <- as.data.frame(readRDS(file.path(FINAL, f)))
  x <- x[, setdiff(names(x), c("z", "level_f")), drop = FALSE]
  saveRDS(x, file.path(CLEAN, f))
  cat(sprintf("[prepare_final_surfaces] %s: %d rows, columns: %s\n", f, nrow(x), paste(names(x), collapse = ", ")))
}
