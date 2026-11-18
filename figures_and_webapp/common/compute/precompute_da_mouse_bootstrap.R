# 100 mouse-resampled DA surfaces (SNc, eYFP, 5 lines) on the SNc voxel grid -> data/updated/derived/.
args <- commandArgs(trailingOnly = FALSE)
here <- sub("^--file=", "", args[grepl("^--file=", args)])
ROOT <- normalizePath(file.path(dirname(here), "..", ".."))
DATA <- file.path(ROOT, "data", "updated")
DER  <- file.path(DATA, "derived"); dir.create(DER, showWarnings = FALSE, recursive = TRUE)
LINES5 <- c("Sox6", "Aldh1a1", "Anxa1", "Calb1", "Vglut2")

snc <- readRDS(file.path(ROOT, "data", "final", "SNc.mask.rds"))
snc$x_r <- round(snc$x, 3); snc$y_r <- round(snc$y, 3)
grid <- unique(snc[, c("x_r", "y_r", "level")])
grid <- grid[order(grid$level, grid$x_r, grid$y_r), ]
write.csv(grid, file.path(DER, "canonical_grid.csv"), row.names = FALSE)
cv_key <- paste(grid$level, round(grid$x_r, 3), round(grid$y_r, 3), sep = "_")

cat("loading bootstraps.rds (2 GB)...\n")
x <- readRDS(file.path(DATA, "bootstraps.rds"))
out <- matrix(0.0, nrow = length(cv_key), ncol = length(x) * length(LINES5))
cn <- character(ncol(out)); col <- 1
for (b in seq_along(x)) {
  e <- x[[b]]; e <- e[e$Injection == "SNc" & e$condition == "eYFP" & e$Line %in% LINES5, ]
  e$prob <- plogis(e$zhat); e$key <- paste(e$level, round(e$x, 3), round(e$y, 3), sep = "_")
  for (ln in LINES5) {
    sub <- e[e$Line == ln, ]; v <- sub$prob[match(cv_key, sub$key)]; v[is.na(v)] <- 0.0
    out[, col] <- v; cn[col] <- sprintf("b%03d_%s", b, ln); col <- col + 1
  }
}
colnames(out) <- cn
saveRDS(as.data.frame(out), file.path(DER, "boot_da_full.rds"))
cat("wrote", file.path(DER, "boot_da_full.rds"), "dim", nrow(out), "x", ncol(out), "\n")
