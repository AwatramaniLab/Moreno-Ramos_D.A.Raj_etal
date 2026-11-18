#!/usr/bin/env Rscript
# Sox6-AldhFlpo (mCherry) point surface and 100 mouse-resampled refits -> data/updated/derived/. Run from the package root.
DATA <- file.path("data", "updated")
DER  <- file.path(DATA, "derived")
dir.create(DER, showWarnings = FALSE, recursive = TRUE)
CHANNEL <- "mCherry"

expit <- function(z) ifelse(is.infinite(z) & z < 0, 0,
                     ifelse(is.infinite(z) & z > 0, 1, 1 / (1 + exp(-z))))
mkkey <- function(d) paste(round(d$x, 3), round(d$y, 3), as.numeric(d$level), sep = "_")

stand <- readRDS(file.path(DATA, "SNc.Aldh1a1Flpo_surface.rds"))
si <- stand[stand$Line == "Sox6-AldhFlpo" & stand$condition == CHANNEL, ]
si$k <- mkkey(si)
pt <- data.frame(k = si$k, x_r = round(si$x, 3), y_r = round(si$y, 3),
                 level = as.numeric(si$level), prob = expit(si$zhat))
pt <- pt[!duplicated(pt$k), ]
write.csv(pt[, c("x_r", "y_r", "level", "prob")],
          file.path(DER, "da_flpo_point.csv"), row.names = FALSE)

b <- readRDS(file.path(DATA, "bootstraps_aldhflpo.rds"))
M <- matrix(NA_real_, nrow = nrow(pt), ncol = length(b), dimnames = list(pt$k, NULL))
for (i in seq_along(b)) {
  d  <- b[[i]]; dm <- d[d$condition == CHANNEL, ]
  agg <- tapply(expit(dm$zhat), mkkey(dm), mean)   # mean over any duplicate keys
  M[, i] <- agg[pt$k]
}
stopifnot(sum(is.na(M)) == 0)
out <- cbind(pt[, c("x_r", "y_r", "level")], as.data.frame(M))
names(out)[-(1:3)] <- sprintf("b%03d", seq_len(ncol(M)))
saveRDS(out, file.path(DER, "da_flpo_boot.rds"))

cat(sprintf("[precompute_da_flpo] channel=%s voxels=%d refits=%d -> %s\n",
            CHANNEL, nrow(pt), length(b), DER))
