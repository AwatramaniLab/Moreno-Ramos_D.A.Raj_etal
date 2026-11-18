#!/usr/bin/env Rscript
# Convert the projection surfaces in data/final/ to the web app's projection_grid_real.csv.
suppressWarnings(suppressMessages(library(data.table)))
setDTthreads(1)

data_dir <- "data"
da_path   <- file.path(data_dir, "final", "all.DA.projection.splines.rds")
snc_mask  <- file.path(data_dir, "final", "SNc.mask.rds")
vta_mask  <- file.path(data_dir, "final", "VTA.mask.rds")
out_path  <- Sys.getenv("PROJECTION_CSV_OUT",
                        file.path("webapp", "app", "data", "natneuro_projection_explorer",
                                  "projection_grid_real.csv"))
out_dir   <- dirname(out_path)
SKIP_MASK <- identical(Sys.getenv("PROJECTION_SKIP_MASK"), "1")
stopifnot(file.exists(da_path), file.exists(snc_mask), file.exists(vta_mask))

SCALE     <- 12.1
OFFSET_ML <- 10200L
OFFSET_DV <- 740L
BREGMA_AP <- 5400
GRID_STEP_RAW <- 2.064
GRID_STEP_UM  <- 25L

group_map <- c("Aldh1a1"="Aldh1a1+", "Anxa1"="Anxa1+", "Calb1"="Calb1+", "Crhbp"="Crhbp+",
               "Sox6"="Sox6+", "Vglut2"="Vglut2+", "Sox6-AldhFlpo"="Sox6-AldhFlpo+")

vkey <- function(d) paste(round(d$x, 3), round(d$y, 3), round(d$level, 3))

cat(sprintf("Loading final DA splines (masking: %s)...\n", if (SKIP_MASK) "OFF" else "ON"))
da <- as.data.frame(readRDS(da_path))
da$Line <- as.character(da$Line)
da$condition <- as.character(da$condition)
unknown <- setdiff(unique(da$Line), names(group_map))
if (length(unknown)) stop("Unmapped Line(s) in the final DA table: ", paste(unknown, collapse=", "))

masks <- list(SNc = vkey(as.data.frame(readRDS(snc_mask))),
              VTA = vkey(as.data.frame(readRDS(vta_mask))))

pivot_combined <- function(df) {
  ey <- df[df$condition == "eYFP",    c("Line","x","y","level","zhat")]; names(ey)[5] <- "ey"
  mc <- df[df$condition == "mCherry", c("Line","x","y","level","zhat")]; names(mc)[5] <- "mc"
  m  <- merge(ey, mc, by = c("Line","x","y","level"))
  inv <- m$Line == "Sox6-AldhFlpo"
  m$intensity <- pmax(exp(ifelse(inv, m$mc - m$ey, m$ey - m$mc)), 0)
  m$union     <- 1 - (1 - plogis(m$ey)) * (1 - plogis(m$mc))   # noisy-OR
  m
}

keep <- c("group","injection_site","x","y","level","intensity","union")
parts <- list()
for (site in c("SNc","VTA")) {
  d <- da[da$Injection == site, ]
  m <- pivot_combined(d)
  n_all <- nrow(m)
  if (!SKIP_MASK) m <- m[vkey(m) %in% masks[[site]], ]
  cat(sprintf("%s: %s voxel-rows -> %s after %s.mask (%.1f%% kept), lines: %s\n",
              site, format(n_all, big.mark=","), format(nrow(m), big.mark=","), site,
              100 * nrow(m) / n_all, paste(sort(unique(m$Line)), collapse=", ")))
  m$group <- group_map[m$Line]
  m$injection_site <- site
  parts[[site]] <- as.data.table(m[, keep])
}
raw <- rbindlist(parts)
cat(sprintf("Combined masked rows: %s\n", format(nrow(raw), big.mark=",")))

all_yraw <- sort(unique(da$y))
all_xraw <- sort(unique(da$x))
stopifnot(all(abs(diff(all_yraw) - GRID_STEP_RAW) < 1e-4))
stopifnot(all(abs(diff(all_xraw) - GRID_STEP_RAW) < 1e-4))
y_idx <- as.integer(round((all_yraw - all_yraw[1]) / GRID_STEP_RAW))
x_idx <- as.integer(round((all_xraw - all_xraw[1]) / GRID_STEP_RAW))
ml_base <- as.integer(round(OFFSET_ML - SCALE * all_yraw[1]))  # smallest y -> most medial
dv_base <- as.integer(round(SCALE * all_xraw[1] + OFFSET_DV))  # smallest x -> most dorsal
ml_lut <- data.table(y = all_yraw, ml_um = ml_base - y_idx * GRID_STEP_UM)
dv_lut <- data.table(x = all_xraw, dv_um = dv_base + x_idx * GRID_STEP_UM)

raw <- ml_lut[raw, on = "y"]
raw <- dv_lut[raw, on = "x"]
raw[, ap_um := as.integer(BREGMA_AP - level)]

agg <- raw[, .(intensity = mean(intensity), union = mean(union)),
           by = .(group, injection_site, ap_um, dv_um, ml_um)]

all_groups <- sort(unique(agg$group))
all_ap <- sort(unique(as.integer(BREGMA_AP - sort(unique(da$level)))))
data_ml <- sort(ml_lut$ml_um); data_dv <- sort(dv_lut$dv_um)
ml_step <- diff(data_ml)[1]; dv_step <- diff(data_dv)[1]
cat(sprintf("Groups: %s\n", paste(all_groups, collapse=", ")))
cat(sprintf("Data grid: ML %d-%d (step %d), DV %d-%d (step %d), %d AP levels\n",
            min(data_ml), max(data_ml), ml_step, min(data_dv), max(data_dv), dv_step, length(all_ap)))

ML_TARGET_MIN <- 1500L; ML_TARGET_MAX <- 5700L
DV_TARGET_MIN <- 1500L; DV_TARGET_MAX <- 7200L
ml_lo <- min(data_ml); while (ml_lo - ml_step >= ML_TARGET_MIN) ml_lo <- ml_lo - ml_step
ml_hi <- max(data_ml); while (ml_hi + ml_step <= ML_TARGET_MAX) ml_hi <- ml_hi + ml_step
dv_lo <- min(data_dv); while (dv_lo - dv_step >= DV_TARGET_MIN) dv_lo <- dv_lo - dv_step
dv_hi <- max(data_dv); while (dv_hi + dv_step <= DV_TARGET_MAX) dv_hi <- dv_hi + dv_step
all_ml <- seq(ml_lo, ml_hi, by = ml_step)
all_dv <- seq(dv_lo, dv_hi, by = dv_step)
cat(sprintf("Extended grid: %d AP x %d DV x %d ML\n", length(all_ap), length(all_dv), length(all_ml)))

master <- CJ(group = all_groups, injection_site = c("SNc","VTA"),
             ap_um = all_ap, dv_um = all_dv, ml_um = all_ml)
setkey(master, group, injection_site, ap_um, dv_um, ml_um)
setkey(agg,    group, injection_site, ap_um, dv_um, ml_um)
merged <- agg[master, on = .(group, injection_site, ap_um, dv_um, ml_um)]
merged[is.na(intensity), intensity := 0]
merged[is.na(union), union := 0]

expected <- length(all_ap) * length(all_dv) * length(all_ml)
for (g in all_groups) for (s in c("SNc","VTA")) {
  n <- nrow(merged[group==g & injection_site==s])
  if (n != expected) stop(sprintf("Grid incomplete %s/%s: %d != %d", g, s, n, expected))
}
cat("Grid completeness verified.\n")

merged[, in_striatum := as.integer(union > 0)]
out <- merged[, .(group, injection_site, ap_um, dv_um, ml_um, intensity, union, in_striatum)]
setorder(out, group, injection_site, ap_um, dv_um, ml_um)

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
cat(sprintf("Writing %s (%s rows)...\n", out_path, format(nrow(out), big.mark=",")))
fwrite(out, out_path)

cat("\n=== Summary (non-zero intensity voxels) ===\n")
for (g in all_groups) for (s in c("SNc","VTA")) {
  sub <- out[group==g & injection_site==s]
  cat(sprintf("  %-16s/%s: %7d nz (%5.1f%%)  union>0.05: %7d  AP planes with data: %s\n",
              g, s, sum(sub$intensity>0), 100*mean(sub$intensity>0), sum(sub$union>0.05),
              paste(sort(unique(sub$ap_um[sub$union > 0])), collapse=",")))
}
cat(sprintf("\nOutput: %s (%.1f MB)\n",
            out_path, file.size(out_path)/1e6))
