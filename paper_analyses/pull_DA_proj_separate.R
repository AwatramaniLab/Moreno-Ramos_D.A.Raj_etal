######
# Combined VTA and SNc for DAT lines only
# We will deal with AldhFlpo below

orig_res <- 0.0645 # µm / px
factor <- 32
ids <- rio::import("IDs_Genotypes_combined.xlsx")
df <- c()
for(region in unique(ids$Injection)) {
  parent <- paste0(parent_dir,region,"_Striatal_Projections/")
  setwd(parent)
  levels <- dir(parent, pattern = "*0um")
  df <- rbind(df, get_images(parent, full_striatum = T, nc = 4))
}
setwd(parent_dir)

df <- dplyr::inner_join(df, ids, by = c("mouse" = "ID"))
df$Line <- as.factor(df$Line)
df$level <- as.numeric( gsub("um","",df$level) )
df$condition <- as.factor(ifelse(df$condition == "C0002","eYFP","mCherry"))

saveRDS(df, "OUTPUT/combined.projection.data.frame.rds")


######
# AldhFlpo line
orig_res <- 0.0645 # µm / px
factor <- 32
ids <- rio::import("SNc_Striatal_Projections_AldhFlpo/IDs_Genotypes.xlsx"); ids$Injection <- "SNc"
parent <- paste0(parent_dir,"SNc_Striatal_Projections_AldhFlpo/")
setwd(parent)
levels <- dir(parent, pattern = "*0um")
df <- get_images(parent, full_striatum = T, nc = 4)
setwd(parent_dir)

df <- dplyr::inner_join(df, ids, by = c("mouse" = "ID"))
df$Line <- as.factor(df$Line)
df$level <- as.numeric( gsub("um","",df$level) )
df$condition <- as.factor(ifelse(df$condition == "C0002","eYFP","mCherry"))

saveRDS(df, "OUTPUT/aldhflpo.projection.data.frame.rds")


