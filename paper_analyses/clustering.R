preds.combined <- readRDS("projection.surfaces.combined.rds")
preds.combined <- preds.combined[,-c(8,10)]
preds.wide.VTA <- subset(preds.combined, condition == "eYFP" & Injection == "VTA") %>%
  spread(Line, zhat)
preds.rows <- preds.wide.VTA[,c("x","y","level")]
preds.wide.VTA <- preds.wide.VTA[,-c(1:6)]
colnames(preds.wide.VTA) <- paste0(colnames(preds.wide.VTA),".VTA")
# cor(inv.logit(preds.wide.VTA), method="spearman")

preds.wide.SNc <- subset(preds.combined, condition == "eYFP" & Injection == "SNc") %>%
  spread(Line, zhat)
preds.wide.SNc <- preds.wide.SNc[,-c(1:6)]
colnames(preds.wide.SNc) <- paste0(colnames(preds.wide.SNc),".SNc")
# cor(inv.logit(preds.wide.SNc), method="spearman")

######
# CORRELATION BETWEEN CALB1 AND SOX6

cor.mat <- cor(inv.logit(cbind(preds.wide.VTA,preds.wide.SNc)[c("Calb1.SNc","Calb1.VTA","Sox6.SNc","Sox6.VTA")]), method="spearman")
round(cor(inv.logit(cbind(preds.wide.VTA,preds.wide.SNc)), method="spearman"),2)

ggplot(data.frame(col = factor(colnames(cor.mat)[as.vector(col(cor.mat))], levels = colnames(cor.mat)),
                  row = factor(rownames(cor.mat)[as.vector(row(cor.mat))], levels = rev(rownames(cor.mat))),
                  rho = as.vector(cor.mat))) +
  geom_tile(aes(x=col,y=row,fill=rho)) +
  geom_text(aes(x=col,y=row,
                label=round(rho,2),
                color = rho < 0.8)) +
  scale_fill_continuous_diverging(rev = T, palette = "Blue-Red 3") +
  scale_color_manual(values = c("white","black"), guide = "none") +
  coord_cartesian(expand = F) +
  theme_minimal() +
  labs(fill = "Spearman's rho") +
  theme(axis.text.x=element_text(angle = 90, hjust = 1, vjust = 0.5),
        aspect.ratio = 1,
        axis.title = element_blank())

ggsave("cor.mat.calb.sox6.pdf", width = 6*.75, height = 5*.75)
preds.rows$level <- factor(preds.rows$level, levels = rev(sort(unique(preds.rows$level))))

#########
### ACTUAL CLUSTERING

orig <- pbmcapply::pbmclapply(2:15, function(i) {
  set.seed(0)
  cluster::clara(inv.logit(cbind(preds.wide.VTA,preds.wide.SNc)), k = i, samples = 20, sampsize = 1000)
}, mc.cores = 15)
saveRDS(orig, "orig_clusters.rds")


###########
# mCherry data
preds.combined <- readRDS("/projects/b1090/Users/vigotsky/Oscar/Combined_Projections/preds.combined.full.striatum.rds")
preds.combined$interaction <- interaction(preds.combined$Line, preds.combined$Injection, preds.combined$condition)
preds.wide <- preds.combined[,-c(4:6,8:9)] %>% spread(interaction, zhat)
orig_mCherry <- pbmcapply::pbmclapply(2:15, function(i) {
  set.seed(0)
  cluster::clara(inv.logit(preds.wide[,-c(1:3)]), k = i, samples = 20, sampsize = 1000)
}, mc.cores = 5)
saveRDS(orig_mCherry, "/projects/b1090/Users/vigotsky/Oscar/Combined_Projections/orig_clusters_mCherry.rds")



boot_results <- readRDS("/projects/b1090/Users/vigotsky/Oscar/Combined_Projections/bootstraps.rds")
boot_clust <- pbmcapply::pbmclapply(1:length(boot_results), function(bb) {
  cur <- subset(boot_results[[bb]], condition == 'eYFP')
  cur$interaction <- interaction(cur$Injection, cur$Line)
  cur <- spread(cur[-c(1,2,5,8,10)], interaction, zhat)
  
  mat <- inv.logit(cur[,-c(1:3)])
  
  out <- lapply(2:15, function(i) {
    set.seed(0)
    cl <-
      cluster::clara(mat,
                     k = i, 
                     samples = 20, 
                     sampsize = 1000)
    
    return(cl)
  })
  
  list(coords = cur[,c(1:3)], clusters = out)
}, mc.cores = 20)
saveRDS(boot_clust, "/projects/b1090/Users/vigotsky/Oscar/Combined_Projections/boot_clust.rds")


boot_clust_mCherry <- pbmcapply::pbmclapply(1:length(boot_results), function(bb) {
  cur <- boot_results[[bb]]
  cur$interaction <- interaction(cur$Injection, cur$Line, cur$condition)
  cur <- spread(cur[-c(1,2,5,8,10)], interaction, zhat)
  
  mat <- inv.logit(cur[,-c(1:3)])
  
  out <- lapply(2:15, function(i) {
    set.seed(0)
    cl <-
      cluster::clara(mat,
                     k = i, 
                     samples = 20, 
                     sampsize = 1000)
    
    return(cl)
  })
  
  list(coords = cur[,c(1:3)], clusters = out)
}, mc.cores = 5)
saveRDS(boot_clust_mCherry, "/projects/b1090/Users/vigotsky/Oscar/Combined_Projections/boot_clust_mCherry.rds")



match_order <- function(mat1, mat2) {
  key1 <- do.call(paste, c(as.data.frame(mat1), sep = "_"))
  key2 <- do.call(paste, c(as.data.frame(mat2), sep = "_"))
  fastmatch::fmatch(key1, key2)
}

boot_clust <- readRDS("/projects/b1090/Users/vigotsky/Oscar/Combined_Projections/boot_clust.rds")
orig <- readRDS("/projects/b1090/Users/vigotsky/Oscar/Combined_Projections/orig_clusters.rds")

# first, we will check to ensure the coordinates align
sapply(boot_clust, function(x) identical(preds.wide[,1:3],x$coords))
# since they all align, there's no need to consider this
# in the cluster stability checks


# Pre-extract clusterings for speed
clusters_list <- lapply(boot_clust, function(x) {
  lapply(x$clusters, `[[`, "clustering")
})

orig_list <- orig
combos <- combn(1:101, 2)
ari <- ri <- matrix(NA, ncol(combos), 14)
stability <- matrix(NA, length(orig[[1]]$clustering), ncol(combos))

for (kk in seq_len(14)) {
  cat("kk =", kk, "\n")
  
  # Pre-pull clusterings for this kk
  aa_list <- vector("list", 101)
  
  aa_list[[1]] <- orig_list[[kk]]$clustering
  for (ii in 2:101) {
    aa_list[[ii]] <- clusters_list[[ii - 1]][[kk]]
  }
  
  ari.tmp <- ri.tmp <- vector("numeric", ncol(combos))
  for (ii in 1:ncol(combos)) {
    if(ii%%100==0) cat("ii =", ii, "\n")
    aa <- aa_list[[combos[1,ii]]]
    bb <- aa_list[[combos[2,ii]]]
    
    ari[ii,kk] <- mclust::adjustedRandIndex(aa, bb)
    ri[ii,kk] <- matchFeat::Rand.index(aa,bb) # fossil::rand.index(aa, bb)
    stability[,ii] <- comembership_score(aa,bb)
  }
}
saveRDS(list(ari,ri,stability),"boot_metrics_mCherry.rds")

boot_metrics <- readRDS("boot_metrics.rds")
ari <- boot_metrics[[1]]
ri <- boot_metrics[[2]]

library(ggplot2)
ggplot() +
  geom_vline(xintercept = 4) +
  stat_summary(data = subset(reshape2::melt(ari), Var1 <= 100),
               aes(x = Var2+1,
                   group = Var2,
                   y = value,
                   color = "Adjusted Rand index")) +
  stat_summary(data = subset(reshape2::melt(ri), Var1 <= 100),
               aes(x = Var2+1,
                   group = Var2,
                   y = value,
                   color = "Rand index")) +
  labs(x = "Number of clusters",
       y = "Rand Index") +
  ylim(0,1) +
  theme(text = element_text(family = "sans"))

ggsave("rand_mCherry.pdf", width = 6, height = 3)

aggregate(value ~ Var2, subset(reshape2::melt(ari), Var1 <= 100), function(x) c(mean(x), sd(x)))


hist( apply( cbind(orig[[4]],sapply(1:100, function(x) clusters_list[[x]][[4]])), 1, sd ) )



A <- cbind(orig[[4]]$clustering,sapply(1:100, function(x) clusters_list[[x]][[4]]))
B <- align_to_reference(A)
sapply(2:ncol(B), function(x) jaccard_pair(B[,1],B[,x]))
plot(sapply(2:ncol(B), function(x) sum(diag(table(A[,1],A[,x]))) / sum(table(A[,1],A[,x]))),
     sapply(2:ncol(B), function(x) sum(diag(table(B[,1],B[,x]))) / sum(table(B[,1],B[,x])))); abline(0,1)



preds.combined <- readRDS("preds.combined.full.striatum.rds")
preds.combined <- preds.combined[,-c(8:9)]
preds.combined$interaction <- interaction(preds.combined$Line, preds.combined$Injection, preds.combined$condition)
preds.wide <- tidyr::spread(preds.combined[,-c(4:6)], interaction,zhat)
identical(preds.wide[,1:3],boot_clust[[1]]$coords) # coords are the same


for(kk in c(3,4,5,8)) {
  print(kk)
  
  xx <- boot_clust[[1]]$coords$y
  yy <- boot_clust[[1]]$coords$x
  lvls <- boot_clust[[1]]$coords$level
  
  clusts <- cbind(orig[[kk-1]]$clustering,sapply(1:100, function(x) clusters_list[[x]][[kk-1]]))
  clusts <- align_to_reference(clusts)
  
  base_cols <- see::palette_material()(kk)
  rgb_cols <- t(col2rgb(base_cols)) / 255
  
  counts <- array(0, c(nrow(clusts), kk))
  
  for (k in seq_len(kk)) {
    counts[,k] <- rowSums(clusts == k)
  }
  
  probs <- counts / ncol(clusts)
  # mean_rgb <- probs %*% rgb_cols
  # mean_cols <- rgb(mean_rgb[,1], mean_rgb[,2], mean_rgb[,3])
  
  lab_cols <- as(coords(as(hex2RGB(base_cols), "LAB")), "matrix")
  
  mean_lab <- probs %*% lab_cols
  mean_cols <- hex(LAB(mean_lab))
  
  stats <- consensus_stats(clusts)
  df <- data.frame(
    x = xx,
    y = yy,
    level = lvls,
    col = mean_cols
  )
  
  df <- cbind(df, stats)
  df$level <- factor(df$level, level = sort(unique(df$level), decreasing = T))
  
  
  
  medoids <- cluster::medoids(inv.logit(preds.wide[,-c(1:3)]), orig[[kk-1]]$clustering)
  medoids <- inv.logit(preds.wide[,-c(1:3)])[medoids,]
  df.loadings <- data.frame(Cluster = as.vector( row(medoids) ),
                            Genotype = as.factor( colnames(medoids)[as.vector(col(medoids))] ),
                            Loading = as.vector(as.matrix(medoids)) )
  df.loadings <- df.loadings %>% tidyr::separate(Genotype, into = c("genotype", "injection", "channel"), sep = "\\.")
  df.loadings$Genotype <- factor(df.loadings$genotype, levels = sort(levels(df.loadings$genotype), decreasing = T))
  
  loadings <- 
    ggplot(df.loadings,
           aes(x = Cluster,
               y = genotype,
               fill = (Loading))) +
    geom_tile() +
    labs(fill = "P(expression)") +
    scale_fill_viridis_c(labels = scales::label_number(),
                         oob = scales::squish) +
    facet_grid(injection + channel ~ .) +
    coord_cartesian(expand = F) +
    theme_minimal() +
    theme(text = element_text(family = "sans")) +
    theme(aspect.ratio = length(unique(df.loadings$genotype)) / length(unique(df.loadings$Cluster)))
  
  
  
  
  ggplot(df, aes(x = x, y = -y)) +
    geom_raster(aes(fill = col)) +
    scale_fill_identity() +
    ggnewscale::new_scale_fill() +
    geom_tile(aes(fill = as.factor(naive)), alpha = 0) +  # invisible but triggers legend
    see::scale_fill_material_d(name = "Cluster") +
    guides(fill = guide_legend(override.aes = list(alpha = 1))) +
    facet_grid(level ~ .) +
    theme_void() +
    theme(aspect.ratio = diff(range(yy)) / diff(range(xx))) +
    theme(text = element_text(family = "sans")) +
    loadings
  ggsave(paste0("mCherry_clusters_blended.",kk,".pdf"), width = 8, height = 8)
  
  
  ggplot(df, aes(x = x, y = -y, fill = entropy)) +
    geom_raster() +
    scale_fill_viridis_c(option = "magma", lim = c(0,1)) +
    facet_grid(level ~ .) +
    theme_void() +
    theme(aspect.ratio = diff(range(yy)) / diff(range(xx))) +
    theme(text = element_text(family = "sans"))
  ggsave(paste0("mCherry_entropy.",kk,".pdf"), width = 3, height = 8)
  
  ggplot(df, aes(x = x, y = -y, fill = naive_prob)) +
    geom_raster() +
    scale_fill_viridis_c(option = "plasma", lim = c(0,1)) +
    facet_grid(level ~ .) +
    theme_void() +
    theme(aspect.ratio = diff(range(yy)) / diff(range(xx))) +
    theme(text = element_text(family = "sans"))
  ggsave(paste0("mCherry_prob.",kk,".pdf"), width = 3, height = 8)
  
  
  ggplot(df, aes(x = x, y = -y, fill = as.factor(naive))) +
    geom_raster() +
    see::scale_fill_material() +
    facet_grid(level ~ .) +
    theme_void() +
    theme(aspect.ratio = diff(range(yy)) / diff(range(xx))) +
    theme(text = element_text(family = "sans")) + loadings
  ggsave(paste0("mCherry_clusters_raw.",kk,".pdf"), width = 8, height = 8)
  
  
  cluster.out <-
    ggplot(df) +
    checkered_background(range(xx),range(-yy)) +
    geom_raster(aes(x = x, y = -y,
                    fill = as.factor(naive),
                    alpha = naive_prob)) +
    see::scale_fill_material() +
    scale_alpha(range = c(0.2, 1)) +
    guides(alpha = "none") +
    facet_grid(level ~ .) +
    theme_void() +
    theme(aspect.ratio = diff(range(yy)) / diff(range(xx))) +
    theme(text = element_text(family = "sans"))
  
  combined <- cluster.out + loadings
  ggsave(paste0("mCherry_clusters.",kk,".pdf"), combined, width = 8, height = 8)
}




#######
# FOR ALDH/SOX6 MAPPING

preds.combined <- readRDS("OUTPUT/preds.combined.full.striatum.rds")
preds.combined <- preds.combined[,-c(8:9)]
preds.combined$interaction <- interaction(preds.combined$Line, preds.combined$Injection, preds.combined$condition)
aldh <- readRDS("OUTPUT/SNc.Aldh1a1Flpo_surface.rds")
aldh <- aldh[,-c(8,10)]
aldh$interaction <- interaction(aldh$Line, aldh$Injection, aldh$condition)

preds.combined <- rbind(preds.combined, aldh)

preds.wide <- tidyr::spread(preds.combined[,-c(4:6)], interaction,zhat)
identical(preds.wide[,1:3],boot_clust[[1]]$coords) # coords are the same

orig <- readRDS("OUTPUT/orig_clusters.rds")

for(kk in c(3,5,8)) {
  print(kk)
  
  medoids <- cluster::medoids(inv.logit(preds.wide[,-c(1:3)]), orig[[kk-1]])
  medoids <- inv.logit(preds.wide[,-c(1:3)])[medoids,]
  df.loadings <- data.frame(Cluster = as.vector( row(medoids) ),
                            Genotype = as.factor( colnames(medoids)[as.vector(col(medoids))] ),
                            Loading = as.vector(as.matrix(medoids)) )
  df.loadings <- df.loadings %>% tidyr::separate(Genotype, into = c("genotype", "injection", "channel"), sep = "\\.")
  df.loadings$Genotype <- factor(df.loadings$genotype, levels = sort(levels(df.loadings$genotype), decreasing = T))
  
  loadings <- 
    ggplot(df.loadings,
           aes(x = Cluster,
               y = genotype,
               fill = (Loading))) +
    geom_tile() +
    labs(fill = "P(expression)") +
    scale_fill_viridis_c(labels = scales::label_number(),
                         oob = scales::squish) +
    facet_wrap(injection + channel ~ .) +
    coord_cartesian(expand = F) +
    theme_minimal() +
    theme(text = element_text(family = "sans")) +
    theme(aspect.ratio = length(unique(df.loadings$genotype)) / length(unique(df.loadings$Cluster)))
  
  ggsave(paste0("OUTPUT/loadings_w_aldhsox6.",kk,".pdf"), loadings, width = 8, height = 8)
}
