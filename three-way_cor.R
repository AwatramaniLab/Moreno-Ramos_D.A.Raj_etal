library(ggplot2)
library(patchwork)

mcor <- function(A) {
  1/sqrt(ncol(A)) * sd(eigen(cor(A))$values)
}

sphericity <- function(A) {
  lambdas <- eigen(cor(A))$values
  sum(lambdas^2) / sum(lambdas)^2
}


MSN.preds <- readRDS("./MSN_Striatal_Projections/projection.surfaces.rds")
MSN.preds$level_f <- factor(MSN.preds$level, levels = rev(sort(as.numeric(unique(MSN.preds$level)))))
MSN.preds <- MSN.preds[,-c(3,7)]
MSN.wide <- tidyr::spread(MSN.preds, population, zhat)

cortico.preds <- readRDS("./Corticostriatal_Projections/projection.surfaces.sections.k50.rds")
cortico.preds$level_f <- factor(cortico.preds$level, levels = rev(sort(as.numeric(unique(cortico.preds$level)))))
cortico.preds <- cortico.preds[,-c(3,7)]
cortico.preds$zhat <- qlogis( (1000*plogis(cortico.preds$zhat)+0.5)/1001 )
cortico.wide <- tidyr::spread(cortico.preds, population, zhat)
cortico.wide <- merge(cortico.wide, MSN.wide, by=c("x","y","level"))

# SNc.preds <- readRDS("./SNc_Striatal_Projections/preds.combined.rds")[,-7]
# SNc.preds <- rbind(SNc.preds,
#                    readRDS("./SNc_Striatal_Projections_AldhFlpo/projection.surfaces.rds")[,-c(6,7)])
SNc.preds <- readRDS("./SNc_Striatal_Projections_AldhFlpo/projection.surfaces.combined.rds")[,-c(6,7)]
SNc.preds$int <- as.factor( interaction(SNc.preds$Line, SNc.preds$condition) )
SNc.preds <- SNc.preds[,-c(1,4,6)]
SNc.wide <- tidyr::spread(SNc.preds, int, zhat)

combined <- merge(SNc.wide, cortico.wide, by=c("x","y","level"))

SNc <- 4:15
MSN <- 16:35
cortico <- 36:ncol(combined)
combos <- expand.grid(SNc, MSN, cortico)

df <- c()
for(i in 1:nrow(combos)) {
  A <- combined[,c(combos[i,1],
                   combos[i,2],
                   combos[i,3])]
  df <- rbind(df,
              data.frame(SNc = colnames(A)[1],
                         MSN = colnames(A)[2],
                         cortico = colnames(A)[3],
                         mcor = mcor(A),
                         sphericity = sphericity(A)))
}

rio::export(df, "triple.cor.xlsx")
hist(df$mcor)

inv.logit <- function(x) exp(x)/(1+exp(x))

nnmf <- NMF::nmf(inv.logit(combined[,4:ncol(combined)]), rank = 3)

pca.unscaled <- prcomp( t( combined[,4:ncol(combined)] ), scale. = F, center = T)
pca.scaled <- prcomp( combined[,4:ncol(combined)], scale. = T, center = T)

autoplot(pca.scaled, shape = F)
cols <- c(rep("SNc",length(SNc)),
          rep("MSN",length(MSN)),
          rep("cortico",length(cortico)))

plot.unscaled <-
  ggplot() +
  geom_text(aes(x = pca.unscaled$rotation[,1],
                 y = pca.unscaled$rotation[,2],
                 label = rownames(pca.unscaled$rotation),
                 color = cols)
             ) +
  scale_color_manual(values = c("#f00","#0f0","#000")) +
  ggtitle("unscaled")


#plot.scaled <-
  ggplot() +
  geom_text(aes(x = pca.scaled$rotation[,1],
                y = pca.scaled$rotation[,2],
                label = rownames(pca.scaled$rotation),
                color = cols)
  ) +
  scale_color_manual(values = c("#f00","#0f0","#000")) +
  ggtitle("scaled")


plot.scaled + plot.unscaled



set.seed(0)
pca <- prcomp( combined[,c(MSN,cortico)], scale. = T, center = T )
pca.comb.wide <- cbind(combined[,1:3], pca$x[,1:3])
pca.comb.long <- tidyr::gather(pca.comb.wide, "component", "score", 4:ncol(pca.comb.wide))
pca.comb.long$level <- factor(pca.comb.long$level, levels = rev(sort(unique(pca.comb.long$level))))

loadings <- as.data.frame(pca$rotation)
loadings <- cbind(subtype = rownames(loadings), loadings)
loadings <- tidyr::gather(loadings, "component", "loading", 2:ncol(loadings))

spatial.plot <-
  ggplot(pca.comb.long,
       aes(y = -x,
           x = y,
           fill = score)) +
  geom_raster() +
  colorspace::scale_fill_continuous_diverging(palette = "Tropic",
                                              rev = T) +
  facet_grid(level ~ component) +
  coord_cartesian(expand = F) +
  theme_minimal() +
  theme(
    panel.background = element_rect(fill = "#000"),
    panel.grid = element_blank(),
    aspect.ratio = diff(range(pca.comb.long$x)) / diff(range(pca.comb.long$y)),
    axis.text = element_blank(),
    axis.title = element_blank())

loading.plot <- ggplot(subset(loadings, component %in% c("PC1","PC2","PC3"))) +
  geom_vline(xintercept = 0) +
  geom_tile(aes(y = subtype,
                 x = component,
                 fill = loading)) +
  colorspace::scale_fill_continuous_diverging(palette = "Green-Orange") +
  coord_cartesian(expand = F) +
  theme_minimal() +
  theme(axis.title = element_blank(),
        aspect.ratio = nrow(pca$rotation) / 3,
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

screeplot(pca)

cormat <- cor(combined[,SNc],pca$x[,1:3])
models <- lm(as.matrix(combined[,SNc]) ~ pca$x[,1:3])


output <-
  ggplot(data.frame(x = as.vector(col(cormat)),
                  y = as.vector(row(cormat)),
                  cor = as.vector(cormat)),
       aes(x = x, y = y, fill = cor)) +
  geom_tile() +
  colorspace::scale_fill_continuous_diverging(palette = "Blue-Red 3", lim = c(-1,1), mid = 0, rev = T) +
  scale_y_continuous(breaks = 1:nrow(cormat), labels = rownames(cormat)) +
  scale_x_continuous(breaks = 1:ncol(cormat), labels = colnames(cormat)) +
  labs(fill = "Pearson's r") +
  theme_minimal() +
  theme(axis.title = element_blank(),
        #axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        aspect.ratio = nrow(cormat) / ncol(cormat)) +
  coord_cartesian(expand = F) +
  ggplot(data.frame(y = rownames(cormat),
                    x = "Total R^2",
                    r2 = unlist(lapply(summary(models),"[[","r.squared"))),
         aes(x = x, y = y, fill = r2)) +
  geom_tile() +
  colorspace::scale_fill_continuous_sequential(palette = "viridis", rev = F, lim=c(0,1)) +
  theme_minimal() +
  coord_cartesian(expand = F) +
  theme(axis.text.y = element_blank(),
        axis.title = element_blank(),
        aspect.ratio = nrow(cormat)) +
  plot_layout(guides = "collect")


loading.plot | (spatial.plot / output) +
  plot_layout(heights = c(1,1),
              widths = c(1,5))

ggsave("pca.plot.2025.08.28.pdf", width = 10, height = 10)


null.clusts <- pbmcapply::pbmclapply(1:2000, function(i) {
  SNc.preds <- readRDS(paste0("./SNc_Striatal_Projections_AldhFlpo/nulls/projection.surfaces.null",i,".rds"))[,-c(6,7)]
  SNc.preds$int <- as.factor( interaction(SNc.preds$Line, SNc.preds$condition) )
  SNc.preds <- SNc.preds[,-c(1,4,6)]
  SNc.wide <- tidyr::spread(SNc.preds, int, zhat)
  combined <- merge(SNc.wide, cortico.wide, by=c("x","y","level"))
  
  models <- lm(as.matrix(combined[,SNc]) ~ pca$x[,1:3])
  as.matrix(anova(models))[2,2:3]
}, mc.cores = 20)

null.clusts <- do.call(rbind, null.clusts)

mean(as.matrix(anova(models))[2,2] <= null.clusts[,1])
mean(as.matrix(anova(models))[2,3] <= null.clusts[,2])
