library(mgcv)
library(Matrix)
library(OpenImageR)
library(imager)
library(gratia)
library(patchwork)
library(ggplot2)
library(colorspace)

region <- "VTA"
parent <- paste0("./",region,"_Striatal_Projections/")
setwd(parent)

df <- readRDS(paste0(parent,"projection.data.frame.rds"))
preds <- readRDS("projection.surfaces.rds")
preds2 <- readRDS(paste0("../",region,"_Striatal_Projections_AldhFlpo/projection.surfaces.rds"))

######
# CLUSTER 

# preds <- rbind(preds, preds2)
preds$int <- as.factor( interaction(preds$condition, preds$Line) )
preds$int <- factor(preds$int, levels = sort(levels(preds$int), decreasing = F))
preds.wide <- tidyr::spread(preds[,-c(1,4,6,7)], int, zhat)
preds.wide$level <- factor(preds.wide$level, levels = sort(unique(preds.wide$level), decreasing = T))

for(i in c(5)) {
  print(i)
  set.seed(0)
  clusts <- cluster::clara(preds.wide[,4:ncol(preds.wide)], k = i, samples = 1000)
  cluster.out <- 
    ggplot(cbind(preds.wide, Cluster = as.factor(clusts$clustering)),
                        aes(x = -x,
                            y = y,
                            fill = Cluster)) +
    geom_tile() +
    see::scale_fill_material() +
    facet_grid(level ~ .) +
    theme_void() +
    theme(aspect.ratio = diff(range(preds.wide$x)) / diff(range(preds.wide$y)))
  
  medoids <- as.matrix(clusts$medoids)
  df.loadings <- data.frame(Cluster = as.vector( row(medoids) ),
                            Genotype = as.factor( colnames(medoids)[as.vector(col(medoids))] ),
                            Loading = as.vector( medoids ))
  df.loadings$Genotype <- factor(df.loadings$Genotype, levels = sort(levels(df.loadings$Genotype), decreasing = T))
  
  loadings <- 
    ggplot(df.loadings,
           aes(x = Cluster,
               y = Genotype,
               fill = (Loading))) +
    geom_tile() +
    labs(fill = "Log odds(expression)") +
    scale_fill_viridis_c(labels = scales::label_number(),
                         oob = scales::squish) +
    coord_cartesian(expand = F) +
    theme_minimal() +
    theme(aspect.ratio = length(unique(df.loadings$Genotype)) / length(unique(df.loadings$Cluster)))
  
  combined <- cluster.out + loadings + plot_layout(ncol = 2, widths = c(3,1))
  combined
  
  ggsave(paste0(region,".spatial.clusters.",i,".pdf"), combined, width = 8, height = 4)
}

#####
# MSNs

parent <- "../SNc_Striatal_Projections/MSN_Correlation/"
setwd(parent)
slices <- dir(parent)
levels <- sapply(strsplit(sapply(strsplit(slices, " "), function(x) x[[5]]),"_"), function(x) x[[1]])
types <- sapply(strsplit(slices, " "), function(x) paste(x[[3]], x[[4]]))
df <- c()
for(i in 1:length(slices)) {
  print(i)
  slice <- slices[i]
  level <- levels[i]
  type <- types[i]
  tmpdir <- paste0("../",level,"/")
  mask <- dir(paste0("../",level), pattern = "Mask")
  if(substr(mask, nchar(mask),nchar(mask)) == "f") {
    roi.img <- tiff::readTIFF(paste0(tmpdir,mask))[,,1]
  } else {
    roi.img <- jpeg::readJPEG(paste0(tmpdir,mask))[,,1]
  }
  roi <- resize(1 - 1*(roi.img > 0),factor)
  roi.coords <- which(roi > 0.5, arr.ind = T)
  roi.sel <- which(roi > 0.5)
  
  section.img <- tiff::readTIFF(slice)
  section <- resize(1*(section.img > 0), factor)
  section.sel <- section[roi.sel]
  
  df.tmp <-
    data.frame(x = roi.coords[,1],
               y = roi.coords[,2],
               z = section.sel,
               type = type,
               level = level)
  
  df <- rbind(df, df.tmp)
}

MSNpred <- c()
combos <- unique(df[,c("type","level")])
for(i in 1:nrow(combos)) {
  print(i)
  df.cur <- subset(df, type == combos[i,"type"] & level == combos[i,"level"])
  xy.mat <- unique(df.cur[,c("x","y")])
  
  
  model <- gam(z ~ s(x,y,k=50), 
               data = df.cur, 
               family = quasibinomial,
               method = "REML")
  predicted <- predict(model, newdata = xy.mat, type = "link")
  
  # (ggplot(df.cur,
  #        aes(x = x, y = y, color = predicted)) +
  #   ggrastr::geom_point_rast())
  # (ggplot(df.cur,
  #          aes(x = x, y = y, color = z)) +
  #   ggrastr::geom_point_rast())
  
  MSNpred <- rbind(MSNpred,
                   data.frame(level = combos[i,"level"],
                              type = combos[i,"type"],
                              x = xy.mat$x,
                              y = xy.mat$y,
                              z = predicted))
  
}

saveRDS(MSNpred, "../SNc_Striatal_Projections/MSN.projection.surfaces.rds")
MSNpred <- readRDS("../SNc_Striatal_Projections/MSN.projection.surfaces.rds")


preds <- subset(preds, condition == "C0002.tif")
preds[,"condition"] <- NULL
preds.wide <- tidyr::spread(preds, line, z)

MSNpred.wide <- tidyr::spread(MSNpred, type, z)



merged <- merge(preds.wide, MSNpred.wide, by=c("level","x","y"))

ggplot(MSNpred,
       aes(x = y, y = -x, color = z)) +
  ggrastr::geom_point_rast() +
  scale_color_gradientn(colors = viridis::magma(50), lim = c(-20,10)) +
  facet_grid(level ~ type, scales = "free_y", space = "free_y")

cormat <- round(cor(merged[,4:8],merged[,9:13]),2)
df.cors <- data.frame(cols = colnames(cormat)[col(cormat)],
                      rows = rownames(cormat)[row(cormat)],
                      cor = as.vector(cormat))

ggplot(df.cors, aes(x = cols, y = rows, fill = cor)) +
  geom_tile() +
  geom_text(aes(label = cor,
                color = abs(cor) < 0.5)) +
  scale_fill_continuous_diverging("Blue-Red 3", rev = T, limits = c(-1,1),
                                  breaks = seq(-1,1,by=0.5)) +
  scale_color_manual(values = c("white","black"), guide = "none") +
  labs(fill = "Correlation") +
  coord_cartesian(expand = F) +
  theme(axis.title = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1),
        aspect.ratio = 1)


cca <- cancor(merged[,4:8],merged[,9:13])
cca
