library(mgcv)
library(Matrix)
library(OpenImageR)
library(imager)
library(gratia)
library(patchwork)
library(ggplot2)
library(colorspace)

resize <- function(A, factor, approach = "averaging") {
  if(approach == "averaging") {
    N <- nrow(A)
    M <- ncol(A)
    
    rows <- seq(1,N,factor)
    cols <- seq(1,M,factor)
    
    Adown <- c()
    for(i in 2:length(rows)) {
      curRow <- rows[i-1]:(rows[i]-1)
      newCol <- c()
      for(j in 2:length(cols)) {
        curCol <- cols[j-1]:(cols[j]-1)
        newCol <- rbind(newCol, mean(A[curRow,curCol]))
      }
      Adown <- cbind(Adown,newCol)
    }
    
    return(t(Adown))
  }
}

get_images <- function(parent) {
  df <- c()
  for(level in levels) {
    if(length(dir(level)) > 0) {
      tmpdir <- paste0(parent,level,"/")
      masks <- dir(level, pattern = "Mask")
      mask <- masks[1]
      if(substr(mask, nchar(mask),nchar(mask)) == "f") {
        roi.img <- tiff::readTIFF(paste0(tmpdir,mask))
      } else {
        roi.img <- jpeg::readJPEG(paste0(tmpdir,mask))
      }
      if(length(dim(roi.img)) == 3) roi.img <- roi.img[,,1]
      roi <- resize(1*(roi.img > 0),factor)
      roi.coords <- which(roi > 0.5, arr.ind = T)
      roi.sel <- which(roi > 0.5)
      
      images <- dir(level)
      images <- images[which(!(images %in% masks))]
      
      dfs <- pbmcapply::pbmclapply(images, function(img) {
        cur <- paste0(strsplit(img," ")[[1]][2:6], collapse = "_")
        
        section.img <- tiff::readTIFF(paste0(tmpdir,img))
        if(length(dim(section.img)) == 3)
          section.img <- section.img[,,1]
        section <- resize(1*(section.img > 0), factor)
        # if(mean(section) > 0.5)
        #   section <- 1 - section
        section.sel <- section[roi.sel]
        
        data.frame(x = roi.coords[,1] * orig_res * factor,
                   y = roi.coords[,2] * orig_res * factor,
                   z = section.sel,
                   population = cur)
        
      }, mc.cores = 20)
      
      dfs <- do.call(rbind.data.frame, dfs)
      dfs$population <- as.factor(dfs$population)
      dfs$level <- level
      df <- rbind(df, dfs)
    }
  }
  df
}


orig_res <- 0.0645 # µm / px
factor <- 32
parent <- paste0("./MSN_Striatal_Projections/")
setwd(parent)
levels <- dir(parent, pattern = "*um")

df <- get_images(parent)
df$level <- as.numeric( gsub("um","",df$level) )

saveRDS(df, paste0(parent,"projection.data.frame.rds"))
df <- readRDS(paste0(parent,"projection.data.frame.rds"))

ggplot(subset(df),
       aes(x = y,
           y = -x,
           fill = log(z+0.01))) +
  geom_tile() +
  scale_fill_viridis_c() +
  facet_grid(level ~ population) +
  theme(aspect.ratio = 1)

aggregate(z ~ population, df, sum)

preds <- c()
for(pop in unique(df$population)) {
  print(pop)
  cur <- subset(df, population == pop)
  model <- bam(z ~ s(x,y,level,k=50),
               data = cur, 
               discrete = T,
               nthreads = 20,
               samfrac = 0.1,
               family = quasibinomial, 
               method = "fREML")
  
  preds <- rbind(preds, cbind(cur, zhat = predict(model, cur)))
}

# saveRDS(model.full, paste0(parent,"GAM.rds"))
# model.full <- readRDS(paste0(parent,"GAM.rds"))
# 
# preds <- cbind(df, zhat=model.full$fitted.values)


saveRDS(preds, "projection.surfaces.rds")
preds <- readRDS("projection.surfaces.rds")

preds$level_f <- factor(preds$level, levels = rev(sort(as.numeric(unique(preds$level)))))

ggplot(preds, 
       aes(x = y, 
           y = -x, 
           fill = plogis(zhat + 0.001))) +
  geom_raster() +
  scale_fill_viridis_c(lim = c(0.001,0.1), 
                       transform = "log10",
                       labels = scales::label_number(),
                       oob = scales::squish) +
  facet_grid(level_f ~ population) +
  labs(x = "x-coordinate",
       y = "y-coordinate",
       fill = "Probability of\nexpression") +
  theme_minimal() +
  theme(aspect.ratio = diff(range(preds$x)) / diff(range(preds$y)),
        panel.background = element_rect(fill = "#000000"),
        panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.title = element_blank())

ggsave("MSN.smooths.prob.pdf", width = 12, height = 6)




ggplot(subset(preds, level_f %in% c("600","900","1200")), 
       aes(x = y, 
           y = -x, 
           fill = plogis(zhat + 0.001))) +
  geom_raster() +
  scale_fill_viridis_c(lim = c(0.001,0.1), 
                       transform = "log10",
                       labels = scales::label_number(),
                       oob = scales::squish) +
  facet_grid(level_f ~ population) +
  labs(x = "x-coordinate",
       y = "y-coordinate",
       fill = "Probability of\nexpression") +
  theme_minimal() +
  theme(aspect.ratio = diff(range(preds$x)) / diff(range(preds$y)),
        panel.background = element_rect(fill = "#000000"),
        panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.title = element_blank())




MSN.preds <- preds[,-c(3,7)]
MSN.wide <- tidyr::spread(MSN.preds, population, zhat)

inv.logit <- function(x) exp(x)/(1+exp(x))

MSN.pca <- prcomp( inv.logit(MSN.wide[,-c(1:3)]), center = T, scale. = F)
screeplot(MSN.pca)

MSN.pca.comb.wide <- cbind(MSN.wide[,1:3], MSN.pca$x[,1:3])
MSN.pca.comb.long <- tidyr::gather(MSN.pca.comb.wide, "component", "score", 4:ncol(MSN.pca.comb.wide))

loadings <- as.data.frame(MSN.pca$rotation)
loadings <- cbind(subtype = rownames(loadings), loadings)
loadings <- tidyr::gather(loadings, "component", "loading", 2:ncol(loadings))

ggplot(MSN.pca.comb.long,
       aes(y = -x,
           x = y,
           fill = score)) +
  geom_tile() +
  colorspace::scale_fill_continuous_diverging() +
  facet_grid(level ~ component)

ggplot(subset(loadings, component %in% c("PC1","PC2","PC3"))) +
  geom_vline(xintercept = 0) +
  geom_point(aes(y = subtype,
                 x = loading,
                 color = loading)) +
  colorspace::scale_color_continuous_diverging(palette = "Berlin") +
  facet_grid(. ~ component)


VTA.preds <- readRDS("../VTA_Striatal_Projections/preds.combined.rds")[,-7]
VTA.preds$int <- as.factor( interaction(VTA.preds$Line, VTA.preds$condition) )
VTA.preds <- VTA.preds[,-c(1,5)]
VTA.wide <- tidyr::spread(VTA.preds, int, zhat)
VTA.wide <- merge(VTA.wide, MSN.wide, by=c("x","y","level"))
VTA.cor <- cor(VTA.wide[,4:15],VTA.wide[,16:ncol(VTA.wide)])

VTA.svd <- svd(VTA.cor)
VTA.cor <- VTA.cor[order( VTA.svd$u[,1], decreasing = F),]
VTA.cor <- VTA.cor[,order( VTA.svd$v[,1], decreasing = T)]


mean(abs(atanh(SNc.cor)))

null.clusts <- pbmcapply::pbmclapply(1:2000, function(i) {
  VTA.preds <- readRDS(paste0("../VTA_Striatal_Projections/nulls/projection.surfaces.null",i,".rds"))[,-c(6,7)]
  VTA.preds$int <- as.factor( interaction(VTA.preds$Line, VTA.preds$condition) )
  VTA.preds <- VTA.preds[,-c(1,4)]
  VTA.wide <- tidyr::spread(VTA.preds, int, zhat)
  VTA.wide <- merge(VTA.wide, MSN.wide, by=c("x","y","level"))
  mean(abs(atanh(cor(VTA.wide[,4:15],VTA.wide[,16:ncol(VTA.wide)]))))
}, mc.cores = 20)

mean(mean(abs(atanh(VTA.cor))) <= na.omit(unlist(null.clusts)))


# ord <- c("SOX.eYFP","CALB.eYFP","VGLUT.eYFP","CRHBP.eYFP","ALDH.eYFP","ANXA.eYFP",
#          "SOX.mCherry","CALB.mCherry","VGLUT.mCherry","CRHBP.mCherry","ALDH.mCherry","ANXA.mCherry")
# VTA.cor <- VTA.cor[rev(ord),]

# pca <- prcomp(VTA.wide[,4:ncol(VTA.wide)], center = T, scale = T, retx = F, rank. = 1)
# 
# VTA.cor <- VTA.cor[order( pca$rotation[,1][1:nrow(VTA.cor)], decreasing = T),]
# VTA.cor <- VTA.cor[,order( pca$rotation[,1][(nrow(VTA.cor)+1):nrow(pca$rotation)], decreasing = T)]


ggplot(data.frame(x = as.vector(col(VTA.cor)),
                  y = as.vector(row(VTA.cor)),
                  cor = as.vector(VTA.cor)),
       aes(x = x, y = y, fill = cor)) +
  geom_tile() +
  scale_fill_continuous_diverging(palette = "Blue-Red 3", lim = c(-1,1), mid = 0, rev = T) +
  scale_y_continuous(breaks = 1:nrow(VTA.cor), labels = rownames(VTA.cor)) +
  scale_x_continuous(breaks = 1:ncol(VTA.cor), labels = colnames(VTA.cor)) +
  labs(fill = "Pearson's r") +
  theme_minimal() +
  theme(axis.title = element_blank(),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        aspect.ratio = ncol(VTA.cor) / nrow(VTA.cor)) +
  coord_flip(expand = F)
  
ggsave("VTA.MSN.cor.SVD.pdf", height = 10, width = 10)


SNc.preds <- readRDS("../SNc_Striatal_Projections/preds.combined.rds")[,-7]
SNc.preds <- rbind(SNc.preds,
                   readRDS("../SNc_Striatal_Projections_AldhFlpo/projection.surfaces.rds")[,-c(6,7)])
SNc.preds$int <- as.factor( interaction(SNc.preds$Line, SNc.preds$condition) )
SNc.preds <- SNc.preds[,-c(1,5)]
SNc.wide <- tidyr::spread(SNc.preds, int, zhat)
SNc.wide <- merge(SNc.wide, MSN.wide, by=c("x","y","level"))
SNc.cor <- cor(SNc.wide[,4:15],SNc.wide[,16:ncol(SNc.wide)])

# ord <- c("Sox6.eYFP","Aldh1a1.eYFP","Anxa1.eYFP","Calb1.eYFP","Vglut2.eYFP","Sox6-AldhFlpo.eYFP",
#          "Sox6.mCherry","Aldh1a1.mCherry","Anxa1.mCherry","Calb1.mCherry","Vglut2.mCherry","Sox6-AldhFlpo.mCherry")
# SNc.cor <- SNc.cor[ord,]

ggplot(data.frame(x = colnames(SNc.cor)[as.vector(col(SNc.cor))],
                  y = as.vector(row(SNc.cor)),
                  cor = as.vector(SNc.cor)),
       aes(x = x, y = y, fill = cor)) +
  geom_tile() +
  scale_fill_continuous_diverging(palette = "Blue-Red 3", lim = c(-1,1), mid = 0, rev = T) +
  scale_y_continuous(breaks = 1:length(ord), labels = ord) +
  coord_cartesian(expand = F) +
  labs(fill = "Pearson's r") +
  theme_minimal() +
  theme(axis.title = element_blank(),
        axis.text.x = element_text(angle = 90, hjust = 1),
        aspect.ratio = nrow(SNc.cor) / ncol(SNc.cor))




SNc.svd <- svd(SNc.cor)
SNc.cor <- SNc.cor[order( SNc.svd$u[,1], decreasing = T),]
SNc.cor <- SNc.cor[,order( SNc.svd$v[,1], decreasing = T)]

ggplot(data.frame(x = as.vector(col(SNc.cor)),
                  y = as.vector(row(SNc.cor)),
                  cor = as.vector(SNc.cor)),
       aes(x = x, y = y, fill = cor)) +
  geom_tile() +
  scale_fill_continuous_diverging(palette = "Blue-Red 3", lim = c(-1,1), mid = 0, rev = T) +
  scale_y_continuous(breaks = 1:nrow(SNc.cor), labels = rownames(SNc.cor)) +
  scale_x_continuous(breaks = 1:ncol(SNc.cor), labels = colnames(SNc.cor)) +
  labs(fill = "Pearson's r") +
  theme_minimal() +
  theme(axis.title = element_blank(),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        aspect.ratio = ncol(SNc.cor) / nrow(SNc.cor)) +
  coord_flip(expand = F)

ggsave("SNc.MSN.cor.SVD.pdf", height = 10, width = 10)


SNc.cor.red <- SNc.cor[unique(which(abs(SNc.cor) >= 0.6, T)[,1]),]
SNc.cor.red <- SNc.cor.red[ord[ord %in% rownames(SNc.cor.red)],unique(which(abs(SNc.cor.red) >= 0.6, T)[,2])]

ggplot(data.frame(x = colnames(SNc.cor.red)[as.vector(col(SNc.cor.red))],
                  y = as.vector(row(SNc.cor.red)),
                  cor = as.vector(SNc.cor.red)),
       aes(x = x, y = y, fill = cor)) +
  geom_tile() +
  scale_fill_continuous_diverging(palette = "Blue-Red 3", lim = c(-1,1), mid = 0, rev = T) +
  scale_y_continuous(breaks = 1:nrow(SNc.cor.red), labels = rownames(SNc.cor.red)) +
  coord_cartesian(expand = F) +
  labs(fill = "Pearson's r") +
  theme_minimal() +
  theme(axis.title = element_blank(),
        axis.text.x = element_text(angle = 90, hjust = 1),
        aspect.ratio = nrow(SNc.cor.red) / ncol(SNc.cor.red))

ggsave("SNc.MSN.cor.red.pdf", height = 10, width = 10)

mean(abs(atanh(SNc.cor)))

null.clusts <- pbmcapply::pbmclapply(1:2000, function(i) {
  SNc.preds <- readRDS(paste0("../SNc_Striatal_Projections_AldhFlpo/nulls/projection.surfaces.null",i,".rds"))[,-c(6,7)]
  SNc.preds$int <- as.factor( interaction(SNc.preds$Line, SNc.preds$condition) )
  SNc.preds <- SNc.preds[,-c(1,4,6)]
  SNc.wide <- tidyr::spread(SNc.preds, int, zhat)
  SNc.wide <- merge(SNc.wide, MSN.wide, by=c("x","y","level"))
  mean(abs(atanh(cor(SNc.wide[,4:15],SNc.wide[,16:ncol(SNc.wide)]))))
}, mc.cores = 20)

mean(mean(abs(atanh(SNc.cor))) <= unlist(null.clusts))
