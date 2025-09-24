library(mgcv)
library(Matrix)
library(OpenImageR)
library(imager)
library(patchwork)
library(ggplot2)
library(colorspace)

source("funcs.R")

get_dims <- function(parent) {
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
      
      df <- rbind(df, data.frame(level = level,
                                 image = "mask",
                                 x = ncol(roi.img),
                                 y = nrow(roi.img)))
      
      images <- dir(level)
      images <- images[which(!(images %in% masks))]
      
      dfs <- pbmcapply::pbmclapply(images, function(img) {
        cur <- strsplit(img,"_")[[1]][2]
        
        section.img <- tiff::readTIFF(paste0(tmpdir,img))
        if(length(dim(section.img)) == 3)
          section.img <- section.img[,,1]
        
        data.frame(level = level,
                   image = img,
                   x = ncol(section.img),
                   y = nrow(section.img))
        
      }, mc.cores = 20)
      
      dfs <- do.call(rbind.data.frame, dfs)
      df <- rbind(df, dfs)
    }
  }
  df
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
        cur <- strsplit(img,"_")[[1]][2]
        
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
parent <- "./Corticostriatal_Projections/"
setwd(parent)
levels <- dir(parent, pattern = "*um")

df <- get_images(parent)
df$level <- as.numeric( gsub("um","",df$level) )

saveRDS(df, paste0(parent,"projection.data.frame.rds"))
df <- readRDS(paste0(parent,"projection.data.frame.rds"))

preds <- c()
pops <- unique(df[,c("population","level")])
for(i in 1:nrow(pops)) {
  pop <- pops[i,]
  print(pop)
  cur <- subset(df, population == pop$population & level == pop$level)
  if(all( range(cur$z) == c(0,0) )) {
    preds <- rbind(preds, cbind(cur, zhat = log(0)))
  } else {
    model <- gam(z ~ s(x,y,k=50),
                 data = cur, 
                 # discrete = T,
                 # nthreads = 20,
                 # samfrac = 0.1,
                 family = quasibinomial, 
                 method = "REML")
    
    preds <- rbind(preds, cbind(cur, zhat = predict(model, cur)))
  }
}

# saveRDS(model.full, paste0(parent,"GAM.rds"))
# model.full <- readRDS(paste0(parent,"GAM.rds"))
# 
# preds <- cbind(df, zhat=model.full$fitted.values)


saveRDS(preds, "projection.surfaces.sections.k50.rds")
preds <- readRDS("projection.surfaces.sections.k50.rds")

preds$level_f <- factor(preds$level, levels = rev(sort(as.numeric(unique(preds$level)))))

hist(plogis(preds$zhat))

ggplot(preds, 
       aes(x = y, 
           y = -x, 
           fill = plogis(zhat))) +
  geom_raster() +
  scale_fill_viridis_c(lim = c(0,1), 
                       #transform = "log10", 
                       labels = scales::label_number(),
                       oob = scales::squish) +
  facet_grid(level_f ~ population) +
  labs(x = "x-coordinate",
       y = "y-coordinate",
       fill = "Cell count") +
  theme_minimal() +
  theme(aspect.ratio = diff(range(preds$x)) / diff(range(preds$y)),
        panel.background = element_rect(fill = "#000000"),
        panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.title = element_blank())

ggsave("corticostriatal.smooths.k50.pdf", width = 40, height = 4)

cortico.preds <- preds[,-c(3,7)]
cortico.preds$zhat <- qlogis( (1000*plogis(cortico.preds$zhat)+0.5)/1001 )
cortico.wide <- tidyr::spread(cortico.preds, population, zhat)

SNc.preds <- readRDS("../SNc_Striatal_Projections/preds.combined.rds")[,-7]
SNc.preds <- rbind(SNc.preds,
                   readRDS("../SNc_Striatal_Projections_AldhFlpo/projection.surfaces.rds")[,-c(6,7)])
SNc.preds$int <- as.factor( interaction(SNc.preds$Line, SNc.preds$condition) )
SNc.preds <- SNc.preds[,-c(1,5)]
SNc.wide <- tidyr::spread(SNc.preds, int, zhat)
SNc.wide <- merge(SNc.wide, cortico.wide, by=c("x","y","level"))
SNc.cor <- cor(SNc.wide[,4:15],SNc.wide[,16:ncol(SNc.wide)],method="pearson")


###### CALCULATE P-VALUE ######
null.clusts <- pbmcapply::pbmclapply(1:2000, function(i) {
  SNc.preds <- readRDS(paste0("../SNc_Striatal_Projections_AldhFlpo/nulls/projection.surfaces.null",i,".rds"))[,-c(6,7)]
  SNc.preds$int <- as.factor( interaction(SNc.preds$Line, SNc.preds$condition) )
  SNc.preds <- SNc.preds[,-c(1,4,6)]
  SNc.wide <- tidyr::spread(SNc.preds, int, zhat)
  SNc.wide <- merge(SNc.wide, cortico.wide, by=c("x","y","level"))
  mean(abs(atanh(cor(SNc.wide[,4:15],SNc.wide[,16:ncol(SNc.wide)]))))
}, mc.cores = 20)

mean(mean(abs(atanh(SNc.cor))) <= unlist(null.clusts))



ord <- c("Sox6.eYFP","Aldh1a1.eYFP","Anxa1.eYFP","Calb1.eYFP","Vglut2.eYFP","Sox6-AldhFlpo.eYFP",
         "Sox6.mCherry","Aldh1a1.mCherry","Anxa1.mCherry","Calb1.mCherry","Vglut2.mCherry","Sox6-AldhFlpo.mCherry")
SNc.cor <- SNc.cor[ord,]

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

ggsave("SNc.corticostriatal.cor.pearson.pdf", width = 15, height = 5)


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

ggsave("SNc.corticostriatal.cor.pearson.red.pdf", height = 10, width = 10)

