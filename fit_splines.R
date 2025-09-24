library(mgcv)
library(Matrix)
library(OpenImageR)
library(imager)
library(gratia)
library(patchwork)
library(ggplot2)
library(colorspace)

source("funcs.R")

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
        cur <- strsplit(img," ")[[1]][3]
        mouse <- strsplit(cur, "_")[[1]][1]
        condition <- strsplit(sub("_warped","",cur, ignore.case=T), "_")[[1]][4]
        if(condition != "C0004.tif") {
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
                     mouse = mouse,
                     condition = sub(".tif","",condition,ignore.case=T))
          
        }
      }, mc.cores = 20)
      
      dfs <- do.call(rbind.data.frame, dfs)
      dfs$mouse <- as.factor(dfs$mouse)
      dfs$condition <- as.factor(dfs$condition)
      dfs$level <- level
      df <- rbind(df, dfs)
    }
  }
  df
}

orig_res <- 0.0645 # µm / px
factor <- 32
region <- "SNc"
parent <- paste0("./",region,"_Striatal_Projections_AldhFlpo/")
dfAldh <- readRDS(paste0(parent,"projection.data.frame.rds"))

parent <- paste0("./",region,"_Striatal_Projections/")
setwd(parent)
levels <- dir(parent, pattern = "*um")

df <- get_images(parent)
df$dummy <- 1
if(file.exists(paste0(parent,"IDs_Genotypes.xlsx"))) {
  ids <- rio::import(paste0(parent,"IDs_Genotypes.xlsx"))
  ids <- rbind(ids,
               data.frame(ID = unique(dfAldh$mouse),
                         Line = "Sox6-AldhFlpo"))
} else {
  ids <- data.frame(ID = unique(df$mouse),
                    Line = "Aldh1a1")
}

df <- merge(df, ids, by.x="mouse", by.y="ID")
df$Line <- as.factor(df$Line)
df$level <- as.numeric( gsub("um","",df$level) )
df$condition <- as.factor(ifelse(df$condition == "C0002","eYFP","mCherry"))

#ggplot(df, aes(x = y, y=-x, fill=z)) + geom_raster() + facet_grid(condition + level ~ mouse)

saveRDS(df, paste0(parent,"projection.data.frame.rds"))
df <- readRDS(paste0(parent,"projection.data.frame.rds"))

#ggplot(subset(df, level == -1800), aes(x = y, y = -x, fill = z)) + geom_raster() + facet_grid(mouse ~ condition) + theme(aspect.ratio = 2) + scale_fill_continuous(lim = c(0,0.5))


df <- rbind(df,dfAldh)


if(length(unique(df$Line)) > 1) {
  model.full <- bam(z ~ 0 + interaction(Line,condition) +
                      s(x,y,level,by=interaction(Line,condition),k=100) + 
                      s(mouse,bs="re",by=dummy) +
                      s(condition,mouse,bs="re",by=dummy), 
                    data = df, 
                    discrete = T,
                    control = list(maxit = 1e3),
                    nthreads = 20,
                    samfrac = 0.1,
                    family = quasibinomial, 
                    method = "fREML")
  
  saveRDS(model.full, paste0(parent,"GAM.rds"))
  model.full <- readRDS(paste0(parent,"GAM.rds"))
  
  pred.X <- unique(df[,-c(1,4)])
  mice <- aggregate(ID ~ Line, subset(ids, ID %in% unique(df$mouse)), function(x) x[1])
  pred.X <- merge(pred.X, mice, by="Line")
  pred.X$dummy <- 0
  colnames(pred.X)[7] <- "mouse"
  pred.X2 <- model.frame(~ interaction(Line, condition) + Line + x + y + level + mouse + dummy + condition, pred.X)
  pred.X2$z <- 0
  #pred.X2 <- pred.X2[colnames(model.full$model)]
  
  preds <- predict(model.full, newdata = pred.X2, type = "link", newdata.guaranteed = T)
  preds <- cbind(pred.X, zhat=preds)
} else {
  model.full <- bam(z ~ 0 + condition +
                      s(x,y,level,by=condition,k=100) + 
                      s(mouse,bs="re",by=dummy) +
                      s(condition,mouse,bs="re",by=dummy), 
                    data = df, 
                    discrete = T,
                    nthreads = 20,
                    samfrac = 0.1,
                    family = quasibinomial, 
                    method = "fREML")
  
  saveRDS(model.full, paste0(parent,"GAM.",region,".rds"))
  model.full <- readRDS(paste0(parent,"GAM.",region,".rds"))
  
  pred.X <- unique(df[,-c(1,4)])
  mice <- aggregate(ID ~ Line, subset(ids, ID %in% unique(df$mouse)), function(x) x[1])
  pred.X <- merge(pred.X, mice, by="Line")
  pred.X$dummy <- 0
  colnames(pred.X)[7] <- "mouse"
  
  preds <- predict(model.full, newdata = pred.X, type = "link")
  preds <- cbind(pred.X, zhat=preds)
}

saveRDS(preds, "projection.surfaces.combined.rds")
preds <- readRDS("projection.surfaces.rds")

##### GENERATE NULL DISTR ####
calculate_nulls()

##### LOAD UNIONS FOR PLOTTING ####
df.union <- readRDS(paste0(parent,"projection.union.data.frame.rds"))

##### MODEL UNIONS #####
if(length(unique(df$Line)) > 1) {
  model.union <- bam(z ~ 0 + Line +
                       s(x,y,level,by=Line,k=100,bs="tp") + 
                       s(mouse,bs="re",by=dummy), 
                     data = df.union, 
                     discrete = T,
                     nthreads = 20,
                     samfrac = 0.1,
                     family = quasibinomial,
                     method = "fREML")
  
  saveRDS(model.union, "GAM.union.rds")
  model.union <- readRDS("GAM.union.rds")
  
  pred.u.X <- unique(df.union[,-c(1,4)])
  mice <- aggregate(ID ~ Line, subset(ids, ID %in% unique(df.union$mouse)), function(x) x[1])
  pred.u.X <- merge(pred.u.X, mice, by="Line")
  pred.u.X$dummy <- 0
  colnames(pred.u.X)[7] <- "mouse"
  
  preds.u <- predict(model.union, newdata = pred.u.X, type = "link")
  preds.u <- cbind(pred.u.X, union=preds.u)
} else {
  model.union <- bam(z ~ 0 + 
                      s(x,y,level,k=100) + 
                      s(mouse,bs="re",by=dummy), 
                    data = df.union, 
                    discrete = T,
                    nthreads = 20,
                    samfrac = 0.1,
                    family = quasibinomial, 
                    method = "fREML")
  
  saveRDS(model.union, "GAM.union.rds")
  model.union <- readRDS("GAM.union.rds")
  
  pred.u.X <- unique(df.union[,-c(1,4)])
  mice <- aggregate(ID ~ Line, subset(ids, ID %in% unique(df.union$mouse)), function(x) x[1])
  pred.u.X <- merge(pred.u.X, mice, by="Line")
  pred.u.X$dummy <- 0
  colnames(pred.u.X)[7] <- "mouse"
  
  preds.u <- predict(model.union, newdata = pred.u.X, type = "link")
  preds.u <- cbind(pred.u.X, union=preds.u)
}

saveRDS(preds.u, "projection.surfaces.union.rds")
preds.u <- readRDS("projection.surfaces.union.rds")

preds.combined <- merge(preds, preds.u[,-4])
preds.combined[,c("dummy","mouse","z")] <- NULL
saveRDS(preds.combined, "preds.combined.rds")



