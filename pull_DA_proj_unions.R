source("funcs.R")

orig_res <- 0.0645 # µm / px
factor <- 32
region <- "SNc"
parent <- paste0("./",region,"_Striatal_Projections/")

setwd(parent)
levels <- dir(parent, pattern = "*um")

df.union <- c()
for(level in levels) {
  print(level)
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
    rm(roi.img)
    
    roi.coords <- which(roi > 0.5, arr.ind = T)
    roi.sel <- which(roi > 0.5)
    
    images_yfp <- dir(level, pattern = "C0002")
    images_mcherry <- dir(level, pattern = "C0003")
    
    dfs <- pbmcapply::pbmclapply(1:length(images_yfp), function(i) {
      if(substr(images_yfp[i],1,30) == substr(images_mcherry[i],1,30)) {
        img <- images_mcherry[i]
        cur <- strsplit(img," ")[[1]][3]
        mouse <- strsplit(cur, "_")[[1]][1]
        
        yfp.img <- tiff::readTIFF(paste0(tmpdir,images_yfp[i]))
        mcherry.img <- tiff::readTIFF(paste0(tmpdir,images_mcherry[i]))
        if(length(dim(yfp.img)) == 3) yfp.img <- yfp.img[,,1]
        if(length(dim(mcherry.img)) == 3) mcherry.img <- mcherry.img[,,1]
        
        yfp.img <- 1*(yfp.img > 0)
        mcherry.img <- 1*(mcherry.img > 0)
        
        section.img <- yfp.img | mcherry.img
        rm(yfp.img, mcherry.img)
        
        section <- resize(section.img, factor)
        rm(section.img)
        
        section.sel <- section[roi.sel]
        
        data.frame(x = roi.coords[,1] * orig_res * factor,
                   y = roi.coords[,2] * orig_res * factor,
                   z = section.sel,
                   mouse = mouse,
                   condition = "union")
      }
    }, mc.cores = 20)
    
    dfs <- do.call(rbind.data.frame, dfs)
    dfs$mouse <- as.factor(dfs$mouse)
    dfs$condition <- as.factor(dfs$condition)
    dfs$level <- level
    df.union <- rbind(df.union, dfs)
  }
}

df.union$dummy <- 1
df.union <- merge(df.union, ids, by.x="mouse", by.y="ID")
df.union$Line <- as.factor(df.union$Line)
df.union$level <- as.numeric( gsub("um","",df.union$level) )

saveRDS(df.union, paste0(parent,"projection.union.data.frame.rds"))