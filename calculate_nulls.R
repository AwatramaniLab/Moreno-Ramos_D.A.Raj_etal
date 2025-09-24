for(i in 1:2000) {
  print(i)
  cur <- df
  cur$Line <- NULL
  
  ids.null <- ids
  ids.null$Line <- sample(ids.null$Line)
  
  cur <- merge(cur, ids.null, by.x="mouse", by.y="ID")
  to_flip <- unique(cur$mouse)[sample(c(T,F),length(unique(cur$mouse)),replace = T)]
  for(flip in to_flip) {
    cur[which(cur$mouse == flip),"condition"] <- ifelse(
      cur[which(cur$mouse == flip),"condition"] == "mCherry",
      "eYFP",
      "mCherry")
  }
  
  cur$condition <- as.factor(cur$condition)
  cur$mouse <- as.factor(cur$mouse)
  cur$Line <- as.factor(cur$Line)
  
  model.full <- bam(z ~ 0 + interaction(Line,condition) +
                      s(x,y,level,by=interaction(Line,condition),k=100,bs="tp") + 
                      s(mouse,bs="re",by=dummy) +
                      s(condition,mouse,bs="re",by=dummy), 
                    data = cur, 
                    discrete = T,
                    nthreads = 20,
                    samfrac = 0.1,
                    family = quasibinomial, 
                    method = "fREML")
  
  saveRDS(model.full, paste0(parent,"./nulls/GAM.null",i,".rds"))
  # model.full <- readRDS(paste0(parent,"./nulls/GAM.null",i,".rds"))
  
  pred.X <- unique(cur[,-c(1,4)])
  mice <- aggregate(ID ~ Line, subset(ids.null, ID %in% unique(cur$mouse)), function(x) x[1])
  pred.X <- merge(pred.X, mice, by="Line")
  pred.X$dummy <- 0
  colnames(pred.X)[7] <- "mouse"
  pred.X$mouse <- as.factor(pred.X$mouse)
  
  preds <- predict(model.full, newdata = pred.X, type = "link")
  preds <- cbind(pred.X, zhat=preds)
  
  saveRDS(preds, paste0("./nulls/projection.surfaces.null",i,".rds"))
}
