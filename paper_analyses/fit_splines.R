setwd(parent_dir)

######
# Start with combined (non-AldhFlpO)

df <- readRDS("OUTPUT/combined.projection.data.frame.rds")
df$inverted <- ifelse(df$inverted, "contralateral","ipsilateral")
df.wide <- tidyr::spread(df, inverted, z)
df.wide$contralateral[which(is.na(df.wide$contralateral))] <- df.wide$ipsilateral[which(is.na(df.wide$contralateral))]
colnames(df.wide)[8] <- "contralateral"

anovas <- list()
preds <- c()
for(ll in unique(df.wide$Line)) {
  print(ll)
  cur <- subset(df.wide, Line == ll)
  anovas[[ll]] <- list()
  cur$interaction <- interaction(cur$condition,cur$Injection)
  cur$mouse <- as.factor(cur$mouse)
  sp_fixed <- NULL
  
  if(ll == "Anxa1") {
    # Anxa seems to get caught in a search for the smoothing
    # parameters and goes in circles. This doesn't substantively
    # affect the fit. Here, we take the smoothing parameters
    # from an initial fit and use them in the final model.
    # This permits full convergence and facilitates inferences.
    model.init <- bam(contralateral ~ 0 + interaction +
                        s(x,y,level,by=interaction,bs="tp",k = 250) + 
                        s(mouse,bs="re") + 
                        s(condition,mouse,bs="re"),
                      data = subset(cur), 
                      discrete = T,
                      samfrac = 0.1, 
                      control = list(maxit = 50),
                      family = quasibinomial, 
                      method = "fREML")
    
    sp_fixed <- model.init$sp
  }
  
  model.full <- bam(contralateral ~ 0 + interaction +
                      s(x,y,level,by=interaction,bs="tp",k = 250) + 
                      s(mouse,bs="re") + 
                      s(condition,mouse,bs="re"),
                    data = subset(cur), 
                    discrete = T,
                    samfrac = 0.1,
                    sp = sp_fixed,
                    family = quasibinomial, 
                    method = "fREML")
  
  if(ll != "Crhbp") {
    cur.tmp <- cur
    cur.tmp$condition[cur.tmp$Injection == "VTA" & cur.tmp$condition == "eYFP"] <- "mCherry"
    cur.tmp$interaction <- interaction(cur.tmp$condition,cur.tmp$Injection)
    model.reduced <- bam(contralateral ~ 0 + interaction +
                           s(x,y,level,by=interaction,bs="tp",k = 250) + 
                           s(mouse,bs="re") + 
                           s(condition,mouse,bs="re"),
                         data = cur.tmp, 
                         discrete = T,
                         samfrac = 0.1,
                         family = quasibinomial, 
                         method = "fREML")
    
    anovas[[ll]]$VTA <- anova(model.reduced, model.full)
    
    cur.tmp <- cur
    cur.tmp$condition[cur.tmp$Injection == "SNc" & cur.tmp$condition == "eYFP"] <- "mCherry"
    cur.tmp$interaction <- interaction(cur.tmp$condition,cur.tmp$Injection)
    model.reduced <- bam(contralateral ~ 0 + interaction +
                           s(x,y,level,by=interaction,bs="tp",k = 250) + 
                           s(mouse,bs="re") + 
                           s(condition,mouse,bs="re"),
                         data = cur.tmp, 
                         discrete = T,
                         samfrac = 0.1,
                         family = quasibinomial, 
                         method = "fREML")
    
    anovas[[ll]]$SNc <- anova(model.reduced, model.full)
    
    cur.tmp <- cur
    cur.tmp$Injection[cur.tmp$Injection == "VTA" & cur.tmp$condition == "eYFP"] <- "SNc"
    cur.tmp$interaction <- interaction(cur.tmp$condition,cur.tmp$Injection)
    model.reduced <- bam(contralateral ~ 0 + interaction +
                           s(x,y,level,by=interaction,bs="tp",k = 250) + 
                           s(mouse,bs="re") + 
                           s(condition,mouse,bs="re"),
                         data = cur.tmp, 
                         discrete = T,
                         samfrac = 0.1,
                         family = quasibinomial, 
                         method = "fREML")
    
    anovas[[ll]]$eYFP <- anova(model.reduced, model.full)
  } else {
    cur.tmp <- cur
    model.reduced <- bam(contralateral ~ 1 +
                           s(x,y,level,bs="tp",k = 250) + 
                           s(mouse,bs="re"),
                         data = cur.tmp, 
                         discrete = T,
                         samfrac = 0.1,
                         family = quasibinomial, 
                         method = "fREML")
    
    anovas[[ll]]$VTA <- anova(model.reduced, model.full)
  }
  
  pred.X <- kit::funique(cur[,-c(3,8:9)])
  # pred.X <- kit::funique(cur[,-c(3,8)]) # for aldhflpo
  pred.X$mouse <- cur[1,"mouse"]
  preds.cur <- predict(model.full, newdata = pred.X, exclude = c("s(mouse)","s(condition,mouse)"), type = "link", discrete = F, se.fit = T)
  preds.cur <- cbind(pred.X, zhat=preds.cur$fit, se=preds.cur$se.fit)
  preds <- rbind(preds, preds.cur)
}

saveRDS(anovas, "OUTPUT/anova.output.combined.rds")
saveRDS(preds, "OUTPUT/projection.surfaces.combined.rds")
preds <- readRDS("OUTPUT/projection.surfaces.combined.rds")



##### BOOTSTRAPS #####

B <- 100

boot_results <- pbmcapply::pbmclapply(seq_len(B), function(b) {
  cat("Bootstrap", b, "\n")
  
  df.boot <- resample_mice(df.wide)
  preds <- fit_and_predict(df.boot)
  
  preds$.boot <- b
  preds
}, mc.cores = 50)
saveRDS(boot_results, "OUTPUT/bootstraps.rds")

# Load smooth surfaces from observed data
preds <- readRDS("OUTPUT/projection.surfaces.combined.rds")
combos <- expand.grid(unique(preds.combined$Injection),unique(preds.combined$Line))
combos <- combos[-which(combos$Var1 == "SNc" & combos$Var2 == "Crhbp"),]
preds.combined$interaction <- interaction(preds.combined$Injection, preds.combined$Line, preds.combined$condition)
preds.combined <- preds.combined[-c(4:6,8,9)]
preds.combined <- tidyr::spread(preds.combined, interaction, zhat)
obs.diff <- matrix(NA, nrow(preds.combined), nrow(combos))
for(ii in 1:nrow(combos)) {
  obs.diff[,ii] <- preds.combined[,paste0(combos[ii,1],".",combos[ii,2],".eYFP")] - 
    preds.combined[,paste0(combos[ii,1],".",combos[ii,2],".mCherry")]
}

# Load smooth surfaces from bootstraps
boot_results <- readRDS("bootstraps.rds")
diffs <- array(NA, dim = c(73895, 100, 11))
for(bb in seq_along(boot_results)) {
  print(bb)
  cur <- boot_results[[bb]]
  cur$interaction <- interaction(cur$Injection, cur$Line, cur$condition)
  cur <- cur[-c(1,2,5,8,10)]
  cur <- tidyr::spread(cur, interaction, zhat)
  for(ii in 1:nrow(combos)) {
    diffs[,bb,ii] <- cur[,paste0(combos[ii,1],".",combos[ii,2],".eYFP")] - 
      cur[,paste0(combos[ii,1],".",combos[ii,2],".mCherry")] -
      obs.diff[,ii]
  }
}

for(ii in 1:nrow(combos)) {
  boot_surface <- t(diffs[,,ii])
  sv <- svd(boot_surface, nu = 0)
  
  tol <- max(dim(boot_surface)) * .Machine$double.eps * sv$d[1]
  k   <- sum(sv$d > tol)
  Vk  <- sv$v[, 1:k]
  
  obs_L2_full  <- sum(obs.diff[,ii]^2)
  boot_L2_full <- rowSums(boot_surface^2)
  
  obs_L2_svd  <- sum((obs.diff[,ii] %*% Vk)^2)
  boot_L2_svd <- rowSums((boot_surface %*% Vk)^2)
  
  # PRINTS BOOTSTRAP P-VALUES FOR PROJECTION DOMINANCE
  print(
    data.frame(combos[ii,1],
      combos[ii,2],
      mean(boot_L2_full >= obs_L2_full),
      mean(boot_L2_svd >= obs_L2_svd))
  )
}

# LOAD OBSERVED DATA SMOOTHS FOR SNc vs. VTA
preds.combined <- readRDS("OUTPUT/preds.combined.full.striatum.rds")
preds.combined <- subset(preds.combined, condition == "eYFP" & Line != "Crhbp")
preds.combined$interaction <- interaction(preds.combined$Injection, preds.combined$Line)
lines <- unique(preds.combined$Line)
preds.combined <- preds.combined[-c(4:6,8,9)]
preds.combined <- tidyr::spread(preds.combined, interaction, zhat)
obs.diff <- matrix(NA, nrow(preds.combined), length(lines))
for(ii in 1:length(lines)) {
  obs.diff[,ii] <- preds.combined[,paste0("SNc.",lines[ii])] - preds.combined[,paste0("VTA.",lines[ii])]
}


# LOAD BOOTSTRAP SMOOTHS FOR SNc vs. VTA
boot_results <- readRDS("OUTPUT/bootstraps.rds")
diffs <- array(NA, dim = c(73895, 100, length(lines)))
for(bb in seq_along(boot_results)) {
  print(bb)
  cur <- subset(boot_results[[bb]], condition == "eYFP")
  cur$interaction <- interaction(cur$Injection, cur$Line)
  cur <- cur[-c(1,2,5,8,10)]
  cur <- tidyr::spread(cur, interaction, zhat)
  for(ii in 1:length(lines)) {
    diffs[,bb,ii] <- cur[,paste0("SNc.",lines[ii])] - cur[,paste0("VTA.",lines[ii])] - obs.diff[,ii]
  }
}

for(ii in 1:length(lines)) {
  boot_surface <- t(diffs[,,ii])
  sv <- svd(boot_surface, nu = 0)
  
  tol <- max(dim(boot_surface)) * .Machine$double.eps * sv$d[1]
  k   <- sum(sv$d > tol)
  Vk  <- sv$v[, 1:k]
  
  obs_L2_full  <- sum(obs.diff[,ii]^2)
  boot_L2_full <- rowSums(boot_surface^2)
  
  obs_L2_svd  <- sum((obs.diff[,ii] %*% Vk)^2)
  boot_L2_svd <- rowSums((boot_surface %*% Vk)^2)
  
  # PRINT SNc vs. VTA P-VALUES
  print(
    data.frame(line = lines[ii],
               full.p = mean(boot_L2_full >= obs_L2_full),
               svd.p = mean(boot_L2_svd >= obs_L2_svd))
  )
}


##### GENERATE NULL DISTR FOR CHANNELS ####
channel.nulls <- list()
for(ll in unique(df.wide$Line)) {
  cur <- subset(df.wide, Line == ll)
  cur$interaction <- interaction(cur$condition,cur$Injection)
  cur$mouse <- as.factor(cur$mouse)
  
  mice <- unique(cur$mouse)
  n_mice <- length(mice)
  all_perms <- expand.grid(replicate(n_mice, c(FALSE, TRUE), simplify = FALSE))
  colnames(all_perms) <- as.character(mice)
  
  perm_datasets <- lapply(seq_len(nrow(all_perms)), function(i) {
    apply_channel_perm(cur, as.list(all_perms[i, ]))
  })
  
  channel.nulls[[ll]] <- pbmcapply::pbmclapply(seq_along(perm_datasets), function(ii) {
    out <- list()
    cur <- perm_datasets[[ii]]
      
    sp_fixed <- NULL
    if(ll == "Anxa1") {
      # Anxa seems to get caught in a search for the smoothing
      # parameters and goes in circles. This doesn't substantively
      # affect the fit. Here, we take the smoothing parameters
      # from an initial fit and use them in the final model.
      # This permits full convergence and facilitates inferences.
      model.init <- bam(contralateral ~ 0 + interaction +
                          s(x,y,level,by=interaction,bs="tp",k = 250) + 
                          s(mouse,bs="re") + 
                          s(condition,mouse,bs="re"),
                        data = subset(cur), 
                        discrete = T,
                        samfrac = 0.1, 
                        control = list(maxit = 50),
                        family = quasibinomial, 
                        method = "fREML")
      
      sp_fixed <- model.init$sp
    }
    
    model.full <- bam(contralateral ~ 0 + interaction +
                        s(x,y,level,by=interaction,bs="tp",k = 250) + 
                        s(mouse,bs="re") + 
                        s(condition,mouse,bs="re"),
                      data = subset(cur), 
                      discrete = T,
                      samfrac = 0.1,
                      sp = sp_fixed,
                      family = quasibinomial, 
                      method = "fREML")
    
    if(ll != "Crhbp") {
      cur.tmp <- cur
      cur.tmp$condition[cur.tmp$Injection == "VTA" & cur.tmp$condition == "eYFP"] <- "mCherry"
      cur.tmp$interaction <- interaction(cur.tmp$condition,cur.tmp$Injection)
      model.reduced <- bam(contralateral ~ 0 + interaction +
                             s(x,y,level,by=interaction,bs="tp",k = 250) + 
                             s(mouse,bs="re") + 
                             s(condition,mouse,bs="re"),
                           data = cur.tmp, 
                           discrete = T,
                           samfrac = 0.1,
                           family = quasibinomial, 
                           method = "fREML")
      
      out$VTA <- anova(model.reduced, model.full)
      
      cur.tmp <- cur
      cur.tmp$condition[cur.tmp$Injection == "SNc" & cur.tmp$condition == "eYFP"] <- "mCherry"
      cur.tmp$interaction <- interaction(cur.tmp$condition,cur.tmp$Injection)
      model.reduced <- bam(contralateral ~ 0 + interaction +
                             s(x,y,level,by=interaction,bs="tp",k = 250) + 
                             s(mouse,bs="re") + 
                             s(condition,mouse,bs="re"),
                           data = cur.tmp, 
                           discrete = T,
                           samfrac = 0.1,
                           family = quasibinomial, 
                           method = "fREML")
      
      out$SNc <- anova(model.reduced, model.full)
    } else {
      cur.tmp <- cur
      model.reduced <- bam(contralateral ~ 1 +
                             s(x,y,level,bs="tp",k = 250) + 
                             s(mouse,bs="re"),
                           data = cur.tmp, 
                           discrete = T,
                           samfrac = 0.1,
                           family = quasibinomial, 
                           method = "fREML")
      
      out$VTA <- anova(model.reduced, model.full)
    }
    
    return(out)
  }, mc.cores = 50)
}
saveRDS(channel.nulls, "OUTPUT/nulls/channel_nulls.rds")


channel.nulls <- readRDS("OUTPUT/nulls/channel_nulls.rds")
df.channel.nulls <- c()
for(ii in names(channel.nulls)) {
  for(jj in seq_along(channel.nulls[[ii]])) {
    for(kk in names(channel.nulls[[ii]][[jj]])) {
      df.channel.nulls <- rbind(df.channel.nulls,
                                data.frame(genotype = ii,
                                           iter = jj,
                                           injection = kk,
                                           Fstat = channel.nulls[[ii]][[jj]][[kk]]$`F`[2]))
    }
  }
}

for(gg in unique(df.channel.nulls$genotype)) {
  cur <- subset(na.omit(df.channel.nulls), genotype == gg)
  for(inj in unique(cur$injection)) {
    print(paste(gg,inj))
    print(round(mean(anovas[[gg]][[inj]]$`F`[2] <= subset(cur, injection == inj)$Fstat),3))
  }
}





##### GENERATE NULL DISTR FOR INJECTIONS ####
injection.nulls <- list()
for(ll in unique(df.wide$Line)) {
  if(ll == "Crhbp") next
  
  cur <- subset(df.wide, Line == ll)
  cur$interaction <- interaction(cur$condition, cur$Injection)
  cur$mouse       <- as.factor(cur$mouse)
  
  # Between-mouse: preserve group sizes
  mice_SNc <- as.character(unique(cur$mouse[cur$Injection == "SNc"]))
  mice_VTA <- as.character(unique(cur$mouse[cur$Injection == "VTA"]))
  all_mice <- c(mice_SNc, mice_VTA)
  n_SNc    <- length(mice_SNc)
  
  # C(n_mice, n_SNc) permutations — first one is identity (original assignment)
  all_perms <- combn(length(all_mice), n_SNc, simplify = FALSE)
  
  # Reorder so identity permutation is first
  identity_idx <- which(sapply(all_perms, function(idx) 
    setequal(all_mice[idx], mice_SNc)))
  all_perms <- c(all_perms[identity_idx], all_perms[-identity_idx])
  
  perm_datasets <- lapply(all_perms, function(snc_idx) {
    apply_inj_perm(cur, snc_mice = all_mice[snc_idx])
  })
  
  # Verify identity permutation
  stopifnot(identical(
    perm_datasets[[1]]$Injection, 
    cur$Injection
  ))
  
  injection.nulls[[ll]] <- pbmcapply::pbmclapply(seq_along(perm_datasets), function(ii) {
      
      out  <- list()
      cur  <- perm_datasets[[ii]]
      
      sp_fixed <- NULL
      if(ll == "Anxa1") {
        model.init <- bam(
          contralateral ~ 0 + interaction +
            s(x, y, level, by = interaction, bs = "tp", k = 250) +
            s(mouse, bs = "re") +
            s(condition, mouse, bs = "re"),
          data     = cur,
          discrete = TRUE, samfrac = 0.1,
          control  = list(maxit = 50),
          family   = quasibinomial, method = "fREML"
        )
        sp_fixed <- model.init$sp
      }
      
      model.full <- bam(
        contralateral ~ 0 + interaction +
          s(x, y, level, by = interaction, bs = "tp", k = 250) +
          s(mouse, bs = "re") +
          s(condition, mouse, bs = "re"),
        data     = cur,
        discrete = TRUE, samfrac = 0.1,
        sp       = sp_fixed,
        family   = quasibinomial, method = "fREML"
      )
      
      # Reduced model: merge eYFP.SNc and eYFP.VTA
      cur.tmp <- cur
      cur.tmp$interaction_red <- as.character(cur.tmp$interaction)
      cur.tmp$interaction_red[cur.tmp$condition == "eYFP"] <- "eYFP.pooled"
      cur.tmp$interaction_red <- as.factor(cur.tmp$interaction_red)
      
      model.reduced <- bam(
        contralateral ~ 0 + interaction_red +
          s(x, y, level, by = interaction_red, bs = "tp", k = 250) +
          s(mouse, bs = "re") +
          s(condition, mouse, bs = "re"),
        data     = cur.tmp,
        discrete = TRUE, samfrac = 0.1,
        family   = quasibinomial, method = "fREML"
      )
      
      out$eYFP <- anova(model.reduced, model.full)
      
      return(out)
    }, mc.cores = 50)
}
saveRDS(injection.nulls, "OUTPUT/nulls/injection_nulls.rds")


injection.nulls <- readRDS("OUTPUT/nulls/injection_nulls.rds")
df.injection.nulls <- c()
for(ii in names(injection.nulls)) {
  for(jj in seq_along(injection.nulls[[ii]])) {
    df.injection.nulls <- rbind(df.injection.nulls,
                              data.frame(genotype = ii,
                                         iter = jj,
                                         injection = kk,
                                         Fstat = injection.nulls[[ii]][[jj]][[1]]$`F`[2]))
  }
}

for(gg in unique(df.injection.nulls$genotype)) {
  cur <- subset(na.omit(df.injection.nulls), genotype == gg)
    print(paste(gg))
    print(mean(anovas[[gg]][["eYFP"]]$`F`[2] <= subset(cur, injection == inj)$Fstat))
}


##### LOAD UNIONS ####

df.union <- readRDS("OUTPUT/combined.projection.union.data.frame.rds")
df.union$inverted <- ifelse(df.union$inverted, "contralateral","ipsilateral")
df.wide <- tidyr::spread(df.union, inverted, z)
df.wide$contralateral[which(is.na(df.wide$contralateral))] <- df.wide$ipsilateral[which(is.na(df.wide$contralateral))]

##### MODEL UNIONS #####
preds.u <- c()
for(ii in unique(df.wide$Injection)) {
  for(ll in unique(subset(df.wide, Injection == ii)$Line)) {
    print(ll)
    cur <- subset(df.wide, Line == ll & Injection == ii)
    cur$mouse <- as.factor(cur$mouse)
    model.union <- bam(contralateral ~ s(x,y,level,k=250,bs="tp") + s(mouse,bs="re"), 
                     data = cur, 
                     discrete = T,
                     nthreads = 20,
                     samfrac = 0.1,
                     family = quasibinomial,
                     method = "fREML")
    
    pred.X <- kit::funique(cur[,-c(3)])
    pred.X$mouse <- cur$mouse[1]
    preds.cur <- predict(model.union, newdata = pred.X, exclude = c("s(mouse)"), type = "link", discrete = F)
    preds.cur <- cbind(pred.X, zhat=preds.cur)
    preds.u <- rbind(preds.u, preds.cur)
  }
}

preds.u$union <- preds.u$zhat
preds.combined <- merge(kit::funique(preds[,-c(7,8)]), kit::funique(preds.u[,-c(3,7:10)]))
saveRDS(preds.combined, "OUTPUT/preds.combined.rds")







######
# AldhFlpO union

df.union <- readRDS("OUTPUT/aldhflpo.projection.union.data.frame.rds")

print(df.union$Line[1])
df.union$mouse <- as.factor(df.union$mouse)
model.union <- bam(z ~ s(x,y,level,k=250,bs="tp") + s(mouse,bs="re"), 
                   data = df.union, 
                   discrete = T,
                   nthreads = 20,
                   samfrac = 0.1,
                   family = quasibinomial,
                   method = "fREML")

pred.X <- kit::funique(df.union[,-c(4:5)])
pred.X$mouse <- df.union$mouse[1]
preds.cur <- predict(model.union, newdata = pred.X, exclude = c("s(mouse)"), type = "link", discrete = F)
preds.cur <- cbind(pred.X, zhat=preds.cur)
preds.u <- preds.cur

Aldh.preds <- readRDS("OUTPUT/aldhflpo.projection.data.frame.rds")
preds.u$union <- preds.u$zhat
preds.combined <- merge(kit::funique(Aldh.preds[,-c(7,8)]), kit::funique(preds.u[,-c(3,4,8:9)]))
saveRDS(preds.combined, "OUTPUT/aldhflpo.combined.rds")

