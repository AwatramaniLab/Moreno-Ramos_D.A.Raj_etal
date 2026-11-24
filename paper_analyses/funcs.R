# Pulls DA projection images for eYFP and mCherry
get_images <- function(parent, full_striatum = F, nc = 20) {
  df <- c()
  for(level in levels) {
    print(level)
    tmpdir <- paste0(parent,level,"/")
    if(length(dir(tmpdir)) > 0) {
      if(full_striatum) {
        masks <- dir("/projects/b1090/Users/vigotsky/Oscar/FULL_STRIATUM_ROI", pattern = paste0("_",level), full.names = T)
      } else {
        masks <- dir(level, pattern = "Mask", full.names = T)
        if(length(masks) == 0) next;
      }
      print(length(masks))
      mask <- masks[1]
      if(substr(mask, nchar(mask),nchar(mask)) == "f") {
        roi.img <- tiff::readTIFF(mask)
      } else {
        roi.img <- jpeg::readJPEG(mask)
      }
      if(length(dim(roi.img)) == 3) roi.img <- roi.img[,,1]
      roi <- resize(1*(roi.img > 0),factor)
      roi.coords <- which(roi > 0.5, arr.ind = T)
      roi.sel <- which(roi > 0.5)
      
      images <- dir(tmpdir, pattern = "tubeness")
      images <- images[which(!(images %in% masks))]
      
      dfs <- pbmcapply::pbmclapply(images, function(img) {
        if(grepl("inverted", img)) {
          cur <- strsplit(img," ")[[1]][4]
        } else {
          cur <- strsplit(img," ")[[1]][3]
        }
        mouse <- strsplit(cur, "_")[[1]][1]
        condition <- strsplit(sub("_warped","",cur, ignore.case=T), "_")[[1]][4]
        if(condition != "C0004.tif") {
          section.img <- tiff::readTIFF(paste0(tmpdir,img))
          if(length(dim(section.img)) == 3) section.img <- section.img[,,1]
          if(identical(dim(section.img) , dim(roi.img))) {
            section <- resize(1*(section.img > 0), factor)
            # if(mean(section) > 0.5)
            #   section <- 1 - section
            section.sel <- section[roi.sel]
            
            data.frame(x = roi.coords[,1] * orig_res * factor,
                       y = roi.coords[,2] * orig_res * factor,
                       z = section.sel,
                       inverted = grepl("inverted", img),
                       mouse = mouse,
                       condition = sub(".tif","",condition,ignore.case=T))
          } else {
            print(paste(level,img,"Dimensions do not match"))
          }
          
        }
      }, mc.cores = nc)
      
      dfs <- do.call(rbind.data.frame, dfs)
      dfs$mouse <- as.factor(dfs$mouse)
      dfs$condition <- as.factor(dfs$condition)
      dfs$level <- level
      df <- rbind(df, dfs)
    }
  }
  df
}

# Pulls DA projections for eYFP UNION mCherry
get_union_images <- function(parent, full_striatum = F, nc = 20) {
  df.union <- c()
  for(level in levels) {
    print(level)
    if(length(dir(level)) > 0) {
      tmpdir <- paste0(parent,level,"/")
      
      if(full_striatum) {
        masks <- dir("../FULL_STRIATUM_ROI", pattern = paste0("_",level), full.names = T)
      } else {
        masks <- dir(level, pattern = "Mask", full.names = T)
      }
      
      mask <- masks[1]
      if(substr(mask, nchar(mask),nchar(mask)) == "f") {
        roi.img <- tiff::readTIFF(mask)
      } else {
        roi.img <- jpeg::readJPEG(mask)
      }
      if(length(dim(roi.img)) == 3) roi.img <- roi.img[,,1]
      roi <- resize(1*(roi.img > 0),factor)
      rm(roi.img)
      
      roi.coords <- which(roi > 0.5, arr.ind = T)
      roi.sel <- which(roi > 0.5)
      
      images_yfp <- dir(level, pattern = "C0002")
      images_mcherry <- dir(level, pattern = "C0003")
      
      dfs <- pbmcapply::pbmclapply(1:length(images_mcherry), function(i) {
        if(any(substr(images_yfp,1,30) %in% substr(images_mcherry[i],1,30))) {
          j <- which(substr(images_yfp,1,30) == substr(images_mcherry[i],1,30))
          img <- images_mcherry[i]
          
          if(grepl("inverted", img)) {
            cur <- strsplit(img," ")[[1]][4]
          } else {
            cur <- strsplit(img," ")[[1]][3]
          }
          
          mouse <- strsplit(cur, "_")[[1]][1]
          
          yfp.img <- tiff::readTIFF(paste0(tmpdir,images_yfp[j]))
          mcherry.img <- tiff::readTIFF(paste0(tmpdir,images_mcherry[i]))
          # if(!identical(dim(yfp.img), dim(mcherry.img)))
          #   print(cur)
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
                     inverted = grepl("inverted", img),
                     mouse = mouse,
                     condition = "union")
        }
      } , mc.cores = nc)
      
      dfs <- do.call(rbind.data.frame, dfs)
      dfs$mouse <- as.factor(dfs$mouse)
      dfs$condition <- as.factor(dfs$condition)
      dfs$level <- level
      df.union <- rbind(df.union, dfs)
    }
  }
  
  df.union
}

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

sort.svd <- function(A, row.dec = F, col.dec = T) {
  A.svd <- svd(A)
  A <- A[order( A.svd$u[,1], decreasing = row.dec),]
  A <- A[,order( A.svd$v[,1], decreasing = row.dec)]
  return(A)
}

get.masks <- function(region, factor = 32, orig_res = 0.0645) {
  df <- c()
  parent <- paste0("/projects/b1090/Users/vigotsky/Oscar/",region,"_Striatal_Projections/")
  levels <- dir(parent, pattern = "0um")
  for(level in levels) {
    print(level)
    tmpdir <- paste0(parent,level,"/")
    if(length(dir(tmpdir)) > 0) {
      
      masks <- dir(paste0(parent,level), pattern = "Mask", full.names = T)
      print(length(masks))
      if(length(masks) == 0) next;
      
      mask <- masks[1]
      print(mask)
      if(substr(mask, nchar(mask),nchar(mask)) == "f") {
        roi.img <- tiff::readTIFF(mask)
      } else {
        roi.img <- jpeg::readJPEG(mask)
      }
      if(length(dim(roi.img)) == 3) roi.img <- roi.img[,,1]
      roi <- resize(1*(roi.img > 0),factor)
      roi.coords <- which(roi > 0.5, arr.ind = T)
      
      df <- rbind(df, 
                  data.frame(x = roi.coords[,1] * orig_res * factor,
                             y = roi.coords[,2] * orig_res * factor,
                             level = level))
    }
  }
  df
}

inv.logit <- function(x) exp(x)/(1+exp(x))

checkered_background <- function(x_range, y_range,
                                 cell_size = 20,
                                 aspect_ratio = 1,
                                 colors = c("white", "grey90")) {
  
  # Adjust x cell size to compensate for panel geometry
  # If aspect_ratio < 1, x is visually compressed so we need to widen x-cells
  x_cell <- cell_size * aspect_ratio
  y_cell <- cell_size
  
  checkerboard <- expand.grid(
    x = seq(floor(x_range[1] / x_cell) * x_cell,
            ceiling(x_range[2] / x_cell) * x_cell,
            by = x_cell),
    
    y = seq(floor(y_range[1] / y_cell) * y_cell,
            ceiling(y_range[2] / y_cell) * y_cell,
            by = y_cell)
  ) |>
    dplyr::mutate(
      fill = factor((floor(x / x_cell) + floor(y / y_cell)) %% 2)
    )
  
  list(
    geom_tile(
      data = checkerboard,
      aes(x = x, y = y, fill = fill),
      width = x_cell,
      height = y_cell,
      show.legend = FALSE
    ),
    
    scale_fill_manual(values = colors, breaks = NULL),
    ggnewscale::new_scale_fill()
  )
}

checkered_background_from_grid <- function(dgrid,
                                           colors = c("white", "grey90")) {
  
  # assume dgrid already has x, y
  # create integer indices based on sorted unique values
  x_vals <- sort(unique(dgrid$x))
  y_vals <- sort(unique(dgrid$y))
  
  checker <- dgrid |>
    mutate(
      ix = (match(x, x_vals) - 1) %/% 3,
      iy = (match(y, y_vals) - 1) %/% 3,
      fill = factor((ix + iy) %% 2)
    )
  
  list(
    geom_tile(
      data = checker,
      aes(x = x, y = y, fill = fill),
      inherit.aes = FALSE,
      show.legend = FALSE
    ),
    scale_fill_manual(values = colors, guide = "none"),
    ggnewscale::new_scale_fill()
  )
}


blur <- function(df, xcol, ycol, zcol, valuecol,
                 sigma, cutoff = 3) {
  
  x <- df[[xcol]]
  y <- df[[ycol]]
  z <- df[[zcol]]
  value <- df[[valuecol]]
  
  stopifnot(length(x) == length(y),
            length(y) == length(z),
            length(z) == length(value))
  
  coords <- cbind(x,y,z)
  
  radius <- cutoff * sigma
  nn <- dbscan::frNN(coords, eps = radius)
  
  n <- nrow(coords)
  out <- numeric(n)
  
  for (i in seq_len(n)) {
    idx <- nn$id[[i]]
    dist <- nn$dist[[i]]
    
    if (length(idx) == 0) {
      out[i] <- NA_real_
      next
    }
    
    w <- exp(-(dist^2) / (2 * sigma^2))
    out[i] <- sum(w * value[idx]) / sum(w)
  }
  
  cbind(df, zhat = out)
}

resample_mice <- function(df) {
  boot_ids <- df %>%
    distinct(Line, Injection, mouse) %>%
    group_by(Line, Injection) %>%
    reframe(
      mouse_orig = mouse,
      mouse = sample(mouse, size = length(mouse), replace = TRUE),
      draw = seq_along(mouse)
    ) %>%
    ungroup() %>%
    mutate(mouse_boot = paste0(mouse, "_", draw))
  
  boot_df <- boot_ids %>%
    left_join(df, by = c("Line", "Injection", "mouse" = "mouse"),
              relationship = "many-to-many") %>%
    mutate(mouse = mouse_boot) 
  
  boot_df
}


fit_and_predict <- function(df.wide, aldh = F) {
  preds <- list()
  
  for (ll in unique(df.wide$Line)) {
    print(ll)
    cur <- subset(df.wide, Line == ll)
    
    if ("Injection" %in% colnames(cur)) {
      cur$interaction <- interaction(cur$condition, cur$Injection)
      cur$mouse_boot <- as.factor(cur$mouse_boot)
      sp_fixed <- NULL
      
      if(ll == "Anxa1") {
        # Anxa seems to get caught in a search for the smoothing
        # parameters and goes in circles. This doesn't substantively
        # affect the fit. Here, we take the smoothing parameters
        # from an initial fit and use them in the final model.
        # This permits full convergence and facilitates inferences.
        model.init <- bam(contralateral ~ 0 + interaction +
                            s(x,y,level,by=interaction,bs="tp",k = 250) + 
                            s(mouse_boot,bs="re") + 
                            s(condition,mouse_boot,bs="re"),
                          data = subset(cur), 
                          discrete = T,
                          samfrac = 0.1, 
                          control = list(maxit = 50),
                          family = quasibinomial, 
                          method = "fREML")
        
        sp_fixed <- model.init$sp
      }
      
      model.full <- bam(
        contralateral ~ 0 + interaction +
          s(x, y, level, by = interaction, bs = "tp", k = 250) + 
          s(mouse_boot, bs = "re") + 
          s(condition, mouse_boot, bs = "re"),
        data = cur,
        discrete = TRUE,
        samfrac = 0.1,
        family = quasibinomial,
        sp = sp_fixed,
        method = "fREML"
      )
      
			if(aldh == F) {
      	pred.X <- kit::funique(cur[, -c(3:6,11:12)])
			} else {
        pred.X <- kit::funique(cur[, -c(3:6,11)]) # for aldhflpo
			}
      pred.X$mouse_boot <- as.factor(cur$mouse_boot[1])
      
      preds.cur <- predict(
        model.full,
        newdata = pred.X,
        exclude = c("s(mouse_boot)", "s(condition,mouse_boot)"),
        type = "link",
        discrete = FALSE
      )
      
      preds[[ll]] <- cbind(pred.X,
                           zhat = preds.cur)
    }
  }
  
  dplyr::bind_rows(preds)
}


apply_channel_perm <- function(df, swap_pattern) {
  df_perm <- df
  for (m in names(swap_pattern)) {
    if (swap_pattern[[m]]) {
      idx <- df$mouse == m
      df_perm$condition[idx] <- ifelse(
        df$condition[idx] == "eYFP", "mCherry", "eYFP"
      )
    }
  }
  df_perm$interaction <- interaction(df_perm$condition, df_perm$Injection)
  df_perm
}

apply_inj_perm <- function(df, snc_mice) {
  df_perm <- df
  df_perm$Injection <- ifelse(df$mouse %in% snc_mice, "SNc", "VTA")
  df_perm$interaction <- interaction(df_perm$condition, df_perm$Injection)
  df_perm
}

comembership_score <- function(a, b) {
  n <- length(a)
  
  a <- as.integer(factor(a))
  b <- as.integer(factor(b))
  
  tab <- table(a, b)
  size_a <- rowSums(tab)
  size_b <- colSums(tab)
  joint <- tab
  
  same_a_count <- size_a[a]
  same_b_count <- size_b[b]
  same_both_count <- joint[cbind(a, b)]
  
  agree_counts <- same_both_count + 
    (n - same_a_count - same_b_count + same_both_count)
  
  (agree_counts - 1) / (n - 1)
}


align_to_reference <- function(mat) {
  ref <- mat[,1]
  out <- mat
  clusts <- 1:length(unique(ref))
  
  for (j in 2:ncol(mat)) {
    x <- mat[,j]
    tab <- table(ref, x)
    perm <- clue::solve_LSAP(tab, maximum = TRUE)
    out[, j] <- plyr::mapvalues(x, perm, clusts)
  }
  
  return(out)
}


mean_color <- function(labels, rgb_cols) {
  tab <- table(factor(labels, levels = seq_len(nrow(rgb_cols))))
  p <- tab / sum(tab)
  
  col_vec <- as.numeric(p) %*% rgb_cols
  rgb(col_vec[1], col_vec[2], col_vec[3])
}

consensus_stats <- function(clusts, K = max(clusts)) {
  N <- nrow(clusts)
  M <- ncol(clusts)
  
  counts <- matrix(0, N, K)
  
  for (k in seq_len(K)) {
    counts[,k] <- rowSums(clusts == k)
  }
  
  probs <- counts / M
  consensus <- max.col(probs)
  
  data.frame(
    consensus = consensus,
    max_prob = probs[cbind(seq_len(N), consensus)],
    naive = clusts[,1],
    naive_prob = probs[cbind(seq_len(N), clusts[,1])],
    entropy = -rowSums(probs * log(probs + 1e-16)) / log(K)
  )
}

jaccard_pair <- function(a, b) {
  mean(sapply(unique(a), function(cl_id) {
    A <- which(a == cl_id)
    B <- which(b == cl_id)
    length(intersect(A, B)) / length(union(A, B))
  }))
}
