parent <- paste0("./",region,"_Striatal_Projections/")
setwd(parent)
preds.combined <- readRDS("preds.combined.rds")
preds.wide <- tidyr::spread(preds.combined, condition, zhat)
preds.wide$diff <- preds.wide$eYFP - preds.wide$mCherry
preds.wide$level_f <- factor(preds.wide$level, levels = rev(sort(as.numeric(unique(preds.wide$level)))))
if(region == "VTA") {
  preds.wide$Line_f <- factor(preds.wide$Line,
                              levels = c("CRHBP","SOX","CALB","VGLUT","ALDH","ANXA"),
                              labels = c("Crhbp","Sox6","Calb1","Vglut2","Aldh1A1","Anxa1"))
} else if(region == "SNc") {
  preds.wide$Line_f <- factor(preds.wide$Line,
                              levels = c("Sox6","Aldh1a1","Anxa1","Calb1","Vglut2"),
                              labels = c("Sox6","Aldh1A1","Anxa1","Calb1","Vglut2"))
}

ggplot(preds.wide, 
       aes(x = y, y = -x, 
           fill = exp(diff), 
           alpha = plogis(union))) +
  geom_raster() +
  scale_fill_continuous_diverging("Blue-Red 2", 
                                  lim = c(1e-2,100), 
                                  rev = T, 
                                  transform = "log10", 
                                  labels = scales::label_number(),
                                  oob = scales::squish) +
  scale_alpha_continuous(lim = c(0,0.4)) +
  facet_grid(level_f ~ Line_f) +
  labs(x = "x-coordinate",
       y = "y-coordinate",
       fill = "Odds(eYFP) / Odds(mCherry)",
       alpha = "Probability of\ndopamine projection") +
  theme_minimal() +
  theme(aspect.ratio = diff(range(preds.wide$x)) / diff(range(preds.wide$y)),
        panel.background = element_rect(fill = "#000000"),
        panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.title = element_blank())

ggsave("SNc.Aldh.smooths.combined.tile_rast.pdf", width = 5, height = 10)

if(region == "VTA") {
  ggsave("VTA.smooths.pdf", width = 12, height = 6)
} else if(region == "SNc") {
  ggsave("SNc.smooths.combined.tile_rast.pdf", width = 12, height = 24)
}