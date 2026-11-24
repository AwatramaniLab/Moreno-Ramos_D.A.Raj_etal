library(mgcv)
library(Matrix)
library(OpenImageR)
library(imager)
library(patchwork)
library(ggplot2)
library(colorspace)
library(tidyr)
library(kit)
library(dplyr)

parent_dir <- "/projects/b1090/Users/vigotsky/Oscar_clean/"
setwd(parent_dir)
source("code/funcs.R")

##########
# STEP 1
# Pull DA projections
# This keeps eYFP and mCherry separate
source("code/pull_DA_proj_separate.R")

##########
# STEP 2
# Pull DA unions
# Used for transparency in spline plots
source("code/pull_DA_proj_unions.R")

##########
# STEP 3
# Fit splines
# Also calculates P-values
source("code/fit_splines.R")

##########
# STEP 4
# Cluster striatum
source("code/clustering.R")

