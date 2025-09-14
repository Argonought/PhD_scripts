#!/usr/bin/Rscript
#Script to take alignment in the form of matrix, find polymorphic sites,
#then plot SNP density across genome
library(ggplot2)
source('~/Documents/Computing/R/R_scripts/Phylogeny/poly_finder.R')
source('~/Documents/Computing/R/R_scripts/slidemean.R')
matrix_to_SNP_plot = function(mat, window_size=100, step_size=50){
  polysites = apply(mat, MARGIN=2, poly_finder)
  polysite_vec = rep(0,length(polysites))
  x = names(which(polysites == T))
  x = as.numeric(x)
  polysite_vec[x] = 1
  polysite_vecsmooth <- slidemean(polysite_vec, window_size, step_size)
  pos = seq(1,length(polysites), step_size)
  dat_poly = cbind(pos, polysite_vecsmooth)
  dat_poly = data.frame(dat_poly)
  #Plot SNP density
  window_size = window_size*2 #total window size for labelling axis
  p = ggplot(dat_poly, aes(x=pos, y=polysite_vecsmooth))
  p = p + geom_line() + theme_bw(base_size=18) +
    xlab(sprintf("Genome position, %dbp step size", step_size)) +
    ylab(sprintf("Mean SNPs per %dbp", window_size))
  p
  #polysite_vecsmooth
}