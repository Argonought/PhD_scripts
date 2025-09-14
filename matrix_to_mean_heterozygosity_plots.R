#!/usr/bin/Rscript
#Script to take alignment in the form of matrix, calculate heterozygosity,
#then plot heterozygosity across genome
library(ggplot2)
source('~/Documents/Computing/R/R_scripts/het_from_vec.R')
source('~/Documents/Computing/R/R_scripts/slidemean.R')
matrix_to_het_plot = function(mat, window_size=100, step_size=50, dashes=FALSE){
  #dashes FALSE means that dashes in alignment don't count towards het score
  het_vec = apply(mat, MARGIN = 2, het_from_vec, dashremove=dashes)
  het_vecsmooth <- slidemean(het_vec, window_size, step_size)
  pos = seq(1,length(het_vec), step_size)
  dat_het = cbind(pos, het_vecsmooth)
  dat_het = data.frame(dat_het)
  #Plot SNP density
  window_size = window_size*2 #total window size for labelling axis
  p = ggplot(dat_het, aes(x=pos, y=het_vecsmooth))
  p = p + geom_line() +
    xlab(sprintf("Genome position, %dbp step size", step_size)) +
    ylab(sprintf("Mean heterozygosity per %dbp", window_size))
  p
}