#Script for getting rand scores using randomised clade groups

source('~/Documents/Computing/R/R_scripts/Phylogeny/group_finder.R')


rand_mat_maker = function(matrx, groups=NULL){
  outvec = vector(length=length(matrx[1,])) #i.e. zero matrix 4441 high and sample size wide
  outvec <- apply(matrx, MARGIN=2, group_finder, group=groups) 
  outvec
  }