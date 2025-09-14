#Script for getting rand scores using randomised clade groups

source('C:/Users/Luke/Documents/R/R_scripts/Phylogeny/group_finder.R')


rand_sampler = function(matrx, sampsize, groups=NULL){
  outmat = matrix(0,length(matrx[1,]), sampsize) #i.e. zero matrix 4441 high and sample size wide
  for (i in 1:length(outmat[1,])){
    clust <- sample(groups) #randomise location factor vector
    outmat[,i] <- apply(matrx, MARGIN=2, group_finder, group=clust) #fill matrix with adj.rand.values
  }
  outmat
  }