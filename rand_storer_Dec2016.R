#!/usr/bin/Rscript
#Script to store sites which have Rand values over threshold in a matrix
#fil = file, ord=character vector with order to match group vector,
#group = character vector of geographic groups, 
#thresh = Rand threshold to store site in output, name=output name
library(seqinr)
library(pdfCluster)
rand_storer_Dec = function(fil, ord, name, group=NULL, thresh=0){
  g = as.factor(group)
  mat = read.alignment(fil, "fasta")
  mat = as.matrix.alignment(mat)
  mat = mat[match(ord, rownames(mat)),] # reorder matrix to make geographic groups
  out = matrix(0, dim(mat)[1], dim(mat)[2])
  for (i in 1:length(mat[1,])){
    s = as.vector(mat[,i])
    if (adj.rand.index(g,s) > thresh){
      out[,i] = mat[,i]
    }
  }
  colnames(out) <- colnames(mat)
  rownames(out) <- rownames(mat)
  out <- out[,which(out[1,] !=0)]
  write.csv(out, name)
}