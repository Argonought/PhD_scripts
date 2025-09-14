#!/usr/bin/Rscript
#Script to store sites which have Rand values over threshold in a matrix
library(seqinr)
library(pdfCluster)
rand_storer = function(fil, group=NULL, thresh=0){
  g = as.factor(group)
  #mat = read.alignment(fil, "fasta") # uncomment to make it read from file
  #mat = as.matrix.alignment(mat)
  mat = fil #If making read from file, comment this line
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
  out
}