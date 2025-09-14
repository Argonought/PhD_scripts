#!/usr/bin/Rscript
#Script to take vector and return heterozygosity (Tajima 1993 unbiased)
library(seqinr)
het_from_vec <- function(v, ambig=TRUE, dashremove=TRUE){
  ab = amb()
  v = tolower(v)
  v = as.vector(v)
  if (ambig != TRUE){
    #remove ambiguous bases from calculation
    v = v[which(v %in% (ab[5:16]))]
  }
  if (dashremove == TRUE){
    #remove dashes from calculation - good in alignments with no indels
    remove <- "-"
    v <- v[! v %in% remove]
  }
  #count number of each base then calculate heterozygosity
  cov = length(v)
  v = table(v)
  v = as.vector(v)
  vrel = v/cov
  het = (cov*(1-sum(vrel^2)))/(cov-1)
  het
}