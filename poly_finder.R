#!/usr/bin/Rscript
#Script to print columns which are polymorphic
library(seqinr)
poly_finder <- function(site, dashremove = TRUE){
  a <- as.vector(site)
  if (dashremove == TRUE){
#Now need to remove - (Use in alignments where - means edge of genome not insertion)
    remove <- "-"
    a <- a[! a %in% remove]
  }
  (length(unique(a))) > 1 # update to report number
}

#Seb Qs
#how to do output - list position in matrix, and also return row names with value
#search using character vector - 
#why 
#
#
#