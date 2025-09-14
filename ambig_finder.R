#!/usr/bin/Rscript
#Script to print columns which contain IUPAC ambiguous bases
#For use with apply on alignments
library(seqinr)
amb <- amb()[5:16]
ambig_finder <- function(site){
  a <- as.vector(site)
  (length(unique(amb %in% a))) == 2
}

#Seb Qs
#how to do output - list position in matrix, and also return row names with value
#search using character vector - 
#
#
#
#