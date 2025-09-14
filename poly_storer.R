#!/usr/bin/Rscript
#Script to return polymorphic columns from a matrix alignment, output in csv
library(seqinr)
source('~/Documents/Computing/R/R_scripts/Phylogeny/poly_finder.R')
poly_storer <- function(alignmentfile, output, dash_remove = TRUE){
  #load alignment and format
  aln = read.alignment(alignmentfile, "fasta")
  aln = as.matrix(aln)
  poly_sites = apply(aln, MARGIN=2, poly_finder, dashremove=dash_remove)
  aln = aln[,which(poly_sites==T)]
  aln
  # forms = SECTION TO ADD SUMMARY LINE HERE
  #write.csv(aln, sprintf("%s_%s.csv", gsub("-","_", Sys.Date()), output))
}