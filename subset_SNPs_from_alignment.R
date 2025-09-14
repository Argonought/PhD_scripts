#!/usr/bin/Rscript
#Script to identify SNPs present that characterise groups of sequences in an
#alignment. Need spreadsheet listing sequence names as groups, alignment file
library(seqinr)
subset_SNPs <- function(align, grps, ){
  aln <- read.alignment(align, fasta)
}

#Get ambiguity codes:
amb()[5:16]

#Convert alignment to matrix
alnmat <- as.matrix.alignment(aln)

#Polymorphic sites
length(unique(site))>1