######better script called amiRNAranking.r








#script to take amiRNA target sites, MCMV genome, and NGS pileup data of the MCMV genome
#script matches target sites to genome then place heterozygosity scores at that location
#into output. 
#load packages
library(seqinr)
#first need to read in inputs
ami_ranking_pileup <- function(targets,genome,pileup) {
  #read in arguments to allow manipulation
  #read in pileup
  d1 <- read.table(pileup, header = TRUE, sep = "", row.names = NULL)
  #add columns for totals of each base, total coverage, and unbiased heterozygosity estimate
  #see Tajima 1993 statistical analysis of DNA polymorphism for equation derivation
  d1$Atot <- d1$A + d1$a
  d1$Ttot <- d1$T + d1$t
  d1$Ctot <- d1$C + d1$c
  d1$Gtot <- d1$G + d1$g
  d1$totcov <- d1$Atot + d1$Ttot + d1$Ctot + d1$Gtot
  d1$heterozygosity <- d1$totcov*(1-((d1$Atot/d1$totcov)^2+(d1$Ttot/d1$totcov)^2+(d1$Ctot/d1$totcov)^2+(d1$Gtot/d1$totcov)^2))/(d1$totcov-1)
  #read fasta file containing target sequences. read.fasta from seqinr package
  sites <- read.fasta(file = targets, seqtype = "DNA", as.string = TRUE)
  #read in genome as one string (change if can't find string searching function)
  gen <- read.fasta(file = genome, seqtype = "DNA", as.string = TRUE)
  #calculate heterozygosity from pileup file

}