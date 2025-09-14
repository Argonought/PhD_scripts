#!/usr/bin/Rscript
#Script to find sites at which pre-selected groups have a SNP which differs
#From other provided groups
library(seqinr)
library(pdfCluster)
group_finder <- function(site, group=FALSE){
  if (group[1]==FALSE){
    stop("Must specify groups with factor vector")
  }
  if (length(site) != length(group)){
    stop("Factor vector and site length different sizes - rectify")
  }
  g = as.factor(group)
  s = as.vector(site)
  #Calculate adjusted rand index
  r = adj.rand.index(g,s)
  #Store positive parts of alignment
  #if (storepos == TRUE && r > 0){
  #  array[,i] = s
  r
  }

#Check all groups are similar enough to continue
#Block to add heterozygosity threshold within groups if needed
#for (i in 1:length(levels(g))){
#  n <- (s[which(g==(levels(g)[i]))])
#  if (het_from_vec(n) > ingrouplim){
#    stop #NEED TO CHECK THIS STOPS ENTIRE SCRIPT
#  }
#}
#Generate vector containing number of different bases in each level of group
#  for (i in 1:length(levels(g))){
#    n[i] <- length(unique(s[which(g==(levels(g)[i]))]))
#  }
  #Move on if within groups is too heterozygous
#  if (all(n<ingrouplim)==FALSE){
#    stop
#  }

#to loop across array
#for (i in 1:length(alnmat2[1,])){
#  n[i] = (adj.rand.index(classes, (alnmat2[,i])))
#}