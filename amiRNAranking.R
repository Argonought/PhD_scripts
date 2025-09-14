#!/usr/bin/Rscript
#script to extract the information on heterozygosity from target sites
#in order to design amiRNAs against the least variable regions of the MCMV genome
#INPUTS: csv - csv file containing either target sites or amiRNA
# ref - DNAString containing reference
# parsed_pileup - pileup created by samtools parsed by pileup2baseindel.pl script
library(Biostrings)
library(seqinr)
amiRNAranking <- function(csv,ref,parsed_pileup,output,targets = TRUE,
                          tier1 = c(3,4,5,6,9,12),tier2 = c(2,10,11,13,15,18),
                          tier3 = c(1,7,8,14,16,17,19,20,21),tier1_weight = 0.82,
                          tier2_weight = 0.36,tier3_weight = 0.07, boolean = TRUE,
                          tier1_thresh = 0.4,tier2_thresh = 0.4,tier3_thresh = 0.4){
 #check tiers are correct
  if (identical(as.integer(sort(c(tier1,tier2,tier3))),c(1:21)) == FALSE){
    stop("Specified tiers don't include all 21bp")
  }
  #Next turn the parsed pileup file into a data frame wiith position and heterozygosity
  d1 <- read.table(parsed_pileup, header = TRUE, sep = ",", row.names = NULL)
  #print(typeof(d1))
  #add for totals of each base
  d1$Atot <- d1$A + d1$a
  d1$Ttot <- d1$T + d1$t
  d1$Ctot <- d1$C + d1$c
  d1$Gtot <- d1$G + d1$g
  d1$totcov <- d1$Atot + d1$Ttot + d1$Ctot + d1$Gtot
  #Calculate heterozygosity using unbiased estimate (see Tajima 1993 for details)
  d1$Heterozygosity <- (d1$totcov*(1-((d1$Atot^2)/(d1$totcov^2) + (d1$Ttot^2)/(d1$totcov^2) + (d1$Ctot^2)/(d1$totcov^2) + (d1$Gtot^2)/(d1$totcov^2))))/(d1$totcov-1)
  #extract the heterozygosity scores into a numeric vector
  d1 <- d1$Heterozygosity
  
  #load target sequences directly into DNAString, removing NAs
  seq <- csv$sequence
  seq <- na.omit(seq)
  #Use gsub in case sequences are given in RNA form (e.g. PSAMs)
  seq <- gsub("U","T",seq,ignore.case = TRUE)
  seq <- DNAStringSet(seq)
  
  if (targets == TRUE) {
    #construct dictionary from amiRNA sequences to align to reference
    pdict <- PDict(seq)
    #Perform matching
    m <- matchPDict(pdict,ref)
  } else {
    #matching occurs literally so take revcom:
    seq <- reverseComplement(seq) 
    #construct dictionary from amiRNA sequences to align to reference
    #allow mismatches as amiRNA designers e.g. WMD3 can allow mismatches
    pdict <- PDict(seq, max.mismatch=3)
    #Perform matching
    m <- matchPDict(pdict,ref,max.mismatch=3)
  }
  #convert ByPos_MIndex to IRanges object, and remove repeat hits
  n <- unique(unlist(m))
  #extract sequence from reference (and convert to XStringViews object)
  n <- Views(ref,n)
  #create vector of alignment start bases to simplify following code
  n <- start(n)
  #create the matrix that will hold output
  p <- matrix(ncol = 26, nrow = length(n))
  #fill first column with the target sequences
  p[,1] <- unlist(strsplit(toString(n),", "))
  
  #start for loop to fill matrix row by row
  for (i in 1:length(n)){
    #fill rows of p using the heterozygosity values for each base from
    #start position of alignment to 20bp later (i.e. 21nt)
    p[i,c(2:22)] <- d1[n[i]+c(0:20)]
    #Next fill remaining columns with the mean variability of bases
    #grouped by their importance to viral resistance breaking - for tiers and rationale see Lin et al 2009
    #use numbers one less than that of tier as o(i) is first base of amiRNA target
    p[i,23] <- mean(d1[n[i]+(tier1-1)])
    p[i,24] <- mean(d1[n[i]+(tier2-1)])
    p[i,25] <- mean(d1[n[i]+(tier3-1)])
  }
  #convert to data frame
  p <- data.frame(p)
  #add colnames
  colnames(p) <- c("Target_start_site","One_Heterozygosity","Two_Heterozygosity",
                   "Three_Heterozygosity","Four_Heterozygosity","Five_Heterozygosity",
                   "Six_Heterozygosity","Seven_Heterozygosity","Eight_Heterozygosity",
                   "Nine_Heterozygosity","Ten_Heterozygosity","Eleven_Heterozygosity",
                   "Twelve_Heterozygosity","Thirteen_Heterozygosity",
                   "Fourteen_Heterozygosity","Fifteen_Heterozygosity",
                   "Sixteen_Heterozygosity","Seventeen_Heterozygosity",
                   "Eighteen_Heterozygosity","Nineteen_Heterozygosity",
                   "Twenty_Heterozygosity","Twenty_one_Heterozygosity",
                   paste("Tier_One_Heterozygosity (Tier 1:",toString(tier1),")"),
                   paste("Tier_Two_Heterozygosity (Tier 2:",toString(tier2),")"),
                   paste("Tier_Three_Heterozygosity (Tier 3:",toString(tier3),")"),
                   "amiRank")
  
  #convert columns to numeric
  for (i in 2:26){
    p[,i] <- as.numeric(as.character(p[,i]))
  }
  #calculate amiRank
  p$amiRank <- (p$Tier_One_Heterozygosity*(length(tier1)/21)*tier1_weight) +
    (p$Tier_Two_Heterozygosity*(length(tier2)/21)*tier2_weight) +
    (p$Tier_Three_Heterozygosity*(length(tier3)/21)*tier3_weight)
  if (boolean == TRUE){
    #calculate heterozygosity threshold percentiles specified from sample heterozygosity
    thresh <- quantile(d1,c((1-tier1_thresh),(1-tier2_thresh),(1-tier3_thresh)))
    q <- data.frame(matrix(NA,nrow=nrow(p),ncol=ncol(p)),stringsAsFactors=FALSE)
    colnames(q) <- colnames(p)
    colnames(q)[26] <- paste("amiRank (Boolean filter - tier 1:",tier1_thresh,", tier 2:",
                             tier2_thresh,", tier 3:",tier3_thresh,")")
    #use interlocking for loops to process each row of data frame, use less than
    #threshold as test (want lowest heterozygosity) and paste value if it works
    #If it fails put NAs in row and use this as filter for loops
    for (i in 1:(nrow(p))){
      for (j in 1:(length(tier1))){
        if (p[i,(tier1[j]+1)] < thresh[1]){
          q[i,(tier1[j]+1)] <- p[i,(tier1[j]+1)]
          #print(p[i,(tier1[j]+1)]) #here for testing code
        } else {
          q[i,] <- "FAIL"
          break
        }
      }
      if (q[i,(tier1[1]+1)] == "FAIL"){
        next
      }
      for (k in 1:(length(tier2))){
        if (p[i,(tier2[k]+1)] < thresh[2]){
          q[i,(tier2[k]+1)] <- p[i,(tier2[k]+1)]
        } else {
          q[i,] <- "FAIL"
          break
        }
      }
      if (q[i,(tier1[1]+1)] == "FAIL"){
        next
      }
      for (l in 1:(length(tier3))){
        if (p[i,(tier3[l]+1)] < thresh[3]){
          q[i,(tier3[l]+1)] <- p[i,(tier3[l]+1)]
        } else {
          q[i,] <- "FAIL"
          break
        }
      }
    }
    #add in target sequences then delete rows containing NA
    q[,c(1,23:26)] <- p[,c(1,23:26)]
    q <- q[which(q$One_Heterozygosity != "FAIL"),]
    #write out as tsv, quote option false means that colnames aren't in quotes  
    write.table(q, file=paste(output,Sys.Date(),".txt",sep="_"), sep="\t",
                quote = FALSE, row.names=FALSE)  
    } else {
      write.table(p, file=paste(output,Sys.Date(),".txt",sep="_"), sep="\t",
                  quote = FALSE, row.names=FALSE) 
    } 
}