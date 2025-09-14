#install Rsamtools if necessary
#DEMO for use of pileup in R
source("http://bioconductor.org/biocLite.R")
biocLite("Rsamtools")
library("Rsamtools")

#check documentation for the pileup function of Rsamtools
??pileup

#change working directory to folder with BAM files
getwd()
list.files()
setwd("/home/participant/Documents/Computing/NGS_Data/FERA_data/Alignments")
#try to import bam file into R workspace
list.files()
#import the bamfile and the index, can import all of it as relatively small file and aligned to small genome (MCMV)
bf <- BamFile("B1_S1_mcmvadams_bowtiealign_sorted.bam", index = "B1_S1_mcmvadams_bowtiealign_sorted.bam.bai")
#Can set parameters for the pileup using Pileupparam
?PileupParam
#in this case set max depth high as we want to get an overview of genome coverage
pileupparams <- PileupParam(maxDepth = 250000L)
#now can perform pileup
??Pileup
#NOPE, need to have a function which tells pileupparams what to do. All I want is the number of reads covering each base, and what percentage match the reference
calcinfoluke <- function(x)
{info <- "seq" #seq is an array of 5 [four nucleotides and N] by the number of files (in this case one)
# by the position in the reference
}
#try using the example version as it seems to produce coverage
calcinfo <- 
  function(x)
  {
    ## information at each pile-up position
    info <- apply(x[["seq"]], 2, function(y) {
      y <- y[c("A", "C", "G", "T"),,drop=FALSE]
      y <- y + 1L                     # continuity
      cvg <- colSums(y)
      p <- y / cvg[col(y)]
      h <- -colSums(p * log(p))
      ifelse(cvg == 4L, NA, h)
    })
    list(seqnames=x[["seqnames"]], pos=x[["pos"]], info=info)
  }
res <- applyPileups(bf, param=pileupparams)
quickCountBam(bf)
