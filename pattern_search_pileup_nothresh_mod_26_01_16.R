#script for taking list of bams, returning list of pileups
#load dependencies
library(Rsamtools)
pattern_search_pileup_nothresh_mod_26_01_16 <- function(searchterm) {
  files <- list.files(pattern = searchterm)
  #set parameters for pileups
  plup_param <- PileupParam(max_depth=10000000, min_base_quality=25, min_mapq=5,
			    min_nucleotide_depth=10, min_minor_allele_depth=1,
			    distinguish_strands=FALSE, 
			    distinguish_nucleotides=TRUE, ignore_query_Ns=TRUE,
			    include_deletions=TRUE, include_insertions=TRUE)
  #no scanBamparams entered as defaults are fine
  pileups <- lapply(files, pileup, pileupParam = plup_param)
  names(pileups) <- list.files(pattern = searchterm)
  pileups
  }