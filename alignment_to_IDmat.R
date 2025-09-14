#Script to take alignment file and return an identity matrix
library(seqinr)
aln_to_IDmat2 <- function(aln, format = "fasta", name="PLACEHOLDER"){
  if (any(format %in% c("fasta",
                        "mase",
                        "clustal",
                        "phylip",
                        "msf")) == F){
    stop("Format should be fasta, mase, clustal, phylip, or msf")
  }
  a <- read.alignment(aln, format)
  if (grepl("\\r", a[[3]][[1]]) == T){
    stop("'\r' present in alignment. Check alignment file and alter
         line end encoding")
  }
  a <- dist.alignment(a, matrix = "identity")
  #convert to %ID and save
  a <- (1 - a^2)*100
  a <- as.matrix(a)
  write.csv(a, paste0(name, ".csv"))
}