#script with bits and bobs from biostrings
library(Biostrings)
library(seqinr)
#load csv with suggested amiRNA targets (for example)
seq <- csv$sequence
#then name each of the sequences
names(seq) <- csv$id
#remove NAs (omit lines):
seq <- na.omit(seq)
#turn to DNAString
WMD <- DNAStringSet(seq)
#However alignment is literal (not revcom), so turn amiRNAs into revcom
WMD <- reverseComplement(WMD)
#turn DNAStringSet into dictionary so it can be aligned to a sequence
pdict <- PDict(WMD)
#can also specify number of mismatches allowed at this point:
pdict <- PDict(WMD, max.mismatch=3)

#Now need to prepare reference sequence for alignment
#read from fasta (needs to be DNAStringSet I THINK not DNAString to use function)
MCMV <- readDNAStringSet("/home/luke/Documents/PhD/Viral_Sequences/MCMV/MCMVsichauanJQ982470.1.fasta","fasta")
#However need to align to DNAString not DNAStringSet, so extract as so:
MCMV <- MCMV[[1]]

ls()#Now can perform the alignment:
m <- matchPDict(pdict,a,max.mismatch=3)
#This m is a ByPos_MIndex
#Can convert this into IRanges, which seems to be more useful...
n <- unlist(m)
# If desired can use views to see the aligned sequences
Views(a,n)
#To observe the values for the start of alignments:
start(n)
#End of alignments:
end(n)
#Length of alignments:
width(n)
#To get the start value for the fourth alignment either use
start(n)[4]
#or
start(n[4])
#TO GET UNIQUE hits:
n <- unique(n)
#To extract sequences of hits from reference
o <- Views(a,n)
#to get single sequences alone (i.e. no start or end point)
toString(o)