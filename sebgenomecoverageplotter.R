#FCC4BKCACXX:4:2303:12891:85682#CTTGAATC/1       16      pTRV1   51      255     22M     *       0       0       GGTGAGAACGCGGTAGAACGTA
#FCC4C47ACXX:7:2113:8063:38755#CTTGAATC/1        0       pTRV1   55      255     20M     *       0       0       AGAACGCGGTAGAACGTACT
##########import functions for profile plotting
source("/home/sm934/code/R/seb_functions.r")
#magic in the background

#load plotting package (ggplot2) and siRNA locus identifier - not suitable for long reads?
library(ggplot2)
library(segmentSeq)

#load virus sequence, MODIFY to match my file
virus <- readDNAStringSet("virus.fa")

#set directory to read BAMfiles
dir <- "bam/dir"
#concatanate names of mock and infected BAMfiles from dir
libfile <- c("mock.bam", "infected.bam")
#name the files
libnames <- c("mock", "infected")
#read BAMfiles into R, with function from segmentseq
#uses list of bamfiles in the specified directory and names them, puts chromosome length as the length of the viral genome
#UPDATE rep as neccessary for different numbers of BAMs
#ASK about function x
#important: XS flag for redundant reads
reads <- readBAM(libfile,libnames=libnames,dir=dir,repl=rep(1:4,1),chrs=sapply(strsplit(names(virus)," "),function(x) x[1]),chrlens=width(virus))
#no need to make reads unique in terms of multi mapping, no multi mapped locations
#However Donna's script has this function so use if needed
#op <- par(mfcol=c(5,2))

save(virus,file="readsVirus.rdata")

##pull coverage information out of alignmentData object
pumatrixgg=makepumatrixgg(reads,weight="counts",sizes=list("big"=c(23:30),"24nt"=24))
pumatrixgg[pumatrixgg$strand=="-",]$coverage <- -pumatrixgg[pumatrixgg$strand=="-",]$coverage

pumatrixgg2 <- pumatrixgg[pumatrixgg$coverage!=0,]

#ggplot(pumatrixgg, aes(x=position,y=coverage,color=size)) + geom_line() + facet_grid(sample~chromosome,scales = "free") + theme_bw()

#overlay
ggplot(pumatrixgg2, aes(x=position,y=coverage,fill=size)) + geom_bar(stat="identity",position = "identity") + facet_grid(sample~chromosome,scales = "free") + theme_bw() + theme(strip.text.y = element_text(size = 7))

#stacked up size coverages
gg <- ggplot(pumatrixgg2, aes(x=position,y=coverage,fill=size)) + geom_bar(stat="identity") + facet_grid(sample~chromosome,scales = "free") + theme_bw() + theme(strip.text.y = element_text(size = 7))

ggsave(gg,"virus_profiles.png")