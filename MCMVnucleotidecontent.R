#script investigating the nucleotide content of BAM files to test whether MCMV genome is 
#single strand or double strand
#MCMV genome used for alignment was Adams 2013 (gi|410095665|gb|JX286709.1|)
#define nucleotide content in vectors with (a,c,g,t)
install.packages("ggplot2")
library(Rsamtools)
library(rbamtools)
library(ggplot2)

MCMV <- c(1197,1116,1116,999)
minusMCMV <- c(999,1116,1116,1197)
#Sum total number of nucleotides in MCMV and make percentage vector of the nucleotides
MCMVpercent <- MCMV/rowsum(MCMV,c(1,1,1,1))
minusMCMVpercent <- minusMCMV/rowsum(minusMCMV,c(1,1,1,1))
#Double stranded MCMV would have the same number of G as C, and A as T due to base pairing
dsMCMV <- vector(mode = "numeric", length = 4)
dsMCMV[c(1,4)] <- (MCMV[1]+MCMV[4])/2
dsMCMV[c(2,3)] <- (MCMV[2]+MCMV[3])/2
dsMCMVpercent <- dsMCMV/rowsum(dsMCMV,c(1,1,1,1))

#Now have MCMV nucleotide contents and dsMCMV nucleotide contents and percentages for each
#attempt with rsamtools
#setwd("/home/participant/Documents/Computing/NGS_Data/FERA_data/Alignments")
#list.files()
#nuc <- c("A","C","G","T")
#bam <- BamFile("B1_S1_mcmvadams_bowtiealign_sorted.bam", index = "B1_S1_mcmvadams_bowtiealign_sorted.bam")
#scanBamHeader(bam)

#extract mapped reads from BAM, and mapped reads by strand
#f <- ScanBamParam(flag = scanBamFlag(isUnmappedQuery = FALSE))
#fpos <- ScanBamParam(flag = scanBamFlag(isUnmappedQuery = FALSE,
#                                        isMinusStrand = FALSE))
#fneg <- ScanBamParam(flag = scanBamFlag(isUnmappedQuery = FALSE,
#                                      isMinusStrand = TRUE))
#map <- BamFile("B1_S1_mcmvadams_bowtiealign_sorted.bam", param=f)

#now try with rbamtools as this has a nucstats option
bam <- bamReader("B1_S1_mcmvadams_bowtiealign_sorted.bam","B1_S1_mcmvadams_bowtiealign_sorted.bam.bai")
#check index has worked
indexInitialized(bam)
# now need to convert this object into a bamRanges object as nucStats works
# on bamRanges objects
# to set a range we need the refid in the bamfile (e.g. 0,1,2)
# would represent alignments 1,2,and 3 in a given bamfile
# to find refids and the reference lengths use:
getRefData(bam)
# so for MCMV in this file the refid is 0 and its length is 4428
# for bamRange function syntax is bamRange(seqid,startcoord,stopcoord)
coords <- c(0,0,4428)
range <- bamRange(bam,coords)
# bamneg <- bamReader(bam,) ATTEMPT to use rbamtools to split by strand, but samtools easier in terminal
nucStats(range)
MCMVhits <- c(73871415,69480811,70937174,62065356)
MCMVhitspercent <- MCMVhits/(rowsum(MCMVhits,c(1,1,1,1)))

#now split bam files to those matching +ve and =-e strand using samtools and check nucleotide composition
bampos <- bamReader("B1_S1_mcmvadams_bowtiealign_positivehits.bam","B1_S1_mcmvadams_bowtiealign_positivehits.bam.bai")
#check index has worked
indexInitialized(bampos)
getRefData(bampos)
# so for MCMV in this file the refid is 0 and its length is 4428
# for bamRange function syntax is bamRange(seqid,startcoord,stopcoord)
coords <- c(0,0,4428)
rangepos <- bamRange(bampos,coords)
nucStats(rangepos)
MCMVhitpos <- c(36907073,34861473,35359957,31101769)
MCMVhitpospercent <- MCMVhitpos/(rowsum(MCMVhitpos,c(1,1,1,1)))

#now for alignments on negative strands
bamneg <- bamReader("B1_S1_mcmvadams_bowtiealign_negativehits.bam","B1_S1_mcmvadams_bowtiealign_negativehits.bam.bai")
#check index has worked
indexInitialized(bamneg)
getRefData(bamneg)
# so for MCMV in this file the refid is 0 and its length is 4428
# for bamRange function syntax is bamRange(seqid,startcoord,stopcoord)
rangeneg <- bamRange(bamneg,coords)
nucStats(rangeneg)
MCMVhitneg <- c(36726787,34345504,35339898,30698950)
MCMVhitnegpercent <- MCMVhitneg/(rowsum(MCMVhitneg,c(1,1,1,1)))
MCMVhitnegpercent
MCMVpercent
MCMVhitpospercent
#nucleotide content still the same! #

#try splitting by read
bamr1 <- bamReader("B1_S1_mcmvadams_bowtiealign_hitsread1.bam","B1_S1_mcmvadams_bowtiealign_hitsread1.bam.bai")
#check index has worked
indexInitialized(bamr1)
# now need to convert this object into a bamRanges object as nucStats works
# on bamRanges objects
# to set a range we need the refid in the bamfile (e.g. 0,1,2)
# would represent alignments 1,2,and 3 in a given bamfile
# to find refids and the reference lengths use:
getRefData(bamr1)
# so for MCMV in this file the refid is 0 and its length is 4428
# for bamRange function syntax is bamRange(seqid,startcoord,stopcoord)
ranger1 <- bamRange(bamr1,coords)
# bamneg <- bamReader(bam,) ATTEMPT to use rbamtools to split by strand, but samtools easier in terminal
nucStats(ranger1)
MCMVhitsr1 <- c(36980032,34789385,35501686,31047762)
MCMVhitsr1percent <- MCMVhitsr1/(rowsum(MCMVhitsr1,c(1,1,1,1)))
MCMVhitsr1percent
MCMVpercent

# OK, so now read2 should definitely be different?
bamr2 <- bamReader("B1_S1_mcmvadams_bowtiealign_hitsread2.bam","B1_S1_mcmvadams_bowtiealign_hitsread2.bam.bai")
#check index has worked
indexInitialized(bamr2)
# now need to convert this object into a bamRanges object as nucStats works
# on bamRanges objects
# to set a range we need the refid in the bamfile (e.g. 0,1,2)
# would represent alignments 1,2,and 3 in a given bamfile
# to find refids and the reference lengths use:
getRefData(bamr2)
# so for MCMV in this file the refid is 0 and its length is 4428
# for bamRange function syntax is bamRange(seqid,startcoord,stopcoord)
ranger2 <- bamRange(bamr2,coords)
# bamneg <- bamReader(bam,) ATTEMPT to use rbamtools to split by strand, but samtools easier in terminal
nucStats(ranger2)
MCMVhitsr2 <- c(36343581,34124822,34907214,30494849)
MCMVhitsr2percent <- MCMVhitsr2/(rowsum(MCMVhitsr2,c(1,1,1,1)))
MCMVhitsr2percent
MCMVpercent
# Same again, no using alignments with the --nofw and --norc options in bowtie2
bamnofw <- bamReader("B1_S1_mcmvadams_bowtiealign_nofw_sorted.bam",
                     "B1_S1_mcmvadams_bowtiealign_nofw_sorted.bam.bai")
#check index has worked
indexInitialized(bamnofw)
# now need to convert this object into a bamRanges object as nucStats works
# on bamRanges objects
# to set a range we need the refid in the bamfile (e.g. 0,1,2)
# would represent alignments 1,2,and 3 in a given bamfile
# to find refids and the reference lengths use:
getRefData(bamnofw)
# so for MCMV in this file the refid is 0 and its length is 4428
# for bamRange function syntax is bamRange(seqid,startcoord,stopcoord)
rangenofw <- bamRange(bamnofw,coords)
# bamneg <- bamReader(bam,) ATTEMPT to use rbamtools to split by strand, but samtools easier in terminal
nucStats(rangenofw)
MCMVnofw <- c(33127661,31113085,31684393,27782041)
MCMVnofwpercent <- MCMVnofw/(rowsum(MCMVnofw,c(1,1,1,1)))

bamnorc <- bamReader("B1_S1_mcmvadams_bowtiealign_norc_sorted.bam",
                     "B1_S1_mcmvadams_bowtiealign_norc_sorted.bam.bai")
#check index has worked
indexInitialized(bamnorc)
# now need to convert this object into a bamRanges object as nucStats works
# on bamRanges objects
# to set a range we need the refid in the bamfile (e.g. 0,1,2)
# would represent alignments 1,2,and 3 in a given bamfile
# to find refids and the reference lengths use:
getRefData(bamnorc)
# so for MCMV in this file the refid is 0 and its length is 4428
# for bamRange function syntax is bamRange(seqid,startcoord,stopcoord)
rangenorc <- bamRange(bamnorc,coords)
# bamneg <- bamReader(bam,) ATTEMPT to use rbamtools to split by strand, but samtools easier in terminal
nucStats(rangenorc)
MCMVnorc <- c(40768358,38393385,39278138,34308095)
MCMVnorcpercent <- MCMVnorc/(rowsum(MCMVnorc,c(1,1,1,1)))


# Now try to plot these nucleotide contents using ggplot
# put all the percentage vectors into a data frame
# difficult to fill dataframe row by row so do as matrix then convert
m <- matrix(c(MCMVpercent,minusMCMVpercent,dsMCMVpercent,MCMVhitspercent,
              MCMVhitpospercent,MCMVhitnegpercent,MCMVhitsr1percent,
              MCMVhitsr2percent,MCMVnofwpercent,MCMVnorcpercent),
            ncol = 1)
#Added proportions in vertical format as this makes plotting easier
#so need to add base informations to the data frame
bases <- c("A","C","G","T")
baserep <- rep(bases, times=10)
m <- cbind(m,baserep)
#use stringsplit to break up list of vector names
s <- strsplit("MCMV,minusMCMV,dsMCMV,MCMVhits,MCMVhits+ve,MCMVhits-ve,MCMVhitsr1,
              MCMVhitsr2,MCMVnofw,MCMVnorc",",")
#strsplit outputs a list of length 1 so unlist to create a character vector
samples <- unlist(s)
#then repeat using the each argument so each sample name is repeated four times (for each base)
samples <- rep(samples,each=4)
# add to matrix
m <- cbind(m,samples)
str(m)
#now convert to data frame
colnames(m) <- c("Proportion","Base","Reads")
colnames(m)
str(m)
#ALTERNATIVE OPTION FOR LABELLING Then assign dimnames. dimnames fills by row then column 
#dimnames(m) <- list(samples,bases)
df <- data.frame(m)
df[,1] <- c(MCMVpercent,minusMCMVpercent,dsMCMVpercent,MCMVhitspercent,
            MCMVhitpospercent,MCMVhitnegpercent,MCMVhitsr1percent,
            MCMVhitsr2percent,MCMVnofwpercent,MCMVnorcpercent)
str(df)

# Now use ggplot to plot the information
p <- ggplot(df,aes(x=Base,y=Proportion, color=Reads))
p + geom_point(size=3,position=position_jitter(width=0.2,height=0))

# layer(
#     data=df, 
#     mapping=aes(x=Base,y=Proportion, color=Reads), 
#     stat="identity", 
#     stat_params=list(), 
#     geom="point", 
#     size=8
#     geom_params=list(), 
#     position="identity"
# )
