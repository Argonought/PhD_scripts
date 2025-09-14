
##########import functions for profile plotting
 #/applications/R-3.1.0/bin/R
 #alignment folder
source("/home/sm934/code/R/seb_functions.r")

library(ggplot2)
library(segmentSeq)
library(RColorBrewer)
#RColorBrewer is a package with different colour sets, check on the internet

virus <- readDNAStringSet("/home/dmb61/DMB_sRNA_7-15788775/Reference_2/TAS3B.fa")

dir <- "/home/dmb61/DMB_sRNA_7-15788775/TAS3B_alignments"
libfile <- c("DMB-7-3_S24_comb.trimmed.bam", "DMB-7-4_S5_comb.trimmed.bam", "DMB-7-1_S23_comb.trimmed.bam", "DMB-7-2_comb.trimmed.bam")

#for more than 2 samples: include 'type' of sample here for the total number of libraries
libnames <- c("wt #1", "wt #2", "dcl2/2 #1", "dcl2/2 #2")

#important: XS flag for redundant reads

reads <- readBAM(libfile,libnames=libnames,dir=dir,repl=rep(1:4,1),chrs=sapply(strsplit(names(virus)," "),function(x) x[1]),chrlens=width(virus))
#add library size (post trimming and fastqc) manually
#dcl2/4 favourites=2:21498484, 13:15272699, 14:14738039, 15:16346493
#wt favourites=4:16792388, 21:14984687, 23:18402668, 24:15349819
#for normalising
reads@libsizes <- c(19627678, 16792388, 22529140, 21498484)
save(reads,file="readsVirus.rdata")


#include only unique reads
readsunique <- reads[reads@alignments$multireads==1,]
#include only multiple mapping reads
readsmulti <- reads[reads@alignments$multireads > 1,]

#make a decision here
#All reads
pumatrixgg <- makepumatrixgg(reads,weight="counts")
#Normalization and all reads
pumatrixgg <- makepumatrixgg(reads,weight="counts",normalize=TRUE)

#Unique reads
pumatrixgg <- makepumatrixgg(readsunique,weight="counts")
#Normalization and unique reads
pumatrixgg <- makepumatrixgg(readsunique,weight="counts",normalize=TRUE)

#Reads mapping muliple times
pumatrixgg <- makepumatrixgg(readsmulti,weight="counts")
#Normalization and multiple reads
pumatrixgg <- makepumatrixgg(readsmulti,weight="counts",normalize=TRUE)

#load the matrix
pumatrixgg[pumatrixgg$strand=="-",]$coverage <- -pumatrixgg[pumatrixgg$strand=="-",]$coverage
pumatrixgg2 <- pumatrixgg[pumatrixgg$coverage!=0,]

#ggplot(pumatrixgg, aes(x=position,y=coverage,color=size)) + geom_line() + facet_grid(sample~chromosome,scales = "free") + theme_bw()

#overlay; most abundant reads on top; unique scale for each sample
#can make the layers transparent using "alpha=0.7", for example
ggplot(pumatrixgg2, aes(x=position,y=coverage,fill=size)) + geom_bar(stat="identity",position = "identity") + facet_grid(sample~chromosome,scales = "free") + theme_bw() + theme(strip.text.y = element_text(size = 7)) + geom_abline(intercept = 0, slope = 0, colour = "dark gray", size = 0.5) + scale_fill_manual(values=brewer.pal(4,"RdYlBu"))
ggsave("test_stack_1000.pdf")

#overlay + same scale; most abundant reads on top and same scale for all samples
ggplot(pumatrixgg2, aes(x=position,y=coverage,fill=size)) + geom_bar(stat="identity",position = "identity") + facet_grid(sample~chromosome) + theme_bw() + theme(strip.text.y = element_text(size = 7)) + geom_abline(intercept = 0, slope = 0, colour = "dark gray", size = 0.5) + scale_fill_manual(values=brewer.pal(4,"RdYlBu"))
ggsave("test_stack_1000.pdf")

#stacked up size coverage and same scale for all samples
ggplot(pumatrixgg2, aes(x=position,y=coverage,fill=size)) + geom_bar(stat="identity") + facet_grid(sample~chromosome) + theme_bw() + theme(strip.text.y = element_text(size = 7)) + geom_abline(intercept = 0, slope = 0, colour = "black", size = 0.2) + scale_fill_manual(values=brewer.pal(4,"RdYlBu"))
ggsave("test_stack_1000.pdf")

#stacked up size coverage and user determined scale
ggplot(pumatrixgg2, aes(x=position,y=coverage,fill=size)) + geom_bar(stat="identity") + facet_grid(sample~chromosome) + theme_bw() + theme(strip.text.y = element_text(size = 7)) + geom_abline(intercept = 0, slope = 0, colour = "gray", size = 0.5) + ylim(-7000, 7000) + scale_fill_manual(values=brewer.pal(4,"RdYlBu"))
ggsave("test_stack_1000.pdf")

#stacked up size coverages and unique scale for each sample
ggplot(pumatrixgg2, aes(x=position,y=coverage,fill=size)) + geom_bar(stat="identity") + facet_grid(sample~chromosome,scales = "free") + theme_bw() + theme(strip.text.y = element_text(size = 7)) + geom_abline(intercept = 0, slope = 0, colour = "dark gray", size = 0.5) + scale_fill_manual(values=brewer.pal(4,"RdYlBu"))
ggsave("test_stack_1000.pdf")

##donna's bug corrected version for stacked up size coverage and unique scale for all samples
gg <- ggplot(pumatrixgg2, aes(x=position,y=coverage,fill=size)) + facet_grid(sample~chromosome,scales = "free") + theme_bw() + theme(strip.text.y = element_text(size = 7)) + geom_abline(intercept = 0, slope = 0, colour = "black", size = 0.3) + scale_fill_manual(values=brewer.pal(4,"RdYlBu"))

gg <- gg + layer(geom="bar",stat="identity",position="stack",data=subset(pumatrixgg2, strand=="+"))
gg <- gg + layer(geom="bar",stat="identity",position="stack",data=subset(pumatrixgg2, strand=="-"))
ggsave("wt_dcl24_1234_TAS3B_All_stacked.pdf",plot=gg)

##donna's bug corrected version for stacked up size coverage and unique scale for all samples, putting multiple figures over columns/rows - needs to be specified
gg <- ggplot(pumatrixgg2, aes(x=position,y=coverage,fill=size)) + facet_wrap(sample~chromosome,scales = "free",ncol=2) + theme_bw() + theme(strip.text.y = element_text(size = 7)) + geom_abline(intercept = 0, slope = 0, colour = "black", size = 0.3) + scale_fill_manual(values=brewer.pal(4,"RdYlBu"))

gg <- gg + layer(geom="bar",stat="identity",position="stack",data=subset(pumatrixgg2, strand=="+"))
gg <- gg + layer(geom="bar",stat="identity",position="stack",data=subset(pumatrixgg2, strand=="-"))
ggsave("wt_test.pdf",plot=gg)

#point plot - actual data? Unique scale for each sample
ggplot(pumatrixgg2, aes(x=position,y=coverage,fill=size)) + geom_point(aes(colour=size),shape=20) + facet_grid(sample~chromosome,scales = "free") + theme_bw() + theme(strip.text.y = element_text(size = 7)) + geom_abline(intercept = 0, slope = 0, colour = "dark gray", size = 0.5) + scale_fill_manual(values=brewer.pal(4,"RdYlBu"))
ggsave("test_stack_1000.pdf")

#pie charts like things to represent all reads (not taking into consideration multiple hits)
ggplot(pumatrixgg2, aes(x=strand,y=abs(coverage),fill=size)) + geom_bar(stat="identity") + facet_grid(sample~chromosome,scales = "free") + theme_bw() + theme(strip.text.y = element_text(size = 7)) + geom_abline(intercept = 0, slope = 0, colour = "dark gray", size = 0.5) + scale_fill_manual(values=brewer.pal(4,"RdYlBu"))
ggsave("test_the_pie.pdf")



