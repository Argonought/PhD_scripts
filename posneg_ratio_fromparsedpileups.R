#simple script to loop through parsed pileup files and give one plot of the balance
#between positive and negative strand across the genome
#try to plot each sample in grey and average in red
#To add mean it is easiest to add combined data then use variables within 
#load packages
library(reshape2)
library(ggplot2)
#set path where we get files
filepath <- "/home/luke/Documents/Computing/NGS_Data/Trip1_data/alignmenttoMCMVsichuan/pileups"
#read the file names matching a patter in:
file.names <- dir(filepath, pattern ="parsed.csv") #IS THIS REQUIRED???
#Now use simple function to read in all csvs and combine them
load_data <- function(file) { 
  files <- dir(file, pattern = "parsed.csv", full.names = TRUE)
  tables <- lapply(files, read.csv)
  do.call(rbind, tables)
}
d1 <- load_data(filepath)
#add columns for pos and neg cov and calculate proportion of +ve strand
d1$poscov <- d1$A + d1$T + d1$C + d1$G
d1$negcov <- d1$a + d1$t + d1$c + d1$g
d1$Strandedness <- d1$poscov/(d1$poscov+d1$negcov)
#extract required columns (loc, Sample, Strandedness)
d1 <- d1[,c(3,15,18)]
#use ggplot2 to plot lines for each sample. first label axes and title
p <- ggplot() + theme_bw() + xlab("MCMV genome position") + 
  ylab("Proportion Positive Reads") + ggtitle("MCMV Strand Bias")
#add lines for samples to graph in light grey, subsetting data
p <- p + geom_line(data=d1[d1$meanlogical=="FALSE",],
                   aes(x = loc,y = Strandedness,group = Sample),colour = "grey")
#add line for mean to plot, so use different aesthetic
p <- p + geom_line(data=d1[d1$meanlogical=="TRUE",],
                   aes(x = loc,y = Strandedness),colour = "red")



############BELOW THIS POINT EARLIER GGPLOT ATTEMPTS##########################

# p <- ggplot(d1,aes(x=loc, y=Strandedness, group=Sample)) #stat_summary(fun.y=mean,geom="line",colour="red")
# #plot graph add axis and title labels and graph title
# p + geom_line(color="grey72") + xlab("MCMV genome position") + ylab("Proportion Positive Reads") + ggtitle("MCMV Strand Bias")
# #Add brightly coloured line for the mean
# p + stat_summary(aes(x=loc, y=Strandedness),fun.y=mean, geom="line", colour="red")
# #save plots produced into same directory as the input files
# ggsave(filename = paste(titles[i],".png",sep=""), path = filepath)
# 
# #add column with variables for mean and everything else
# 
# titles <- "combinedpileupstrandbias" 
# #gsub("_bowtie2MCMVsichuan__parsed1.txt","",file.names)
# #start i loop to process files
# for(i in 1:length(file.names)){
#   d1 <- read.table(paste(filepath,file.names[i],sep=""), header = TRUE, sep = ",", row.names = NULL)
#   #add columns containing positive and negative coverage, calculate proportion of +ve
#   d1$poscov <- d1$A + d1$T + d1$C + d1$G
#   d1$negcov <- d1$a + d1$t + d1$c + d1$g
#   d1$Strandedness <- d1$poscov/(d1$poscov+d1$negcov)
#   #add sample name
#   d1$Sample <- file.names[i]
#   #extract desired columns (locus, sample,strandedness)
#   d1 <- d1[,c(17,16,2)]
#   #melt the data into long format
#   test <- melt(d1,id.vars = c("chr","loc"))
#   p <- ggplot(test,aes(x=loc, y=value))
#   #plot graph add axis and title labels and graph title
#   p + geom_line() + xlab("MCMV genome position") + ylab("Reads") + ggtitle(paste(titles[i]))
#   #save plots produced into same directory as the input files
#   ggsave(filename = paste(titles[i],".png",sep=""), path = filepath)
# }
