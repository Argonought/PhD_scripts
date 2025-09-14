#simple script to loop through parsed pileup files and give (ugly) strand coverage plots
#load packages
library(reshape2)
library(ggplot2)
#set path where we get files
filepath <- "/home/luke/Documents/Computing/NGS_Data/Trip1_data/alignmenttoMCMVsichuan/pileups/together/"
#read the file names matching a patter in:
file.names <- dir(filepath, pattern ="parsed1.txt")
titles <- "combinedpileupstrandbias" 
#gsub("_bowtie2MCMVsichuan__parsed1.txt","",file.names)
#start i loop to process files
for(i in 1:length(file.names)){
  d1 <- read.table(paste(filepath,file.names[i],sep=""), header = TRUE, sep = "", row.names = NULL)
  #add columns containing positive and negative coverage and deleted unwanted columns
  d1$poscov <- d1$A + d1$T + d1$C + d1$G
  d1$negcov <- -(d1$a + d1$t + d1$c + d1$g)
  d1$Insertion <- NULL
  d1$Deletion <- NULL
  d1$ref <- NULL
  #melt the data into long format
  test <- melt(d1,id.vars = c("chr","loc"))
  p <- ggplot(test,aes(x=loc, y=value))
  #plot graph add axis and title labels and graph title
  p <- p + geom_line() + xlab("MCMV genome position") + ylab("Reads") + ggtitle(paste(titles[i]))
  #save plots produced into same directory as the input files
  ggsave(filename = paste(titles[i],".png",sep=""), path = filepath)
}
