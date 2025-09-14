#simple script to loop through parsed pileup files and give estimate of variability
#load packages
library(reshape2)
library(ggplot2)
#read the file names matching a patter in:
file.names <- dir(pattern ="parsed1.txt")
feletitles <- gsub("_parsed1.txt","_heterozygosity",file.names)
#start i loop to process files
for(i in 1:length(file.names)){
  d1 <- read.table(paste(file.names[i]), header = TRUE, sep = "", row.names = NULL)
  #add for totals of each base
  d1$Atot <- d1$A + d1$a
  d1$Ttot <- d1$T + d1$t
  d1$Ctot <- d1$C + d1$c
  d1$Gtot <- d1$G + d1$g
  d1$totcov <- d1$Atot + d1$Ttot + d1$Ctot + d1$Gtot
  #Calculate heterozygosity using unbiased estimate (see Tajima 1993 for details)
  d1$Heterozygosity <- (d1$totcov*(1-((d1$Atot^2)/(d1$totcov^2) + (d1$Ttot^2)/(d1$totcov^2) + (d1$Ctot^2)/(d1$totcov^2) + (d1$Gtot^2)/(d1$totcov^2))))/(d1$totcov-1)
  d1 <- d1[,c(2,19)]
  d1[is.na(d1)] <- 0
  #plot heterozygosity using ggplot
  p <- ggplot(d1,aes(x=loc, y=Heterozygosity))
  #plot graph add axis and title labels and graph title
  p + geom_line() + xlab("MCMV genome position") + ggtitle(paste(titles[i]))
  #save plots produced into same directory as the input files
  print(titles[i])
  ggsave(filename = paste(titles[i],".png",sep=""))
}
