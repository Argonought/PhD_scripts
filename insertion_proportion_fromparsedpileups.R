#simple script to loop through parsed pileup files and give plots showing the proportion of insertions in a pileup
#load packages
#run script once wd is set to the directory with the parsed pileups
library(reshape2)
library(ggplot2)
#read the file names matching a patter in:
file.names <- dir(pattern ="parsed1.txt$")
titles <- gsub("parsed1.txt","_indel_proportion",file.names)
#gsub("_bowtie2MCMVsichuan__parsed1.txt","",file.names)
#start i loop to process files
for(i in 1:length(file.names)){
  d1 <- read.table(file.names[i], header = TRUE, sep = "", row.names = NULL)
  #add columns containing positive and negative coverage and deleted unwanted columns
  d1$poscov <- d1$A + d1$T + d1$C + d1$G
  d1$negcov <- (d1$a + d1$t + d1$c + d1$g)
  d1$Total_coverage <- d1$poscov + d1$negcov
  #Need to convert the strange |4:GTGA|2:AT|1:GCATG| format of the insertion column to the number of insertions
  #Do this by converting the Insertion field into a string, splitting it by any number of anything except numbers
  #then convert to numeric and sum.
  #Due to the nature of lists the only route I can think is taking the insertions column as a vector
  #then using a for loop to extract numbers and sum them, then attach the output vector to the data frame
  a <- as.character(d1$Insertion)
  b <- numeric()
  for (j in 1:length(a)){
    b[j] <- sum(as.numeric(unlist(strsplit(a[j],"[^0-9]+"))))
  }
  d1$Insertion_count <- b
  rm(a,b)
  #do the same for deletions
  c <- as.character(d1$Deletion)
  d <- numeric()
  for (k in 1:length(c)){
    d[k] <- sum(as.numeric(unlist(strsplit(c[k],"[^0-9]+"))))
  }
  d1$Deletion_count <- d
  rm(c,d)
  d1$Insertion_proportion <- d1$Insertion_count/d1$Total_coverage
  d1$Deletion_proportion <- d1$Deletion_count/d1$Total_coverage
  d1 <- d1[,c(1,2,19,20)]
  d1[is.na(d1)] <- 0
  #melt the data into long format
  test <- melt(d1,id.vars = c("chr","loc"))
  #Define x and y values, followed by how to group and colour them
  p <- ggplot(test,aes(x=loc, y=value, group=variable, colour=variable))
  #plot graph add axis and title labels and graph title
  p + geom_line() + xlab("MCMV genome position") + ylab("Indels/Reads") + ggtitle(paste(titles[i]))
  #save plots produced into same directory as the input files
  ggsave(filename = paste(titles[i],".png",sep=""))
}
