#Simple script to take list of files and add their names as a variable to allow merging
#set path where we get files
filepath <- "/home/luke/Documents/Computing/NGS_Data/Trip1_data/alignmenttoMCMVsichuan/pileups/"
#read the file names matching a pattern in:
file.names <- dir(filepath, pattern ="parsed1.txt$")
outfilenames <- gsub("parsed1.txt","_named_parsed.csv",file.names)
#use for loop to go through files adding the column
for(i in 1:length(file.names)){
  d1 <- read.table(paste(filepath,file.names[i],sep=""), header = TRUE, sep = "", row.names = NULL)
  #add sample name column
  d1$Sample <- file.names[i]
  #write .csv file
  write.csv(d1,paste(filepath,outfilenames[i],sep=""))
}