#Script to pad a data frame with NAs when a specified factor
#misses a defined sequence
library(data.table)
pad_data_frame <- function(frame, index = NULL) {
  if (any(is.null(index))) {
    stop(paste0("Must provide inde",
                "x to which it will be compared"))
  }
  print("NOTE THIS SCRIPT HAS A NUMBER OF PROBLEMS")
  print("COLUMN TO BE JOINED WITH INDEX MUST BE")
  print("ALTERED IN THE SCRIPT")
  print("start is the column currently being compared")
  frame$start <- as.numeric(frame$start)
  DT <- as.data.table(frame)
  #set chosen column as key for data table
  setkey(DT, start)
  #Use cross join function to 
  DT <- DT[CJ(index)]
  DF <- setDF(DT)
  DF
}