#!/usr/bin/Rscript
#Script to take a column from a data frame, and calculate the mean and
#variance. Useful for extracting data from lists of data frame
column_grabber <- function(frame, column = NULL) {
if is.null(column) {
    stop(paste0("Must provide name of column to be extracted"))
  }
frame$column


#this removes the heterozygosity values from each data frame in  the list and joins them in a matrix
heterozyg_matrix ← sapply(pile_of_parsed_pileups, function(x) {x$heterozygosity})
#name columns after the samples from which they were taken
colnames(heterozyg_matrix) ← names(pile_of_parsed_pileups) NOT NEEDED colnames carry
#name rows for positions in MCMV genome
rownames(heterozyg_matrix) ← 1:(length(heterozyg_matrix[,1])
#convert to data frame
heterozyg_frame ← data.frame(heterozyg_matrix)
#Add mean and variance
heterozyg_frame$mean_heterozygosity ← apply(heterozyg_frame, 1, mean, na.rm = TRUE)
heterozyg_frame$heterozygosity_variance ← apply(heterozyg_frame, 1, var, na.rm = TRUE)
#write to file
write.table(heterozyg_frame, file = “Combined_MCMV_heterozygosity_scores_01_12_15.csv”, quote = FALSE, sep = “,”)