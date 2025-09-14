#!/usr/bin/Rscript
#Script to take pileups, parse into base frequency table with heterozygosity
pileup_to_base_freqs_and_heterozygosity <- function(pileup) {
#replace awkward column names to allow manipulation later
    pileup$nucleotide <- sub("=", "same_as_ref", pileup$nucleotide)
    pileup$nucleotide <- sub("-", "deletions", pileup$nucleotide)
    pileup$nucleotide <- sub("+", "insertions", pileup$nucleotide, fixed = TRUE) #+ is meta
    pileup$nucleotide <- as.factor(pileup$nucleotide)
    nucleotides <- (c("A", "C", "deletions", "G", "insertions", "T")) # define levels of nucleotide
    print("hi")
    
    res <- split(pileup, pileup$seqnames) # splits pileup by chromosome
    res <- lapply(res, function (x) {split(x, x$pos)}) #splits chromosome
#pileups so that they are a list of pileups for each position

#Apply the following function to each item in the list of chromosome pileups
    res <- lapply(res, function (positionsplit) {
#Then apply the function each to the position lists inside each chrs list
        nuctab <- lapply(positionsplit, function(each) {
#take the one instance of the seq name and position for each position list
                        chr = as.character(unique(each$seqnames))
                        pos = as.character(unique(each$pos))
#use sapply to sum the number of nucleotides in each list
                        tablecounts <- sapply(nucleotides, function (n) {sum(each$count[each$nucleotide == n])})
                        c(chr,pos, tablecounts)
                    })
#convert to data frame and remove row numbering
        nuctab <- data.frame(do.call("rbind", nuctab),stringsAsFactors=F)
        rownames(nuctab) <- NULL
        nuctab
    })
#collapse list by combinining all the data frames in the list by rows
    res <- data.frame(do.call("rbind", res),stringsAsFactors=F) 
    rownames(res) <- NULL
    colnames(res) <- c("seqnames","start",nucleotides)
    #convert numeric columns to numeric
    res[3:ncol(res)] <- apply(res[3:ncol(res)], 2, as.numeric)
    #Use unbiased heterozygosity estimate from Tajima 1993
    res$coverage <- res$A + res$C + res$G + res$T
    res$heterozygosity <- (res$coverage*(1-(res$A^2)/(res$coverage^2) - 
			  (res$T^2)/(res$coverage^2) - 
			  (res$C^2)/(res$coverage^2) - 
			  (res$G^2)/(res$coverage^2)))/(res$coverage-1)
    res$indels <- res$insertions + res$deletions
    res$insertion_proportion <- res$insertions / res$coverage
    res$deletion_proportion <- res$deletions / res$coverage
    res$indel_proportion <- res$indels / res$coverage
    res
}