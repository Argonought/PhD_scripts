pileup_to_base_freqs <- function(pileup) {
    nucleotides <- levels(pileup$nucleotide) # take the levels of nucleotide
#which is each base, N, = (same as ref), + (insertion) and - 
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
    res <- data.frame(do.call("rbind", res),stringsAsFactors=F)
    rownames(res) <- NULL
    colnames(res) <- c("seqnames","start",nucleotides)
    #convert numeric columns to numeric
    res[3:ncol(res)] <- apply(res[3:ncol(res)], 2, as.numeric)
    res
}