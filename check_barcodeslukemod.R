# FASTQ file
fqfile <- "141226_I295_FCC60CJACXX_L2_CHKPEI14120068_1.fq"

#number of barcodes used
numBar <- 30

# construct barcodes
system(paste("sed -n '1~4p' ", fqfile, " | sed -n 's/.*#\\([ACGT]*\\)\\/[1-2]/\\1/p' | sort | uniq -c > ", fqfile, "_barcodes", sep = ""))

# read barcode table
bc <- read.table(paste(fqfile, "_barcodes", sep = ""), header = FALSE, sep = "")
bc <- bc[order(bc[,1], decreasing = TRUE),]

# check top sequenced barcodes match what you put in
bc[1:numBar,]

# number of failing barcodes
sum(bc[-(1:numBar), 1])

bcsplit <- do.call("rbind", strsplit(as.character(bc[,2]), ""))
distances <- do.call("cbind", lapply(1:numBar, function(ii) colSums(t(bcsplit[,1:5]) != bcsplit[ii,1:5])))

# number of recoverable barcodes
sapply(1:numBar, function(jj) sum(bc[distances[,jj] <= 1,1])) - bc[1:numBar,1]

# percentage of recoverable barcodes
(sapply(1:numBar, function(jj) sum(bc[distances[,jj] <= 1,1])) - bc[1:numBar,1]) / bc[1:numBar,1] * 100

#note there were many additional lines of code below this, inspect closely (chech_barcodes.R) to identify required processes if script fails

