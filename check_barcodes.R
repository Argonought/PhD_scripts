# FASTQ file
fqfile <- "BC_RNASeq0913_l1_1.fq"

#number of barcodes used
numBar <- 6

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

###28/11/2013
## look at my bisulfite data
fqfile <- 'QG_02H_read1.fq'
numBar <- 10
# then construct barcode table, but it takes several hours.
system(paste("sed -n '1~4p' ", fqfile, " | sed -n 's/.*#\\([ACGT]*\\)\\/[1-2]/\\1/p' | sort | uniq -c > ", fqfile, "_barcodes", sep = ""))
bc <- read.table(paste(fqfile, "_barcodes", sep = ""), header = FALSE, sep = "")
bc <- bc[order(bc[,1], decreasing = TRUE),]
bc[1:numBar,]
            V1       V2
57599 55840273 TTAGGCAT
7600  51101484 ACTTGATG
23883 49911366 CGATGTTT
35418 46223246 GCCAATGT
17289 45415908 CAGATCTG
4518  43737812 ACAGTGGT
53538 40973341 TGACCACT
48172 40330141 TAGCTTGT
33721 35848571 GATCAGCG
12387 29669523 ATCACGTT
> sum(bc[-(1:numBar), 1])
[1] 14086869
> bcsplit <- do.call("rbind", strsplit(as.character(bc[,2]), ""))
> distances <- do.call("cbind", lapply(1:numBar, function(ii) colSums(t(bcsplit[,1:5]) != bcsplit[ii,1:5])))
> sapply(1:numBar, function(jj) sum(bc[distances[,jj] <= 1,1])) - bc[1:numBar,1]
 [1] 1250184  762763  783763 1640893 1233910 1422803  935663 1207705  703693
[10]  606023
> (sapply(1:numBar, function(jj) sum(bc[distances[,jj] <= 1,1])) - bc[1:numBar,1]) / bc[1:numBar,1] * 100
 [1] 2.238857 1.492644 1.570310 3.549930 2.716911 3.253027 2.283590 2.994547
 [9] 1.962960 2.042577

###Same thing for QG_04H
las library lost quite a few reads, and quite a few recoverable. indexes nearly matching ACAGTGGT are ACAGTGGG ACAGTGGA ACAGTGGC ACAGTGTT.
add these to the lilbrary:
cp QG_04H_ACAGTGGT_1.fq QG_04H_ACAGTGGT_1_recover.fq
cp QG_04H_ACAGTGGT_2.fq QG_04H_ACAGTGGT_2_recover.fq
grep --no-group-separator -A 3 'ACAGTGGG' QG_04H_read1.fq >> QG_04H_ACAGTGGT_1_recover.fq
grep --no-group-separator -A 3 'ACAGTGGG' QG_04H_read2.fq >> QG_04H_ACAGTGGT_2_recover.fq

grep --no-group-separator -A 3 'ACAGTGGA' QG_04H_read1.fq >> QG_04H_ACAGTGGT_1_recover.fq
grep --no-group-separator -A 3 'ACAGTGGA' QG_04H_read2.fq >> QG_04H_ACAGTGGT_2_recover.fq

grep --no-group-separator -A 3 'ACAGTGGC' QG_04H_read1.fq >> QG_04H_ACAGTGGT_1_recover.fq
grep --no-group-separator -A 3 'ACAGTGGC' QG_04H_read2.fq >> QG_04H_ACAGTGGT_2_recover.fq

grep --no-group-separator -A 3 'ACAGTGTT' QG_04H_read1.fq >> QG_04H_ACAGTGGT_1_recover.fq
grep --no-group-separator -A 3 'ACAGTGTT' QG_04H_read2.fq >> QG_04H_ACAGTGGT_2_recover.fq


