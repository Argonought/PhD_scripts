#script to import data from genomecov function of bedtools and generate coverage graphs
#genomecov function was scaled per million reads in the library
#import data for both strands and make vectors for position and depth
d1 <- read.table("/home/participant/Documents/Computing/NGS_Data/FERA_data/Alignments/B1_S1_mcmvadams_bowtiealign_bedgraph.csv",
                 header = TRUE , sep = ",", row.names = NULL)
d2 <- read.table("/home/participant/Documents/Computing/NGS_Data/FERA_data/Alignments/B2_S2_mcmvadams_bowtiealign_bedgraph.csv",
                 header = TRUE , sep = ",", row.names = NULL)
d3 <- read.table("/home/participant/Documents/Computing/NGS_Data/FERA_data/Alignments/B3_S3_mcmvadams_bowtiealign_bedgraph.csv",
                 header = TRUE , sep = ",", row.names = NULL)
pos1 <- d1[,2]
dep1 <- d1[,3]
pos2 <- d2[,2]
dep2 <- d2[,3]
pos3 <- d3[,2]
dep3 <- d3[,3]
#now use basic plot function and add new lines for each sample
plot(pos1, dep1, main = "MCMV Coverage", ylab = "RPM", xlab = "MCMV Genome Position", type = "l", col = "red")
lines(pos2, dep2, col = "blue")
lines(pos3, dep3, col = "green")
legend("topright", y = NULL, legend = c("B1_S1","B2_S2","B3_S3"),lty = 1, 
       col = c("red","blue","green"))
#Now try to combine the plus and minus strand data
one_plus <- read.table("/home/luke/Documents/Computing/NGS_Data/FERA_data/Alignments/B1_S1_mcmvadams_bowtiealign_bedgraphplusstrand.csv",
                    header = TRUE , sep = ",", row.names = NULL)
one_minus <- read.table("/home/luke/Documents/Computing/NGS_Data/FERA_data/Alignments/B1_S1_mcmvadams_bowtiealign_bedgraphminusstrand.csv",
                    header = TRUE , sep = ",", row.names = NULL)
two_plus <- read.table("/home/luke/Documents/Computing/NGS_Data/FERA_data/Alignments/B2_S2_mcmvadams_bowtiealign_bedgraphplusstrand.csv",
                    header = TRUE , sep = ",", row.names = NULL)
two_minus <- read.table("/home/luke/Documents/Computing/NGS_Data/FERA_data/Alignments/B2_S2_mcmvadams_bowtiealign_bedgraphminusstrand.csv",
                    header = TRUE , sep = ",", row.names = NULL)
three_plus <- read.table("/home/luke/Documents/Computing/NGS_Data/FERA_data/Alignments/B3_S3_mcmvadams_bowtiealign_bedgraphplusstrand.csv",
                    header = TRUE , sep = ",", row.names = NULL)
three_minus <- read.table("/home/luke/Documents/Computing/NGS_Data/FERA_data/Alignments/B3_S3_mcmvadams_bowtiealign_bedgraphminusstrand.csv",
                    header = TRUE , sep = ",", row.names = NULL)
#make vectors for pos and depth, try to make depth values negative for minus strand
pos <- one_plus[,2]
cov1plus <- one_plus[,3]
cov1minus <- -one_minus[,3]
cov2plus <- two_plus[,3]
cov2minus <- -two_minus[,3]
cov3plus <- three_plus[,3]
cov3minus <- -three_minus[,3]

#now make a plot
plot(pos, cov1plus, main = "MCMV Coverage", ylab = "RPM", xlab = "MCMV Genome Position",
     type = "l", col = "red", ylim = c(-100000,100000))
lines(pos, cov1minus, col = "red")
lines(pos, cov2plus, col = "blue")
lines(pos, cov2minus, col = "blue")
lines(pos, cov3plus, col = "green")
lines(pos, cov3minus, col = "green")
legend("topright", y = NULL, legend = c("B1_S1","B2_S2","B3_S3"),lty = 1, 
       col = c("red","blue","green"), cex = 0.7)


#now try to see how the coverage varies over the genome by plott
summary(dep1)
dep1sort <- sort(dep1)
dep1sort[10]
plot(dep1sort, ylim = c(0,5000), type = "line")
dep1sort[100]

#still confused about the level of symmetry between plus and minus strand
#in addition to the nucleotide content of reads 'aligned' to plus and minus strands
#so try using bedgraph on the bam files created with nofw and norc options
#of bowtie
one_plus_alt <- read.table("/home/luke/Documents/Computing/NGS_Data/FERA_data/Alignments/B1_S1_bowtiealign_bedgraph_plusstrandroute2",
                       header = TRUE , sep = "", row.names = NULL)
one_minus_alt <- read.table("/home/luke/Documents/Computing/NGS_Data/FERA_data/Alignments/B1_S1_bowtiealign_bedgraph_minusstrandroute2",
                        header = TRUE , sep = "", row.names = NULL)
two_plus_alt <- read.table("/home/luke/Documents/Computing/NGS_Data/FERA_data/Alignments/B2_S2_bowtiealign_bedgraph_plusstrandroute2",
                           header = TRUE , sep = "", row.names = NULL)
two_minus_alt <- read.table("/home/luke/Documents/Computing/NGS_Data/FERA_data/Alignments/B2_S2_bowtiealign_bedgraph_minusstrandroute2",
                            header = TRUE , sep = "", row.names = NULL)
three_plus_alt <- read.table("/home/luke/Documents/Computing/NGS_Data/FERA_data/Alignments/B3_S3_bowtiealign_bedgraph_plusstrandroute2",
                           header = TRUE , sep = "", row.names = NULL)
three_minus_alt <- read.table("/home/luke/Documents/Computing/NGS_Data/FERA_data/Alignments/B3_S3_bowtiealign_bedgraph_minusstrandroute2",
                            header = TRUE , sep = "", row.names = NULL)
pos <- one_plus_alt[,2]
cov1plus <- one_plus_alt[,3]
cov1minus <- -one_minus_alt[,3]
cov2plus <- two_plus_alt[,3]
cov2minus <- -two_minus_alt[,3]
cov3plus <- three_plus_alt[,3]
cov3minus <- -three_minus_alt[,3]

plot(pos, cov1plus, main = "MCMV Coverage", ylab = "RPM", xlab = "MCMV Genome Position",
     type = "l", col = "red", ylim = c(-100000,100000))
lines(pos, cov1minus, col = "red")
lines(pos, cov2plus, col = "blue")
lines(pos, cov2minus, col = "blue")
lines(pos, cov3plus, col = "green")
lines(pos, cov3minus, col = "green")
legend("topright", y = NULL, legend = c("B1_S1","B2_S2","B3_S3"),lty = 1, 
       col = c("red","blue","green"), cex = 0.7)

# Now try to plot coverage these nucleotide contents using ggplot
RPM <- c(cov1plus,cov1minus,cov2plus,cov2minus,cov3plus,cov3minus)
Position <- rep(pos, times=6)
str(positionrep)
Sample <- c("S1","S1_neg","S2","S2_neg","S3","S3_neg")
Sample <- rep(Sample,each=4427)
#make just S1, S2 rather than plus and minus to allow colour coding in ggplot
#sample <- c("S1","S2","S3")
#sample <- rep(sample,each=8854)
#doing it this way results in filling, instead make own colour pallette
#with repeated colours so lines are coloured in the same way
cbbPalette <- c("#FF3333","#FF3333", "#00CC33", "#00CC33", "#0000FF", "#0000FF")
df <- data.frame(Sample,Position,RPM)
str(df)

# Now use ggplot to plot the information
library(ggplot)
p <- ggplot(df,aes(x=Position,y=RPM,color=Sample))
p + geom_line()+scale_colour_manual(values=cbbPalette)
p + guides(fill = guide_legend(title="Sample"))
#p + guides(colour = guide_legend(overide.aes(labels = c("S1","S2","S3"))))
#guide = guide_legend(labels = c("S1","S2","S3")
#p + scale_fill_continuous(guide = guide_legend(labels = c("S1","S2","S3")))
#p + scale_colour_discrete(name="Sample",
                          labels = c("S1","S2","S3"))
