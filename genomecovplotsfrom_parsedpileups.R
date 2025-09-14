#script to read parsed base counts from pileup output
#read in the table:
d1 <- read.table("/home/luke/Documents/Computing/NGS_Data/Trip1_data/alignmenttoMCMVsichuan/pileups/ANETF1S2_bowtie2MCMVsichuan__parsed1.txt",
                 header = TRUE , sep = "", row.names = NULL)
#check table has laoded properly
head(d1)
head(d1$ref)
#add extra columns for coverage, plus and minus strand breakdown
d1$totalcoverage <- d1$A + d1$T + d1$C + d1$G + d1$a + d1$t + d1$c + d1$g
poscov <- d1$A + d1$T + d1$C + d1$G
negcov <- -(d1$a + d1$t + d1$c + d1$g)
d2 <- subset(d1,select = c(loc,poscov))
head(d2)
d3 <- subset(d1,select = c(loc,negcov))
head(d3)

test <- c(1,2,3)
testsquare <- (test)^2




strandedcov <- c(poscov,negcov)
s <- c('positive','negative')
strand <- rep(s,each=4436)
#now just need to double length of dataframe and attach strand vector as column

plot(d1$loc,d1$totalcoverage)
#use reshape2 to alter data structure to fit ggplot2
library(reshape2)
test <- melt(d1,id.vars = c("chr","loc","ref","Insertion","Deletion"))
head(test)
str(test)
postest <- test$value
filename <- "test"
filename[1]
#try to use ggplot to plot the positive and negative coverage
library(ggplot2)
p <- ggplot(test,aes(x=loc, y=value))
p <- p + geom_line() + xlab("MCMV genome position") + ylab("Reads") + ggtitle(paste(filename[1]))
p + geom_line()+scale_colour_manual(values=cbbPalette)
p + geom_line(d1,y=negcov)
p + guides(fill = guide_legend(title="Sample"))
p + ylab("MCMV genome position") + xlab("Reads")
ggsave(filename = paste(filename[1],".png",sep = ""), path = filepath)

cbbPalette <- c("#FF3333","#FF3333", "#00CC33", "#00CC33", "#0000FF", "#0000FF")
