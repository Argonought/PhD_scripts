#Script to convert fermentation experiment data into graphs - plot means and 
# 95% CI 

#parameters
source('~/Documents/Computing/R/R_scripts/summarySE.R')
library(ggplot2)
ferm_graph_mean_CI <- function(fermdat, name) {
  if (is.character(fermdat)==T){
    fermdat <- read.csv(fermdat)
  }
  if (all(c("Treatment", "Hour", "Brix", "pH") %in% colnames(fermdat))==F){
    stop("Colnames should read Treatment Hour Brix pH (any order)")
  }
  fermdat$H <- 10^(-fermdat$pH)
  #Summarize variables by treatment and timepoint, then plot individually
  pd <- position_dodge(0.1)
  #pH
  sum <- summarySE(data=fermdat, "pH", groupvars=c("Treatment", "Hour"))
  p = ggplot(sum, aes(x=Hour, y=pH, colour=Treatment))
  p = p + geom_errorbar(aes(ymin=pH-ci, ymax=pH+ci), width=0.1, position=pd) +
    geom_line(position=pd) + geom_point(position=pd)
  ggsave(file=paste0("pH_", name, ".pdf", sep=""))
  #Proton conc
  sum <- summarySE(data=fermdat, "H", groupvars=c("Treatment", "Hour"))
  p = ggplot(sum, aes(x=Hour, y=H, colour=Treatment))
  p = p + geom_errorbar(aes(ymin=H-ci, ymax=H+ci), width=0.1, position=pd) +
    geom_line(position=pd) + geom_point(position=pd)
  ggsave(file=paste0("Proton_", name, ".pdf", sep=""))
  #Brix
  sum <- summarySE(data=fermdat, "Brix", groupvars=c("Treatment", "Hour"))
  p = ggplot(sum, aes(x=Hour, y=Brix, colour=Treatment))
  p = p + geom_errorbar(aes(ymin=Brix-ci, ymax=Brix+ci), width=0.1, position=pd) +
    geom_line(position=pd) + geom_point(position=pd)
  ggsave(file=paste0("Brix_", name, ".pdf", sep=""))
}