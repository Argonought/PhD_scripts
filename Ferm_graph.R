#Script to convert fermentation experiment data into graphs
library(ggplot2)
ferm_graph <- function(fermdat, name) {
  if (is.character(fermdat)==T){
    fermdat <- read.csv(fermdat)
  }
  if (all(c("Sample", "Hour", "Brix", "pH") %in% colnames(fermdat))==F){
    stop("Colnames should read Sample Hour Brix pH (any order)")
  }
  fermdat$H <- 10^(-fermdat$pH)
  p = ggplot(fermdat, aes(x=Hour, y=pH, colour=Sample))
  p = p + geom_line() + geom_point()
  p
  ggsave(file=paste0("pH_", name, ".pdf", sep=""))
  p = ggplot(fermdat, aes(x=Hour, y=Brix, colour=Sample))
  p = p + geom_line() + geom_point()
  p
  ggsave(file=paste0("Brix_", name, ".pdf", sep=""))
  p = ggplot(fermdat, aes(x=Hour, y=H, colour=Sample))
  p = p + geom_line() + geom_point()
  p
  ggsave(file=paste0("Proton_", name, ".pdf", sep=""))
}