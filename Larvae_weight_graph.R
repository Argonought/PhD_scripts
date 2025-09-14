#Script for graphing weight data

#Parameters:
#Outname names the graph produced - suffix determines format
#file is a csv containing weight data
#the csv needs the columns Treatment, Day, Mean
library(dplyr)
library(ggplot2)
weight_graph = function(file, outname=NULL){
  d = read.csv(file)
  #look for Treatment, Day in colnames and return error if absent
  if (all(c("Treatment", "Day", "Mean") %in% colnames(d)) == FALSE){
    stop("Must use Treatment, Day, Mean as colnames")
  }
  d = data.frame(group_by(d, Treatment, Day) %>% #dplyr pipe operator, group then summarise
    summarise(Group_mean = mean(Mean, na.rm = TRUE),
              SD = sd(Mean, na.rm = TRUE)/sqrt(length(Mean))))
  pd = position_dodge(0.1)
  p = ggplot(aes(x=Day, y=Group_mean, color=Treatment), data=d) +
    geom_errorbar(aes(ymin=Group_mean - SD, ymax=Group_mean + SD),
                  width=0.1, position=pd) +
    geom_line(position=pd) +
    geom_point(position=pd) +
    ylab("Mean")
  ggsave(filename=outname, width=35, height=25, unit="cm", plot=p, dpi=300)
}
