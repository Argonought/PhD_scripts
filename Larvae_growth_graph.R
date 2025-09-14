#Script for graphing growth data

#Parameters:
#Outname names the graph produced - suffix determines format
#file is a csv containing weight data
#the csv needs the columns Treatment, Day, Mean
library(dplyr)
library(ggplot2)
growth_graph = function(file, outname=NULL){
  d = read.csv(file)
  #look for Treatment, Day in colnames and return error if absent
  if (all(c("Tray", 
            "Treatment", 
            "Day", "Mean") %in% colnames(d)) == FALSE){
    stop("Must use Treatment, Day, Mean as colnames")
  }
  # Make growth function
  rate <- function(x)x/lag(x)
  change <- function(x)x - lag(x)
  #Use growth function to calculate growth/day, and summarize per treatment
  #
  d = data.frame(d %>%
                   group_by(Tray) %>%
                   mutate(Daygrowth = growth(Mean)/change(Day)))
  # summarize by treatment
  d = data.frame(d %>%
                   group_by(Treatment, Day) %>%
                   summarise(Group_growth = mean(Daygrowth, na.rm=TRUE),
                             Group_sd = sd(Daygrowth, na.rm=TRUE)))
  #Plot growth
  pd = position_dodge(0.2)
  p = ggplot(aes(x=Day, y=Group_growth, color=Treatment), data=d) +
    geom_errorbar(aes(ymin=Group_growth - Group_sd, 
                      ymax=Group_growth + Group_sd),
                  width=0.1, position=pd) +
    geom_line(position=pd) +
    geom_point(position=pd) +
    ylab("% Growth per day")
  ggsave(filename=outname, width=35, height=25, unit="cm", plot=p, dpi=300)
}