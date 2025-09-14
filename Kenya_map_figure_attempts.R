#Script documenting my attempts to generate a map of Kenya showing sampling 
#sites, maybe using pie charts to show the breakdown of reads in samples at
#each point.
library(maps)
library(mapdata) #provides high res country outlines
library(maptools) #can read shapefiles (layers of data e.g. roads) for use on maps
library(scales)
library(sp)
library(spatstat)
map('worldHires', 'Kenya') # looks in mapdata database worldHires and plots Kenya

#Plot multiple countries by placing them in a vector
map('worldHires', c('Kenya', 'Ethiopia'), ylim=c(-5,10), add=TRUE)
map('worldHires', c('Kenya', 'Ethiopia'), ylim=c(-5,20))

#try plotting using GPS only
map('worldHires', ylim=c(-5,10), xlim=c(30,45)) #this is a nice map of the region
# Add decimal degrees data to plots sampling plots
farms <- read.csv("/home/luke/Documents/Computing/R/Maps/2014_farm_locations.csv")
points(farms$Lon, farms$Lat, pch=3, cex=1, lwd=0.1, col="red")

#Try to add counties to Kenya and Ethiopia
#Add Kenyan counties
Ken_counties <- readShapePoly(paste("/home/luke/Documents/Computing/R/Maps/Ken",
                                    "ya_counties/County.shp", sep="")) #this works
#Add Ethiopian zones
Eth_zones <- readShapePoly(paste("/home/luke/Documents/Computing/R/Maps/Eth",
                                    "iopia_zones/Ethiopia_admin_WGS84.shp", sep=""))
#Ehthiopian regions
Eth_regions <- readShapePoly(paste("/home/luke/Documents/Computing/R/Maps/Ethi",
                                   "opia_zones/Ethiopia_regions_2014.shp", sep=""))


#Disconnect between border of Kenya and counties, which is due to body of water.
#Try adding shapefile of African water bodies to help
water <- readShapePoly(paste("/home/luke/Documents/Computing/R/Maps/Africa_wat",
                                   "erbodies/africa_water_bodies.shp", sep=""))
plot(water, add=TRUE, col=alpha("blue",0.4))


names(Ken_counties)
Ken_counties$COUNTY

#Kenya with counties and sampling sites
map('worldHires', 'Kenya')
plot(Ken_counties, lwd=0.1 , add=TRUE, col=alpha("green",0.1))
points(farms$Lon, farms$Lat, pch=3, cex=2, lwd=2, col="red")
#add water
plot(water, add=TRUE, col=alpha("blue",0.4))

#Ethiopia with counties, sampling sites, and water
map('worldHires', 'Ethiopia') #THIS NOT ACCURATE, EXTRA PART IN NORTH
#LOAD SHAPEFILE INSTEAD
Eth <- readShapePoly(paste("/home/luke/Documents/Computing/R/Maps/Ethi",
                                   "opia_zones/ETH_outline.shp", sep=""))
plot(Eth, xlim=c(33,48), ylim=c(3,15))
plot(Eth_zones, lwd=0.1 , add=TRUE, col=alpha("green",0.1))
plot(Eth_regions, lwd=0.1 , add=TRUE, col=alpha("green",0.1))
points(farms$Lon, farms$Lat, pch=3, cex=2, lwd=2, col="red")
#add water
plot(water, lwd=0.1, add=TRUE, col=alpha("blue",0.4))


#To do zoomed in map just with sampling sites:
map('worldHires', ylim=c(-1.6,1.5), xlim=c(35.4,38.7))
plot(Ken_counties, lwd=0.1 , add=TRUE, col=alpha("green",0.1))
points(farms$Lon, farms$Lat, pch=3, cex=1, lwd=2, col="red")

#To get some data on crop losses per county can use Kate Snipes report and email her.
