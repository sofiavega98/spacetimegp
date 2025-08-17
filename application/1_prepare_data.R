# Script to prepare TS according to Rachel's TS paper

# Load libraries
library(sf)
library(data.table)
library(readr)
library(tigris)

project_path <- "/n/dominici_nsaph_l3/Lab/projects/tc-mortality-mtgp/"

# Load data
load("/n/dominici_nsaph_l3/Lab/analysis_archive/tropical_cyclones/sensitive/data/time_series_data.RData")
head(storm_list)

names(storm_list)

dat <- storm_list[["Katrina-2005"]]


dat<-setDT(dat)

## choose control counties (only counties within 150 miles of an exposed county) ##
## extract treated county fips codes ##
trt_fips<-as.character(dat[exposed==1,fips])

## read in the county distances file ##
county_dists <- read_csv(paste0(project_path,"data/county_dists2010.csv"))

setDT(county_dists)
county_dists[,':='(county1=str_pad(county1,5,'left','0'),county2=str_pad(county2,5,'left','0'))]
## find fips codes for controls ##
ctl_fips<-county_dists[(county1 %in% trt_fips) & (mi_to_county<=150),county2]
## subset the data to include only treated and control counties ##
dat<-dat[as.character(fips) %in% c(trt_fips,ctl_fips)]

## remove any county with <5 events for any event or with less than 100 medicare pop ##
## order the dataset appropriately ##
dat<-dat[order(dat$fips,dat$time)]
kk<-dat[,.(resp=sum(resp),copd=sum(copd),cvd=sum(cvd),deaths=sum(deaths),pop=last(ffs_denom)),by=fips]
rm_fips<-kk[resp<5 | copd<5 | cvd<5 | deaths<5 | pop<100,fips]
data<-dat[!(fips %in% rm_fips)]

# Load county shapefile data (includes lat/lon centroids)
counties <- counties(cb = TRUE, resolution = "20m") %>%
  st_centroid() %>%                      # get centroid of each county
  mutate(lat = st_coordinates(.)[,2],   # extract lat
         lon = st_coordinates(.)[,1],   # extract lon
         fips = paste0(STATEFP, COUNTYFP)) %>% # construct full FIPS code
  select(fips, lat, lon)

# Ensure fips is character in both datasets for the join
data$fips <- as.character(data$fips)

# Join to add lat/lon
data <- left_join(data, counties, by = "fips")

save(data, file = paste0(project_path,"data/katrina.Rdata"))


