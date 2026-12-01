#####################################################################################################
#####     AQUATIC WARBLER TREND MONITORING FROM REPEATED TRANSECT SURVEYS           #################
##### 	DATA PREPARATION FOR MULTI-YEAR ANALYSIS IN JAGS  				#################
#####################################################################################################
## based on Kery et al 2005
## modified by steffen.oppel@rspb.org.uk on 24 Aug 2013
## modified by steffen.oppel@vogelwarte.ch in January 2026


rm(list=ls())
YEAR<-2025					### LAST YEAR WITH DATA FOR MONITORING
nyears<-length(c(2011:YEAR))		### number of years for analysis
nsites<-50					### number of transects




library(tidyverse)
library(data.table)
library(jagsUI)
library(readxl)
library(IPMbook)
library(reshape2)
filter<-dplyr::filter
select<-dplyr::select




############################################################################
#
# 1. LOAD DATA-------------
# 
##############################################################################
try(setwd("C:/Users/jba/OneDrive - Vogelwarte/Projects/Aquatic Warbler Steffen/Github repo/AQWA"),silent=T)
try(setwd("C:/STEFFEN/OneDrive - Vogelwarte/ExternalCollaborations/AQWA"),silent=T)
try(setwd("C:/Users/sop/OneDrive - Vogelwarte/ExternalCollaborations/AQWA"),silent=T)

AW<-fread("data/AQWA_counts_POL.csv") %>%
  mutate(Date=dmy(Date))
head(AW)
years<-unique(AW$Year)
table(AW$No_singing_males)

hab<-fread("data/AQWA_habitat_POL.csv") %>%
  mutate(Date=dmy(Date)) %>%
  dplyr::filter(!is.na(Transect))
head(hab)
dim(hab)
dim(AW)


### CONVERT DATES INTO A CONTINUOUS NUMBER STARTING ON the earliest day ever surveyed
AW$yday<-yday(AW$Date)
min(AW$yday)
AW$yday<-AW$yday-(min(AW$yday)-1)



########## SPLIT SURVEYS DATA FRAME INTO SITE AND SURVEY SPECIFIC INFORMATION ###########
# sites<-aggregate(tree_height~Transect_ID+Block+Year+Dead_vegetation+Water+Veg_height, data=surveys, FUN='unique')
# surveys<-aggregate(Date~Transect_ID+Count+Year+MeanTemperatureC+MeanWindSpeedKmh+Precipitationmm+Observer, data=surveys, FUN='unique')
# head(surveys)
# dim(surveys)
# head(sites)
# dim(sites)

sites<-hab %>%
  dplyr::filter(!is.na(Transect)) %>%
  dplyr::filter(Transect!="") %>%
  group_by(Year, Transect) %>%
  summarise(veg_height=mean(Av_veget_height),tree=mean(Trees_shrubs),tree_height=mean(Tree_shrub_av_height), reed=mean(Reed), water=mean(Water_level), litter=mean(Litter)) %>%
  ungroup()
  #mutate(site=paste(Transect,"_",Part_of_transect))
dim(sites)


habsurveys<-hab %>%
  group_by(Year, Transect) %>%
  summarise(day=first(Date)) %>%
  ungroup()
dim(habsurveys)

surveys<-AW %>%
  group_by(Year,Transect_no, Control) %>%
  summarise(N=sum(No_singing_males),day=first(yday))
dim(surveys)


### TRYING TO UNDERSTAND HOW OFTEN EACH TRANSECT WAS COUNTED

surveys %>%
  group_by(Year,Transect_no) %>%
  summarise(counts=max(Control)) %>%
  pivot_wider(names_from='Year', values_from='counts')


nsites<-length(unique(sites$Transect))
nyears<-length(unique(surveys$Year))


# ### ADD THE NUMBER OF AQWA TO EACH SURVEY, including zero counts (which are not in the imported query)
# 
# surveys$AQWA <- 0  										 # creates a blank data frame that has zero for every count
# surveys$Transect<-paste(surveys$Transect_ID,surveys$Count,surveys$year,sep = "_")		# creates a matching expression for each transect and count
# birds$Transect<-paste(birds$Transect_ID,birds$Count, birds$Year ,sep = "_")			# creates a matching expression for each transect and count
# surveys$AQWA[match(birds$Transect,surveys$Transect)]<-birds$SumOfnumber_males		# adds the data to the right transect and count based on the matching expression for each transect and count
# surveys$AQWA[is.na(surveys$AQWA)]<-0								# all NA in the AQWA field are because of zero counts
# head(surveys)
# 
# 
# #### ADD MISSING SURVEYS ###########
# 
# 
# if (dim(surveys)[1]==nyears*3*nsites){    					### this must be same dimensions as 50*3*2=300 
# surveys<-surveys[order(surveys$Transect_ID,surveys$Count, decreasing=F),]
# head(surveys)



######################################################################################################
# 
# 2. CREATE ARRAY WITH SURVEY DATA TO SAVE FOR JAGS -------------------------
# 
#######################################################################################################

# number of transects changes over time
# number of controls varies by year and transect
# needs robust loop to generate a full array


# If duplicates per cell **do not** exist:
AQWA.y <- acast(surveys, Transect_no ~ Control ~ Year, value.var = "N")
obs.cov.day <- acast(surveys, Transect_no ~ Control ~ Year, value.var = "day")
obs.cov.eff <- acast(surveys, Transect_no ~ Control ~ Year, value.var = "N")
obs.cov.eff <- ifelse(is.na(obs.cov.eff),0,1)
             




######################################################################################################
#
# 3. PREPARE SITE AND OBSERVATION COVARIATES FOR EXPLORATORY N-MIXTURE MODELS IN 'unmarked' ----------
#
#######################################################################################################
## habitat is recorded per 200 m section (5 per transect) once per year from 2012 (NO habitat data in 2011)
## in 11 transect-years habitat was recorded in two controls - these records are averaged
## all habitat variables are ordered categories (see sheet 'Guildelines' in data/Monitoring data 2011-2025.xlsx):
##   Av_veget_height 1-<40cm, 2-41-80cm, 3-81-120cm, 4->120cm
##   Water_level     1-below ground, 2-appears if stomped, 3-up to 15cm, 4->15cm
##   Litter          1-<10%, 2-10-50%, 3-51-100%, 4-100% and >15cm thick
##   Reed            1-<5%, 2-6-50%, 3->50%
##   Trees_shrubs    1-up to 5%, 2-6-30%, 3->30%
##   Clumps_of_veg   1-lack, 2-<25%, 3-25-75%, 4->75%
##   Ruts            1-no signs, 2-scarce, 3-many
##   Nest_place      1-lack or scarce, 2-multiple
##   Use_type        1-mowing, 2-grazing, 3-mowing+grazing, 4-no use, 5-other
##   When_used       1-last year, 2-two or more years ago, 3-not relevant
##   Tree_shrub_spec 1-willow, 2-birch, 3-alder, 4-not relevant
## each ordinal variable is summarised per transect-year in two ways:
##   (a) mean category score across sections (e.g. 'veg')
##   (b) proportion of sections in each category (e.g. 'veg_p1'...'veg_p4', as veg1-veg4 in the 2013 analysis)


## 3.1. CLEAN SECTION-LEVEL HABITAT DATA -----------------------------------------

### set codes outside the documented range to NA (e.g. Reed=0, Ruts=0, Nest_place=3)
hab_codes<-list(Use_type=1:5, When_used=1:3, Ruts=1:3, Clumps_of_vegetation=1:4,
                Av_veget_height=1:4, Trees_shrubs=1:3, Tree_shrub_spec=1:4,
                Reed=1:3, Water_level=1:4, Litter=1:4, Nest_place=1:2)
habsec<-hab %>% dplyr::filter(Transect!="")
sapply(names(hab_codes), function(v) sum(!is.na(habsec[[v]]) & !(habsec[[v]] %in% hab_codes[[v]])))   ### number of invalid codes set to NA
for (v in names(hab_codes)) {habsec[[v]][!(habsec[[v]] %in% hab_codes[[v]])]<-NA}

habsec<-habsec %>%
  rename(veg=Av_veget_height, wat=Water_level, lit=Litter, reed=Reed, tree=Trees_shrubs,
         clump=Clumps_of_vegetation, ruts=Ruts, nest=Nest_place) %>%
  mutate(mown=as.integer(Use_type %in% c(1,3)),                       ### binary land use indicators per section
         grazed=as.integer(Use_type %in% c(2,3)),
         unused=as.integer(Use_type==4),
         used_lastyear=as.integer(When_used==1),
         willow=as.integer(Tree_shrub_spec==1),
         birch=as.integer(Tree_shrub_spec==2),
         alder=as.integer(Tree_shrub_spec==3),
         tree_height=ifelse(Tree_shrub_spec %in% 4, 0, Tree_shrub_av_height)) %>%   ### no trees/shrubs = 0 cm
  mutate(across(c(mown,grazed,unused), ~ifelse(is.na(Use_type), NA, .x)),
         used_lastyear=ifelse(is.na(When_used), NA, used_lastyear),
         across(c(willow,birch,alder), ~ifelse(is.na(Tree_shrub_spec), NA, .x)))


## 3.2. SUMMARISE HABITAT PER TRANSECT AND YEAR ----------------------------------

ord_vars<-c("veg","wat","lit","reed","tree","clump","ruts","nest")
bin_vars<-c("mown","grazed","unused","used_lastyear","willow","birch","alder")

siteCov.long<-habsec %>%
  group_by(Year, Transect) %>%
  summarise(across(all_of(ord_vars), list(p1=~mean(.x==1, na.rm=T), p2=~mean(.x==2, na.rm=T),
                                          p3=~mean(.x==3, na.rm=T), p4=~mean(.x==4, na.rm=T)), .names="{.col}_{.fn}"),
            across(all_of(c(ord_vars,bin_vars,"tree_height")), ~mean(.x, na.rm=T)),
            nsections=n_distinct(Part_of_transect),
            .groups="drop") %>%
  mutate(across(where(is.numeric), ~ifelse(is.nan(.x), NA, .x)))

### remove proportion columns for categories that do not exist (e.g. reed_p4, nest_p3)
emptycats<-paste(rep(ord_vars,each=4), paste0("p",1:4), sep="_")
emptycats<-emptycats[sapply(emptycats, function(v) all(siteCov.long[[v]] %in% c(0,NA)))]
siteCov.long<-siteCov.long %>% select(-all_of(emptycats))
covnames<-setdiff(names(siteCov.long), c("Year","Transect","nsections"))
head(siteCov.long)
summary(siteCov.long)


## 3.3. CAST SITE COVARIATES INTO TRANSECT x YEAR MATRICES (SAME ORDER AS AQWA.y) ----

transects<-dimnames(AQWA.y)[[1]]
yearnames<-dimnames(AQWA.y)[[3]]
nsites<-length(transects)
nyears<-length(yearnames)

sitegrid<-expand_grid(Year=as.integer(yearnames), Transect=transects) %>%   ### Transect varies fastest within Year
  left_join(siteCov.long, by=c("Year","Transect"))

siteCovList<-lapply(setNames(covnames,covnames), function(v)
  matrix(sitegrid[[v]], nrow=nsites, ncol=nyears, dimnames=list(transects,yearnames)))
siteCovList$veg[1:5,]     ### check: one row per transect, one column per year; 2011 is all NA


## 3.4. OBSERVATION COVARIATES (TRANSECT x CONTROL x YEAR) -------------------------
## no weather or observer data are available in the raw data - only survey date and survey round

obs.cov.round<-array(rep(as.integer(dimnames(AQWA.y)[[2]]), each=nsites), dim=dim(AQWA.y), dimnames=dimnames(AQWA.y))
obs.cov.round[is.na(AQWA.y)]<-NA
dim(obs.cov.day)
dim(obs.cov.round)


## 3.5. STACK TRANSECT-YEARS AS 'SITES' FOR SINGLE-SEASON pcount MODELS --------------
## each transect-year becomes one row; year and transect enter as site covariates

y.stacked<-do.call(rbind, lapply(1:nyears, function(t) AQWA.y[,,t]))
day.stacked<-do.call(rbind, lapply(1:nyears, function(t) obs.cov.day[,,t]))
round.stacked<-do.call(rbind, lapply(1:nyears, function(t) obs.cov.round[,,t]))
rownames(y.stacked)<-rownames(day.stacked)<-rownames(round.stacked)<-paste(sitegrid$Transect, sitegrid$Year, sep="_")

siteCovs.stacked<-sitegrid %>%
  mutate(year=Year-min(Year), yearF=factor(Year), Transect=factor(Transect)) %>%
  as.data.frame()

### remove transect-years without any count (transects TBB51-TBB80 in 2011)
keep<-rowSums(!is.na(y.stacked))>0
y.stacked<-y.stacked[keep,]
day.stacked<-day.stacked[keep,]
round.stacked<-round.stacked[keep,]
siteCovs.stacked<-siteCovs.stacked[keep,]
dim(y.stacked)

### standardise continuous covariates (store mean and sd for back-transformation)
scalevars<-c(covnames,"year")
cov.scaling<-data.frame(covariate=c(scalevars,"day"),
                        mean=c(sapply(siteCovs.stacked[scalevars], mean, na.rm=T), mean(day.stacked, na.rm=T)),
                        sd=c(sapply(siteCovs.stacked[scalevars], sd, na.rm=T), sd(day.stacked, na.rm=T)))
siteCovs.scaled<-siteCovs.stacked
for (v in scalevars) {siteCovs.scaled[[v]]<-(siteCovs.stacked[[v]]-cov.scaling$mean[cov.scaling$covariate==v])/cov.scaling$sd[cov.scaling$covariate==v]}
obsCovs.stacked<-list(day=(day.stacked-cov.scaling$mean[cov.scaling$covariate=="day"])/cov.scaling$sd[cov.scaling$covariate=="day"],
                      round=matrix(as.character(round.stacked), nrow=nrow(round.stacked)))   ### character is converted to factor by unmarked

### transect-years with complete CORE habitat data (2012-2025 only) - use for model selection with habitat covariates
### nest, used_lastyear, tree_height and tree species have more missing transect-years (36-75) and are NOT in the core set
### NOTE: unmarked drops sites with missing values in covariates used in a model, so compare models by AIC only on the SAME sites
core.covs<-c(grep("^(veg|wat|lit|reed|tree|clump|ruts)", covnames, value=T), "mown","grazed","unused")
core.covs<-setdiff(core.covs, "tree_height")
hab.complete<-complete.cases(siteCovs.stacked[,core.covs])
colSums(is.na(siteCovs.stacked[hab.complete,covnames]))   ### remaining NA in non-core covariates
table(hab.complete, siteCovs.stacked$Year)


## 3.6. CREATE unmarkedFramePCount OBJECTS (if 'unmarked' is installed) -------------

if (requireNamespace("unmarked", quietly=TRUE)) {
  umf.all<-unmarked::unmarkedFramePCount(y=y.stacked, siteCovs=siteCovs.scaled, obsCovs=obsCovs.stacked)
  umf.hab<-unmarked::unmarkedFramePCount(y=y.stacked[hab.complete,], siteCovs=siteCovs.scaled[hab.complete,],
                                         obsCovs=lapply(obsCovs.stacked, function(x) x[hab.complete,]))
  summary(umf.hab)
  ### example: m1<-unmarked::pcount(~day+round ~veg+wat+lit+year, data=umf.hab, K=max(y.stacked,na.rm=T)+50)
} else {
  message("Package 'unmarked' not installed - frames can be built later from y.stacked, siteCovs.scaled and obsCovs.stacked")
}





#### SAVE WORKSPACE

try(setwd("C:/Users/jba/OneDrive - Vogelwarte/Projects/Aquatic Warbler Steffen/Github repo/AQWA"),silent=T)
try(setwd("C:/STEFFEN/OneDrive - Vogelwarte/ExternalCollaborations/AQWA"),silent=T)
try(setwd("C:/Users/sop/OneDrive - Vogelwarte/ExternalCollaborations/AQWA"),silent=T)
### remove temporary objects only (keeps AW, hab, AQWA.y, obs.cov.*, siteCov.long, siteCovList, *.stacked, cov.scaling, umf.*)
rm(list=intersect(c("habsurveys","sites","sitegrid","keep","v","emptycats","scalevars","hab_codes","YEAR"), ls()))
ls()
save.image("data\\AQWA_trend_input.RData")

### OBSOLETE (2013 manuscript; refers to covariates veg2, wat2 etc. that are now in siteCovList)
# bugs.data<-list(M = AQWA.y, nsite=nsites, nrep=3, primocc=seq(1:nyears), nyear=nyears,veg2=veg2,veg3=veg3,veg4=veg4, wat2=wat2,wat3=wat3,wat4=wat4)
# rm(AQWA.y,d,day,lit1,lit2,lit3,lit4,nsites,nyears,rain,temp,veg1,veg2,veg23,veg3,veg4,wat1,wat2,wat3,wat4,wind)
# save.image("C:\\STEFFEN\\MANUSCRIPTS\\Submitted\\AQWA_census\\PeerageofScience\\AquaticWarbler_monitoring_data.RData")




######################################################################################################
# 
# 7. SPECIFY TREND MODEL IN JAGS ------------------------
# 
#######################################################################################################


model{
  
  # Priors
  loglam~dunif(-5,5)##mean abundance prior
  trend~dunif(-10,10)##    trend prior
  
  for(i in 1:nsite){
    lam.site[i]~dnorm(0,tau.site)T(-20, 20)## needs to be T(-20, 20) in JAGS
  }
  tau.site<-1/(sigma.site*sigma.site)
  sigma.site~dunif(0,10)
  for(year in 1:nyear){
    p0[year]~dunif(0,1)
    logitp0[year]<-log(p0[year]/(1-p0[year]))
  }
  tau.lp<-1/(sigma.p*sigma.p)
  sigma.p~dunif(0,10)
  
  
  # State and observation models
  for(year in 1:nyear){
    for(i in 1:nsite){
      log(lambda[i,year])<- loglam + trend*primocc[year]+lam.site[i]## 'primocc' is the primary occasion - here: years
      #log(lambda[i,year])<- loglam + lam.site[i]
      N[i,year]~dpois(lambda[i,year])
      
      for(t in 1:nrep){
        M[i,t,year]~dbin(p[i,t,year],N[i,year])
        p[i,t,year] <- exp(lp[i,t,year])/(1+exp(lp[i,t,year]))
        lp[i,t,year] ~ dnorm(mu.lp[i,t,year], tau.lp)T(-20, 20) # H.c.
        mu.lp[i,t,year]<-logitp0[year]
      }
    }
  }
  
  # Computation of fit statistic (Bayesian p-value)
  # Fit statistic for observed data
  # Also, generate replicate data and compute fit stats for them
  for(year in 1:nyear){
    totalN[year]<-sum(N[,year])
    
    for(i in 1:nsite){
      for(t in 1:nrep){
        
        # Actual data
        eval[i,t,year] <-N[i,year]*p[i,t,year] # Expected value
        sd.resi[i,t,year]<-sqrt(eval[i,t,year]*(1-p[i,t,year])) +0.5
        E[i,t,year]<-(M[i,t,year]-eval[i,t,year])/ sd.resi[i,t,year]
        E2[i,t,year] <- pow(E[i,t,year],2)
        
        # Replicate data sets
        M.new[i,t,year]~dbin(p[i,t,year],N[i,year])
        E.new[i,t,year]<-(M.new[i,t,year]-eval[i,t,year])/sd.resi[i,t,year]
        E2.new[i,t,year] <- pow(E.new[i,t,year], 2)
      }
    }
  }
  fit <- sum(E2[,,])# Sum up squared residuals for actual data set
  fit.new <- sum(E2.new[,,]) # Sum up for replicate data sets
}

