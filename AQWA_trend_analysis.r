#######################################################################################################################################
#################################### AQUATIC WARBLER MONITORING DATA ANALYSIS 2026 ####################################################
#######################################################################################################################################
# written by steffen.oppel@rspb.org.uk
# adapted in January 2026 to data up to 2025


## update 10 Dec 2026
## expanded data preparation to include site- and observation-level values for covariates in AQWA_BMM_data_preparation_multiyear.r
## fitted exploratory models in 'unmarked' to assess which covariate relationships are best for detection and site abundance in AQWA_unmarked_covariate_selection.r
## selected top model to build into trend model:
# detection: (day + I(day^2) + yearF + veg + reed)
# abundance: (veg + I(veg^2) + lit + reed + clump + mown + year + wat_p2 + wat_p3 + wat_p4)  



############### LOAD THE REQUIRED PACKAGES #########################################################

library(jagsUI)



############### SET THE WORKING DIRECTORY #########################################################

try(setwd("C:/Users/jba/OneDrive - Vogelwarte/Projects/Aquatic Warbler Steffen/Github repo/AQWA"),silent=T)
try(setwd("C:/STEFFEN/OneDrive - Vogelwarte/ExternalCollaborations/AQWA"),silent=T)
try(setwd("C:/Users/sop/OneDrive - Vogelwarte/ExternalCollaborations/AQWA"),silent=T)


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 1. LOAD DATA (prepared in script AQWA_BMM_data_preparation_multiyear.r) ----------
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

load("data\\AQWA_trend_input.RData")
y<-AQWA.y
# y<-y[1:50,,]  ## only analyse the 50 transects that existed since 2011
head(y)
str(y)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 2. FORMULATE TREND MODEL AND ANALYSE DATA ----------
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

## 2.1. Specify model in BUGS language ------
## covariates of the top model from AQWA_unmarked_covariate_selection.r (all standardised with the means and SDs in 'cov.scaling'):
##   detection: p0[year] (= yearF) + day + day^2 + veg + reed
##   abundance: year (trend) + veg + veg^2 + lit + reed + clump + mown + wat_p2 + wat_p3 + wat_p4 + random transect effect
## habitat covariates are in array habcov[transect, year, k] with k: 1=veg, 2=lit, 3=reed, 4=clump, 5=mown, 6=wat_p2, 7=wat_p3, 8=wat_p4
## there are no habitat data in 2011 and a few transect-years lack data: missing values are imputed in the model from a transect-specific mean

sink("models/NmixTrend_covariates.jags")
cat("
model{

  # PRIORS FOR ABUNDANCE ---------------------------------------------------
    loglam~dunif(-5,5)					## mean log abundance at mean covariate values
    trend~dnorm(0,0.01)					## trend per SD of (standardised) year
    beta.veg~dnorm(0,0.01)				## vegetation height (linear)
    beta.veg2~dnorm(0,0.01)				## vegetation height (quadratic)
    beta.lit~dnorm(0,0.01)				## litter
    beta.reed~dnorm(0,0.01)				## reed cover
    beta.clump~dnorm(0,0.01)			## vegetation clumps
    beta.mown~dnorm(0,0.01)				## proportion of sections mown
    beta.wat2~dnorm(0,0.01)				## proportion of sections with water level category 2
    beta.wat3~dnorm(0,0.01)				## proportion of sections with water level category 3
    beta.wat4~dnorm(0,0.01)				## proportion of sections with water level category 4

    for(i in 1:nsite){
      lam.site[i]~dnorm(0,tau.site)T(-20, 20)		## random transect effect; needs to be T(-20, 20) in JAGS
    }
    tau.site<-1/(sigma.site*sigma.site)
    sigma.site~dunif(0,10)


  # PRIORS FOR DETECTION ---------------------------------------------------
    for(year in 1:nyear){
      p0[year]~dunif(0,1)					## annual detection probability at mean date, veg and reed
      logitp0[year]<-log(p0[year]/(1-p0[year]))
    }
    alpha.day~dnorm(0,0.01)				## survey date (linear)
    alpha.day2~dnorm(0,0.01)			## survey date (quadratic)
    alpha.veg~dnorm(0,0.01)				## vegetation height
    alpha.reed~dnorm(0,0.01)			## reed cover
    tau.lp<-1/(sigma.p*sigma.p)
    sigma.p~dunif(0,10)


  # IMPUTATION OF MISSING HABITAT COVARIATES ------------------------------
    for(k in 1:ncov){
      tau.cov[k]<-1/(sigma.cov[k]*sigma.cov[k])
      sigma.cov[k]~dunif(0,10)
      for(i in 1:nsite){
        mu.cov[i,k]~dnorm(0,0.01)			## transect-specific mean of covariate k
        for(year in 1:nyear){
          habcov[i,year,k]~dnorm(mu.cov[i,k],tau.cov[k])		## observed values are data, missing values are imputed
        }
      }
    }


  # STATE AND OBSERVATION MODELS -------------------------------------------
    for(year in 1:nyear){
      for(i in 1:nsite){
        log(lambda[i,year])<- loglam + trend*yr[year] + lam.site[i] +
                              beta.veg*habcov[i,year,1] + beta.veg2*pow(habcov[i,year,1],2) +
                              beta.lit*habcov[i,year,2] + beta.reed*habcov[i,year,3] +
                              beta.clump*habcov[i,year,4] + beta.mown*habcov[i,year,5] +
                              beta.wat2*habcov[i,year,6] + beta.wat3*habcov[i,year,7] + beta.wat4*habcov[i,year,8]
        N[i,year]~dpois(lambda[i,year])

        for(t in 1:nrep){
          M[i,t,year] ~ dbin(p[i,t,year],N[i,year])
          p[i,t,year] <- exp(lp[i,t,year])/(1+exp(lp[i,t,year]))
          lp[i,t,year] ~ dnorm(mu.lp[i,t,year], tau.lp)T(-20, 20) # H.c.
          mu.lp[i,t,year]<-logitp0[year] + alpha.day*day[i,t,year] + alpha.day2*pow(day[i,t,year],2) +
                           alpha.veg*habcov[i,year,1] + alpha.reed*habcov[i,year,3]
        }
      }
    }


  # DERIVED PARAMETERS -----------------------------------------------------
    trend.annual<-trend/sd.year			## trend on log scale per year
    popgrowth<-exp(trend.annual)		## mean annual population growth rate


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
    fit <- sum(E2[,,])		# Sum up squared residuals for actual data set
    fit.new <- sum(E2.new[,,]) 	# Sum up for replicate data sets
}
",fill = TRUE)
sink()


## 2.2. Prepare covariates, bundle data, initial values and specify monitored parameters -----------
R = nrow(y)
T = ncol(y)
nyears = dim(y)[3]

## standardise covariates with the same means and SDs as in the unmarked models, so that coefficients are comparable
scale_cov <- function(x, v) (x - cov.scaling$mean[cov.scaling$covariate==v]) / cov.scaling$sd[cov.scaling$covariate==v]

## habitat covariates: array transect x year x covariate (same transect and year order as y)
hab.vars <- c("veg","lit","reed","clump","mown","wat_p2","wat_p3","wat_p4")		## order must match k in JAGS model
habcov <- array(NA, dim = c(R, nyears, length(hab.vars)), dimnames = list(dimnames(y)[[1]], dimnames(y)[[3]], hab.vars))
for (v in hab.vars) {
  habcov[,,v] <- scale_cov(siteCovList[[v]][dimnames(y)[[1]], dimnames(y)[[3]]], v)
}
apply(is.na(habcov), c(2,3), sum)		## number of missing (= imputed) transects per year and covariate

## survey date: standardised; dates are only missing where no count was done, these are set to the mean (0)
day <- scale_cov(obs.cov.day[dimnames(y)[[1]], dimnames(y)[[2]], dimnames(y)[[3]]], "day")
stopifnot(sum(is.na(day) & !is.na(y)) == 0)
day[is.na(day)] <- 0

## standardised year (as 'year' in unmarked models, where year = Year - 2011)
yr <- scale_cov(as.numeric(dimnames(y)[[3]]) - 2011, "year")
sd.year <- cov.scaling$sd[cov.scaling$covariate=="year"]

jags.data <- list(M = y, nsite = R, nrep = T, nyear = nyears,
                  yr = yr, sd.year = sd.year,
                  habcov = habcov, ncov = length(hab.vars),
                  day = day)

# Initial values
Nst <- apply(ifelse(is.na(y),0,y), c(1, 3), max) + 1
Nst[is.na(Nst)] <- 1
habcov.init <- array(ifelse(is.na(habcov), 0, NA), dim = dim(habcov))		## inits only for missing covariate values
inits <- function(){list(N = Nst, loglam = runif(1, -1, 1), trend = runif(1, -0.1, 0.1),
                         beta.veg = runif(1, -0.1, 0.1), beta.veg2 = runif(1, -0.1, 0.1), beta.lit = runif(1, -0.1, 0.1),
                         beta.reed = runif(1, -0.1, 0.1), beta.clump = runif(1, -0.1, 0.1), beta.mown = runif(1, -0.1, 0.1),
                         beta.wat2 = runif(1, -0.1, 0.1), beta.wat3 = runif(1, -0.1, 0.1), beta.wat4 = runif(1, -0.1, 0.1),
                         sigma.site = runif(1, 0, 1), sigma.p = runif(1, 0, 1), p0 = runif(nyears, 0.2, 0.8),
                         alpha.day = runif(1, -0.1, 0.1), alpha.day2 = runif(1, -0.1, 0.1),
                         alpha.veg = runif(1, -0.1, 0.1), alpha.reed = runif(1, -0.1, 0.1),
                         mu.cov = matrix(0, R, length(hab.vars)), sigma.cov = rep(1, length(hab.vars)),
                         habcov = habcov.init)}

# Parameters monitored
parameters <- c("loglam","trend","trend.annual","popgrowth",
                "beta.veg","beta.veg2","beta.lit","beta.reed","beta.clump","beta.mown","beta.wat2","beta.wat3","beta.wat4",
                "p0","alpha.day","alpha.day2","alpha.veg","alpha.reed",
                "sigma.site","sigma.p","lam.site","totalN","N", "fit", "fit.new")

# MCMC settings
ni <- 50000				## fit statistic needs >400000 to converge!!
nt <- 40
nb <- 10000
nc <- 3


## 2.3. RUN MODEL IN JAGS  -----------
trend.model <- jags(jags.data,
                  inits,
                  parameters,
                  "models/NmixTrend_covariates.jags",
                  n.chains = nc, n.thin = nt, n.iter = ni, n.burnin = nb, n.cores=nc, parallel=T)



## 2.4. SUMMARISE OUTPUT AND EVALUATE MODEL  -----------------------------------

# Evaluation of fit
plot(trend.model$sims.list$fit, trend.model$sims.list$fit.new, main = "", xlab = "Discrepancy actual data", ylab = "Discrepancy replicate data", frame.plot = FALSE)
abline(0, 1, lwd = 2, col = "black")
mean(trend.model$sims.list$fit.new > trend.model$sims.list$fit)
mean(trend.model$mean$fit) / mean(trend.model$mean$fit.new)

# Summarize posteriors
print(trend.model, dig = 2)




## 2.5. CHECK CONVERGENCE AND WRITE ALL OUTPUT INTO A TEXT FILE ----------------

out<-as.data.frame(trend.model$summary)  
out$parameter<-row.names(trend.model$summary)
names(out)[c(12,5,3,7)]<-c('parm','median','lcl','ucl')
print(trend.model, dig=3)
out %>% arrange(desc(Rhat)) %>% select(parm, median, lcl, ucl, Rhat, n.eff)
write.table(out, "output/AQWA_Biebrza_trend_model_output.csv", sep=",")




## 2.6. FIGURE OF POPULATION TRAJECTORY  ---------------------------------------

data.frame(Ntot = trend.model$mean$totalN,
                     cip = trend.model$q2.5$totalN,
                     cim = trend.model$q97.5$totalN,
                     year=seq(2011,2025,1)) %>%


  
  ggplot(aes(x = year, y = Ntot)) +
  geom_line(linewidth = 1.1, col="firebrick") +
  geom_ribbon(aes(ymin = cim, ymax = cip), linetype = 2, fill="firebrick", alpha=0.2) +
  xlab("Year") + ylab("Aquatic Warbler population size") +
  theme(panel.background=element_rect(fill="white", colour="black"), 
        axis.text=element_text(size=14, color="black"),
        axis.title=element_text(size=16),
        panel.grid.major = element_line(linewidth=.1, color="grey94"),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(fill=NA, colour = "black"))



ggsave("output/AQWA_Biebrza_trend_2011_2025.jpg", width=291,height=201, quality=100, units="mm")





#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 3. COMPARE RAW DATA WITH ESTIMATES ----------
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
AW %>% ##dplyr::filter(Year==2015) %>% dplyr::filter(Transect_no=="TBB74")
  ## dplyr::filter(as.numeric(substr(Transect_no,4,6))<51) %>% ## remove transect data that were not monitored in all years
  group_by(Year,Transect_no, Control) %>%
  summarise(N=sum(No_singing_males),day=first(yday)) %>%
  ungroup() %>%
  group_by(Year,Transect_no) %>%
  summarise(Max=mean(N)) %>% ##print(n=80)
  ungroup() %>%
  group_by(Year) %>%
  #summarise(mean=mean(Max,na.rm=T),lcl=quantile(Max,0.025, na.rm=T),ucl=quantile(Max,0.975,na.rm=T)) %>%
  summarise(mean=mean(Max,na.rm=T),sd=sd(Max,na.rm=T)) %>% mutate(lcl=mean-0.5*sd,ucl=mean+0.5*sd, Data="Raw data (Mean N per transect)") %>%
  
  bind_rows(
    data.frame(mean = trend.model$mean$totalN,
               lcl = trend.model$q2.5$totalN,
               ucl = trend.model$q97.5$totalN,
               Year=seq(2011,2025,1),
               Data="Model estimates (Total Number)")) %>%
  
  
  ggplot(aes(x = Year, y = mean, col=Data, fill=Data)) +
  geom_line(linewidth = 1.1) +
  geom_ribbon(aes(ymin = lcl, ymax = ucl), linetype = 2, alpha=0.2) +
  scale_x_continuous(breaks=seq(2011,2025,2), labels=seq(2011,2025,2)) +
  facet_wrap(~Data, ncol=1, scales="free_y") +
  xlab("Year") + ylab("Aquatic Warbler abundance") +
  theme(panel.background=element_rect(fill="white", colour="black"), 
        axis.text=element_text(size=14, color="black"),
        axis.title=element_text(size=16),
        strip.text=element_text(size=14, color="black"),
        strip.background=element_rect(fill="white", colour="black"),
        legend.text=element_text(size=12),
        legend.title = element_text(size=14),
        legend.position="none",
        legend.position.inside=c(0.18,0.82),
        panel.grid.major = element_line(linewidth=.1, color="grey94"),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(fill=NA, colour = "black"))


ggsave("output/AQWA_Biebrza_trend_2011_2025.jpg", width=201,height=291, quality=100, units="mm")



