#######################################################################################################################################
############### AQUATIC WARBLER MONITORING - COVARIATE SELECTION FOR TREND MODEL USING N-MIXTURE MODELS IN 'unmarked' ##################
#######################################################################################################################################
# written by steffen.oppel@vogelwarte.ch, December 2026
# PURPOSE: explore which habitat covariates best explain abundance and detection of singing males,
#          to decide which covariates to build into the JAGS trend model in 'AQWA_trend_analysis.r'
# DATA:    prepared in 'AQWA_BMM_data_preparation_multiyear.r' and saved in data/AQWA_trend_input.RData
#
# APPROACH (multi-stage all-subsets selection, ranked by AIC):
#   - every transect x year is one 'site' (stacked design), with up to 3 counts per year
#   - all models contain a linear year trend and a random transect intercept on abundance (1|Transect),
#     which mirrors the structure of the JAGS trend model (loglam + trend*year + lam.site[i])
#   - Stage 0: check the mixture/heterogeneity structure (Poisson, NegBin, Poisson + random transect effect)
#   - Stage 1: all combinations of DETECTION covariates, with a global abundance model
#   - Stage 2: all combinations of ABUNDANCE covariates, with the best detection model from stage 1
#   - Stage 3: compare parameterisation of the ordinal habitat variables (mean score vs. proportion of sections per category)
#   - Stage 4: re-check the top detection models with the final abundance model
#   - all models are fitted to exactly the same sites, so AIC values are comparable across all stages
#
# NOTES:
#   - MuMIn::dredge() does not work for pcount models with random effects (unmarked >= 1.4), so all subsets are built and fitted here
#   - habitat data do not exist for 2011, so model selection uses 2012-2025 transect-years with complete habitat data
#   - covariates are standardised (mean 0, SD 1); means and SDs are in 'cov.scaling' (needed to scale covariates in JAGS the same way)
#   - fitting ~650 models with a random effect takes ~1-2 hours on 5 cores. Results are saved to output/ so the script does not need to be re-run.



############### LOAD THE REQUIRED PACKAGES #########################################################

library(unmarked)
library(parallel)



############### SET THE WORKING DIRECTORY #########################################################

try(setwd("C:/Users/jba/OneDrive - Vogelwarte/Projects/Aquatic Warbler Steffen/Github repo/AQWA"),silent=T)
try(setwd("C:/STEFFEN/OneDrive - Vogelwarte/ExternalCollaborations/AQWA"),silent=T)
try(setwd("C:/Users/sop/OneDrive - Vogelwarte/ExternalCollaborations/AQWA"),silent=T)



############### SETTINGS #########################################################

K <- 120                                    ## upper bound of abundance; max count is 65, AIC is identical for K=120 and K=200
MIXTURE <- "P"                              ## Poisson; overdispersion among transects is handled by the random transect effect
RANDOM <- "(1|Transect)"                    ## random transect intercept on abundance (as lam.site in JAGS model)
NCORES <- max(1, detectCores() - 1)         ## number of cores for parallel model fitting
COR.THRESHOLD <- 0.7                        ## covariates with |r| above this threshold are never included in the same model

## candidate covariates (all standardised); I(x^2) is only fitted when x is also in the model
DET.CANDIDATES <- c("day", "I(day^2)",      ## survey date (seasonal change in song activity)
                    "round",                ## survey round (1,2,3) as factor
                    "yearF",                ## annual differences in detection (as p0[year] in JAGS model)
                    "veg",                  ## vegetation height (could hamper visibility/audibility)
                    "reed")                 ## reed cover (noisier, denser vegetation)

ABU.CANDIDATES <- c("veg", "I(veg^2)",      ## mean vegetation height score (1-4)
                    "wat", "I(wat^2)",      ## mean water level score (1-4); AQWA prefer intermediate water levels
                    "lit",                  ## mean litter score
                    "reed",                 ## mean reed cover score
                    "tree",                 ## mean tree/shrub cover score
                    "clump",                ## mean vegetation clump score
                    "ruts",                 ## mean score of ruts/damage by machinery
                    "mown")                 ## proportion of sections mown ('unused' is the near-perfect inverse, r=-0.97)

## alternative parameterisation of ordinal habitat variables: proportion of sections in each category (category 1 = reference)
PROP.ALTERNATIVES <- list(veg = "veg_p2 + veg_p3 + veg_p4",
                          wat = "wat_p2 + wat_p3 + wat_p4",
                          lit = "lit_p2 + lit_p3 + lit_p4")



#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 1. LOAD DATA AND CREATE UNMARKED FRAME ----------
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

load("data\\AQWA_trend_input.RData")
suppressWarnings(rm(list = intersect(c("filter", "select"), ls())))   ## copies of dplyr functions were saved in the RData file

## y.stacked:       transect-year x 3 counts
## siteCovs.scaled: standardised habitat covariates per transect-year (+ Transect, year, yearF)
## obsCovs.stacked: standardised survey date ('day') and survey round per count
dim(y.stacked)
head(siteCovs.scaled[, c("Transect", "Year", "year", "yearF", "veg", "wat", "lit")])

## identify transect-years with complete data for ALL candidate covariates (so that all models use the same sites)
strip_I <- function(x) gsub("I\\(|\\^2\\)", "", x)
all.site.vars <- unique(c(strip_I(ABU.CANDIDATES), setdiff(strip_I(DET.CANDIDATES), c("day", "round")),
                          trimws(unlist(strsplit(unlist(PROP.ALTERNATIVES), "\\+"))), "year", "yearF", "Transect"))
keep <- complete.cases(siteCovs.scaled[, all.site.vars]) & rowSums(!is.na(y.stacked)) > 0
sprintf("%i of %i transect-years (%i transects, years %s) have complete covariate data",
        sum(keep), length(keep), length(unique(siteCovs.scaled$Transect[keep])),
        paste(range(siteCovs.scaled$Year[keep]), collapse = "-"))

## drop unused factor levels (e.g. 2011 in yearF)
sc <- droplevels(siteCovs.scaled[keep, ])
oc <- list(day = obsCovs.stacked$day[keep, ],
           round = matrix(as.character(obsCovs.stacked$round[keep, ]), ncol = ncol(y.stacked)))

umf <- unmarkedFramePCount(y = y.stacked[keep, ], siteCovs = sc, obsCovs = oc)
obsCovs(umf)$round <- factor(obsCovs(umf)$round)
summary(umf)


## CORRELATION AMONG CANDIDATE COVARIATES ##
cand.vars <- unique(strip_I(c(ABU.CANDIDATES, setdiff(DET.CANDIDATES, c("day", "I(day^2)", "round", "yearF")))))
cor.mat <- cor(sc[, cand.vars])
round(cor.mat, 2)
high.cor <- which(abs(cor.mat) > COR.THRESHOLD & upper.tri(cor.mat), arr.ind = TRUE)
high.cor.pairs <- cbind(rownames(cor.mat)[high.cor[, 1]], colnames(cor.mat)[high.cor[, 2]])
high.cor.pairs   ## these pairs will never be in the same submodel



#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 2. HELPER FUNCTIONS TO BUILD AND FIT MODEL SETS ----------
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

## all subsets of a set of candidate terms, respecting:
##   (a) quadratic terms only together with their linear term
##   (b) no pair of highly correlated covariates in the same submodel
all_subsets <- function(terms, cor.pairs = high.cor.pairs) {
  sets <- unlist(lapply(0:length(terms), function(k) combn(terms, k, simplify = FALSE)), recursive = FALSE)
  ok <- vapply(sets, function(s) {
    quad <- grep("^I\\(", s, value = TRUE)
    if (length(quad) > 0 && !all(strip_I(quad) %in% s)) return(FALSE)
    if (nrow(cor.pairs) > 0) {
      for (i in seq_len(nrow(cor.pairs))) if (all(cor.pairs[i, ] %in% strip_I(s))) return(FALSE)
    }
    TRUE
  }, logical(1))
  vapply(sets[ok], function(s) if (length(s) == 0) "1" else paste(s, collapse = " + "), character(1))
}

## fit a single pcount model and return a one-row summary (fitted model objects are too large to keep for hundreds of models)
fit_one <- function(det, abu, umf, K, mixture, random) {
  state <- paste(c(abu, random), collapse = " + ")
  form <- as.formula(paste("~", det, "~", state))
  t0 <- Sys.time()
  m <- tryCatch(suppressWarnings(pcount(form, data = umf, K = K, mixture = mixture)), error = function(e) e)
  if (inherits(m, "error")) {
    return(data.frame(det = det, abu = abu, nPars = NA, logLik = NA, AIC = NA, converged = FALSE, SE.ok = FALSE,
                      mins = NA, error = conditionMessage(m)))
  }
  nll <- m@negLogLike
  aic <- m@AIC
  se <- tryCatch(sqrt(diag(vcov(m))), error = function(e) NA)
  data.frame(det = det, abu = abu, nPars = round((aic - 2 * nll) / 2), logLik = -nll, AIC = aic,
             converged = isTRUE(m@opt$convergence == 0), SE.ok = all(is.finite(se)),
             mins = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), error = "")
}

## fit a set of models in parallel (det and abu are vectors of the same length, or one of them length 1)
fit_set <- function(det, abu, random = RANDOM, mixture = MIXTURE, label = "") {
  grid <- data.frame(det = det, abu = abu, stringsAsFactors = FALSE)
  cat(sprintf("\n%s: fitting %i models on %i cores - started %s\n", label, nrow(grid), NCORES, format(Sys.time(), "%H:%M")))
  cl <- makeCluster(NCORES, rscript_args = "--vanilla")   ## vanilla: do not load user profile on every worker
  on.exit(stopCluster(cl))
  clusterCall(cl, function(p) .libPaths(p), .libPaths())
  clusterEvalQ(cl, suppressPackageStartupMessages(library(unmarked)))
  res <- parLapplyLB(cl, seq_len(nrow(grid)), function(i, grid, umf, K, mixture, random, fit_one) {
    fit_one(grid$det[i], grid$abu[i], umf, K, mixture, random)
  }, grid = grid, umf = umf, K = K, mixture = mixture, random = random, fit_one = fit_one)
  res <- do.call(rbind, res)
  res$stage <- label
  cat(sprintf("%s: finished %s; %i models failed, %i with non-finite SEs\n", label, format(Sys.time(), "%H:%M"),
              sum(is.na(res$AIC)), sum(!res$SE.ok & !is.na(res$AIC))))
  res
}

## AIC table: sorted, with delta AIC and Akaike weights
aic_table <- function(res) {
  res <- res[!is.na(res$AIC), ]
  res <- res[!duplicated(res[, c("det", "abu")]), ]
  res <- res[order(res$AIC), ]
  res$deltaAIC <- round(res$AIC - min(res$AIC), 2)
  res$weight <- round(exp(-0.5 * res$deltaAIC) / sum(exp(-0.5 * res$deltaAIC)), 4)
  res$cum.weight <- round(cumsum(res$weight), 4)
  res$model <- paste0("p(", res$det, ") lambda(", res$abu, ")")
  rownames(res) <- NULL
  res[, c("model", "det", "abu", "nPars", "logLik", "AIC", "deltaAIC", "weight", "cum.weight", "converged", "SE.ok", "stage")]
}

## summed Akaike weights of each term (relative variable importance) in one part of the model
term_importance <- function(tab, part = c("abu", "det"), terms) {
  part <- match.arg(part)
  imp <- vapply(terms, function(t) {
    has <- vapply(strsplit(tab[[part]], " \\+ "), function(x) t %in% x, logical(1))
    sum(tab$weight[has])
  }, numeric(1))
  data.frame(term = terms, summed.weight = round(imp, 3), n.models = vapply(terms, function(t)
    sum(vapply(strsplit(tab[[part]], " \\+ "), function(x) t %in% x, logical(1))), numeric(1)),
    row.names = NULL)[order(-imp), ]
}

## clean model string for printing
print_top <- function(tab, n = 20) print(head(tab[, c("model", "nPars", "AIC", "deltaAIC", "weight", "cum.weight", "SE.ok")], n), right = FALSE)



#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 3. STAGE 0: CHECK HETEROGENEITY STRUCTURE (Poisson vs NegBin vs Poisson + random transect effect) ----------
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

DET.GLOBAL <- paste(DET.CANDIDATES, collapse = " + ")
ABU.GLOBAL <- paste(c(ABU.CANDIDATES, "year"), collapse = " + ")

stage0 <- rbind(
  fit_set(DET.GLOBAL, ABU.GLOBAL, random = NULL, mixture = "P", label = "S0_Poisson"),
  fit_set(DET.GLOBAL, ABU.GLOBAL, random = NULL, mixture = "NB", label = "S0_NegBin"),
  fit_set(DET.GLOBAL, ABU.GLOBAL, random = RANDOM, mixture = "P", label = "S0_Poisson_RE"))
stage0$model <- c("Poisson", "Negative binomial", "Poisson + (1|Transect)")
stage0$deltaAIC <- round(stage0$AIC - min(stage0$AIC), 1)
stage0[, c("model", "nPars", "logLik", "AIC", "deltaAIC")]
## a Poisson model without transect heterogeneity is strongly overdispersed and will overstate covariate support;
## all following models therefore use Poisson + random transect effect, which matches the JAGS trend model
## (if the NegBin model has much lower AIC, consider an overdispersion term in the JAGS model)



#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 4. STAGE 1: SELECT DETECTION COVARIATES (with global abundance model) ----------
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

det.sets <- all_subsets(DET.CANDIDATES)
stage1 <- fit_set(det.sets, ABU.GLOBAL, label = "S1_detection")
tab1 <- aic_table(stage1)
print_top(tab1, 15)
term_importance(tab1, "det", DET.CANDIDATES)

BEST.DET <- tab1$det[1]
BEST.DET



#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 5. STAGE 2: SELECT ABUNDANCE COVARIATES (with best detection model) ----------
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## the linear year trend is always included, because it is the parameter of interest in the trend model

abu.sets <- all_subsets(ABU.CANDIDATES)
abu.sets <- ifelse(abu.sets == "1", "year", paste(abu.sets, "+ year"))
stage2 <- fit_set(BEST.DET, abu.sets, label = "S2_abundance")
tab2 <- aic_table(stage2)
print_top(tab2, 20)
term_importance(tab2, "abu", ABU.CANDIDATES)

BEST.ABU <- tab2$abu[1]
BEST.ABU



#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 6. STAGE 3: PARAMETERISATION OF ORDINAL HABITAT VARIABLES (mean score vs. proportion per category) ----------
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## for each of veg, wat, lit in the top abundance model, replace the mean score (linear + quadratic) with the
## proportion of sections in categories 2-4 (as in the 2013 analysis), singly and in all combinations

swap_terms <- function(abu, vars) {
  terms <- strsplit(abu, " \\+ ")[[1]]
  for (v in vars) terms <- c(terms[!strip_I(terms) %in% v], PROP.ALTERNATIVES[[v]])
  paste(terms, collapse = " + ")
}
vars.in.top <- intersect(names(PROP.ALTERNATIVES), strip_I(strsplit(BEST.ABU, " \\+ ")[[1]]))
if (length(vars.in.top) > 0) {
  swaps <- unlist(lapply(seq_along(vars.in.top), function(k) combn(vars.in.top, k, simplify = FALSE)), recursive = FALSE)
  abu.alt <- vapply(swaps, function(v) swap_terms(BEST.ABU, v), character(1))
  stage3 <- fit_set(BEST.DET, abu.alt, label = "S3_parameterisation")
  tab3 <- aic_table(rbind(stage2[stage2$abu == BEST.ABU, ], stage3))
  print_top(tab3)
  BEST.ABU <- tab3$abu[1]
} else {
  stage3 <- NULL
  cat("none of", names(PROP.ALTERNATIVES), "in top abundance model - stage 3 skipped\n")
}



#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 7. STAGE 4: RE-CHECK TOP DETECTION MODELS WITH FINAL ABUNDANCE MODEL ----------
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## the detection model was selected with the global abundance model; check that the ranking holds

det.recheck <- setdiff(head(tab1$det, 8), BEST.DET)
stage4 <- fit_set(det.recheck, BEST.ABU, label = "S4_detection_recheck")



#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 8. COMBINED AIC TABLE OF ALL MODELS (all fitted to the same data) ----------
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

## null model (only year trend, constant detection) for reference
stage.null <- fit_set("1", "year", label = "null")

all.res <- rbind(stage1, stage2, stage3, stage4, stage.null)
AIC.TABLE <- aic_table(all.res)

cat("\n\n######## MOST SUPPORTED MODELS (all models include", RANDOM, "in abundance) ########\n")
print_top(AIC.TABLE, 25)
cat(sprintf("\n%i models fitted; %i models within 2 AIC units of the top model; null model is %.1f AIC units worse\n",
            nrow(AIC.TABLE), sum(AIC.TABLE$deltaAIC <= 2), AIC.TABLE$deltaAIC[AIC.TABLE$det == "1" & AIC.TABLE$abu == "year"]))

## relative importance of covariates (summed Akaike weights across all models)
term_importance(AIC.TABLE, "det", DET.CANDIDATES)
term_importance(AIC.TABLE, "abu", c(ABU.CANDIDATES, unlist(strsplit(unlist(PROP.ALTERNATIVES), " \\+ "))))

## models with problems (failed or non-finite SEs) - check these if they rank highly
subset(all.res, is.na(AIC) | !SE.ok, select = c(det, abu, stage, error))


## WRITE OUTPUT ##
dir.create("output", showWarnings = FALSE)
write.csv(AIC.TABLE, "output/AQWA_pcount_AIC_table_all_models.csv", row.names = FALSE)
write.csv(stage0[, c("model", "nPars", "logLik", "AIC", "deltaAIC")], "output/AQWA_pcount_AIC_mixture_check.csv", row.names = FALSE)
sink("output/AQWA_pcount_AIC_table_top_models.txt")
cat("AQWA N-mixture covariate selection (unmarked::pcount,", MIXTURE, "+", RANDOM, ", K =", K, ")\n")
cat("Data:", nrow(sc), "transect-years,", length(unique(sc$Transect)), "transects,", paste(range(sc$Year), collapse = "-"), "\n\n")
print_top(AIC.TABLE, 25)
sink()



#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 9. SUMMARY OF TOP MODEL ----------
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

top.form <- as.formula(paste("~", AIC.TABLE$det[1], "~", AIC.TABLE$abu[1], "+", RANDOM))
top.form
top <- pcount(top.form, data = umf, K = K, mixture = MIXTURE)
summary(top)
saveRDS(list(top = top, AIC.TABLE = AIC.TABLE, stage0 = stage0, umf = umf, cov.scaling = cov.scaling),
        "output/AQWA_pcount_selection_results.rds")

## check that K is large enough: estimates should not change with larger K
top.K <- update(top, K = 2 * K)
round(cbind(K = coef(top), K2 = coef(top.K)), 3)

## goodness of fit of top model (parametric bootstrap with Freeman-Tukey statistic; slow, increase nsim for final check)
freeTuke <- function(fm) {
  observed <- getY(fm@data)
  expected <- fitted(fm)
  sum((sqrt(observed) - sqrt(expected))^2, na.rm = TRUE)
}
# pb <- parboot(top, freeTuke, nsim = 100, parallel = TRUE, ncores = NCORES)
# pb

## covariates to build into the JAGS trend model:
cat("\nDETECTION covariates (logit(p)):", AIC.TABLE$det[1],
    "\nABUNDANCE covariates (log(lambda)):", AIC.TABLE$abu[1], "+ random transect effect\n")
