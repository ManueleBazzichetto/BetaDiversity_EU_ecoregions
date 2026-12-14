#This script includes R code to run statistical matching on grassland- (habitat type 'R') and forest-ecoregions (habitat type 'T')

library(data.table)
library(sf)
#library(terra)
library(ggplot2)
library(ggpubr)

#using statistical matching should allow obtaining samples for the two periods that
#have comparable (balanced) distribution of (observed) covariates. In turn, this should allow making inference
#on the 'effect' of time on the change in the influence of the environmental drivers
#on beta diversity spatial patterns.

#note that GDMs are correlative models, so they don't allow causal inference on the effect of the drivers
#within each period.

#the problem is that EVA data are spatially, temporally and environmentally biased.
#Comparing two samples that vary a lot in terms of environmental conditions may confound
#effect of time - differences in the influence of drivers may be driven by differences
#in samples' covariates rather than, e.g. an increase in the importance of anthropogenic
#pressures over time.

#at this stage, true duplicates, that is relevés with identical Sampl_year, coordinates, plant composition and rel. abundances
#have been already excluded.

library(MatchIt) #installed on Oct. 24th 2025
#library(cobalt) ##installed on Oct. 24th 2025

#--CALIPER

#remember that the idea is to use a caliper to ameliorate covariates balance (both SDM and var ratio), without loosing too many observations!
#caliper increases balance at the cost of precision - therefore the best method + caliper combination is the one
#that allows reaching balance and keeping as many obs as possible

#caliper should only be used to reach balance of otherwise unbalanced covariates!

#for info on how to set a caliper,
#check https://stats.stackexchange.com/questions/621309/propensity-scores-variable-k1-matching-with-caliper-some-technical-questions
#calipers can be specified for individual covariates or for the propensity score (or both)
#when std.caliper = TRUE calipers are expressed in std dev units, otherwise in raw units
#for example, if using caliper on prop score, if std.caliper = TRUE the difference in prop score expressed in std dev units must be
#below the caliper value for the control obs to be matched with a treat obs. Otherwise the diff in raw values of the prop score
#must be lower than the caliper value.
#setting link = "linear.logit" when a caliper is specified means that the difference between logit of the prop score betw control and tr
#is actually being computed - so, the units refer to the logit-transformed prop score (linear prop score)
#note that this is the recommended way of using caliper for prop score (see link above)

#STRATEGY FOR USING CALIPER:
#For var ratio:
#Use a caliper, starting from a caliper = 2, for all covariates with var ratio > 2 - decrease it by a .1 step until var ratio is within the .5 - 2 range
#For SMD:
#If balanced is not reached for a single covariate and its functions/interactions - start with std caliper = 2 for all covariates involved and progressively decrease the cal (by 0.1 std dev unit) until all covariates are below .1 abs SMD 
#If balance is not reached for a single covariate + prop score - start with caliper = 2 for both and decrease both by a 0.1 step - stop decreasing caliper when both variables (and those involved in interactions) are within
#the 0.10 threshold - if a good balance is achieved for one of the two (in terms of both main effects, interactions and functions), keep decreasing caliper only for the one that is still unbalanced
#If multiple or all covariates (and/or their functions and interactions) are not balanced (+ prop score) - start with caliper = 2, decrease it by a 0.1 step - stop for a covariate when is balanced - continue
#with the others until they are balanced - decrease caliper for all variables when they are involved in unbalanced interactions

#--K:1 ratio

#IMPORTANT! When using K:1 ratio, all treatment units should receive the same number of control obs, otherwise weights should be included
#in the analyses! See 'Common mistakes' section on this page: https://cran.r-project.org/web/packages/MatchIt/vignettes/estimating-effects.html

#--Do not estimate prop score in genetic matching

#to do not estimate prop score in genetic matching, set distance = 'mahalanobis' - see examples method_genetic()

#--Reproducibility

#remember to allow reproducibility in case of matching methods based on stochastic processes (genetic)

#--Set estimand

#Check the estimand argument (in matchit() call), which can be used to change the labeling of tr vs. control groups
#Changing the labeling doesn't mean a different estimand is actually being targeted - it's a mere trick to set labels

#--Which period is treatment (and which is control)?

#create 1/0 version of the Period column -> it is completely arbitrary which group is 1 or 0 in this case because the estimand is going to be the ATO
#setting the smallest group in terms of sample size as 1 allows more easily using the k:1 ratio, because more control units (zeros) are matched to the ones, i.e. treatment unit

#--Genetic matching - notes

#see genoud (from Matching) to set pop.size: https://stackoverflow.com/questions/48500267/pop-size-argument-in-genmatch-respectively-genoud

#check https://kosukeimai.github.io/MatchIt/reference/method_genetic.html for more details
#try out with distance = some method for prop. score -> this computes the prop. score and adds it to the covariates used to
#compute the GMD

#-------------------------------------------------function for extracting summary stats from matching object

#write a function to run several checks (weights all equal to 1, matched sample size, no replacement)
#and extract summary stats to compare the performance of different matching methods

#extract matched data:
#match_data keeps the original order of the data
#a distance column is added when propensity score is used as the distance (see help)
#weights should include matching weights by default (though in my case weights should be all 1)
#subclass - not sure what this means when using nearest neighbor

#matching stats can be extracted from summary(matchit obj)
#the summary object is a list, which includes, among other objects, the sum.matched obj, that is
#"a matrix of balance statistics for each covariate in the matched sample" (from help of summary() function)
#from this object, I can check if SMD for all covariates is < .1, check if the variance ratio is between 0.5 and 2
#and compute the average SMD as a means to compare different methods

#from the summary()$nn object I can compare sample size of matched units when a caliper is used

#note that the GWD stats is affected by the number of covariates and, more specifically, by the inclusion of the prop score

check_match_performance <- function(mobj, smd_thr = 0.1, var_thrs = c(0.5, 2)) {
  
  #check matching was performed w/o replacement
  if(mobj$info$replace[1]) stop('Matching was performed with replacement')
  
  #check that all weights are either 0 (unmatched obs) or 1 (matched obs)
  #this should indicate whether tr obs were all matched to the same number of control obs
  if(!all(mobj$weights %in% c(0, 1))) stop("Matching weights are not all 0 or 1")
  
  #check if a caliper was used
  cal_used <- 'caliper' %in% names(mobj)
  
  #extract matrix of summary stats
  m_sum <- summary(mobj, interactions = T)
  
  m_stats <- m_sum$sum.matched
  
  smd <- m_stats[, 'Std. Mean Diff.']
  
  #check smd is always below ths
  if(!(all(abs(smd) <= smd_thr))) stop(paste('SMD > than', smd_thr, 'detected!', sep = ' '))
  
  #compute average of abs smd
  avg_smd <- mean(abs(smd))
  
  #compute generalized weighted distance
  gwd_smd <- sum(smd)
  
  #compute max abs std diff
  max_smd <- max(abs(smd))
  
  #check if var ratio of all covariates is within thrs
  var_rat <- m_stats[, 'Var. Ratio']
  
  var_rat <- all(var_rat >= var_thrs[1] & var_rat <= var_thrs[2])
  
  #return result
  res <- data.frame(Avg_smd = avg_smd, Gwd_smd = gwd_smd, Max_smd = max_smd, Var_rat = var_rat)
  
  #if a caliper was used, check number of matched units
  if(cal_used) {
    
    message('Caliper detected!')
    
    #extract matrix with sample sizes
    nn_mat <- m_sum$nn
    
    #sum sample sizes of Control and Treated
    nn_mat <- sum(nn_mat['Matched', ])
    
    res$Smp_sz <- nn_mat
    
  }
  
  return(res)
  
  }

#test
#check_match_performance(mobj = Cant_mf_mahala1_ord1_ratio1, smd_thr = .05)

#-------------------------------------------------statistical matching of grasslands

grass_col_to_use <- c('PlotID', 'Releve_area_m2', 'ESy_plus_LLM_lev1', 'EunisVerbose_lev1', 'Sampl_year', 'X_laea', 'Y_laea', 'Period', 'Prcp', 'Tavg',
                      'Elevation', 'Roughness', 'Slope', 'Hmi_value')

#remove observations for which env data are missing (NA) - I should drop NAs for all env variables, including those not used for matching
#because these observations will be anyway excluded from the final sample used to fit the GDM
#therefore, they should not be considered for matching
env_var_nm <- c('Prcp', 'Tavg', 'Elevation', 'Roughness', 'Slope', 'Hmi_value')

all(env_var_nm %in% colnames(Grass_meta)) 

#drop NAs for environmental drivers
sapply(Grass_meta[env_var_nm], function(cl) sum(is.na(cl)))

grass_loc_to_drop <- complete.cases(Grass_meta[env_var_nm])

sum(!grass_loc_to_drop) #1,465 (out of 165,075)

Grass_meta <- Grass_meta[grass_loc_to_drop, ]

#check habitat type
unique(Grass_meta$ESy_plus_LLM_lev1) #'R'

#check NAs in Sampl_year and Period
sum(is.na(Grass_meta$Sampl_year)) #0
sum(is.na(Grass_meta$Period)) #0

#check plot size
sum(is.na(Grass_meta$Releve_area_m2)) #0
range(Grass_meta$Releve_area_m2) #4 100
sort(table(Grass_meta$Releve_area_m2))

#check abundance of observations for the different ecoregions
table(Grass_meta$ECO_NAME)
table(Grass_meta$ECO_NAME, Grass_meta$Period)

#check on remaining ecoregions
setdiff(unique(Grass_meta$ECO_NAME), Grass_eco_minN) #chr(0)
setdiff(Grass_eco_minN, unique(Grass_meta$ECO_NAME)) #chr(0)

grass_sel_econm <- setNames(Grass_eco_minN,
                            nm = c('Pan_mf', 'WesEu_bf', 'Alps_cmf', 'EuAtl_mf', 'CenEu_mf',
                                   'Carp_mf', 'Baltic_mf', 'ItaScl_sdf', 'Sar_mf', 'Celtic_bf'))

#order grass_sel_econm alphabetically
grass_sel_econm <- sort(grass_sel_econm)

#select columns for matching and add Period_bin column
Grass_sel_ecor <- lapply(grass_sel_econm, function(eco_nm) {
  
  #select grass_col_to_use
  dtf <- Grass_meta[Grass_meta$ECO_NAME == eco_nm, grass_col_to_use]
  
  #add Period_bin col
  prd_tr <- table(dtf[['Period']])
  prd_tr <- names(prd_tr[which.min(prd_tr)])
  
  dtf$Period_bin <- ifelse(dtf$Period == prd_tr, 1, 0)
  
  return(dtf)
  
})

#check
lapply(Grass_sel_ecor, function(i) table(i[['Period_bin']]))
all(sapply(Grass_sel_ecor, function(i) isTRUE(sum(i[['Period_bin']] == 1) < sum(i[['Period_bin']] == 0)))) #TRUE

#check correlation between topographic variables before running the statistical matching

lapply(Grass_sel_ecor, function(ecor) {
  
  require(car)
  
  #with slope
  vif_vals <- vif(lm(Period_bin ~ Elevation + Roughness + Slope, data = ecor))
  
  #w/o slope
  vif_vals_noslo <- vif(lm(Period_bin ~ Elevation + Roughness, data = ecor))
  
  vif_vals_noslo <- c(vif_vals_noslo, 'Slope' = NA)
  
  #rbind results
  vif_overall <- rbind(vif_vals, vif_vals_noslo)
  
  return(vif_overall)
  
  })

#roughness and slope are highly correlated in all ecoregions

ggplot(Grass_meta, aes(x = Slope, y = Roughness, col = ECO_NAME)) +
  geom_point() +
  geom_smooth(method = 'lm', se = F)

#the formula for matchit will always be the same, so it's worth creating an object for it
formula_for_matchit <- as.formula("Period_bin ~ Elevation + Roughness")

#create a vector of seeds for genetic algorithm
set.seed(7485)

grass_seeds <- round(runif(n = length(Grass_sel_ecor), min = 1, max = 1000), digits = 0)

grass_seeds <- setNames(object = grass_seeds, nm = names(Grass_sel_ecor))

#Alps_cmf  Baltic_mf    Carp_mf  Celtic_bf   CenEu_mf   EuAtl_mf ItaScl_sdf     Pan_mf     Sar_mf   WesEu_bf 
#     528         87        243        782        644        433        367        347        151        339

# ------  1. Alps_conifer_and_mixed_forests - GENETIC ------

#check
table(Grass_sel_ecor$Alps_cmf$Period)
table(Grass_sel_ecor$Alps_cmf$Period_bin)


#------check initial imbalance

Alps_cmf_init_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Alps_cmf, method = NULL, distance = 'glm')

summary(Alps_cmf_init_gr)
plot(summary(Alps_cmf_init_gr))
plot(Alps_cmf_init_gr, type = 'density')

#------nearest neighbor

#--propensity score

#logit
Alps_cmf_pscore1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Alps_cmf, method = 'nearest', distance = 'glm')

Alps_cmf_pscore1_gr
summary(Alps_cmf_pscore1_gr, un = FALSE) #this prevents comparison pre-matching to be printed
summary(Alps_cmf_pscore1_gr, un = FALSE, interactions = T)
plot(Alps_cmf_pscore1_gr, type = 'jitter', interactive = F)
plot(Alps_cmf_pscore1_gr, type = 'density', interactive = F)
plot(summary(Alps_cmf_pscore1_gr))
plot(summary(Alps_cmf_pscore1_gr, interactions = T))
plot(summary(Alps_cmf_pscore1_gr, interactions = T, un = F))

#order
Alps_cmf_pscore1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Alps_cmf, method = 'nearest',
                                distance = 'glm', m.order = 'closest')

summary(Alps_cmf_pscore1_ord1_gr, un = F)
plot(Alps_cmf_pscore1_ord1_gr, type = 'jitter', interactive = F)
plot(Alps_cmf_pscore1_ord1_gr, type = 'density', interactive = F)
plot(summary(Alps_cmf_pscore1_ord1_gr, un = F))
plot(summary(Alps_cmf_pscore1_ord1_gr, interactions = T, un = F))

#order + ratio -> this increases precision at the expenses of balance
Alps_cmf_pscore1_ord1_ratio1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Alps_cmf, method = 'nearest',
                                       distance = 'glm', m.order = 'closest', ratio = 2) #2 control units matched to 1 tr


summary(Alps_cmf_pscore1_ord1_ratio1_gr, un = F, interactions = T)
plot(Alps_cmf_pscore1_ord1_ratio1_gr, type = 'jitter', interactive = F)
plot(Alps_cmf_pscore1_ord1_ratio1_gr, type = 'density', interactive = F)
plot(summary(Alps_cmf_pscore1_ord1_ratio1_gr, un = F))
plot(summary(Alps_cmf_pscore1_ord1_ratio1_gr, interactions = T, un = F))

#using caliper on all covariates and prop score
Alps_cmf_pscore1_ord1_ratio1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Alps_cmf, method = 'nearest',
                                           distance = 'glm', m.order = 'closest', ratio = 2, std.caliper = TRUE,
                                           caliper = c(2, Elevation = 1.4, Roughness = 1.4), link = "linear.logit")

summary(Alps_cmf_pscore1_ord1_ratio1_cal1_gr, un = F, interactions = T) # ESS < Matched (SS)
plot(summary(Alps_cmf_pscore1_ord1_ratio1_cal1_gr, interactions = T, un = F))

#--Mahalanobis

Alps_cmf_mahala1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Alps_cmf, method = 'nearest', distance = 'mahalanobis')

summary(Alps_cmf_mahala1_gr)
plot(Alps_cmf_mahala1_gr, type = 'density', interactive = F)
plot(summary(Alps_cmf_mahala1_gr, un = F))
plot(summary(Alps_cmf_mahala1_gr, interactions = T, un = F))

#order
Alps_cmf_mahala1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Alps_cmf, method = 'nearest',
                                distance = 'mahalanobis', m.order = 'closest')

summary(Alps_cmf_mahala1_ord1_gr, un = F)
plot(Alps_cmf_mahala1_ord1_gr, type = 'density', interactive = F)
plot(summary(Alps_cmf_mahala1_ord1_gr, un = F))
plot(summary(Alps_cmf_mahala1_ord1_gr, interactions = T, un = F))

#order + ratio -> this increases precision at the expenses of balance
Alps_cmf_mahala1_ord1_ratio1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Alps_cmf, method = 'nearest',
                                       distance = 'mahalanobis', m.order = 'closest', ratio = 2) #2 control units matched to 1 tr

summary(Alps_cmf_mahala1_ord1_ratio1_gr, un = T, interactions = T)
plot(Alps_cmf_mahala1_ord1_ratio1_gr, type = 'density', interactive = F)
plot(summary(Alps_cmf_mahala1_ord1_ratio1_gr, un = F))
plot(summary(Alps_cmf_mahala1_ord1_ratio1_gr, interactions = T, un = F))

#using caliper on all covariates
Alps_cmf_mahala1_ord1_ratio1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Alps_cmf, method = 'nearest',
                                           distance = 'mahalanobis', m.order = 'closest', ratio = 2, std.caliper = TRUE,
                                           caliper = c(Elevation = 1.3, Roughness = 1.3))

summary(Alps_cmf_mahala1_ord1_ratio1_cal1_gr, un = F, interactions = T) # ESS < Matched (SS)
plot(summary(Alps_cmf_mahala1_ord1_ratio1_cal1_gr, interactions = T, un = F))


#--robust Mahalanobis

Alps_cmf_rob_mahala1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Alps_cmf,
                               method = 'nearest', distance = 'robust_mahalanobis')

summary(Alps_cmf_rob_mahala1_gr)
plot(Alps_cmf_rob_mahala1_gr, type = 'density', interactive = F)
plot(summary(Alps_cmf_rob_mahala1_gr, un = F))
plot(summary(Alps_cmf_rob_mahala1_gr, interactions = T, un = F))

#order
Alps_cmf_rob_mahala1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Alps_cmf, method = 'nearest',
                                    distance = 'robust_mahalanobis', m.order = 'closest')

summary(Alps_cmf_rob_mahala1_ord1_gr, un = F)
plot(Alps_cmf_rob_mahala1_ord1_gr, type = 'density', interactive = F)
plot(summary(Alps_cmf_rob_mahala1_ord1_gr, un = F))
plot(summary(Alps_cmf_rob_mahala1_ord1_gr, interactions = T, un = F))


#order + ratio -> this increases precision at the expenses of balance
Alps_cmf_rob_mahala1_ord1_ratio1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Alps_cmf, method = 'nearest',
                                           distance = 'robust_mahalanobis', m.order = 'closest', ratio = 2) #2 control units matched to 1 tr

summary(Alps_cmf_rob_mahala1_ord1_ratio1_gr, un = F, interactions = T)
plot(Alps_cmf_rob_mahala1_ord1_ratio1_gr, type = 'density', interactive = F)
plot(summary(Alps_cmf_rob_mahala1_ord1_ratio1_gr, un = F))
plot(summary(Alps_cmf_rob_mahala1_ord1_ratio1_gr, interactions = T, un = F))

#using caliper on all covariates
Alps_cmf_rob_mahala1_ord1_ratio1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Alps_cmf, method = 'nearest',
                                               distance = 'robust_mahalanobis', m.order = 'closest', ratio = 2, std.caliper = TRUE,
                                               caliper = c(Elevation = 1.2, Roughness = 1.2))

summary(Alps_cmf_rob_mahala1_ord1_ratio1_cal1_gr, un = F, interactions = T) # ESS < Matched (SS)
plot(summary(Alps_cmf_rob_mahala1_ord1_ratio1_cal1_gr, interactions = T, un = F))

#------genetic matching

#using GMD without prop.score - note that distance is set to mahalanobis so that prop score is not estimated - see examples method_genetic()
set.seed(grass_seeds[['Alps_cmf']])
Alps_cmf_genetic1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Alps_cmf,
                                method = 'genetic', pop.size = 100, distance = 'mahalanobis')

summary(Alps_cmf_genetic1_gr)
plot(Alps_cmf_genetic1_gr, type = 'density', interactive = F)
plot(summary(Alps_cmf_genetic1_gr, un = F))
plot(summary(Alps_cmf_genetic1_gr, interactions = T, un = F))

#order: it is not possible to set m.order = 'closest'
#ratio
set.seed(grass_seeds[['Alps_cmf']])
Alps_cmf_genetic1_ratio1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Alps_cmf,
                                   method = 'genetic', ratio = 2, pop.size = 100, distance = 'mahalanobis')


summary(Alps_cmf_genetic1_ratio1_gr, un = F, interactions = T)
plot(Alps_cmf_genetic1_ratio1_gr, type = 'density', interactive = F)
plot(summary(Alps_cmf_genetic1_ratio1_gr, un = F))
plot(summary(Alps_cmf_genetic1_ratio1_gr, interactions = T, un = F))

#using caliper on all covariates
set.seed(grass_seeds[['Alps_cmf']])
Alps_cmf_genetic1_ratio1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Alps_cmf,
                                       method = 'genetic', ratio = 2, pop.size = 100, distance = 'mahalanobis',
                                       std.caliper = TRUE, caliper = c(Elevation = 0.7, Roughness = 1))

summary(Alps_cmf_genetic1_ratio1_cal1_gr, un = F, interactions = T) #
plot(summary(Alps_cmf_genetic1_ratio1_cal1_gr, interactions = T, un = F))

#--check matching performance

#no comparison, since genetic is the only method that provided good balance and effective K:1 ratio
Alps_gr_perf <- check_match_performance(mobj = Alps_cmf_genetic1_ratio1_cal1_gr)

# ------ 2. Baltic_mixed_forests - GENETIC -------

#check
table(Grass_sel_ecor$Baltic_mf$Period)
table(Grass_sel_ecor$Baltic_mf$Period_bin)

#------check initial imbalance

Baltic_mf_init_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Baltic_mf, method = NULL, distance = 'glm')

summary(Baltic_mf_init_gr)
plot(summary(Baltic_mf_init_gr))
plot(Baltic_mf_init_gr, type = 'density')

#------nearest neighbor

#--propensity score

#logit
Baltic_mf_pscore1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Baltic_mf, method = 'nearest', distance = 'glm')

Baltic_mf_pscore1_gr
summary(Baltic_mf_pscore1_gr, un = FALSE) #this prevents comparison pre-matching to be printed
summary(Baltic_mf_pscore1_gr, un = FALSE, interactions = T)
plot(Baltic_mf_pscore1_gr, type = 'jitter', interactive = F)
plot(Baltic_mf_pscore1_gr, type = 'density', interactive = F)
plot(summary(Baltic_mf_pscore1_gr))
plot(summary(Baltic_mf_pscore1_gr, un = F))
plot(summary(Baltic_mf_pscore1_gr, interactions = T))
plot(summary(Baltic_mf_pscore1_gr, interactions = T, un = F))

#order
Baltic_mf_pscore1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Baltic_mf, method = 'nearest',
                                    distance = 'glm', m.order = 'closest')

summary(Baltic_mf_pscore1_ord1_gr, un = F)
plot(Baltic_mf_pscore1_ord1_gr, type = 'jitter', interactive = F)
plot(Baltic_mf_pscore1_ord1_gr, type = 'density', interactive = F)
plot(summary(Baltic_mf_pscore1_ord1_gr, un = F))
plot(summary(Baltic_mf_pscore1_ord1_gr, interactions = T, un = F))

#order + ratio -> this increases precision at the expenses of balance
Baltic_mf_pscore1_ord1_ratio1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Baltic_mf, method = 'nearest',
                                           distance = 'glm', m.order = 'closest', ratio = 2) #2 control units matched to 1 tr


summary(Baltic_mf_pscore1_ord1_ratio1_gr, un = F, interactions = T)
plot(Baltic_mf_pscore1_ord1_ratio1_gr, type = 'jitter', interactive = F)
plot(Baltic_mf_pscore1_ord1_ratio1_gr, type = 'density', interactive = F)
plot(summary(Baltic_mf_pscore1_ord1_ratio1_gr, un = F))
plot(summary(Baltic_mf_pscore1_ord1_ratio1_gr, interactions = T, un = F))

#using a caliper for Elevation and Roughness
Baltic_mf_pscore1_ord1_ratio1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Baltic_mf, method = 'nearest',
                                                 distance = 'glm', m.order = 'closest', ratio = 2,
                                                 std.caliper = TRUE, caliper = c(Elevation = 2, Roughness = 2))

summary(Baltic_mf_pscore1_ord1_ratio1_cal1_gr, un = F, interactions = T) # ESS < Matched (SS)
plot(summary(Baltic_mf_pscore1_ord1_ratio1_cal1_gr, interactions = T, un = F))

#--Mahalanobis

Baltic_mf_mahala1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Baltic_mf, method = 'nearest', distance = 'mahalanobis')

summary(Baltic_mf_mahala1_gr)
plot(Baltic_mf_mahala1_gr, type = 'density', interactive = F)
plot(summary(Baltic_mf_mahala1_gr, un = F))
plot(summary(Baltic_mf_mahala1_gr, interactions = T, un = F))

#order
Baltic_mf_mahala1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Baltic_mf, method = 'nearest',
                                    distance = 'mahalanobis', m.order = 'closest')

summary(Baltic_mf_mahala1_ord1_gr, un = F)
plot(Baltic_mf_mahala1_ord1_gr, type = 'density', interactive = F)
plot(summary(Baltic_mf_mahala1_ord1_gr, un = F))
plot(summary(Baltic_mf_mahala1_ord1_gr, interactions = T, un = F))

#order + ratio -> this increases precision at the expenses of balance
Baltic_mf_mahala1_ord1_ratio1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Baltic_mf, method = 'nearest',
                                           distance = 'mahalanobis', m.order = 'closest', ratio = 2) #2 control units matched to 1 tr

summary(Baltic_mf_mahala1_ord1_ratio1_gr, un = F, interactions = T)
plot(Baltic_mf_mahala1_ord1_ratio1_gr, type = 'density', interactive = F)
plot(summary(Baltic_mf_mahala1_ord1_ratio1_gr, un = F))
plot(summary(Baltic_mf_mahala1_ord1_ratio1_gr, interactions = T, un = F))

#using a caliper for Elevation and Roughness
Baltic_mf_mahala1_ord1_ratio1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Baltic_mf, method = 'nearest',
                                                 distance = 'mahalanobis', m.order = 'closest', ratio = 2,
                                                 std.caliper = TRUE, caliper = c(Elevation = 2, Roughness = 2))

summary(Baltic_mf_mahala1_ord1_ratio1_cal1_gr, un = F, interactions = T) # ESS < Matched (SS)
plot(summary(Baltic_mf_mahala1_ord1_ratio1_cal1_gr, interactions = T, un = F))

#--robust Mahalanobis

Baltic_mf_rob_mahala1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Baltic_mf,
                                   method = 'nearest', distance = 'robust_mahalanobis')

summary(Baltic_mf_rob_mahala1_gr)
plot(Baltic_mf_rob_mahala1_gr, type = 'density', interactive = F)
plot(summary(Baltic_mf_rob_mahala1_gr, un = F))
plot(summary(Baltic_mf_rob_mahala1_gr, interactions = T, un = F))

#order
Baltic_mf_rob_mahala1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Baltic_mf, method = 'nearest',
                                        distance = 'robust_mahalanobis', m.order = 'closest')

summary(Baltic_mf_rob_mahala1_ord1_gr, un = F)
plot(Baltic_mf_rob_mahala1_ord1_gr, type = 'density', interactive = F)
plot(summary(Baltic_mf_rob_mahala1_ord1_gr, un = F))
plot(summary(Baltic_mf_rob_mahala1_ord1_gr, interactions = T, un = F))


#order + ratio -> this increases precision at the expenses of balance
Baltic_mf_rob_mahala1_ord1_ratio1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Baltic_mf, method = 'nearest',
                                               distance = 'robust_mahalanobis', m.order = 'closest', ratio = 2) #2 control units matched to 1 tr

summary(Baltic_mf_rob_mahala1_ord1_ratio1_gr, un = F, interactions = T)
plot(Baltic_mf_rob_mahala1_ord1_ratio1_gr, type = 'density', interactive = F)
plot(summary(Baltic_mf_rob_mahala1_ord1_ratio1_gr, un = F))
plot(summary(Baltic_mf_rob_mahala1_ord1_ratio1_gr, interactions = T, un = F))

#using a caliper for Elevation
Baltic_mf_rob_mahala1_ord1_ratio1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Baltic_mf, method = 'nearest',
                                                distance = 'robust_mahalanobis', m.order = 'closest', ratio = 2,
                                                std.caliper = TRUE, caliper = c(Elevation = 2))

summary(Baltic_mf_rob_mahala1_ord1_ratio1_cal1_gr, un = F, interactions = T) # ESS < Matched (SS)
plot(summary(Baltic_mf_rob_mahala1_ord1_ratio1_cal1_gr, interactions = T, un = F))

#------genetic matching

#using GMD without prop.score
set.seed(grass_seeds[['Baltic_mf']])
Baltic_mf_genetic1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Baltic_mf,
                                 method = 'genetic', pop.size = 100, distance = 'mahalanobis')

summary(Baltic_mf_genetic1_gr)
plot(Baltic_mf_genetic1_gr, type = 'density', interactive = F)
plot(summary(Baltic_mf_genetic1_gr, un = F))
plot(summary(Baltic_mf_genetic1_gr, interactions = T, un = F))

#order: it is not possible to set m.order = 'closest'

#ratio
set.seed(grass_seeds[['Baltic_mf']])
Baltic_mf_genetic1_ratio1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Baltic_mf,
                                       method = 'genetic', ratio = 2, pop.size = 100, distance = 'mahalanobis')


summary(Baltic_mf_genetic1_ratio1_gr, un = F, interactions = T)
plot(Baltic_mf_genetic1_ratio1_gr, type = 'density', interactive = F)
plot(summary(Baltic_mf_genetic1_ratio1_gr, un = F))
plot(summary(Baltic_mf_genetic1_ratio1_gr, interactions = T, un = F))

#using a caliper for Elevation and Roughness
set.seed(grass_seeds[['Baltic_mf']])
Baltic_mf_genetic1_ratio1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Baltic_mf,
                                        method = 'genetic', ratio = 2, pop.size = 100, distance = 'mahalanobis',
                                        std.caliper = TRUE, caliper = c(Elevation = 1.8, Roughness = 2))

summary(Baltic_mf_genetic1_ratio1_cal1_gr, un = F, interactions = T) #
plot(summary(Baltic_mf_genetic1_ratio1_cal1_gr, interactions = T, un = F))

#--check matching performance

#same as for Alps_cmf
Baltic_gr_perf <- check_match_performance(mobj = Baltic_mf_genetic1_ratio1_cal1_gr)

# ------ 3. Carpathian_montane_forests - GENETIC ------

#balanced sample size between periods - don't test ratio = 2

#check
table(Grass_sel_ecor$Carp_mf$Period)
table(Grass_sel_ecor$Carp_mf$Period_bin)

#------check initial imbalance

Carp_mf_init_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Carp_mf, method = NULL, distance = 'glm')

summary(Carp_mf_init_gr)
plot(summary(Carp_mf_init_gr))
plot(Carp_mf_init_gr, type = 'density')

#------nearest neighbor

#--propensity score

#logit
Carp_mf_pscore1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Carp_mf, method = 'nearest', distance = 'glm')

summary(Carp_mf_pscore1_gr)
plot(Carp_mf_pscore1_gr, type = 'jitter', interactive = F)
plot(Carp_mf_pscore1_gr, type = 'density', interactive = F)
plot(summary(Carp_mf_pscore1_gr))
plot(summary(Carp_mf_pscore1_gr, un = F))
plot(summary(Carp_mf_pscore1_gr, interactions = T))
plot(summary(Carp_mf_pscore1_gr, interactions = T, un = F))

#order
Carp_mf_pscore1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Carp_mf, method = 'nearest',
                                   distance = 'glm', m.order = 'closest')

summary(Carp_mf_pscore1_ord1_gr, un = F, interactions = T)
plot(Carp_mf_pscore1_ord1_gr, type = 'jitter', interactive = F)
plot(Carp_mf_pscore1_ord1_gr, type = 'density', interactive = F)
plot(summary(Carp_mf_pscore1_ord1_gr, un = F))
plot(summary(Carp_mf_pscore1_ord1_gr, interactions = T, un = F))

#using caliper on all covariates (+ prop score)
Carp_mf_pscore1_ord1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Carp_mf, method = 'nearest',
                                   distance = 'glm', m.order = 'closest',
                                   std.caliper = TRUE, caliper = c(2, Elevation = 2, Roughness = 2),
                                   link = "linear.logit")

summary(Carp_mf_pscore1_ord1_cal1_gr, un = F, interactions = T) #
plot(summary(Carp_mf_pscore1_ord1_cal1_gr, interactions = T, un = F))

#--Mahalanobis

Carp_mf_mahala1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Carp_mf, method = 'nearest', distance = 'mahalanobis')

summary(Carp_mf_mahala1_gr)
plot(Carp_mf_mahala1_gr, type = 'density', interactive = F)
plot(summary(Carp_mf_mahala1_gr, un = F))
plot(summary(Carp_mf_mahala1_gr, interactions = T, un = F))

#order
Carp_mf_mahala1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Carp_mf, method = 'nearest',
                                   distance = 'mahalanobis', m.order = 'closest')

summary(Carp_mf_mahala1_ord1_gr, un = F, interactions = T)
plot(Carp_mf_mahala1_ord1_gr, type = 'density', interactive = F)
plot(summary(Carp_mf_mahala1_ord1_gr, un = F))
plot(summary(Carp_mf_mahala1_ord1_gr, interactions = T, un = F))

#using caliper on all covariates
Carp_mf_mahala1_ord1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Carp_mf, method = 'nearest',
                                   distance = 'mahalanobis', m.order = 'closest', std.caliper = TRUE,
                                   caliper = c(Elevation = 2, Roughness = 2))

summary(Carp_mf_mahala1_ord1_cal1_gr, un = F, interactions = T) #
plot(summary(Carp_mf_mahala1_ord1_cal1_gr, interactions = T, un = F))

#--robust Mahalanobis

Carp_mf_rob_mahala1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Carp_mf,
                                  method = 'nearest', distance = 'robust_mahalanobis')

summary(Carp_mf_rob_mahala1_gr)
plot(Carp_mf_rob_mahala1_gr, type = 'density', interactive = F)
plot(summary(Carp_mf_rob_mahala1_gr, un = F))
plot(summary(Carp_mf_rob_mahala1_gr, interactions = T, un = F))

#order
Carp_mf_rob_mahala1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Carp_mf, method = 'nearest',
                                       distance = 'robust_mahalanobis', m.order = 'closest')

summary(Carp_mf_rob_mahala1_ord1_gr, un = F, interactions = T)
plot(Carp_mf_rob_mahala1_ord1_gr, type = 'density', interactive = F)
plot(summary(Carp_mf_rob_mahala1_ord1_gr, un = F))
plot(summary(Carp_mf_rob_mahala1_ord1_gr, interactions = T, un = F))

#using caliper on all covariates
Carp_mf_rob_mahala1_ord1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Carp_mf, method = 'nearest',
                                       distance = 'robust_mahalanobis', m.order = 'closest', std.caliper = TRUE,
                                       caliper = c(Elevation = 1.7, Roughness = 1.8))

summary(Carp_mf_rob_mahala1_ord1_cal1_gr, un = F, interactions = T) #
plot(summary(Carp_mf_rob_mahala1_ord1_cal1_gr, interactions = T, un = F))

#------genetic matching

#using GMD without prop.score
set.seed(grass_seeds[['Carp_mf']])
Carp_mf_genetic1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Carp_mf,
                               method = 'genetic', pop.size = 100, distance = 'mahalanobis')

summary(Carp_mf_genetic1_gr, un = F, interactions = T)
plot(Carp_mf_genetic1_gr, type = 'density', interactive = F)
plot(summary(Carp_mf_genetic1_gr, un = F))
plot(summary(Carp_mf_genetic1_gr, interactions = T, un = F))

#using caliper on all covariates
set.seed(grass_seeds[['Carp_mf']])
Carp_mf_genetic1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Carp_mf,
                               method = 'genetic', pop.size = 100, distance = 'mahalanobis', std.caliper = TRUE,
                               caliper = c(Elevation = 0.9, Roughness = 1))

summary(Carp_mf_genetic1_cal1_gr, un = F, interactions = T) #
plot(summary(Carp_mf_genetic1_cal1_gr, interactions = T, un = F))

#--check matching performance

#compare all methods (with caliper)
Carp_gr_perf <- do.call(rbind, lapply(list(PScore = Carp_mf_pscore1_ord1_cal1_gr, Mah = Carp_mf_mahala1_ord1_cal1_gr,
                           RMah = Carp_mf_rob_mahala1_ord1_cal1_gr, Genetic = Carp_mf_genetic1_cal1_gr),
                      check_match_performance))

Carp_gr_perf #GENETIC provides a good balance and 'only' 444 observations less than the second 'best performing' method

# ------ 4. Celtic_broadleaf_forests - GENETIC ------

#check
table(Grass_sel_ecor$Celtic_bf$Period)
table(Grass_sel_ecor$Celtic_bf$Period_bin)

#------check initial imbalance

Celtic_bf_init_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Celtic_bf, method = NULL, distance = 'glm')

summary(Celtic_bf_init_gr)
plot(summary(Celtic_bf_init_gr))
plot(summary(Celtic_bf_init_gr, interactions = T))
plot(Celtic_bf_init_gr, type = 'density')

#------nearest neighbor

#--propensity score

#logit
Celtic_bf_pscore1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Celtic_bf, method = 'nearest', distance = 'glm')

summary(Celtic_bf_pscore1_gr)
plot(Celtic_bf_pscore1_gr, type = 'jitter', interactive = F)
plot(Celtic_bf_pscore1_gr, type = 'density', interactive = F)
plot(summary(Celtic_bf_pscore1_gr))
plot(summary(Celtic_bf_pscore1_gr, un = F))
plot(summary(Celtic_bf_pscore1_gr, interactions = T))
plot(summary(Celtic_bf_pscore1_gr, interactions = T, un = F))

#order
Celtic_bf_pscore1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Celtic_bf, method = 'nearest',
                                   distance = 'glm', m.order = 'closest')

summary(Celtic_bf_pscore1_ord1_gr, un = F, interactions = T)
plot(Celtic_bf_pscore1_ord1_gr, type = 'jitter', interactive = F)
plot(Celtic_bf_pscore1_ord1_gr, type = 'density', interactive = F)
plot(summary(Celtic_bf_pscore1_ord1_gr, un = F))
plot(summary(Celtic_bf_pscore1_ord1_gr, interactions = T, un = F))

#order + ratio -> this increases precision at the expenses of balance
Celtic_bf_pscore1_ord1_ratio1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Celtic_bf, method = 'nearest',
                                            distance = 'glm', m.order = 'closest', ratio = 2)

summary(Celtic_bf_pscore1_ord1_ratio1_gr, un = F, interactions = T)
plot(Celtic_bf_pscore1_ord1_ratio1_gr, type = 'jitter', interactive = F)
plot(Celtic_bf_pscore1_ord1_ratio1_gr, type = 'density', interactive = F)
plot(summary(Celtic_bf_pscore1_ord1_ratio1_gr, un = F))
plot(summary(Celtic_bf_pscore1_ord1_ratio1_gr, interactions = T, un = F))

#using a caliper on Elevation, Roughness and Prop score (for both SMD and Var Ratio)
Celtic_bf_pscore1_ord1_ratio1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Celtic_bf, method = 'nearest',
                                     distance = 'glm', m.order = 'closest', std.caliper = T, ratio = 2, 
                                     caliper = c(2, Elevation = 1.9, Roughness = 2), link = 'linear.logit')

summary(Celtic_bf_pscore1_ord1_ratio1_cal1_gr, un = F, interactions = T) #ESS < Matched (SS)
plot(summary(Celtic_bf_pscore1_ord1_ratio1_cal1_gr, interactions = T, un = F))


#--Mahalanobis

Celtic_bf_mahala1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Celtic_bf, method = 'nearest', distance = 'mahalanobis')

summary(Celtic_bf_mahala1_gr)
plot(Celtic_bf_mahala1_gr, type = 'density', interactive = F)
plot(summary(Celtic_bf_mahala1_gr, un = F))
plot(summary(Celtic_bf_mahala1_gr, interactions = T, un = F))

#order
Celtic_bf_mahala1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Celtic_bf, method = 'nearest',
                                   distance = 'mahalanobis', m.order = 'closest')

summary(Celtic_bf_mahala1_ord1_gr, un = F, interactions = T)
plot(Celtic_bf_mahala1_ord1_gr, type = 'density', interactive = F)
plot(summary(Celtic_bf_mahala1_ord1_gr, un = F))
plot(summary(Celtic_bf_mahala1_ord1_gr, interactions = T, un = F))

#order + ratio
Celtic_bf_mahala1_ord1_ratio1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Celtic_bf, method = 'nearest',
                                            distance = 'mahalanobis', m.order = 'closest', ratio = 2) #2 control units matched to 1 tr

summary(Celtic_bf_mahala1_ord1_ratio1_gr, un = F, interactions = T)
plot(Celtic_bf_mahala1_ord1_ratio1_gr, type = 'density', interactive = F)
plot(summary(Celtic_bf_mahala1_ord1_ratio1_gr, un = F))
plot(summary(Celtic_bf_mahala1_ord1_ratio1_gr, interactions = T, un = F))

#using a caliper for Elevation and Roughness
Celtic_bf_mahala1_ord1_ratio1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Celtic_bf, method = 'nearest', ratio = 2,
                                     distance = 'mahalanobis', m.order = 'closest', std.caliper = TRUE,
                                     caliper = c(Elevation = 1.4, Roughness = 2))

summary(Celtic_bf_mahala1_ord1_ratio1_cal1_gr, un = F, interactions = T) #ESS < Matched (SS)
plot(summary(Celtic_bf_mahala1_ord1_ratio1_cal1_gr, interactions = T, un = F))


#--robust Mahalanobis

Celtic_bf_rob_mahala1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Celtic_bf,
                                  method = 'nearest', distance = 'robust_mahalanobis')

summary(Celtic_bf_rob_mahala1_gr)
plot(Celtic_bf_rob_mahala1_gr, type = 'density', interactive = F)
plot(summary(Celtic_bf_rob_mahala1_gr, un = F))
plot(summary(Celtic_bf_rob_mahala1_gr, interactions = T, un = F))

#order
Celtic_bf_rob_mahala1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Celtic_bf, method = 'nearest',
                                       distance = 'robust_mahalanobis', m.order = 'closest')

summary(Celtic_bf_rob_mahala1_ord1_gr, un = F, interactions = T)
plot(Celtic_bf_rob_mahala1_ord1_gr, type = 'density', interactive = F)
plot(summary(Celtic_bf_rob_mahala1_ord1_gr, un = F))
plot(summary(Celtic_bf_rob_mahala1_ord1_gr, interactions = T, un = F))

#order + ratio
Celtic_bf_rob_mahala1_ord1_ratio1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Celtic_bf, method = 'nearest',
                                            distance = 'robust_mahalanobis', m.order = 'closest', ratio = 2) #2 control units matched to 1 tr

summary(Celtic_bf_rob_mahala1_ord1_ratio1_gr, un = F, interactions = T)
plot(Celtic_bf_rob_mahala1_ord1_ratio1_gr, type = 'density', interactive = F)
plot(summary(Celtic_bf_rob_mahala1_ord1_ratio1_gr, un = F))
plot(summary(Celtic_bf_rob_mahala1_ord1_ratio1_gr, interactions = T, un = F))

#using a caliper for Elevation and Roughness
Celtic_bf_rob_mahala1_ord1_ratio1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Celtic_bf, method = 'nearest',
                                              distance = 'robust_mahalanobis', m.order = 'closest', ratio = 2,
                                              std.caliper = TRUE, caliper = c(Elevation = 1.4, Roughness = 2))

summary(Celtic_bf_rob_mahala1_ord1_ratio1_cal1_gr, un = F, interactions = T) #ESS < Matched (SS)
plot(summary(Celtic_bf_rob_mahala1_ord1_ratio1_cal1_gr, interactions = T, un = F))


#------genetic matching

#using GMD without prop.score
set.seed(grass_seeds[['Celtic_bf']])
Celtic_bf_genetic1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Celtic_bf,
                                 method = 'genetic', pop.size = 100, distance = 'mahalanobis')

summary(Celtic_bf_genetic1_gr, un = F, interactions = T)
plot(Celtic_bf_genetic1_gr, type = 'density', interactive = F)
plot(summary(Celtic_bf_genetic1_gr, un = F))
plot(summary(Celtic_bf_genetic1_gr, interactions = T, un = F))

#ratio
set.seed(grass_seeds[['Celtic_bf']])
Celtic_bf_genetic1_ratio1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Celtic_bf, ratio = 2,
                                 method = 'genetic', pop.size = 100, distance = 'mahalanobis')

summary(Celtic_bf_genetic1_ratio1_gr, un = F, interactions = T)
plot(Celtic_bf_genetic1_ratio1_gr, type = 'density', interactive = F)
plot(summary(Celtic_bf_genetic1_ratio1_gr, un = F))
plot(summary(Celtic_bf_genetic1_ratio1_gr, interactions = T, un = F))

#using a caliper for Elevation and Roughness
set.seed(grass_seeds[['Celtic_bf']])
Celtic_bf_genetic1_ratio1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Celtic_bf,
                                 method = 'genetic', pop.size = 100, distance = 'mahalanobis', ratio = 2,
                                 std.caliper = TRUE, caliper = c(Elevation = 2, Roughness = 2))

summary(Celtic_bf_genetic1_ratio1_cal1_gr, un = FALSE, interactions = T) #
plot(summary(Celtic_bf_genetic1_ratio1_cal1_gr, interactions = T, un = F))

#--check matching performance

#only genetic provides good balance and ESS = Matched SS
Celtic_gr_perf <- check_match_performance(Celtic_bf_genetic1_ratio1_cal1_gr)

Celtic_gr_perf


# ------ 5. Central_European_mixed_forests - Mahalanobis ------

#balanced sample size between periods - don't test ratio = 2

#check
table(Grass_sel_ecor$CenEu_mf$Period)
table(Grass_sel_ecor$CenEu_mf$Period_bin)

#------check initial imbalance

CenEu_mf_init_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$CenEu_mf, method = NULL, distance = 'glm')

summary(CenEu_mf_init_gr)
plot(summary(CenEu_mf_init_gr))
plot(summary(CenEu_mf_init_gr, interactions = T))
plot(CenEu_mf_init_gr, type = 'density')

#------nearest neighbor

#--propensity score

#logit
CenEu_mf_pscore1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$CenEu_mf, method = 'nearest', distance = 'glm')

summary(CenEu_mf_pscore1_gr)
plot(CenEu_mf_pscore1_gr, type = 'jitter', interactive = F)
plot(CenEu_mf_pscore1_gr, type = 'density', interactive = F)
plot(summary(CenEu_mf_pscore1_gr))
plot(summary(CenEu_mf_pscore1_gr, un = F))
plot(summary(CenEu_mf_pscore1_gr, interactions = T))
plot(summary(CenEu_mf_pscore1_gr, interactions = T, un = F))

#order
CenEu_mf_pscore1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$CenEu_mf, method = 'nearest',
                                     distance = 'glm', m.order = 'closest')

summary(CenEu_mf_pscore1_ord1_gr, un = F, interactions = T)
plot(CenEu_mf_pscore1_ord1_gr, type = 'jitter', interactive = F)
plot(CenEu_mf_pscore1_ord1_gr, type = 'density', interactive = F)
plot(summary(CenEu_mf_pscore1_ord1_gr, un = F))
plot(summary(CenEu_mf_pscore1_ord1_gr, interactions = T, un = F))

#--Mahalanobis

CenEu_mf_mahala1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$CenEu_mf, method = 'nearest', distance = 'mahalanobis')

summary(CenEu_mf_mahala1_gr, un = F, interactions = T)
plot(CenEu_mf_mahala1_gr, type = 'density', interactive = F)
plot(summary(CenEu_mf_mahala1_gr, un = F))
plot(summary(CenEu_mf_mahala1_gr, interactions = T, un = F))

#order
CenEu_mf_mahala1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$CenEu_mf, method = 'nearest',
                                     distance = 'mahalanobis', m.order = 'closest')

summary(CenEu_mf_mahala1_ord1_gr, un = F, interactions = T)
plot(CenEu_mf_mahala1_ord1_gr, type = 'density', interactive = F)
plot(summary(CenEu_mf_mahala1_ord1_gr, un = F))
plot(summary(CenEu_mf_mahala1_ord1_gr, interactions = T, un = F))

#--robust Mahalanobis

CenEu_mf_rob_mahala1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$CenEu_mf,
                                    method = 'nearest', distance = 'robust_mahalanobis')

summary(CenEu_mf_rob_mahala1_gr)
plot(CenEu_mf_rob_mahala1_gr, type = 'density', interactive = F)
plot(summary(CenEu_mf_rob_mahala1_gr, un = F))
plot(summary(CenEu_mf_rob_mahala1_gr, interactions = T, un = F))

#order
CenEu_mf_rob_mahala1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$CenEu_mf, method = 'nearest',
                                         distance = 'robust_mahalanobis', m.order = 'closest')

summary(CenEu_mf_rob_mahala1_ord1_gr, un = F, interactions = T)
plot(CenEu_mf_rob_mahala1_ord1_gr, type = 'density', interactive = F)
plot(summary(CenEu_mf_rob_mahala1_ord1_gr, un = F))
plot(summary(CenEu_mf_rob_mahala1_ord1_gr, interactions = T, un = F))

#------genetic matching

#using GMD without prop.score
set.seed(grass_seeds[['CenEu_mf']])
CenEu_mf_genetic1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$CenEu_mf,
                                method = 'genetic', pop.size = 100, distance = 'mahalanobis')

summary(CenEu_mf_genetic1_gr, un = F, interactions = T)
plot(CenEu_mf_genetic1_gr, type = 'density', interactive = F)
plot(summary(CenEu_mf_genetic1_gr, un = F))
plot(summary(CenEu_mf_genetic1_gr, interactions = T, un = F))

#--check matching performance

#compare all methods
CenEu_gr_perf <- do.call(rbind, lapply(list(PScore = CenEu_mf_pscore1_ord1_gr,
                                            Mah = CenEu_mf_mahala1_ord1_gr,
                                            RMah = CenEu_mf_rob_mahala1_ord1_gr,
                                            Genetic = CenEu_mf_genetic1_gr),
                                       check_match_performance))
CenEu_gr_perf #Mahalanobis

# ------ 6. European_Atlantic_mixed_forests - Mahalanobis ------

#check
table(Grass_sel_ecor$EuAtl_mf$Period)
table(Grass_sel_ecor$EuAtl_mf$Period_bin)

#------check initial imbalance

EuAtl_mf_init_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$EuAtl_mf, method = NULL, distance = 'glm')

summary(EuAtl_mf_init_gr)
plot(summary(EuAtl_mf_init_gr))
plot(EuAtl_mf_init_gr, type = 'density')

#------nearest neighbor

#--propensity score

#logit
EuAtl_mf_pscore1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$EuAtl_mf, method = 'nearest', distance = 'glm')

summary(EuAtl_mf_pscore1_gr) 
summary(EuAtl_mf_pscore1_gr, un = FALSE, interactions = T)
plot(EuAtl_mf_pscore1_gr, type = 'jitter', interactive = F)
plot(EuAtl_mf_pscore1_gr, type = 'density', interactive = F)
plot(summary(EuAtl_mf_pscore1_gr))
plot(summary(EuAtl_mf_pscore1_gr, un = F))
plot(summary(EuAtl_mf_pscore1_gr, interactions = T))
plot(summary(EuAtl_mf_pscore1_gr, interactions = T, un = F))

#order
EuAtl_mf_pscore1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$EuAtl_mf, method = 'nearest',
                                     distance = 'glm', m.order = 'closest')

summary(EuAtl_mf_pscore1_ord1_gr, un = F)
plot(EuAtl_mf_pscore1_ord1_gr, type = 'jitter', interactive = F)
plot(EuAtl_mf_pscore1_ord1_gr, type = 'density', interactive = F)
plot(summary(EuAtl_mf_pscore1_ord1_gr, un = F))
plot(summary(EuAtl_mf_pscore1_ord1_gr, interactions = T, un = F))

#order + ratio -> this increases precision at the expenses of balance
EuAtl_mf_pscore1_ord1_ratio1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$EuAtl_mf, method = 'nearest',
                                            distance = 'glm', m.order = 'closest', ratio = 2) #2 control units matched to 1 tr


summary(EuAtl_mf_pscore1_ord1_ratio1_gr, un = F, interactions = T)
plot(EuAtl_mf_pscore1_ord1_ratio1_gr, type = 'jitter', interactive = F)
plot(EuAtl_mf_pscore1_ord1_ratio1_gr, type = 'density', interactive = F)
plot(summary(EuAtl_mf_pscore1_ord1_ratio1_gr, un = F))
plot(summary(EuAtl_mf_pscore1_ord1_ratio1_gr, interactions = T, un = F))

#using caliper on Elevation for var ratio
EuAtl_mf_pscore1_ord1_ratio1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$EuAtl_mf, method = 'nearest',
                                           distance = 'glm', m.order = 'closest', ratio = 2,
                                           std.caliper = T, caliper = c(Elevation = 2))

summary(EuAtl_mf_pscore1_ord1_ratio1_cal1_gr, un = F, interactions = T) #
plot(summary(EuAtl_mf_pscore1_ord1_ratio1_cal1_gr, un = F, interactions = T))


#--Mahalanobis

EuAtl_mf_mahala1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$EuAtl_mf, method = 'nearest', distance = 'mahalanobis')

summary(EuAtl_mf_mahala1_gr)
plot(EuAtl_mf_mahala1_gr, type = 'density', interactive = F)
plot(summary(EuAtl_mf_mahala1_gr, un = F))
plot(summary(EuAtl_mf_mahala1_gr, interactions = T, un = F))

#order
EuAtl_mf_mahala1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$EuAtl_mf, method = 'nearest',
                                     distance = 'mahalanobis', m.order = 'closest')

summary(EuAtl_mf_mahala1_ord1_gr, un = F)
plot(EuAtl_mf_mahala1_ord1_gr, type = 'density', interactive = F)
plot(summary(EuAtl_mf_mahala1_ord1_gr, un = F))
plot(summary(EuAtl_mf_mahala1_ord1_gr, interactions = T, un = F))

#order + ratio -> this increases precision at the expenses of balance
EuAtl_mf_mahala1_ord1_ratio1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$EuAtl_mf, method = 'nearest',
                                            distance = 'mahalanobis', m.order = 'closest', ratio = 2) #2 control units matched to 1 tr

summary(EuAtl_mf_mahala1_ord1_ratio1_gr, un = F, interactions = T)
plot(EuAtl_mf_mahala1_ord1_ratio1_gr, type = 'density', interactive = F)
plot(summary(EuAtl_mf_mahala1_ord1_ratio1_gr, un = F))
plot(summary(EuAtl_mf_mahala1_ord1_ratio1_gr, interactions = T, un = F))

#using caliper on Elevation and Roughness for var ratio
EuAtl_mf_mahala1_ord1_ratio1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$EuAtl_mf, method = 'nearest',
                                           distance = 'mahalanobis', m.order = 'closest', ratio = 2,
                                           std.caliper = T, caliper = c(Elevation = 2, Roughness = 2))

summary(EuAtl_mf_mahala1_ord1_ratio1_cal1_gr, un = F, interactions = T) #
plot(summary(EuAtl_mf_mahala1_ord1_ratio1_cal1_gr, un = F, interactions = T))


#--robust Mahalanobis

EuAtl_mf_rob_mahala1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$EuAtl_mf,
                                    method = 'nearest', distance = 'robust_mahalanobis')

summary(EuAtl_mf_rob_mahala1_gr)
plot(EuAtl_mf_rob_mahala1_gr, type = 'density', interactive = F)
plot(summary(EuAtl_mf_rob_mahala1_gr, un = F))
plot(summary(EuAtl_mf_rob_mahala1_gr, interactions = T, un = F))

#order
EuAtl_mf_rob_mahala1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$EuAtl_mf, method = 'nearest',
                                         distance = 'robust_mahalanobis', m.order = 'closest')

summary(EuAtl_mf_rob_mahala1_ord1_gr, un = F)
plot(EuAtl_mf_rob_mahala1_ord1_gr, type = 'density', interactive = F)
plot(summary(EuAtl_mf_rob_mahala1_ord1_gr, un = F))
plot(summary(EuAtl_mf_rob_mahala1_ord1_gr, interactions = T, un = F))


#order + ratio -> this increases precision at the expenses of balance
EuAtl_mf_rob_mahala1_ord1_ratio1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$EuAtl_mf, method = 'nearest',
                                                distance = 'robust_mahalanobis', m.order = 'closest', ratio = 2) #2 control units matched to 1 tr

summary(EuAtl_mf_rob_mahala1_ord1_ratio1_gr, un = F, interactions = T)
plot(EuAtl_mf_rob_mahala1_ord1_ratio1_gr, type = 'density', interactive = F)
plot(summary(EuAtl_mf_rob_mahala1_ord1_ratio1_gr, un = F))
plot(summary(EuAtl_mf_rob_mahala1_ord1_ratio1_gr, interactions = T, un = F))

#using caliper on Elevation and Roughness for var ratio
EuAtl_mf_rob_mahala1_ord1_ratio1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$EuAtl_mf, method = 'nearest',
                                               distance = 'robust_mahalanobis', m.order = 'closest', ratio = 2,
                                               std.caliper = T, caliper = c(Elevation = 2, Roughness = 2))

summary(EuAtl_mf_rob_mahala1_ord1_ratio1_cal1_gr, un = F, interactions = T) #
plot(summary(EuAtl_mf_rob_mahala1_ord1_ratio1_cal1_gr, un = F, interactions = T))


#------genetic matching

#using GMD without prop.score
set.seed(grass_seeds[['EuAtl_mf']])
EuAtl_mf_genetic1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$EuAtl_mf,
                                 method = 'genetic', pop.size = 100, distance = 'mahalanobis')

summary(EuAtl_mf_genetic1_gr)
plot(EuAtl_mf_genetic1_gr, type = 'density', interactive = F)
plot(summary(EuAtl_mf_genetic1_gr, un = F))
plot(summary(EuAtl_mf_genetic1_gr, interactions = T, un = F))

#order: it is not possible to set m.order = 'closest'

#ratio
set.seed(grass_seeds[['EuAtl_mf']])
EuAtl_mf_genetic1_ratio1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$EuAtl_mf,
                                        method = 'genetic', ratio = 2, pop.size = 100, distance = 'mahalanobis')


summary(EuAtl_mf_genetic1_ratio1_gr, un = F, interactions = T)
plot(EuAtl_mf_genetic1_ratio1_gr, type = 'density', interactive = F)
plot(summary(EuAtl_mf_genetic1_ratio1_gr, un = F))
plot(summary(EuAtl_mf_genetic1_ratio1_gr, interactions = T, un = F))

#using caliper on Elevation and Roughness for var ratio
set.seed(grass_seeds[['EuAtl_mf']])
EuAtl_mf_genetic1_ratio1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$EuAtl_mf,
                                       method = 'genetic', ratio = 2, pop.size = 100, distance = 'mahalanobis',
                                       std.caliper = TRUE, caliper = c(Elevation = 2, Roughness = 2))


summary(EuAtl_mf_genetic1_ratio1_cal1_gr, un = F, interactions = T) #
plot(summary(EuAtl_mf_genetic1_ratio1_cal1_gr, un = F, interactions = T))

#--check matching performance

#compare all methods
EuAtl_gr_perf <- do.call(rbind, lapply(list(PScore = EuAtl_mf_pscore1_ord1_ratio1_cal1_gr,
                                            Mah = EuAtl_mf_mahala1_ord1_ratio1_cal1_gr,
                                            RMah = EuAtl_mf_rob_mahala1_ord1_ratio1_cal1_gr,
                                            Genetic = EuAtl_mf_genetic1_ratio1_cal1_gr),
                                       check_match_performance))

EuAtl_gr_perf #Mahalanobis

# ------ 7. Italian_sclerophyllous_and_semi_deciduous_forests - Mahalanobis ------

#balanced sample size between periods - don't test ratio = 2

#check
table(Grass_sel_ecor$ItaScl_sdf$Period)
table(Grass_sel_ecor$ItaScl_sdf$Period_bin)

#------check initial imbalance

ItaScl_sdf_init_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$ItaScl_sdf, method = NULL, distance = 'glm')

summary(ItaScl_sdf_init_gr)
plot(summary(ItaScl_sdf_init_gr))
plot(summary(ItaScl_sdf_init_gr, interactions = T))
plot(ItaScl_sdf_init_gr, type = 'density')

#------nearest neighbor

#--propensity score

#logit
ItaScl_sdf_pscore1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$ItaScl_sdf, method = 'nearest', distance = 'glm')

summary(ItaScl_sdf_pscore1_gr)
plot(ItaScl_sdf_pscore1_gr, type = 'jitter', interactive = F)
plot(ItaScl_sdf_pscore1_gr, type = 'density', interactive = F)
plot(summary(ItaScl_sdf_pscore1_gr))
plot(summary(ItaScl_sdf_pscore1_gr, un = F))
plot(summary(ItaScl_sdf_pscore1_gr, interactions = T))
plot(summary(ItaScl_sdf_pscore1_gr, interactions = T, un = F))

#order
ItaScl_sdf_pscore1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$ItaScl_sdf, method = 'nearest',
                                    distance = 'glm', m.order = 'closest')

summary(ItaScl_sdf_pscore1_ord1_gr, un = F, interactions = T)
plot(ItaScl_sdf_pscore1_ord1_gr, type = 'jitter', interactive = F)
plot(ItaScl_sdf_pscore1_ord1_gr, type = 'density', interactive = F)
plot(summary(ItaScl_sdf_pscore1_ord1_gr, un = F))
plot(summary(ItaScl_sdf_pscore1_ord1_gr, interactions = T, un = F))

#--Mahalanobis

ItaScl_sdf_mahala1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$ItaScl_sdf, method = 'nearest', distance = 'mahalanobis')

summary(ItaScl_sdf_mahala1_gr)
plot(ItaScl_sdf_mahala1_gr, type = 'density', interactive = F)
plot(summary(ItaScl_sdf_mahala1_gr, un = F))
plot(summary(ItaScl_sdf_mahala1_gr, interactions = T, un = F))

#order
ItaScl_sdf_mahala1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$ItaScl_sdf, method = 'nearest',
                                    distance = 'mahalanobis', m.order = 'closest')

summary(ItaScl_sdf_mahala1_ord1_gr, un = F, interactions = T)
plot(ItaScl_sdf_mahala1_ord1_gr, type = 'density', interactive = F)
plot(summary(ItaScl_sdf_mahala1_ord1_gr, un = F))
plot(summary(ItaScl_sdf_mahala1_ord1_gr, interactions = T, un = F))

#--robust Mahalanobis

ItaScl_sdf_rob_mahala1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$ItaScl_sdf,
                                   method = 'nearest', distance = 'robust_mahalanobis')

summary(ItaScl_sdf_rob_mahala1_gr)
plot(ItaScl_sdf_rob_mahala1_gr, type = 'density', interactive = F)
plot(summary(ItaScl_sdf_rob_mahala1_gr, un = F))
plot(summary(ItaScl_sdf_rob_mahala1_gr, interactions = T, un = F))

#order
ItaScl_sdf_rob_mahala1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$ItaScl_sdf, method = 'nearest',
                                        distance = 'robust_mahalanobis', m.order = 'closest')

summary(ItaScl_sdf_rob_mahala1_ord1_gr, un = F, interactions = T)
plot(ItaScl_sdf_rob_mahala1_ord1_gr, type = 'density', interactive = F)
plot(summary(ItaScl_sdf_rob_mahala1_ord1_gr, un = F))
plot(summary(ItaScl_sdf_rob_mahala1_ord1_gr, interactions = T, un = F))

#------genetic matching

#using GMD without prop.score
set.seed(grass_seeds[['ItaScl_sdf']])
ItaScl_sdf_genetic1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$ItaScl_sdf,
                                method = 'genetic', pop.size = 100, distance = 'mahalanobis')

summary(ItaScl_sdf_genetic1_gr, un = F, interactions = T)
plot(ItaScl_sdf_genetic1_gr, type = 'density', interactive = F)
plot(summary(ItaScl_sdf_genetic1_gr, un = F))
plot(summary(ItaScl_sdf_genetic1_gr, interactions = T, un = F))

#--check matching performance

#compare all methods
ItaScl_gr_perf <- do.call(rbind, lapply(list(PScore = ItaScl_sdf_pscore1_ord1_gr,
                                             Mah = ItaScl_sdf_mahala1_ord1_gr,
                                             RMah = ItaScl_sdf_rob_mahala1_ord1_gr,
                                             Genetic = ItaScl_sdf_genetic1_gr),
                                        check_match_performance))

ItaScl_gr_perf #Mahalanobis


# ------ 8. Pannonian_mixed_forests - Rob. Mahalanobis ------

#balanced sample size between periods - don't test ratio = 2

#check
table(Grass_sel_ecor$Pan_mf$Period)
table(Grass_sel_ecor$Pan_mf$Period_bin)

#------check initial imbalance

Pan_mf_init_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Pan_mf, method = NULL, distance = 'glm')

summary(Pan_mf_init_gr)
plot(summary(Pan_mf_init_gr))
plot(summary(Pan_mf_init_gr, interactions = T))
plot(Pan_mf_init_gr, type = 'density')

#------nearest neighbor

#--propensity score

#logit
Pan_mf_pscore1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Pan_mf, method = 'nearest', distance = 'glm')

summary(Pan_mf_pscore1_gr)
plot(Pan_mf_pscore1_gr, type = 'jitter', interactive = F)
plot(Pan_mf_pscore1_gr, type = 'density', interactive = F)
plot(summary(Pan_mf_pscore1_gr))
plot(summary(Pan_mf_pscore1_gr, un = F))
plot(summary(Pan_mf_pscore1_gr, interactions = T))
plot(summary(Pan_mf_pscore1_gr, interactions = T, un = F))

#order
Pan_mf_pscore1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Pan_mf, method = 'nearest',
                                    distance = 'glm', m.order = 'closest')

summary(Pan_mf_pscore1_ord1_gr, un = F, interactions = T)
plot(Pan_mf_pscore1_ord1_gr, type = 'jitter', interactive = F)
plot(Pan_mf_pscore1_ord1_gr, type = 'density', interactive = F)
plot(summary(Pan_mf_pscore1_ord1_gr, un = F))
plot(summary(Pan_mf_pscore1_ord1_gr, interactions = T, un = F))

#caliper on Elevation and propensity score for SMD
Pan_mf_pscore1_ord1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Pan_mf, method = 'nearest',
                                  distance = 'glm', m.order = 'closest', std.caliper = TRUE,
                                  caliper = c(2, Elevation = 2), link = "linear.logit")

summary(Pan_mf_pscore1_ord1_cal1_gr, un = F, interactions = T) #
plot(summary(Pan_mf_pscore1_ord1_cal1_gr, un = F, interactions = TRUE))

#--Mahalanobis

Pan_mf_mahala1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Pan_mf, method = 'nearest', distance = 'mahalanobis')

summary(Pan_mf_mahala1_gr)
plot(Pan_mf_mahala1_gr, type = 'density', interactive = F)
plot(summary(Pan_mf_mahala1_gr, un = F))
plot(summary(Pan_mf_mahala1_gr, interactions = T, un = F))

#order
Pan_mf_mahala1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Pan_mf, method = 'nearest',
                                    distance = 'mahalanobis', m.order = 'closest')

summary(Pan_mf_mahala1_ord1_gr, un = F, interactions = T)
plot(Pan_mf_mahala1_ord1_gr, type = 'density', interactive = F)
plot(summary(Pan_mf_mahala1_ord1_gr, un = F))
plot(summary(Pan_mf_mahala1_ord1_gr, interactions = T, un = F))

#using a caliper for Elevation and Roughness
Pan_mf_mahala1_ord1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Pan_mf, method = 'nearest',
                                       distance = 'mahalanobis', m.order = 'closest',
                                       std.caliper = TRUE, caliper = c(Elevation = 2, Roughness = 2))

summary(Pan_mf_mahala1_ord1_cal1_gr, un = F, interactions = T) #
plot(summary(Pan_mf_mahala1_ord1_cal1_gr, interactions = T, un = F))


#--robust Mahalanobis

Pan_mf_rob_mahala1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Pan_mf,
                                   method = 'nearest', distance = 'robust_mahalanobis')

summary(Pan_mf_rob_mahala1_gr)
plot(Pan_mf_rob_mahala1_gr, type = 'density', interactive = F)
plot(summary(Pan_mf_rob_mahala1_gr, un = F))
plot(summary(Pan_mf_rob_mahala1_gr, interactions = T, un = F))

#order
Pan_mf_rob_mahala1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Pan_mf, method = 'nearest',
                                        distance = 'robust_mahalanobis', m.order = 'closest')

summary(Pan_mf_rob_mahala1_ord1_gr, un = F, interactions = T)
plot(Pan_mf_rob_mahala1_ord1_gr, type = 'density', interactive = F)
plot(summary(Pan_mf_rob_mahala1_ord1_gr, un = F))
plot(summary(Pan_mf_rob_mahala1_ord1_gr, interactions = T, un = F))

#using caliper on Elevation and Roughness
Pan_mf_rob_mahala1_ord1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Pan_mf, method = 'nearest',
                                      distance = 'robust_mahalanobis', m.order = 'closest', std.caliper = TRUE,
                                      caliper = c(Elevation = 1.8, Roughness = 2))

summary(Pan_mf_rob_mahala1_ord1_cal1_gr, un = FALSE, interactions = T)
plot(summary(Pan_mf_rob_mahala1_ord1_cal1_gr, un = FALSE, interactions = TRUE))


#------genetic matching

#using GMD without prop.score
set.seed(grass_seeds[['Pan_mf']])
Pan_mf_genetic1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Pan_mf,
                                method = 'genetic', pop.size = 100, distance = 'mahalanobis')

summary(Pan_mf_genetic1_gr, un = F, interactions = T)
plot(Pan_mf_genetic1_gr, type = 'density', interactive = F)
plot(summary(Pan_mf_genetic1_gr, un = F))
plot(summary(Pan_mf_genetic1_gr, interactions = T, un = F))


#using a caliper for Elevation and Roughness
set.seed(grass_seeds[['Pan_mf']])
Pan_mf_genetic1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Pan_mf,
                              method = 'genetic', pop.size = 100, distance = 'mahalanobis',
                              std.caliper = TRUE, caliper = c(Elevation = 1.2, Roughness = 1.4))

summary(Pan_mf_genetic1_cal1_gr, un = F, interactions = T) #
plot(summary(Pan_mf_genetic1_cal1_gr, interactions = T, un = F))

#--check matching performance

#compare all methods (with caliper)
Pan_gr_perf <- do.call(rbind, lapply(list(PScore = Pan_mf_pscore1_ord1_cal1_gr,
                                          Mah = Pan_mf_mahala1_ord1_cal1_gr,
                                          RMah = Pan_mf_rob_mahala1_ord1_cal1_gr,
                                          Genetic = Pan_mf_genetic1_cal1_gr),
                                     check_match_performance))

Pan_gr_perf #RMah has slightly better performance than Genetic and allows retaining more observations

# ------ 9. Sarmatic_mixed_forests - GENETIC ------

#check
table(Grass_sel_ecor$Sar_mf$Period)
table(Grass_sel_ecor$Sar_mf$Period_bin)

#------check initial imbalance

Sar_mf_init_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Sar_mf, method = NULL, distance = 'glm')

summary(Sar_mf_init_gr)
plot(summary(Sar_mf_init_gr))
plot(Sar_mf_init_gr, type = 'density')

#------nearest neighbor

#--propensity score

#logit
Sar_mf_pscore1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Sar_mf, method = 'nearest', distance = 'glm')

summary(Sar_mf_pscore1_gr) 
summary(Sar_mf_pscore1_gr, un = FALSE, interactions = T)
plot(Sar_mf_pscore1_gr, type = 'jitter', interactive = F)
plot(Sar_mf_pscore1_gr, type = 'density', interactive = F)
plot(summary(Sar_mf_pscore1_gr))
plot(summary(Sar_mf_pscore1_gr, un = F))
plot(summary(Sar_mf_pscore1_gr, interactions = T))
plot(summary(Sar_mf_pscore1_gr, interactions = T, un = F))

#order
Sar_mf_pscore1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Sar_mf, method = 'nearest',
                                    distance = 'glm', m.order = 'closest')

summary(Sar_mf_pscore1_ord1_gr, un = F)
plot(Sar_mf_pscore1_ord1_gr, type = 'jitter', interactive = F)
plot(Sar_mf_pscore1_ord1_gr, type = 'density', interactive = F)
plot(summary(Sar_mf_pscore1_ord1_gr, un = F))
plot(summary(Sar_mf_pscore1_ord1_gr, interactions = T, un = F))

#order + ratio -> this increases precision at the expenses of balance
Sar_mf_pscore1_ord1_ratio1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Sar_mf, method = 'nearest',
                                           distance = 'glm', m.order = 'closest', ratio = 2) #2 control units matched to 1 tr


summary(Sar_mf_pscore1_ord1_ratio1_gr, un = F, interactions = T)
plot(Sar_mf_pscore1_ord1_ratio1_gr, type = 'jitter', interactive = F)
plot(Sar_mf_pscore1_ord1_ratio1_gr, type = 'density', interactive = F)
plot(summary(Sar_mf_pscore1_ord1_ratio1_gr, un = F))
plot(summary(Sar_mf_pscore1_ord1_ratio1_gr, interactions = T, un = F))

#caliper for all variables and prop score (for both SMD and Var Ratio)
Sar_mf_pscore1_ord1_ratio1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Sar_mf, method = 'nearest',
                                              distance = 'glm', m.order = 'closest', ratio = 2, std.caliper = TRUE,
                                              link = 'linear.logit', caliper = c(2, Elevation = 2, Roughness = 2))

summary(Sar_mf_pscore1_ord1_ratio1_cal1_gr, un = F, interactions = T) #ESS < Matched (SS)
plot(summary(Sar_mf_pscore1_ord1_ratio1_cal1_gr, interactions = T, un = F))

#--Mahalanobis

Sar_mf_mahala1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Sar_mf, method = 'nearest', distance = 'mahalanobis')

summary(Sar_mf_mahala1_gr)
plot(Sar_mf_mahala1_gr, type = 'density', interactive = F)
plot(summary(Sar_mf_mahala1_gr, un = F))
plot(summary(Sar_mf_mahala1_gr, interactions = T, un = F))

#order
Sar_mf_mahala1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Sar_mf, method = 'nearest',
                                    distance = 'mahalanobis', m.order = 'closest')

summary(Sar_mf_mahala1_ord1_gr, un = F)
plot(Sar_mf_mahala1_ord1_gr, type = 'density', interactive = F)
plot(summary(Sar_mf_mahala1_ord1_gr, un = F))
plot(summary(Sar_mf_mahala1_ord1_gr, interactions = T, un = F))

#order + ratio -> this increases precision at the expenses of balance
Sar_mf_mahala1_ord1_ratio1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Sar_mf, method = 'nearest',
                                           distance = 'mahalanobis', m.order = 'closest', ratio = 2) #2 control units matched to 1 tr

summary(Sar_mf_mahala1_ord1_ratio1_gr, un = F, interactions = T)
plot(Sar_mf_mahala1_ord1_ratio1_gr, type = 'density', interactive = F)
plot(summary(Sar_mf_mahala1_ord1_ratio1_gr, un = F))
plot(summary(Sar_mf_mahala1_ord1_ratio1_gr, interactions = T, un = F))

#caliper for all variables (for both SMD and Var Ratio)
Sar_mf_mahala1_ord1_ratio1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Sar_mf, method = 'nearest',
                                         distance = 'mahalanobis', m.order = 'closest', ratio = 2, std.caliper = TRUE,
                                         caliper = c(Elevation = 1.7, Roughness = 1.7))

summary(Sar_mf_mahala1_ord1_ratio1_cal1_gr, un = F, interactions = T) #ESS < Matched (SS)
plot(summary(Sar_mf_mahala1_ord1_ratio1_cal1_gr, interactions = T, un = F))

#--robust Mahalanobis

Sar_mf_rob_mahala1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Sar_mf,
                                   method = 'nearest', distance = 'robust_mahalanobis')

summary(Sar_mf_rob_mahala1_gr)
plot(Sar_mf_rob_mahala1_gr, type = 'density', interactive = F)
plot(summary(Sar_mf_rob_mahala1_gr, un = F))
plot(summary(Sar_mf_rob_mahala1_gr, interactions = T, un = F))

#order
Sar_mf_rob_mahala1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Sar_mf, method = 'nearest',
                                        distance = 'robust_mahalanobis', m.order = 'closest')

summary(Sar_mf_rob_mahala1_ord1_gr, un = F)
plot(Sar_mf_rob_mahala1_ord1_gr, type = 'density', interactive = F)
plot(summary(Sar_mf_rob_mahala1_ord1_gr, un = F))
plot(summary(Sar_mf_rob_mahala1_ord1_gr, interactions = T, un = F))


#order + ratio -> this increases precision at the expenses of balance
Sar_mf_rob_mahala1_ord1_ratio1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Sar_mf, method = 'nearest',
                                               distance = 'robust_mahalanobis', m.order = 'closest', ratio = 2) #2 control units matched to 1 tr

summary(Sar_mf_rob_mahala1_ord1_ratio1_gr, un = F, interactions = T)
plot(Sar_mf_rob_mahala1_ord1_ratio1_gr, type = 'density', interactive = F)
plot(summary(Sar_mf_rob_mahala1_ord1_ratio1_gr, un = F))
plot(summary(Sar_mf_rob_mahala1_ord1_ratio1_gr, interactions = T, un = F))

#caliper for all variables (for both SMD and Var Ratio)
Sar_mf_rob_mahala1_ord1_ratio1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Sar_mf, method = 'nearest',
                                             distance = 'robust_mahalanobis', m.order = 'closest', ratio = 2,
                                             std.caliper = TRUE, caliper = c(Elevation = 1.5, Roughness = 1.5))

summary(Sar_mf_rob_mahala1_ord1_ratio1_cal1_gr, un = F, interactions = T) #ESS < Matched (SS)
plot(summary(Sar_mf_rob_mahala1_ord1_ratio1_cal1_gr, interactions = T, un = F))

#------genetic matching

#using GMD without prop.score
set.seed(grass_seeds[['Sar_mf']])
Sar_mf_genetic1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Sar_mf,
                                method = 'genetic', pop.size = 100, distance = 'mahalanobis')

summary(Sar_mf_genetic1_gr)
plot(Sar_mf_genetic1_gr, type = 'density', interactive = F)
plot(summary(Sar_mf_genetic1_gr, un = F))
plot(summary(Sar_mf_genetic1_gr, interactions = T, un = F))

#order: it is not possible to set m.order = 'closest'

#ratio
set.seed(grass_seeds[['Sar_mf']])
Sar_mf_genetic1_ratio1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Sar_mf,
                                       method = 'genetic', ratio = 2, pop.size = 100, distance = 'mahalanobis')


summary(Sar_mf_genetic1_ratio1_gr, un = F, interactions = T)
plot(Sar_mf_genetic1_ratio1_gr, type = 'density', interactive = F)
plot(summary(Sar_mf_genetic1_ratio1_gr, un = F))
plot(summary(Sar_mf_genetic1_ratio1_gr, interactions = T, un = F))

#caliper for all variables (for both SMD and Var Ratio)
set.seed(grass_seeds[['Sar_mf']])
Sar_mf_genetic1_ratio1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$Sar_mf,
                                     method = 'genetic', ratio = 2, pop.size = 100, distance = 'mahalanobis',
                                     std.caliper = TRUE, caliper = c(Elevation = 1.6, Roughness = 1.5))

summary(Sar_mf_genetic1_ratio1_cal1_gr, un = F, interactions = T)
plot(summary(Sar_mf_genetic1_ratio1_cal1_gr, interactions = T, un = F))

#--check matching performance

#only Genetic provides good balance and matching 2:1
Sar_gr_perf <- check_match_performance(Sar_mf_genetic1_ratio1_cal1_gr)

Sar_gr_perf #GENETIC


# ------ 10. Western_European_broadleaf_forests - Mahalanobis ------

#balanced sample size between periods - don't test ratio = 2

#check
table(Grass_sel_ecor$WesEu_bf$Period)
table(Grass_sel_ecor$WesEu_bf$Period_bin)

#------check initial imbalance

WesEu_bf_init_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$WesEu_bf, method = NULL, distance = 'glm')

summary(WesEu_bf_init_gr)
plot(summary(WesEu_bf_init_gr))
plot(summary(WesEu_bf_init_gr, interactions = T))
plot(WesEu_bf_init_gr, type = 'density')

#------nearest neighbor

#--propensity score

#logit
WesEu_bf_pscore1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$WesEu_bf, method = 'nearest', distance = 'glm')

summary(WesEu_bf_pscore1_gr)
plot(WesEu_bf_pscore1_gr, type = 'jitter', interactive = F)
plot(WesEu_bf_pscore1_gr, type = 'density', interactive = F)
plot(summary(WesEu_bf_pscore1_gr))
plot(summary(WesEu_bf_pscore1_gr, un = F))
plot(summary(WesEu_bf_pscore1_gr, interactions = T))
plot(summary(WesEu_bf_pscore1_gr, interactions = T, un = F))

#order
WesEu_bf_pscore1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$WesEu_bf, method = 'nearest',
                                  distance = 'glm', m.order = 'closest')

summary(WesEu_bf_pscore1_ord1_gr, un = F, interactions = T)
plot(WesEu_bf_pscore1_ord1_gr, type = 'jitter', interactive = F)
plot(WesEu_bf_pscore1_ord1_gr, type = 'density', interactive = F)
plot(summary(WesEu_bf_pscore1_ord1_gr, un = F))
plot(summary(WesEu_bf_pscore1_ord1_gr, interactions = T, un = F))

#using caliper on Elevation and prop score (for SMD) and on Roughness (for var ratio)
WesEu_bf_pscore1_ord1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$WesEu_bf, method = 'nearest',
                                         distance = 'glm', m.order = 'closest',
                                         std.caliper = TRUE, caliper = c(2, Elevation = 2, Roughness = 2),
                                         link = "linear.logit")

summary(WesEu_bf_pscore1_ord1_cal1_gr, un = F, interactions = T) #
plot(summary(WesEu_bf_pscore1_ord1_cal1_gr, interactions = T, un = F))

#--Mahalanobis

WesEu_bf_mahala1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$WesEu_bf, method = 'nearest', distance = 'mahalanobis')

summary(WesEu_bf_mahala1_gr)
plot(WesEu_bf_mahala1_gr, type = 'density', interactive = F)
plot(summary(WesEu_bf_mahala1_gr, un = F))
plot(summary(WesEu_bf_mahala1_gr, interactions = T, un = F))

#order
WesEu_bf_mahala1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$WesEu_bf, method = 'nearest',
                                  distance = 'mahalanobis', m.order = 'closest')

summary(WesEu_bf_mahala1_ord1_gr, un = F, interactions = T)
plot(WesEu_bf_mahala1_ord1_gr, type = 'density', interactive = F)
plot(summary(WesEu_bf_mahala1_ord1_gr, un = F))
plot(summary(WesEu_bf_mahala1_ord1_gr, interactions = T, un = F))

#using caliper on Elevation (for SMD) and on Roughness (for var ratio)
WesEu_bf_mahala1_ord1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$WesEu_bf, method = 'nearest',
                                    distance = 'mahalanobis', m.order = 'closest',
                                    std.caliper = TRUE, caliper = c(Elevation = 1.7, Roughness = 2))

summary(WesEu_bf_mahala1_ord1_cal1_gr, un = F, interactions = T) #
plot(summary(WesEu_bf_mahala1_ord1_cal1_gr, interactions = T, un = F))


#--robust Mahalanobis

WesEu_bf_rob_mahala1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$WesEu_bf,
                                 method = 'nearest', distance = 'robust_mahalanobis')

summary(WesEu_bf_rob_mahala1_gr)
plot(WesEu_bf_rob_mahala1_gr, type = 'density', interactive = F)
plot(summary(WesEu_bf_rob_mahala1_gr, un = F))
plot(summary(WesEu_bf_rob_mahala1_gr, interactions = T, un = F))

#order
WesEu_bf_rob_mahala1_ord1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$WesEu_bf, method = 'nearest',
                                      distance = 'robust_mahalanobis', m.order = 'closest')

summary(WesEu_bf_rob_mahala1_ord1_gr, un = F, interactions = T)
plot(WesEu_bf_rob_mahala1_ord1_gr, type = 'density', interactive = F)
plot(summary(WesEu_bf_rob_mahala1_ord1_gr, un = F))
plot(summary(WesEu_bf_rob_mahala1_ord1_gr, interactions = T, un = F))

#using caliper on Elevation (for SMD) and on Roughness (for var ratio)
WesEu_bf_rob_mahala1_ord1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$WesEu_bf, method = 'nearest',
                                        distance = 'robust_mahalanobis', m.order = 'closest',
                                        std.caliper = TRUE, caliper = c(Elevation = 1.6, Roughness = 2))

summary(WesEu_bf_rob_mahala1_ord1_cal1_gr, un = F, interactions = T) #
plot(summary(WesEu_bf_rob_mahala1_ord1_cal1_gr, interactions = T, un = F))


#------genetic matching

#using GMD without prop.score
set.seed(grass_seeds[['WesEu_bf']])
WesEu_bf_genetic1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$WesEu_bf,
                              method = 'genetic', pop.size = 100, distance = 'mahalanobis')

summary(WesEu_bf_genetic1_gr, un = F, interactions = T)
plot(WesEu_bf_genetic1_gr, type = 'density', interactive = F)
plot(summary(WesEu_bf_genetic1_gr, un = F))
plot(summary(WesEu_bf_genetic1_gr, interactions = T, un = F))

#using caliper on Elevation (for SMD) and Roughness (for Var Ratio and SMD after some adjustments of the caliper)
set.seed(grass_seeds[['WesEu_bf']])
WesEu_bf_genetic1_cal1_gr <- matchit(formula_for_matchit, data = Grass_sel_ecor$WesEu_bf,
                                method = 'genetic', pop.size = 100, distance = 'mahalanobis',
                                std.caliper = TRUE, caliper = c(Elevation = 2, Roughness = 0.8))

summary(WesEu_bf_genetic1_cal1_gr, un = F, interactions = T)
plot(summary(WesEu_bf_genetic1_cal1_gr, un = F))
plot(summary(WesEu_bf_genetic1_cal1_gr, un = F, interactions = T))

#--check matching performance

#compare all methods
Wes_gr_perf <- do.call(rbind, lapply(list(PScore = WesEu_bf_pscore1_ord1_cal1_gr,
                                          Mah = WesEu_bf_mahala1_ord1_cal1_gr,
                                          RMah = WesEu_bf_rob_mahala1_ord1_cal1_gr,
                                          Genetic = WesEu_bf_genetic1_cal1_gr), check_match_performance))

Wes_gr_perf #Mah and Prop score performs similarly, but Mah has larger sample size




# ----
# ----

# ------ End of stat matching for grasslands ------

#----extract matched datasets and prepare them for GDMs

#Alps_conifer_and_mixed_forests: Alps_cmf_genetic1_ratio1_cal1_gr
#Baltic_mixed_forests: Baltic_mf_genetic1_ratio1_cal1_gr
#Carpathian_montane_forests: Carp_mf_genetic1_cal1_gr
#Celtic_broadleaf_forests: Celtic_bf_genetic1_ratio1_cal1_gr
#Central_European_mixed_forests: CenEu_mf_mahala1_ord1_gr
#European_Atlantic_mixed_forests: EuAtl_mf_mahala1_ord1_ratio1_cal1_gr
#Italian_sclerophyllous_and_semi_deciduous_forests: ItaScl_sdf_mahala1_ord1_gr
#Pannonian_mixed_forests: Pan_mf_rob_mahala1_ord1_cal1_gr
#Sarmatic_mixed_forests: Sar_mf_genetic1_ratio1_cal1_gr
#Western_European_broadleaf_forests: WesEu_bf_mahala1_ord1_cal1_gr

Matched_datasets_grass <- list(Alps_cmf = Alps_cmf_genetic1_ratio1_cal1_gr,
                               Baltic_mf = Baltic_mf_genetic1_ratio1_cal1_gr,
                               Carp_mf = Carp_mf_genetic1_cal1_gr,
                               Celtic_bf = Celtic_bf_genetic1_ratio1_cal1_gr,
                               CenEu_mf = CenEu_mf_mahala1_ord1_gr,
                               EuAtl_mf = EuAtl_mf_mahala1_ord1_ratio1_cal1_gr,
                               ItaScl_sdf = ItaScl_sdf_mahala1_ord1_gr,
                               Pan_mf = Pan_mf_rob_mahala1_ord1_cal1_gr,
                               Sar_mf = Sar_mf_genetic1_ratio1_cal1_gr,
                               WesEu_bf = WesEu_bf_mahala1_ord1_cal1_gr)


Matched_datasets_grass <- lapply(Matched_datasets_grass, function(mobj) {
  
  #extract matched data - drop 'matchdata' class because this obj type is not compatible with gdm package
  dtf <- as.data.frame(MatchIt::match_data(mobj))
  
  #check weights are all 1
  if(!all(dtf[['weights']] == 1)) stop('Not all weights are 1')
  
  #drop weights, subclass and distance columns
  dtf <- dtf[setdiff(colnames(dtf), c('distance', 'weights', 'subclass'))]
  
  #split data frame in period 1 and 2
  dtf_pr1 <- dtf[which(dtf[['Period']] == 'period1'), ]
  
  dtf_pr2 <- dtf[which(dtf[['Period']] == 'period2'), ]
  
  #res
  res <- list(Period1 = dtf_pr1, Period2 =  dtf_pr2)
  
  return(res)
  
  })


#check all datasets have min sample size (1k observations per period)
all(sapply(Matched_datasets_grass, function(eco) all(sapply(eco, function(prd) nrow(prd) >= 1000L)))) #TRUE

#save Matched_datasets_grass to run GDM in another R project
save(Matched_datasets_grass, file = 'tmp_obj/Matched_dt_grass.RData')

#save elements in Matched_dataset_grass separately

#names(Matched_datasets_grass)

for(nm in names(Matched_datasets_grass)) {
  
  tmp_to_save <- Matched_datasets_grass[[nm]]
  
  save(tmp_to_save, file = paste0('tmp_obj/Separate_matched_dt_grass/', nm, '_gr.RData'))
  
  
}

rm(tmp_to_save, nm)

#-------------------------------------------------statistical matching of forests

#use grass_col_to_use because columns to select in Forest_meta are the same

all(env_var_nm %in% colnames(Forest_meta)) #T

#drop NAs for environmental drivers
sapply(Forest_meta[env_var_nm], function(cl) sum(is.na(cl)))

forest_loc_to_drop <- complete.cases(Forest_meta[env_var_nm])

sum(!forest_loc_to_drop) #1,244 (out of 109,827)

Forest_meta <- Forest_meta[forest_loc_to_drop, ]

#check habitat type
unique(Forest_meta$ESy_plus_LLM_lev1) #'T'

#check NAs in Sampl_year and Period
sum(is.na(Forest_meta$Sampl_year)) #0
sum(is.na(Forest_meta$Period)) #0

#check plot size
sum(is.na(Forest_meta$Releve_area_m2)) #0
range(Forest_meta$Releve_area_m2) #50 1000
sort(table(Forest_meta$Releve_area_m2))

#check abundance of observations for the different ecoregions
table(Forest_meta$ECO_NAME)
table(Forest_meta$ECO_NAME, Forest_meta$Period) #only Aegean_and_Western_Turkey_sclerophyllous_and_mixed_forests has less than 1k obs (prd2)

#drop observations for Aegean_and_Western_Turkey_sclerophyllous_and_mixed_forests
Forest_meta <- Forest_meta[Forest_meta$ECO_NAME != 'Aegean_and_Western_Turkey_sclerophyllous_and_mixed_forests', ] #106,229

#check differences in ecoregions between forests and grasslands
setdiff(unique(Forest_meta$ECO_NAME), unique(Grass_meta$ECO_NAME)) #Dinaric_Mountains_mixed_forests, Tyrrhenian_Adriatic_sclerophyllous_and_mixed_forests, Rodope_montane_mixed_forests
setdiff(unique(Grass_meta$ECO_NAME), unique(Forest_meta$ECO_NAME)) #Baltic_mixed_forests, Celtic_broadleaf_forests

#check on remaining ecoregions
setdiff(Forest_eco_minN, unique(Forest_meta$ECO_NAME)) #Aegean_and_Western_Turkey_sclerophyllous_and_mixed_forests
setdiff(unique(Forest_meta$ECO_NAME), Forest_eco_minN) #chr(0)

#order for_sel_econm alphabetically
for_sel_econm <- sort(unique(Forest_meta$ECO_NAME))

for_sel_econm <- setNames(for_sel_econm, nm = c('Alps_cmf', 'Carp_mf', 'CenEu_mf', 'DinMon_mf', 'EuAtl_mf',
                                                'ItaScl_sdf', 'Pan_mf', 'RodMon_mf', 'Sar_mf', 'TyrAdr_smf', 'WesEu_bf'))

#select columns for matching and add Period_bin column 
For_sel_ecor <- lapply(for_sel_econm, function(eco_nm) {
  
  #select grass_col_to_use
  dtf <- Forest_meta[Forest_meta$ECO_NAME == eco_nm, grass_col_to_use]
  
  #add Period_bin col
  prd_tr <- table(dtf[['Period']])
  prd_tr <- names(prd_tr[which.min(prd_tr)])
  
  dtf$Period_bin <- ifelse(dtf$Period == prd_tr, 1, 0)
  
  return(dtf)
  
  })


#check
lapply(For_sel_ecor, function(i) table(i[['Period_bin']]))
all(sapply(For_sel_ecor, function(eco_dtf) isTRUE(sum(eco_dtf[['Period_bin']] == 1) < sum(eco_dtf[['Period_bin']] == 0)))) #TRUE

#check correlation between topographic variables before running the statistical matching

#roughness and slope are super correlated - removing slope fixes the problem
lapply(For_sel_ecor, function(i) {
  
  require(car)
  
  dtf <- i[c('Period_bin', 'Elevation', 'Roughness', 'Slope')]
  
  #with slope
  vif_vals <- car::vif(lm(formula(dtf), data = dtf))
  
  #w/o slope
  dtf_noslo <- dtf[setdiff(colnames(dtf), 'Slope')]
  
  vif_vals_noslo <- car::vif(lm(formula(dtf_noslo), data = dtf_noslo))
  
  vif_vals_noslo <- c(vif_vals_noslo, 'Slope' = NA_real_)
  
  vif_overall <- rbind(vif_vals, vif_vals_noslo)
  
  return(vif_overall)
  
})

#roughness and slope are highly correlated in all ecoregions
ggplot(Forest_meta, aes(x = Slope, y = Roughness, col = ECO_NAME)) +
  geom_point() +
  geom_smooth(method = 'lm', se = F)


#the formula for matchit will always be the same, so it's worth creating an object for it
#formula_for_matchit <- as.formula("Period_bin ~ Elevation + Roughness")

#create a vector of seeds for genetic algorithm
set.seed(5768)

forest_seeds <- round(runif(n = length(For_sel_ecor), min = 1, max = 1000), digits = 0)

forest_seeds <- setNames(object = forest_seeds, nm = names(For_sel_ecor))

#Alps_cmf    Carp_mf   CenEu_mf  DinMon_mf   EuAtl_mf ItaScl_sdf     Pan_mf  RodMon_mf     Sar_mf TyrAdr_smf   WesEu_bf 
#     726        823        785        233        174         33        413        567         63        194        249

# ------  1. Alps_conifer_and_mixed_forests - Mahalanobis ------

table(For_sel_ecor$Alps_cmf$Period)
table(For_sel_ecor$Alps_cmf$Period_bin)

#------check initial imbalance

Alps_cmf_init_for <- matchit(formula_for_matchit, data = For_sel_ecor$Alps_cmf, method = NULL, distance = 'glm')

summary(Alps_cmf_init_for)
plot(summary(Alps_cmf_init_for))
plot(Alps_cmf_init_for, type = 'density')

#------nearest neighbor

#--propensity score

#logit
Alps_cmf_pscore1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Alps_cmf, method = 'nearest', distance = 'glm')

Alps_cmf_pscore1_for
summary(Alps_cmf_pscore1_for, un = FALSE) #this prevents comparison pre-matching to be printed
summary(Alps_cmf_pscore1_for, un = FALSE, interactions = T)
plot(Alps_cmf_pscore1_for, type = 'jitter', interactive = F)
plot(Alps_cmf_pscore1_for, type = 'density', interactive = F)
plot(summary(Alps_cmf_pscore1_for))
plot(summary(Alps_cmf_pscore1_for, interactions = T))
plot(summary(Alps_cmf_pscore1_for, interactions = T, un = F))

#order + ratio -> this increases precision at the expenses of balance
Alps_cmf_pscore1_ord1_ratio1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Alps_cmf, method = 'nearest',
                                           distance = 'glm', m.order = 'closest', ratio = 2) #2 control units matched to 1 tr


summary(Alps_cmf_pscore1_ord1_ratio1_for, un = F, interactions = T)
plot(Alps_cmf_pscore1_ord1_ratio1_for, type = 'jitter', interactive = F)
plot(Alps_cmf_pscore1_ord1_ratio1_for, type = 'density', interactive = F)
plot(summary(Alps_cmf_pscore1_ord1_ratio1_for, un = F))
plot(summary(Alps_cmf_pscore1_ord1_ratio1_for, interactions = T, un = F))

#--Mahalanobis

Alps_cmf_mahala1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Alps_cmf, method = 'nearest', distance = 'mahalanobis')

summary(Alps_cmf_mahala1_for)
plot(Alps_cmf_mahala1_for, type = 'density', interactive = F)
plot(summary(Alps_cmf_mahala1_for, un = F))
plot(summary(Alps_cmf_mahala1_for, interactions = T, un = F))

#order + ratio -> this increases precision at the expenses of balance
Alps_cmf_mahala1_ord1_ratio1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Alps_cmf, method = 'nearest',
                                           distance = 'mahalanobis', m.order = 'closest', ratio = 2) #2 control units matched to 1 tr

summary(Alps_cmf_mahala1_ord1_ratio1_for, un = T, interactions = T)
plot(Alps_cmf_mahala1_ord1_ratio1_for, type = 'density', interactive = F)
plot(summary(Alps_cmf_mahala1_ord1_ratio1_for, un = F))
plot(summary(Alps_cmf_mahala1_ord1_ratio1_for, interactions = T, un = F))

#--robust Mahalanobis

Alps_cmf_rob_mahala1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Alps_cmf,
                                   method = 'nearest', distance = 'robust_mahalanobis')

summary(Alps_cmf_rob_mahala1_for)
plot(Alps_cmf_rob_mahala1_for, type = 'density', interactive = F)
plot(summary(Alps_cmf_rob_mahala1_for, un = F))
plot(summary(Alps_cmf_rob_mahala1_for, interactions = T, un = F))

#order + ratio -> this increases precision at the expenses of balance
Alps_cmf_rob_mahala1_ord1_ratio1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Alps_cmf, method = 'nearest',
                                               distance = 'robust_mahalanobis', m.order = 'closest', ratio = 2) #2 control units matched to 1 tr

summary(Alps_cmf_rob_mahala1_ord1_ratio1_for, un = F, interactions = T)
plot(Alps_cmf_rob_mahala1_ord1_ratio1_for, type = 'density', interactive = F)
plot(summary(Alps_cmf_rob_mahala1_ord1_ratio1_for, un = F))
plot(summary(Alps_cmf_rob_mahala1_ord1_ratio1_for, interactions = T, un = F))

#------genetic matching

#using GMD without prop.score - note that distance is set to mahalanobis so that prop score is not estimated - see examples method_genetic() 
set.seed(forest_seeds[['Alps_cmf']])
Alps_cmf_genetic1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Alps_cmf,
                                method = 'genetic', pop.size = 100, distance = 'mahalanobis')

summary(Alps_cmf_genetic1_for)
plot(Alps_cmf_genetic1_for, type = 'density', interactive = F)
plot(summary(Alps_cmf_genetic1_for, un = F))
plot(summary(Alps_cmf_genetic1_for, interactions = T, un = F))

#order: it is not possible to set m.order = 'closest'
#ratio
set.seed(forest_seeds[['Alps_cmf']])
Alps_cmf_genetic1_ratio1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Alps_cmf,
                                       method = 'genetic', ratio = 2, pop.size = 100, distance = 'mahalanobis')


summary(Alps_cmf_genetic1_ratio1_for, un = F, interactions = T)
plot(Alps_cmf_genetic1_ratio1_for, type = 'density', interactive = F)
plot(summary(Alps_cmf_genetic1_ratio1_for, un = F))
plot(summary(Alps_cmf_genetic1_ratio1_for, interactions = T, un = F))

#--check matching performance

#excluding propensity score since it does not provide good balance in case of k:1 ratio
Alps_for_perf <- do.call(rbind, lapply(list(Mah = Alps_cmf_mahala1_ord1_ratio1_for,
                                            RMah = Alps_cmf_rob_mahala1_ord1_ratio1_for,
                                            Genetic = Alps_cmf_genetic1_ratio1_for), check_match_performance))

Alps_for_perf #Mahalanobis (performance close to RMah)


# ------ 2. Carpathian_montane_forests - Mahalanobis ------

#balanced sample size between periods - don't test ratio = 2

table(For_sel_ecor$Carp_mf$Period)
table(For_sel_ecor$Carp_mf$Period_bin)

#------check initial imbalance

Carp_mf_init_for <- matchit(formula_for_matchit, data = For_sel_ecor$Carp_mf, method = NULL, distance = 'glm')

summary(Carp_mf_init_for)
plot(summary(Carp_mf_init_for))
plot(Carp_mf_init_for, type = 'density')

#------nearest neighbor

#--propensity score

#logit
Carp_mf_pscore1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Carp_mf, method = 'nearest', distance = 'glm')

summary(Carp_mf_pscore1_for, un = FALSE) #this prevents comparison pre-matching to be printed
summary(Carp_mf_pscore1_for, un = FALSE, interactions = T)
plot(Carp_mf_pscore1_for, type = 'jitter', interactive = F)
plot(Carp_mf_pscore1_for, type = 'density', interactive = F)
plot(summary(Carp_mf_pscore1_for))
plot(summary(Carp_mf_pscore1_for, interactions = T))
plot(summary(Carp_mf_pscore1_for, interactions = T, un = F))

#order
Carp_mf_pscore1_ord1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Carp_mf, method = 'nearest',
                                   distance = 'glm', m.order = 'closest')

summary(Carp_mf_pscore1_ord1_for, un = F, interactions = T)
plot(Carp_mf_pscore1_ord1_for, type = 'jitter', interactive = F)
plot(Carp_mf_pscore1_ord1_for, type = 'density', interactive = F)
plot(summary(Carp_mf_pscore1_ord1_for, un = F))
plot(summary(Carp_mf_pscore1_ord1_for, interactions = T, un = F))

#--Mahalanobis

Carp_mf_mahala1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Carp_mf, method = 'nearest', distance = 'mahalanobis')

summary(Carp_mf_mahala1_for)
plot(Carp_mf_mahala1_for, type = 'density', interactive = F)
plot(summary(Carp_mf_mahala1_for, un = F))
plot(summary(Carp_mf_mahala1_for, interactions = T, un = F))

#order
Carp_mf_mahala1_ord1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Carp_mf, method = 'nearest',
                                   distance = 'mahalanobis', m.order = 'closest')

summary(Carp_mf_mahala1_ord1_for, un = F, interactions = T)
plot(Carp_mf_mahala1_ord1_for, type = 'density', interactive = F)
plot(summary(Carp_mf_mahala1_ord1_for, un = F))
plot(summary(Carp_mf_mahala1_ord1_for, interactions = T, un = F))

#--robust Mahalanobis

Carp_mf_rob_mahala1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Carp_mf,
                                    method = 'nearest', distance = 'robust_mahalanobis')

summary(Carp_mf_rob_mahala1_for)
plot(Carp_mf_rob_mahala1_for, type = 'density', interactive = F)
plot(summary(Carp_mf_rob_mahala1_for, un = F))
plot(summary(Carp_mf_rob_mahala1_for, interactions = T, un = F))

#order
Carp_mf_rob_mahala1_ord1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Carp_mf, method = 'nearest',
                                       distance = 'robust_mahalanobis', m.order = 'closest')

summary(Carp_mf_rob_mahala1_ord1_for, un = F, interactions = T)
plot(Carp_mf_rob_mahala1_ord1_for, type = 'density', interactive = F)
plot(summary(Carp_mf_rob_mahala1_ord1_for, un = F))
plot(summary(Carp_mf_rob_mahala1_ord1_for, interactions = T, un = F))

#------genetic matching

#using GMD without prop.score - note that distance is set to mahalanobis so that prop score is not estimated - see examples method_genetic() 
set.seed(forest_seeds[['Carp_mf']])
Carp_mf_genetic1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Carp_mf,
                                 method = 'genetic', pop.size = 100, distance = 'mahalanobis')

summary(Carp_mf_genetic1_for, interactions = T, un = F)
plot(Carp_mf_genetic1_for, type = 'density', interactive = F)
plot(summary(Carp_mf_genetic1_for, un = F))
plot(summary(Carp_mf_genetic1_for, interactions = T, un = F))

#--check matching performance

#
Carp_for_perf <- do.call(rbind, lapply(list(PScore = Carp_mf_pscore1_ord1_for,
                                            Mah = Carp_mf_mahala1_ord1_for,
                                            RMah = Carp_mf_rob_mahala1_ord1_for,
                                            Genetic = Carp_mf_genetic1_for), check_match_performance))

Carp_for_perf #Mahalanobis


# ------ 3. Central_European_mixed_forests - PSCORE ------

#balanced sample size between periods - don't test ratio = 2

table(For_sel_ecor$CenEu_mf$Period)
table(For_sel_ecor$CenEu_mf$Period_bin)

#------check initial imbalance

CenEu_mf_init_for <- matchit(formula_for_matchit, data = For_sel_ecor$CenEu_mf, method = NULL, distance = 'glm')

summary(CenEu_mf_init_for)
plot(summary(CenEu_mf_init_for))
plot(CenEu_mf_init_for, type = 'density')

#------nearest neighbor

#--propensity score

#logit
CenEu_mf_pscore1_for <- matchit(formula_for_matchit, data = For_sel_ecor$CenEu_mf, method = 'nearest', distance = 'glm')

summary(CenEu_mf_pscore1_for, un = FALSE) #this prevents comparison pre-matching to be printed
summary(CenEu_mf_pscore1_for, un = FALSE, interactions = T)
plot(CenEu_mf_pscore1_for, type = 'jitter', interactive = F)
plot(CenEu_mf_pscore1_for, type = 'density', interactive = F)
plot(summary(CenEu_mf_pscore1_for))
plot(summary(CenEu_mf_pscore1_for, interactions = T))
plot(summary(CenEu_mf_pscore1_for, interactions = T, un = F))

#order
CenEu_mf_pscore1_ord1_for <- matchit(formula_for_matchit, data = For_sel_ecor$CenEu_mf, method = 'nearest',
                                    distance = 'glm', m.order = 'closest')

summary(CenEu_mf_pscore1_ord1_for, un = F, interactions = T)
plot(CenEu_mf_pscore1_ord1_for, type = 'jitter', interactive = F)
plot(CenEu_mf_pscore1_ord1_for, type = 'density', interactive = F)
plot(summary(CenEu_mf_pscore1_ord1_for, un = F))
plot(summary(CenEu_mf_pscore1_ord1_for, interactions = T, un = F))

#using caliper on all covariates (+ prop score)
CenEu_mf_pscore1_ord1_cal1_for <- matchit(formula_for_matchit, data = For_sel_ecor$CenEu_mf, method = 'nearest',
                                        distance = 'glm', m.order = 'closest',
                                        std.caliper = TRUE, caliper = c(2, Elevation = 2, Roughness = 2),
                                        link = "linear.logit")

summary(CenEu_mf_pscore1_ord1_cal1_for, un = F, interactions = T) #
plot(summary(CenEu_mf_pscore1_ord1_cal1_for, interactions = T, un = F))

#--Mahalanobis

CenEu_mf_mahala1_for <- matchit(formula_for_matchit, data = For_sel_ecor$CenEu_mf, method = 'nearest', distance = 'mahalanobis')

summary(CenEu_mf_mahala1_for)
plot(CenEu_mf_mahala1_for, type = 'density', interactive = F)
plot(summary(CenEu_mf_mahala1_for, un = F))
plot(summary(CenEu_mf_mahala1_for, interactions = T, un = F))

#order
CenEu_mf_mahala1_ord1_for <- matchit(formula_for_matchit, data = For_sel_ecor$CenEu_mf, method = 'nearest',
                                    distance = 'mahalanobis', m.order = 'closest')

summary(CenEu_mf_mahala1_ord1_for, un = F, interactions = T)
plot(CenEu_mf_mahala1_ord1_for, type = 'density', interactive = F)
plot(summary(CenEu_mf_mahala1_ord1_for, un = F))
plot(summary(CenEu_mf_mahala1_ord1_for, interactions = T, un = F))

#using caliper on all covariates
CenEu_mf_mahala1_ord1_cal1_for <- matchit(formula_for_matchit, data = For_sel_ecor$CenEu_mf, method = 'nearest',
                                        distance = 'mahalanobis', m.order = 'closest', std.caliper = TRUE,
                                        caliper = c(Elevation = 2, Roughness = 2))

summary(CenEu_mf_mahala1_ord1_cal1_for, un = F, interactions = T) #
plot(summary(CenEu_mf_mahala1_ord1_cal1_for, interactions = T, un = F))

#--robust Mahalanobis

CenEu_mf_rob_mahala1_for <- matchit(formula_for_matchit, data = For_sel_ecor$CenEu_mf,
                                   method = 'nearest', distance = 'robust_mahalanobis')

summary(CenEu_mf_rob_mahala1_for)
plot(CenEu_mf_rob_mahala1_for, type = 'density', interactive = F)
plot(summary(CenEu_mf_rob_mahala1_for, un = F))
plot(summary(CenEu_mf_rob_mahala1_for, interactions = T, un = F))

#order
CenEu_mf_rob_mahala1_ord1_for <- matchit(formula_for_matchit, data = For_sel_ecor$CenEu_mf, method = 'nearest',
                                        distance = 'robust_mahalanobis', m.order = 'closest')

summary(CenEu_mf_rob_mahala1_ord1_for, un = F, interactions = T)
plot(CenEu_mf_rob_mahala1_ord1_for, type = 'density', interactive = F)
plot(summary(CenEu_mf_rob_mahala1_ord1_for, un = F))
plot(summary(CenEu_mf_rob_mahala1_ord1_for, interactions = T, un = F))

#using caliper on all covariates
CenEu_mf_rob_mahala1_ord1_cal1_for <- matchit(formula_for_matchit, data = For_sel_ecor$CenEu_mf, method = 'nearest',
                                            distance = 'robust_mahalanobis', m.order = 'closest', std.caliper = TRUE,
                                            caliper = c(Elevation = 2, Roughness = 2))

summary(CenEu_mf_rob_mahala1_ord1_cal1_for, un = F, interactions = T) #
plot(summary(CenEu_mf_rob_mahala1_ord1_cal1_for, interactions = T, un = F))

#------genetic matching

#using GMD without prop.score - note that distance is set to mahalanobis so that prop score is not estimated - see examples method_genetic() 
set.seed(forest_seeds[['CenEu_mf']])
CenEu_mf_genetic1_for <- matchit(formula_for_matchit, data = For_sel_ecor$CenEu_mf,
                                method = 'genetic', pop.size = 100, distance = 'mahalanobis')

summary(CenEu_mf_genetic1_for, interactions = T, un = F)
plot(CenEu_mf_genetic1_for, type = 'density', interactive = F)
plot(summary(CenEu_mf_genetic1_for, un = F))
plot(summary(CenEu_mf_genetic1_for, interactions = T, un = F))

#using caliper on all covariates
set.seed(forest_seeds[['CenEu_mf']])
CenEu_mf_genetic1_cal1_for <- matchit(formula_for_matchit, data = For_sel_ecor$CenEu_mf,
                                    method = 'genetic', pop.size = 100, distance = 'mahalanobis', std.caliper = TRUE,
                                    caliper = c(Elevation = 1.5, Roughness = 1.8))

summary(CenEu_mf_genetic1_cal1_for, un = F, interactions = T) #
plot(summary(CenEu_mf_genetic1_cal1_for, interactions = T, un = F))


#--check matching performance

#all methods with caliper
CenEu_for_perf <- do.call(rbind, lapply(list(PScore = CenEu_mf_pscore1_ord1_cal1_for,
                                            Mah = CenEu_mf_mahala1_ord1_cal1_for,
                                            RMah = CenEu_mf_rob_mahala1_ord1_cal1_for,
                                            Genetic = CenEu_mf_genetic1_cal1_for), check_match_performance))

CenEu_for_perf #Prop score has the best performance (although it has lowest sample size)

# ------ 4. Dinaric_Mountains_mixed_forests - PSCORE ------

#balanced sample size between periods - don't test ratio = 2

table(For_sel_ecor$DinMon_mf$Period)
table(For_sel_ecor$DinMon_mf$Period_bin)

#------check initial imbalance

DinMon_mf_init_for <- matchit(formula_for_matchit, data = For_sel_ecor$DinMon_mf, method = NULL, distance = 'glm')

summary(DinMon_mf_init_for)
plot(summary(DinMon_mf_init_for))
plot(DinMon_mf_init_for, type = 'density')

#------nearest neighbor

#--propensity score

#logit
DinMon_mf_pscore1_for <- matchit(formula_for_matchit, data = For_sel_ecor$DinMon_mf, method = 'nearest', distance = 'glm')

summary(DinMon_mf_pscore1_for, un = FALSE) #this prevents comparison pre-matching to be printed
summary(DinMon_mf_pscore1_for, un = FALSE, interactions = T)
plot(DinMon_mf_pscore1_for, type = 'jitter', interactive = F)
plot(DinMon_mf_pscore1_for, type = 'density', interactive = F)
plot(summary(DinMon_mf_pscore1_for))
plot(summary(DinMon_mf_pscore1_for, interactions = T))
plot(summary(DinMon_mf_pscore1_for, interactions = T, un = F))

#order
DinMon_mf_pscore1_ord1_for <- matchit(formula_for_matchit, data = For_sel_ecor$DinMon_mf, method = 'nearest',
                                     distance = 'glm', m.order = 'closest')

summary(DinMon_mf_pscore1_ord1_for, un = F, interactions = T)
plot(DinMon_mf_pscore1_ord1_for, type = 'jitter', interactive = F)
plot(DinMon_mf_pscore1_ord1_for, type = 'density', interactive = F)
plot(summary(DinMon_mf_pscore1_ord1_for, un = F))
plot(summary(DinMon_mf_pscore1_ord1_for, interactions = T, un = F))

#--Mahalanobis

DinMon_mf_mahala1_for <- matchit(formula_for_matchit, data = For_sel_ecor$DinMon_mf, method = 'nearest', distance = 'mahalanobis')

summary(DinMon_mf_mahala1_for)
plot(DinMon_mf_mahala1_for, type = 'density', interactive = F)
plot(summary(DinMon_mf_mahala1_for, un = F))
plot(summary(DinMon_mf_mahala1_for, interactions = T, un = F))

#order
DinMon_mf_mahala1_ord1_for <- matchit(formula_for_matchit, data = For_sel_ecor$DinMon_mf, method = 'nearest',
                                     distance = 'mahalanobis', m.order = 'closest')

summary(DinMon_mf_mahala1_ord1_for, un = F, interactions = T)
plot(DinMon_mf_mahala1_ord1_for, type = 'density', interactive = F)
plot(summary(DinMon_mf_mahala1_ord1_for, un = F))
plot(summary(DinMon_mf_mahala1_ord1_for, interactions = T, un = F))

#--robust Mahalanobis

DinMon_mf_rob_mahala1_for <- matchit(formula_for_matchit, data = For_sel_ecor$DinMon_mf,
                                    method = 'nearest', distance = 'robust_mahalanobis')

summary(DinMon_mf_rob_mahala1_for)
plot(DinMon_mf_rob_mahala1_for, type = 'density', interactive = F)
plot(summary(DinMon_mf_rob_mahala1_for, un = F))
plot(summary(DinMon_mf_rob_mahala1_for, interactions = T, un = F))

#order
DinMon_mf_rob_mahala1_ord1_for <- matchit(formula_for_matchit, data = For_sel_ecor$DinMon_mf, method = 'nearest',
                                         distance = 'robust_mahalanobis', m.order = 'closest')

summary(DinMon_mf_rob_mahala1_ord1_for, un = F, interactions = T)
plot(DinMon_mf_rob_mahala1_ord1_for, type = 'density', interactive = F)
plot(summary(DinMon_mf_rob_mahala1_ord1_for, un = F))
plot(summary(DinMon_mf_rob_mahala1_ord1_for, interactions = T, un = F))

#------genetic matching

#using GMD without prop.score - note that distance is set to mahalanobis so that prop score is not estimated - see examples method_genetic() 
set.seed(forest_seeds[['DinMon_mf']])
DinMon_mf_genetic1_for <- matchit(formula_for_matchit, data = For_sel_ecor$DinMon_mf,
                                 method = 'genetic', pop.size = 100, distance = 'mahalanobis')

summary(DinMon_mf_genetic1_for, un = F, interactions = T)
plot(DinMon_mf_genetic1_for, type = 'density', interactive = F)
plot(summary(DinMon_mf_genetic1_for, un = F))
plot(summary(DinMon_mf_genetic1_for, interactions = T, un = F))

#--check matching performance

#
DinMon_for_perf <- do.call(rbind, lapply(list(PScore = DinMon_mf_pscore1_ord1_for,
                                             Mah = DinMon_mf_mahala1_ord1_for,
                                             RMah = DinMon_mf_rob_mahala1_ord1_for,
                                             Genetic = DinMon_mf_genetic1_for), check_match_performance))

DinMon_for_perf #Prop score


# ------ 5. European_Atlantic_mixed_forests - GENETIC ------

table(For_sel_ecor$EuAtl_mf$Period)
table(For_sel_ecor$EuAtl_mf$Period_bin)

#------check initial imbalance

EuAtl_mf_init_for <- matchit(formula_for_matchit, data = For_sel_ecor$EuAtl_mf, method = NULL, distance = 'glm')

summary(EuAtl_mf_init_for)
plot(summary(EuAtl_mf_init_for))
plot(EuAtl_mf_init_for, type = 'density')

#------nearest neighbor

#--propensity score

#logit
EuAtl_mf_pscore1_for <- matchit(formula_for_matchit, data = For_sel_ecor$EuAtl_mf, method = 'nearest', distance = 'glm')

EuAtl_mf_pscore1_for
summary(EuAtl_mf_pscore1_for, un = FALSE) #this prevents comparison pre-matching to be printed
summary(EuAtl_mf_pscore1_for, un = FALSE, interactions = T)
plot(EuAtl_mf_pscore1_for, type = 'jitter', interactive = F)
plot(EuAtl_mf_pscore1_for, type = 'density', interactive = F)
plot(summary(EuAtl_mf_pscore1_for))
plot(summary(EuAtl_mf_pscore1_for, interactions = T))
plot(summary(EuAtl_mf_pscore1_for, interactions = T, un = F))

#order + ratio -> this increases precision at the expenses of balance
EuAtl_mf_pscore1_ord1_ratio1_for <- matchit(formula_for_matchit, data = For_sel_ecor$EuAtl_mf, method = 'nearest',
                                            distance = 'glm', m.order = 'closest', ratio = 2) #2 control units matched to 1 tr


summary(EuAtl_mf_pscore1_ord1_ratio1_for, un = F, interactions = T)
plot(EuAtl_mf_pscore1_ord1_ratio1_for, type = 'jitter', interactive = F)
plot(EuAtl_mf_pscore1_ord1_ratio1_for, type = 'density', interactive = F)
plot(summary(EuAtl_mf_pscore1_ord1_ratio1_for, un = F))
plot(summary(EuAtl_mf_pscore1_ord1_ratio1_for, interactions = T, un = F))

#caliper on all covariates and prop score (for both SMD and Var Ratio)
EuAtl_mf_pscore1_ord1_ratio1_cal1_for <- matchit(formula_for_matchit, data = For_sel_ecor$EuAtl_mf, method = 'nearest',
                                                 distance = 'glm', m.order = 'closest', ratio = 2, std.caliper = TRUE,
                                                 link = 'linear.logit', caliper = c(2, Elevation = 2, Roughness = 1.9))

summary(EuAtl_mf_pscore1_ord1_ratio1_cal1_for, un = F, interactions = T) # Matched ESS < Matched
plot(summary(EuAtl_mf_pscore1_ord1_ratio1_cal1_for, un = F, interactions = T))


#--Mahalanobis

EuAtl_mf_mahala1_for <- matchit(formula_for_matchit, data = For_sel_ecor$EuAtl_mf, method = 'nearest', distance = 'mahalanobis')

summary(EuAtl_mf_mahala1_for)
plot(EuAtl_mf_mahala1_for, type = 'density', interactive = F)
plot(summary(EuAtl_mf_mahala1_for, un = F))
plot(summary(EuAtl_mf_mahala1_for, interactions = T, un = F))

#order + ratio -> this increases precision at the expenses of balance
EuAtl_mf_mahala1_ord1_ratio1_for <- matchit(formula_for_matchit, data = For_sel_ecor$EuAtl_mf, method = 'nearest',
                                            distance = 'mahalanobis', m.order = 'closest', ratio = 2) #2 control units matched to 1 tr

summary(EuAtl_mf_mahala1_ord1_ratio1_for, un = T, interactions = T)
plot(EuAtl_mf_mahala1_ord1_ratio1_for, type = 'density', interactive = F)
plot(summary(EuAtl_mf_mahala1_ord1_ratio1_for, un = F))
plot(summary(EuAtl_mf_mahala1_ord1_ratio1_for, interactions = T, un = F))

#caliper on all covariates (for both SMD and Var Ratio)
EuAtl_mf_mahala1_ord1_ratio1_cal1_for <- matchit(formula_for_matchit, data = For_sel_ecor$EuAtl_mf, method = 'nearest',
                                                 distance = 'mahalanobis', m.order = 'closest', ratio = 2, std.caliper = TRUE,
                                                 caliper = c(Elevation = 2, Roughness = 2))

summary(EuAtl_mf_mahala1_ord1_ratio1_cal1_for, un = FALSE, interactions = TRUE) # Matched ESS < Matched
plot(summary(EuAtl_mf_mahala1_ord1_ratio1_cal1_for, un = FALSE, interactions = TRUE))

#--robust Mahalanobis

EuAtl_mf_rob_mahala1_for <- matchit(formula_for_matchit, data = For_sel_ecor$EuAtl_mf,
                                    method = 'nearest', distance = 'robust_mahalanobis')

summary(EuAtl_mf_rob_mahala1_for)
plot(EuAtl_mf_rob_mahala1_for, type = 'density', interactive = F)
plot(summary(EuAtl_mf_rob_mahala1_for, un = F))
plot(summary(EuAtl_mf_rob_mahala1_for, interactions = T, un = F))

#order + ratio -> this increases precision at the expenses of balance
EuAtl_mf_rob_mahala1_ord1_ratio1_for <- matchit(formula_for_matchit, data = For_sel_ecor$EuAtl_mf, method = 'nearest',
                                                distance = 'robust_mahalanobis', m.order = 'closest', ratio = 2) #2 control units matched to 1 tr

summary(EuAtl_mf_rob_mahala1_ord1_ratio1_for, un = F, interactions = T)
plot(EuAtl_mf_rob_mahala1_ord1_ratio1_for, type = 'density', interactive = F)
plot(summary(EuAtl_mf_rob_mahala1_ord1_ratio1_for, un = F))
plot(summary(EuAtl_mf_rob_mahala1_ord1_ratio1_for, interactions = T, un = F))

#caliper on all covariates (for both SMD and Var Ratio)
EuAtl_mf_rob_mahala1_ord1_ratio1_cal1_for <- matchit(formula_for_matchit, data = For_sel_ecor$EuAtl_mf, method = 'nearest',
                                                 distance = 'robust_mahalanobis', m.order = 'closest', ratio = 2, std.caliper = TRUE,
                                                 caliper = c(Elevation = 2, Roughness = 2))

summary(EuAtl_mf_rob_mahala1_ord1_ratio1_cal1_for, un = FALSE, interactions = TRUE) # Matched ESS < Matched
plot(summary(EuAtl_mf_rob_mahala1_ord1_ratio1_cal1_for, un = FALSE, interactions = TRUE))

#------genetic matching

#using GMD without prop.score - note that distance is set to mahalanobis so that prop score is not estimated - see examples method_genetic() 
set.seed(forest_seeds[['EuAtl_mf']])
EuAtl_mf_genetic1_for <- matchit(formula_for_matchit, data = For_sel_ecor$EuAtl_mf,
                                 method = 'genetic', pop.size = 100, distance = 'mahalanobis')

summary(EuAtl_mf_genetic1_for)
plot(EuAtl_mf_genetic1_for, type = 'density', interactive = F)
plot(summary(EuAtl_mf_genetic1_for, un = F))
plot(summary(EuAtl_mf_genetic1_for, interactions = T, un = F))

#order: it is not possible to set m.order = 'closest'
#ratio
set.seed(forest_seeds[['EuAtl_mf']])
EuAtl_mf_genetic1_ratio1_for <- matchit(formula_for_matchit, data = For_sel_ecor$EuAtl_mf,
                                        method = 'genetic', ratio = 2, pop.size = 100, distance = 'mahalanobis')


summary(EuAtl_mf_genetic1_ratio1_for, un = F, interactions = T)
plot(EuAtl_mf_genetic1_ratio1_for, type = 'density', interactive = F)
plot(summary(EuAtl_mf_genetic1_ratio1_for, un = F))
plot(summary(EuAtl_mf_genetic1_ratio1_for, interactions = T, un = F))

#caliper on all covariates (for both SMD and Var Ratio)
set.seed(forest_seeds[['EuAtl_mf']])
EuAtl_mf_genetic1_ratio1_cal1_for <- matchit(formula_for_matchit, data = For_sel_ecor$EuAtl_mf,
                                        method = 'genetic', ratio = 2, pop.size = 100, distance = 'mahalanobis',
                                        std.caliper = TRUE, caliper = c(Elevation = 2, Roughness = 1.9))

summary(EuAtl_mf_genetic1_ratio1_cal1_for, un = FALSE, interactions = TRUE) #
plot(summary(EuAtl_mf_genetic1_ratio1_cal1_for, un = FALSE, interactions = TRUE))

#--check matching performance

#
EuAtl_for_perf <- check_match_performance(mobj = EuAtl_mf_genetic1_ratio1_cal1_for) 

EuAtl_for_perf #Genetic is the only method providing balance and allowing to match each treatm obs to the same number of control obs (2)


# ------ 6. Italian_sclerophyllous_and_semi_deciduous_forests - GENETIC ------

#balanced sample size between periods - don't test ratio = 2

table(For_sel_ecor$ItaScl_sdf$Period)
table(For_sel_ecor$ItaScl_sdf$Period_bin)

#------check initial imbalance

ItaScl_sdf_init_for <- matchit(formula_for_matchit, data = For_sel_ecor$ItaScl_sdf, method = NULL, distance = 'glm')

summary(ItaScl_sdf_init_for)
plot(summary(ItaScl_sdf_init_for))
plot(ItaScl_sdf_init_for, type = 'density')

#------nearest neighbor

#--propensity score

#logit
ItaScl_sdf_pscore1_for <- matchit(formula_for_matchit, data = For_sel_ecor$ItaScl_sdf, method = 'nearest', distance = 'glm')

summary(ItaScl_sdf_pscore1_for, un = FALSE) #this prevents comparison pre-matching to be printed
summary(ItaScl_sdf_pscore1_for, un = FALSE, interactions = T)
plot(ItaScl_sdf_pscore1_for, type = 'jitter', interactive = F)
plot(ItaScl_sdf_pscore1_for, type = 'density', interactive = F)
plot(summary(ItaScl_sdf_pscore1_for))
plot(summary(ItaScl_sdf_pscore1_for, interactions = T))
plot(summary(ItaScl_sdf_pscore1_for, interactions = T, un = F))

#order
ItaScl_sdf_pscore1_ord1_for <- matchit(formula_for_matchit, data = For_sel_ecor$ItaScl_sdf, method = 'nearest',
                                      distance = 'glm', m.order = 'closest')

summary(ItaScl_sdf_pscore1_ord1_for, un = F, interactions = T)
plot(ItaScl_sdf_pscore1_ord1_for, type = 'jitter', interactive = F)
plot(ItaScl_sdf_pscore1_ord1_for, type = 'density', interactive = F)
plot(summary(ItaScl_sdf_pscore1_ord1_for, un = F))
plot(summary(ItaScl_sdf_pscore1_ord1_for, interactions = T, un = F))

#using caliper on all variables and prop score
ItaScl_sdf_pscore1_ord1_cal1_for <- matchit(formula_for_matchit, data = For_sel_ecor$ItaScl_sdf, method = 'nearest',
                                          distance = 'glm', m.order = 'closest',
                                          std.caliper = TRUE, caliper = c(2, Elevation = 2, Roughness = 2),
                                          link = "linear.logit")

summary(ItaScl_sdf_pscore1_ord1_cal1_for, un = F, interactions = T) #
plot(summary(ItaScl_sdf_pscore1_ord1_cal1_for, interactions = T, un = F))

#--Mahalanobis

ItaScl_sdf_mahala1_for <- matchit(formula_for_matchit, data = For_sel_ecor$ItaScl_sdf, method = 'nearest', distance = 'mahalanobis')

summary(ItaScl_sdf_mahala1_for)
plot(ItaScl_sdf_mahala1_for, type = 'density', interactive = F)
plot(summary(ItaScl_sdf_mahala1_for, un = F))
plot(summary(ItaScl_sdf_mahala1_for, interactions = T, un = F))

#order
ItaScl_sdf_mahala1_ord1_for <- matchit(formula_for_matchit, data = For_sel_ecor$ItaScl_sdf, method = 'nearest',
                                      distance = 'mahalanobis', m.order = 'closest')

summary(ItaScl_sdf_mahala1_ord1_for, un = F, interactions = T)
plot(ItaScl_sdf_mahala1_ord1_for, type = 'density', interactive = F)
plot(summary(ItaScl_sdf_mahala1_ord1_for, un = F))
plot(summary(ItaScl_sdf_mahala1_ord1_for, interactions = T, un = F))

#using caliper on all variables
ItaScl_sdf_mahala1_ord1_cal1_for <- matchit(formula_for_matchit, data = For_sel_ecor$ItaScl_sdf, method = 'nearest',
                                          distance = 'mahalanobis', m.order = 'closest', std.caliper = TRUE,
                                          caliper = c(Elevation = 2, Roughness = 1.9))

summary(ItaScl_sdf_mahala1_ord1_cal1_for, un = F, interactions = T) #
plot(summary(ItaScl_sdf_mahala1_ord1_cal1_for, interactions = T, un = F))

#--robust Mahalanobis

ItaScl_sdf_rob_mahala1_for <- matchit(formula_for_matchit, data = For_sel_ecor$ItaScl_sdf,
                                     method = 'nearest', distance = 'robust_mahalanobis')

summary(ItaScl_sdf_rob_mahala1_for)
plot(ItaScl_sdf_rob_mahala1_for, type = 'density', interactive = F)
plot(summary(ItaScl_sdf_rob_mahala1_for, un = F))
plot(summary(ItaScl_sdf_rob_mahala1_for, interactions = T, un = F))

#order
ItaScl_sdf_rob_mahala1_ord1_for <- matchit(formula_for_matchit, data = For_sel_ecor$ItaScl_sdf, method = 'nearest',
                                          distance = 'robust_mahalanobis', m.order = 'closest')

summary(ItaScl_sdf_rob_mahala1_ord1_for, un = F, interactions = T)
plot(ItaScl_sdf_rob_mahala1_ord1_for, type = 'density', interactive = F)
plot(summary(ItaScl_sdf_rob_mahala1_ord1_for, un = F))
plot(summary(ItaScl_sdf_rob_mahala1_ord1_for, interactions = T, un = F))

#using caliper on all variables
ItaScl_sdf_rob_mahala1_ord1_cal1_for <- matchit(formula_for_matchit, data = For_sel_ecor$ItaScl_sdf, method = 'nearest',
                                              distance = 'robust_mahalanobis', m.order = 'closest', std.caliper = TRUE,
                                              caliper = c(Elevation = 1.9, Roughness = 1.9))

summary(ItaScl_sdf_rob_mahala1_ord1_cal1_for, un = F, interactions = T) #
plot(summary(ItaScl_sdf_rob_mahala1_ord1_cal1_for, interactions = T, un = F))

#------genetic matching

#using GMD without prop.score - note that distance is set to mahalanobis so that prop score is not estimated - see examples method_genetic() 
set.seed(forest_seeds[['ItaScl_sdf']])
ItaScl_sdf_genetic1_for <- matchit(formula_for_matchit, data = For_sel_ecor$ItaScl_sdf,
                                  method = 'genetic', pop.size = 100, distance = 'mahalanobis')

summary(ItaScl_sdf_genetic1_for, un = F, interactions = T)
plot(ItaScl_sdf_genetic1_for, type = 'density', interactive = F)
plot(summary(ItaScl_sdf_genetic1_for, un = F))
plot(summary(ItaScl_sdf_genetic1_for, interactions = T, un = F))

#using caliper on all variables
set.seed(forest_seeds[['ItaScl_sdf']])
ItaScl_sdf_genetic1_cal1_for <- matchit(formula_for_matchit, data = For_sel_ecor$ItaScl_sdf,
                                      method = 'genetic', pop.size = 100, distance = 'mahalanobis', std.caliper = TRUE,
                                      caliper = c(Elevation = 2, Roughness = 2))

summary(ItaScl_sdf_genetic1_cal1_for, un = F, interactions = T) #
plot(summary(ItaScl_sdf_genetic1_cal1_for, interactions = T, un = F))

#--check matching performance

#all methods with caliper
ItaScl_for_perf <- do.call(rbind, lapply(list(PScore = ItaScl_sdf_pscore1_ord1_cal1_for,
                                             Mah = ItaScl_sdf_mahala1_ord1_cal1_for,
                                             RMah = ItaScl_sdf_rob_mahala1_ord1_cal1_for,
                                             Genetic = ItaScl_sdf_genetic1_cal1_for), check_match_performance))

ItaScl_for_perf #Genetic

# ------ 7. Pannonian_mixed_forests - GENETIC ------


#balanced sample size between periods - don't test ratio = 2

table(For_sel_ecor$Pan_mf$Period)
table(For_sel_ecor$Pan_mf$Period_bin)

#------check initial imbalance

Pan_mf_init_for <- matchit(formula_for_matchit, data = For_sel_ecor$Pan_mf, method = NULL, distance = 'glm')

summary(Pan_mf_init_for)
plot(summary(Pan_mf_init_for))
plot(Pan_mf_init_for, type = 'density')

#------nearest neighbor

#--propensity score

#logit
Pan_mf_pscore1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Pan_mf, method = 'nearest', distance = 'glm')

summary(Pan_mf_pscore1_for, un = FALSE) #this prevents comparison pre-matching to be printed
summary(Pan_mf_pscore1_for, un = FALSE, interactions = T)
plot(Pan_mf_pscore1_for, type = 'jitter', interactive = F)
plot(Pan_mf_pscore1_for, type = 'density', interactive = F)
plot(summary(Pan_mf_pscore1_for))
plot(summary(Pan_mf_pscore1_for, interactions = T))
plot(summary(Pan_mf_pscore1_for, interactions = T, un = F))

#order
Pan_mf_pscore1_ord1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Pan_mf, method = 'nearest',
                                       distance = 'glm', m.order = 'closest')

summary(Pan_mf_pscore1_ord1_for, un = F, interactions = T)
plot(Pan_mf_pscore1_ord1_for, type = 'jitter', interactive = F)
plot(Pan_mf_pscore1_ord1_for, type = 'density', interactive = F)
plot(summary(Pan_mf_pscore1_ord1_for, un = F))
plot(summary(Pan_mf_pscore1_ord1_for, interactions = T, un = F))


#--Mahalanobis

Pan_mf_mahala1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Pan_mf, method = 'nearest', distance = 'mahalanobis')

summary(Pan_mf_mahala1_for)
summary(Pan_mf_mahala1_for, interactions = T, un = F)
plot(Pan_mf_mahala1_for, type = 'density', interactive = F)
plot(summary(Pan_mf_mahala1_for, un = F))
plot(summary(Pan_mf_mahala1_for, interactions = T, un = F))

#order
Pan_mf_mahala1_ord1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Pan_mf, method = 'nearest',
                                       distance = 'mahalanobis', m.order = 'closest')

summary(Pan_mf_mahala1_ord1_for, un = F, interactions = T)
plot(Pan_mf_mahala1_ord1_for, type = 'density', interactive = F)
plot(summary(Pan_mf_mahala1_ord1_for, un = F))
plot(summary(Pan_mf_mahala1_ord1_for, interactions = T, un = F))

#--robust Mahalanobis

Pan_mf_rob_mahala1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Pan_mf,
                                      method = 'nearest', distance = 'robust_mahalanobis')

summary(Pan_mf_rob_mahala1_for, interactions = T, un = F)
plot(Pan_mf_rob_mahala1_for, type = 'density', interactive = F)
plot(summary(Pan_mf_rob_mahala1_for, un = F))
plot(summary(Pan_mf_rob_mahala1_for, interactions = T, un = F))

#order
Pan_mf_rob_mahala1_ord1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Pan_mf, method = 'nearest',
                                           distance = 'robust_mahalanobis', m.order = 'closest')

summary(Pan_mf_rob_mahala1_ord1_for, un = F, interactions = T)
plot(Pan_mf_rob_mahala1_ord1_for, type = 'density', interactive = F)
plot(summary(Pan_mf_rob_mahala1_ord1_for, un = F))
plot(summary(Pan_mf_rob_mahala1_ord1_for, interactions = T, un = F))


#------genetic matching

#using GMD without prop.score - note that distance is set to mahalanobis so that prop score is not estimated - see examples method_genetic() 
set.seed(forest_seeds[['Pan_mf']])
Pan_mf_genetic1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Pan_mf,
                                   method = 'genetic', pop.size = 100, distance = 'mahalanobis')

summary(Pan_mf_genetic1_for, un = F, interactions = T)
plot(Pan_mf_genetic1_for, type = 'density', interactive = F)
plot(summary(Pan_mf_genetic1_for, un = F))
plot(summary(Pan_mf_genetic1_for, interactions = T, un = F))

#--check matching performance

#compare all methods
Pan_for_perf <- do.call(rbind, lapply(list(PScore = Pan_mf_pscore1_ord1_for,
                                           Mah = Pan_mf_mahala1_ord1_for,
                                           RMah = Pan_mf_rob_mahala1_ord1_for,
                                           Genetic = Pan_mf_genetic1_for), check_match_performance))

Pan_for_perf #Genetic

# ------ 8. Rodope_montane_mixed_forests - LESS THAN 1K OBS MATCHED ------

#balanced sample size between periods - don't test ratio = 2

table(For_sel_ecor$RodMon_mf$Period)
table(For_sel_ecor$RodMon_mf$Period_bin)

#------check initial imbalance

RodMon_mf_init_for <- matchit(formula_for_matchit, data = For_sel_ecor$RodMon_mf, method = NULL, distance = 'glm')

summary(RodMon_mf_init_for)
plot(summary(RodMon_mf_init_for))
plot(summary(RodMon_mf_init_for, interactions = T))
plot(RodMon_mf_init_for, type = 'density')

#------nearest neighbor

#--propensity score

#logit
RodMon_mf_pscore1_for <- matchit(formula_for_matchit, data = For_sel_ecor$RodMon_mf, method = 'nearest', distance = 'glm')

summary(RodMon_mf_pscore1_for, un = F, interactions = T)
plot(summary(RodMon_mf_pscore1_for, un = F, interactions = T))

#order
RodMon_mf_pscore1_ord1_for <- matchit(formula_for_matchit, data = For_sel_ecor$RodMon_mf, method = 'nearest', distance = 'glm',
                                      m.order = 'closest')

summary(RodMon_mf_pscore1_ord1_for, un = F, interactions = T)
plot(summary(RodMon_mf_pscore1_ord1_for, un = F, interactions = T))

#caliper on all variables and distance
RodMon_mf_pscore1_ord1_cal1_for <- matchit(formula_for_matchit, data = For_sel_ecor$RodMon_mf, method = 'nearest', distance = 'glm',
                                      m.order = 'closest', std.caliper = TRUE, link = 'linear.logit',
                                      caliper = c(1.2, Elevation = 1.2, Roughness = 1.7))

summary(RodMon_mf_pscore1_ord1_cal1_for, un = F, interactions = T) #less than 1K obs matched
plot(summary(RodMon_mf_pscore1_ord1_cal1_for, un = F, interactions = T))


#--Mahalanobis

RodMon_mf_mahala1_for <- matchit(formula_for_matchit, data = For_sel_ecor$RodMon_mf, method = 'nearest', distance = 'mahalanobis')

summary(RodMon_mf_mahala1_for, un = F, interactions = T)
plot(summary(RodMon_mf_mahala1_for, un = F, interactions = T))

#order
RodMon_mf_mahala1_ord1_for <- matchit(formula_for_matchit, data = For_sel_ecor$RodMon_mf, method = 'nearest', distance = 'mahalanobis',
                                      m.order = 'closest')

summary(RodMon_mf_mahala1_ord1_for, un = F, interactions = T)
plot(summary(RodMon_mf_mahala1_ord1_for, un = F, interactions = T))

#caliper on all variables
RodMon_mf_mahala1_ord1_cal1_for <- matchit(formula_for_matchit, data = For_sel_ecor$RodMon_mf, method = 'nearest', distance = 'mahalanobis',
                                      m.order = 'closest', std.caliper = TRUE, caliper = c(Elevation = 1.1, Roughness = 1.1))

summary(RodMon_mf_mahala1_ord1_cal1_for, un = F, interactions = T) #less than 1K obs matched
plot(summary(RodMon_mf_mahala1_ord1_cal1_for, un = F, interactions = T))


#--robust Mahalanobis

RodMon_mf_rob_mahala1_for <- matchit(formula_for_matchit, data = For_sel_ecor$RodMon_mf, method = 'nearest', distance = 'robust_mahalanobis')

summary(RodMon_mf_rob_mahala1_for, un = F, interactions = T)
plot(summary(RodMon_mf_rob_mahala1_for, un = F, interactions = T))

#order
RodMon_mf_rob_mahala1_ord1_for <- matchit(formula_for_matchit, data = For_sel_ecor$RodMon_mf, method = 'nearest', distance = 'robust_mahalanobis',
                                          m.order = 'closest')

summary(RodMon_mf_rob_mahala1_ord1_for, un = F, interactions = T)
plot(summary(RodMon_mf_rob_mahala1_ord1_for, un = F, interactions = T))

#caliper on all variables
RodMon_mf_rob_mahala1_ord1_cal1_for <- matchit(formula_for_matchit, data = For_sel_ecor$RodMon_mf, method = 'nearest', distance = 'robust_mahalanobis',
                                          m.order = 'closest', std.caliper = TRUE, caliper = c(Elevation = 1.1, Roughness = 1.1))

summary(RodMon_mf_rob_mahala1_ord1_cal1_for, un = F, interactions = T) #less than 1K obs matched
plot(summary(RodMon_mf_rob_mahala1_ord1_cal1_for, un = F, interactions = T))

#------genetic matching

#using GMD without prop.score - note that distance is set to mahalanobis so that prop score is not estimated - see examples method_genetic() 
set.seed(forest_seeds[['RodMon_mf']])
RodMon_mf_genetic1_for <- matchit(formula_for_matchit, data = For_sel_ecor$RodMon_mf,
                                   method = 'genetic', pop.size = 100, distance = 'mahalanobis')

summary(RodMon_mf_genetic1_for, un = F, interactions = T)
plot(summary(RodMon_mf_genetic1_for, un = F, interactions = T))

#caliper on Elevation
#roughness scored SMD > 0.1 when Elevation = 1.8, so a caliper for it was included from the subsequent run
set.seed(forest_seeds[['RodMon_mf']])
RodMon_mf_genetic1_cal1_for <- matchit(formula_for_matchit, data = For_sel_ecor$RodMon_mf,
                                  method = 'genetic', pop.size = 100, distance = 'mahalanobis',
                                  std.caliper = TRUE, caliper = c(Elevation = 0.4, Roughness = 0.8))

summary(RodMon_mf_genetic1_cal1_for, un = F, interactions = T) #less than 1K obs matched
plot(summary(RodMon_mf_genetic1_cal1_for, un = F, interactions = T))

#--check matching performance

#NO METHOD ALLOWS HAVING AT LEAST 1K OBSERVATIONS PER PERIOD

# ------ 9. Sarmatic_mixed_forests - Mahalanobis ------

table(For_sel_ecor$Sar_mf$Period)
table(For_sel_ecor$Sar_mf$Period_bin)

#------check initial imbalance

Sar_mf_init_for <- matchit(formula_for_matchit, data = For_sel_ecor$Sar_mf, method = NULL, distance = 'glm')

summary(Sar_mf_init_for, un = F, interactions = T)
plot(summary(Sar_mf_init_for))
plot(summary(Sar_mf_init_for, interactions = T))
plot(Sar_mf_init_for, type = 'density')

#------nearest neighbor

#--propensity score

#logit
Sar_mf_pscore1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Sar_mf, method = 'nearest', distance = 'glm')

summary(Sar_mf_pscore1_for, un = F, interactions = T)
plot(summary(Sar_mf_pscore1_for, un = F, interactions = T))

#order + ratio
Sar_mf_pscore1_ord1_ratio1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Sar_mf, method = 'nearest', distance = 'glm',
                                          m.order = 'closest', ratio = 2)

summary(Sar_mf_pscore1_ord1_ratio1_for, un = F, interactions = T)
plot(summary(Sar_mf_pscore1_ord1_ratio1_for, un = F, interactions = T))

#caliper on Roughness for Var Ratio
Sar_mf_pscore1_ord1_ratio1_cal1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Sar_mf, method = 'nearest', distance = 'glm',
                                          m.order = 'closest', ratio = 2, std.caliper = TRUE, caliper = c(Roughness = 2))

summary(Sar_mf_pscore1_ord1_ratio1_cal1_for, un = F, interactions = T)
plot(summary(Sar_mf_pscore1_ord1_ratio1_cal1_for, un = F, interactions = T))

#--Mahalanobis

Sar_mf_mahala1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Sar_mf, method = 'nearest', distance = 'mahalanobis')

summary(Sar_mf_mahala1_for, un = F, interactions = T)
plot(summary(Sar_mf_mahala1_for, un = F, interactions = T))

#order + ratio
Sar_mf_mahala1_ord1_ratio1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Sar_mf, method = 'nearest', distance = 'mahalanobis',
                                          m.order = 'closest', ratio = 2)

summary(Sar_mf_mahala1_ord1_ratio1_for, un = F, interactions = T)
plot(summary(Sar_mf_mahala1_ord1_ratio1_for, un = F, interactions = T))

#caliper on roughness for Var Ratio
Sar_mf_mahala1_ord1_ratio1_cal1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Sar_mf, method = 'nearest', distance = 'mahalanobis',
                                          m.order = 'closest', ratio = 2, std.caliper = TRUE, caliper = c(Roughness = 2))

summary(Sar_mf_mahala1_ord1_ratio1_cal1_for, un = F, interactions = T)
plot(summary(Sar_mf_mahala1_ord1_ratio1_cal1_for, un = F, interactions = T))

#--robust Mahalanobis

Sar_mf_rob_mahala1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Sar_mf, method = 'nearest', distance = 'robust_mahalanobis')

summary(Sar_mf_rob_mahala1_for, un = F, interactions = T)
plot(summary(Sar_mf_rob_mahala1_for, un = F, interactions = T))

#order + ratio
Sar_mf_rob_mahala1_ord1_ratio1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Sar_mf, method = 'nearest', distance = 'robust_mahalanobis',
                                              m.order = 'closest', ratio = 2)

summary(Sar_mf_rob_mahala1_ord1_ratio1_for, un = F, interactions = T)
plot(summary(Sar_mf_rob_mahala1_ord1_ratio1_for, un = F, interactions = T))

#caliper on roughness for Var Ratio
Sar_mf_rob_mahala1_ord1_ratio1_cal1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Sar_mf, method = 'nearest', distance = 'robust_mahalanobis',
                                              m.order = 'closest', ratio = 2, std.caliper = TRUE, caliper = c(Roughness = 2))

summary(Sar_mf_rob_mahala1_ord1_ratio1_cal1_for, un = F, interactions = T)
plot(summary(Sar_mf_rob_mahala1_ord1_ratio1_cal1_for, un = F, interactions = T))

#------genetic matching

#using GMD without prop.score - note that distance is set to mahalanobis so that prop score is not estimated - see examples method_genetic() 
set.seed(forest_seeds[['Sar_mf']])
Sar_mf_genetic1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Sar_mf,
                               method = 'genetic', pop.size = 100, distance = 'mahalanobis')

summary(Sar_mf_genetic1_for, un = F, interactions = T)
plot(summary(Sar_mf_genetic1_for, un = F, interactions = T))

#ratio
set.seed(forest_seeds[['Sar_mf']])
Sar_mf_genetic1_ratio1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Sar_mf,
                               method = 'genetic', pop.size = 100, distance = 'mahalanobis', ratio = 2)

summary(Sar_mf_genetic1_ratio1_for, un = F, interactions = T)
plot(summary(Sar_mf_genetic1_ratio1_for, un = F, interactions = T))

#caliper on roughness for Var Ratio
set.seed(forest_seeds[['Sar_mf']])
Sar_mf_genetic1_ratio1_cal1_for <- matchit(formula_for_matchit, data = For_sel_ecor$Sar_mf,
                                      method = 'genetic', pop.size = 100, distance = 'mahalanobis', ratio = 2,
                                      std.caliper = TRUE, caliper = c(Roughness = 2))

summary(Sar_mf_genetic1_ratio1_cal1_for, un = F, interactions = T)
plot(summary(Sar_mf_genetic1_ratio1_cal1_for, un = F, interactions = T))

#--check matching performance

Sar_for_perf <- do.call(rbind, lapply(list(PScore = Sar_mf_pscore1_ord1_ratio1_cal1_for,
                                           Mah = Sar_mf_mahala1_ord1_ratio1_cal1_for,
                                           RMah = Sar_mf_rob_mahala1_ord1_ratio1_cal1_for,
                                           Genetic = Sar_mf_genetic1_ratio1_cal1_for), check_match_performance))

Sar_for_perf #Mahalanobis (notice that all methods provide the same sample size)


# ------ 10. Tyrrhenian_Adriatic_sclerophyllous_and_mixed_forests - PSCORE ------

#balanced sample size between periods - don't test ratio = 2

table(For_sel_ecor$TyrAdr_smf$Period)
table(For_sel_ecor$TyrAdr_smf$Period_bin)

#------check initial imbalance

TyrAdr_smf_init_for <- matchit(formula_for_matchit, data = For_sel_ecor$TyrAdr_smf, method = NULL, distance = 'glm')

summary(TyrAdr_smf_init_for)
plot(summary(TyrAdr_smf_init_for))
plot(TyrAdr_smf_init_for, type = 'density')

#------nearest neighbor

#--propensity score

#logit
TyrAdr_smf_pscore1_for <- matchit(formula_for_matchit, data = For_sel_ecor$TyrAdr_smf, method = 'nearest', distance = 'glm')

summary(TyrAdr_smf_pscore1_for, un = FALSE) #this prevents comparison pre-matching to be printed
summary(TyrAdr_smf_pscore1_for, un = FALSE, interactions = T)
plot(TyrAdr_smf_pscore1_for, type = 'jitter', interactive = F)
plot(TyrAdr_smf_pscore1_for, type = 'density', interactive = F)
plot(summary(TyrAdr_smf_pscore1_for))
plot(summary(TyrAdr_smf_pscore1_for, interactions = T))
plot(summary(TyrAdr_smf_pscore1_for, interactions = T, un = F))

#order
TyrAdr_smf_pscore1_ord1_for <- matchit(formula_for_matchit, data = For_sel_ecor$TyrAdr_smf, method = 'nearest',
                                      distance = 'glm', m.order = 'closest')

summary(TyrAdr_smf_pscore1_ord1_for, un = F, interactions = T)
plot(TyrAdr_smf_pscore1_ord1_for, type = 'jitter', interactive = F)
plot(TyrAdr_smf_pscore1_ord1_for, type = 'density', interactive = F)
plot(summary(TyrAdr_smf_pscore1_ord1_for, un = F))
plot(summary(TyrAdr_smf_pscore1_ord1_for, interactions = T, un = F))

#using caliper on roughness (for SMD and Var Ratio - see var ratio of roughness^2) and prop score
TyrAdr_smf_pscore1_ord1_cal1_for <- matchit(formula_for_matchit, data = For_sel_ecor$TyrAdr_smf, method = 'nearest',
                                            distance = 'glm', m.order = 'closest',
                                            std.caliper = TRUE, link = "linear.logit", caliper = c(2, Roughness = 2))

summary(TyrAdr_smf_pscore1_ord1_cal1_for, un = F, interactions = T) #
plot(summary(TyrAdr_smf_pscore1_ord1_cal1_for, interactions = T, un = F))

#--Mahalanobis

TyrAdr_smf_mahala1_for <- matchit(formula_for_matchit, data = For_sel_ecor$TyrAdr_smf, method = 'nearest', distance = 'mahalanobis')

summary(TyrAdr_smf_mahala1_for)
plot(TyrAdr_smf_mahala1_for, type = 'density', interactive = F)
plot(summary(TyrAdr_smf_mahala1_for, un = F))
plot(summary(TyrAdr_smf_mahala1_for, interactions = T, un = F))

#order
TyrAdr_smf_mahala1_ord1_for <- matchit(formula_for_matchit, data = For_sel_ecor$TyrAdr_smf, method = 'nearest',
                                      distance = 'mahalanobis', m.order = 'closest')

summary(TyrAdr_smf_mahala1_ord1_for, un = F, interactions = T)
plot(TyrAdr_smf_mahala1_ord1_for, type = 'density', interactive = F)
plot(summary(TyrAdr_smf_mahala1_ord1_for, un = F))
plot(summary(TyrAdr_smf_mahala1_ord1_for, interactions = T, un = F))

#using caliper on roughness
TyrAdr_smf_mahala1_ord1_cal1_for <- matchit(formula_for_matchit, data = For_sel_ecor$TyrAdr_smf, method = 'nearest',
                                            distance = 'mahalanobis', m.order = 'closest', std.caliper = TRUE,
                                            caliper = c(Roughness = 2))

summary(TyrAdr_smf_mahala1_ord1_cal1_for, un = F, interactions = T) #
plot(summary(TyrAdr_smf_mahala1_ord1_cal1_for, interactions = T, un = F))

#--robust Mahalanobis

TyrAdr_smf_rob_mahala1_for <- matchit(formula_for_matchit, data = For_sel_ecor$TyrAdr_smf,
                                     method = 'nearest', distance = 'robust_mahalanobis')

summary(TyrAdr_smf_rob_mahala1_for)
plot(TyrAdr_smf_rob_mahala1_for, type = 'density', interactive = F)
plot(summary(TyrAdr_smf_rob_mahala1_for, un = F))
plot(summary(TyrAdr_smf_rob_mahala1_for, interactions = T, un = F))

#order
TyrAdr_smf_rob_mahala1_ord1_for <- matchit(formula_for_matchit, data = For_sel_ecor$TyrAdr_smf, method = 'nearest',
                                          distance = 'robust_mahalanobis', m.order = 'closest')

summary(TyrAdr_smf_rob_mahala1_ord1_for, un = F, interactions = T)
plot(TyrAdr_smf_rob_mahala1_ord1_for, type = 'density', interactive = F)
plot(summary(TyrAdr_smf_rob_mahala1_ord1_for, un = F))
plot(summary(TyrAdr_smf_rob_mahala1_ord1_for, interactions = T, un = F))

#using caliper on roughness
TyrAdr_smf_rob_mahala1_ord1_cal1_for <- matchit(formula_for_matchit, data = For_sel_ecor$TyrAdr_smf, method = 'nearest',
                                                distance = 'robust_mahalanobis', m.order = 'closest', std.caliper = TRUE,
                                                caliper = c(Roughness = 2))

summary(TyrAdr_smf_rob_mahala1_ord1_cal1_for, un = F, interactions = T) #
plot(summary(TyrAdr_smf_rob_mahala1_ord1_cal1_for, interactions = T, un = F))

#------genetic matching

#using GMD without prop.score - note that distance is set to mahalanobis so that prop score is not estimated - see examples method_genetic() 
set.seed(forest_seeds[['TyrAdr_smf']])
TyrAdr_smf_genetic1_for <- matchit(formula_for_matchit, data = For_sel_ecor$TyrAdr_smf,
                                  method = 'genetic', pop.size = 100, distance = 'mahalanobis')

summary(TyrAdr_smf_genetic1_for, interactions = T, un = F)
plot(TyrAdr_smf_genetic1_for, type = 'density', interactive = F)
plot(summary(TyrAdr_smf_genetic1_for, un = F))
plot(summary(TyrAdr_smf_genetic1_for, interactions = T, un = F))

#using caliper on roughness
set.seed(forest_seeds[['TyrAdr_smf']])
TyrAdr_smf_genetic1_cal1_for <- matchit(formula_for_matchit, data = For_sel_ecor$TyrAdr_smf,
                                        method = 'genetic', pop.size = 100, distance = 'mahalanobis', std.caliper = TRUE,
                                        caliper = c(Roughness = 2))

summary(TyrAdr_smf_genetic1_cal1_for, un = F, interactions = T) #
plot(summary(TyrAdr_smf_genetic1_cal1_for, interactions = T, un = F))

#--check matching performance

#all methods with caliper
TyrAdr_for_perf <- do.call(rbind, lapply(list(PScore = TyrAdr_smf_pscore1_ord1_cal1_for,
                                              Mah = TyrAdr_smf_mahala1_ord1_cal1_for,
                                              RMah = TyrAdr_smf_rob_mahala1_ord1_cal1_for,
                                              Genetic = TyrAdr_smf_genetic1_cal1_for), check_match_performance))

TyrAdr_for_perf #PScore, Mah and RMah provide very similar performances and sample sizes - I am choosing PScore only because it provides largest sample size

# ------ 11. Western_European_broadleaf_forests - Mahalanobis ------

#balanced sample size between periods - don't test ratio = 2

table(For_sel_ecor$WesEu_bf$Period)
table(For_sel_ecor$WesEu_bf$Period_bin)

#------check initial imbalance

WesEu_bf_init_for <- matchit(formula_for_matchit, data = For_sel_ecor$WesEu_bf, method = NULL, distance = 'glm')

summary(WesEu_bf_init_for)
plot(summary(WesEu_bf_init_for))
plot(WesEu_bf_init_for, type = 'density')

#------nearest neighbor

#--propensity score

#logit
WesEu_bf_pscore1_for <- matchit(formula_for_matchit, data = For_sel_ecor$WesEu_bf, method = 'nearest', distance = 'glm')

summary(WesEu_bf_pscore1_for, un = FALSE) #this prevents comparison pre-matching to be printed
summary(WesEu_bf_pscore1_for, un = FALSE, interactions = T)
plot(WesEu_bf_pscore1_for, type = 'jitter', interactive = F)
plot(WesEu_bf_pscore1_for, type = 'density', interactive = F)
plot(summary(WesEu_bf_pscore1_for))
plot(summary(WesEu_bf_pscore1_for, interactions = T))
plot(summary(WesEu_bf_pscore1_for, interactions = T, un = F))

#order
WesEu_bf_pscore1_ord1_for <- matchit(formula_for_matchit, data = For_sel_ecor$WesEu_bf, method = 'nearest',
                                       distance = 'glm', m.order = 'closest')

summary(WesEu_bf_pscore1_ord1_for, un = F, interactions = T)
plot(WesEu_bf_pscore1_ord1_for, type = 'jitter', interactive = F)
plot(WesEu_bf_pscore1_ord1_for, type = 'density', interactive = F)
plot(summary(WesEu_bf_pscore1_ord1_for, un = F))
plot(summary(WesEu_bf_pscore1_ord1_for, interactions = T, un = F))

#--Mahalanobis

WesEu_bf_mahala1_for <- matchit(formula_for_matchit, data = For_sel_ecor$WesEu_bf, method = 'nearest', distance = 'mahalanobis')

summary(WesEu_bf_mahala1_for)
plot(WesEu_bf_mahala1_for, type = 'density', interactive = F)
plot(summary(WesEu_bf_mahala1_for, un = F))
plot(summary(WesEu_bf_mahala1_for, interactions = T, un = F))

#order
WesEu_bf_mahala1_ord1_for <- matchit(formula_for_matchit, data = For_sel_ecor$WesEu_bf, method = 'nearest',
                                       distance = 'mahalanobis', m.order = 'closest')

summary(WesEu_bf_mahala1_ord1_for, un = F, interactions = T)
plot(WesEu_bf_mahala1_ord1_for, type = 'density', interactive = F)
plot(summary(WesEu_bf_mahala1_ord1_for, un = F))
plot(summary(WesEu_bf_mahala1_ord1_for, interactions = T, un = F))

#--robust Mahalanobis

WesEu_bf_rob_mahala1_for <- matchit(formula_for_matchit, data = For_sel_ecor$WesEu_bf,
                                      method = 'nearest', distance = 'robust_mahalanobis')

summary(WesEu_bf_rob_mahala1_for)
plot(WesEu_bf_rob_mahala1_for, type = 'density', interactive = F)
plot(summary(WesEu_bf_rob_mahala1_for, un = F))
plot(summary(WesEu_bf_rob_mahala1_for, interactions = T, un = F))

#order
WesEu_bf_rob_mahala1_ord1_for <- matchit(formula_for_matchit, data = For_sel_ecor$WesEu_bf, method = 'nearest',
                                           distance = 'robust_mahalanobis', m.order = 'closest')

summary(WesEu_bf_rob_mahala1_ord1_for, un = F, interactions = T)
plot(WesEu_bf_rob_mahala1_ord1_for, type = 'density', interactive = F)
plot(summary(WesEu_bf_rob_mahala1_ord1_for, un = F))
plot(summary(WesEu_bf_rob_mahala1_ord1_for, interactions = T, un = F))

#------genetic matching

#using GMD without prop.score - note that distance is set to mahalanobis so that prop score is not estimated - see examples method_genetic() 
set.seed(forest_seeds[['WesEu_bf']])
WesEu_bf_genetic1_for <- matchit(formula_for_matchit, data = For_sel_ecor$WesEu_bf,
                                   method = 'genetic', pop.size = 100, distance = 'mahalanobis')

summary(WesEu_bf_genetic1_for, interactions = T, un = F)
plot(WesEu_bf_genetic1_for, type = 'density', interactive = F)
plot(summary(WesEu_bf_genetic1_for, un = F))
plot(summary(WesEu_bf_genetic1_for, interactions = T, un = F))

#--check matching performance

#
WesEu_for_perf <- do.call(rbind, lapply(list(PScore = WesEu_bf_pscore1_ord1_for,
                                              Mah = WesEu_bf_mahala1_ord1_for,
                                              RMah = WesEu_bf_rob_mahala1_ord1_for,
                                              Genetic = WesEu_bf_genetic1_for), check_match_performance))

WesEu_for_perf #Mah, which anyway has nearly the same performance as Genetic in terms of Avg_smd


# ----
# ----

# ------ End of stat matching for forests ------

#----extract matched datasets and prepare them for GDMs

#Alps_conifer_and_mixed_forests: Alps_cmf_mahala1_ord1_ratio1_for
#Carpathian_montane_forests: Carp_mf_mahala1_ord1_for
#Central_European_mixed_forests: CenEu_mf_pscore1_ord1_cal1_for
#Dinaric_Mountains_mixed_forests: DinMon_mf_pscore1_ord1_for
#European_Atlantic_mixed_forests: EuAtl_mf_genetic1_ratio1_cal1_for
#Italian_sclerophyllous_and_semi_deciduous_forests: ItaScl_sdf_genetic1_cal1_for
#Pannonian_mixed_forests: Pan_mf_genetic1_for
#Sarmatic_mixed_forests: Sar_mf_mahala1_ord1_ratio1_cal1_for
#Tyrrhenian_Adriatic_sclerophyllous_and_mixed_forests: TyrAdr_smf_pscore1_ord1_cal1_for
#Western_European_broadleaf_forests: WesEu_bf_mahala1_ord1_for


Matched_datasets_forest <- list(Alps_cmf = Alps_cmf_mahala1_ord1_ratio1_for,
                                Carp_mf = Carp_mf_mahala1_ord1_for,
                                CenEu_mf = CenEu_mf_pscore1_ord1_cal1_for,
                                DinMon_mf = DinMon_mf_pscore1_ord1_for,
                                EuAtl_mf = EuAtl_mf_genetic1_ratio1_cal1_for,
                                ItaScl_sdf = ItaScl_sdf_genetic1_cal1_for,
                                Pan_mf = Pan_mf_genetic1_for,
                                Sar_mf = Sar_mf_mahala1_ord1_ratio1_cal1_for,
                                TyrAdr_smf = TyrAdr_smf_pscore1_ord1_cal1_for,
                                WesEu_bf = WesEu_bf_mahala1_ord1_for)


Matched_datasets_forest <- lapply(Matched_datasets_forest, function(mobj) {
  
  #extract matched data - drop 'matchdata' class because this obj type is not accepted by gdm package
  dtf <- as.data.frame(MatchIt::match_data(mobj))
  
  #check weights are all 1
  if(!all(dtf[['weights']] == 1)) stop('Not all weights are 1')
  
  #drop weights, subclass and distance columns
  dtf <- dtf[setdiff(colnames(dtf), c('distance', 'weights', 'subclass'))]
  
  #split data frame in period 1 and 2
  dtf_pr1 <- dtf[which(dtf[['Period']] == 'period1'), ]
  
  dtf_pr2 <- dtf[which(dtf[['Period']] == 'period2'), ]
  
  #res
  res <- list(Period1 = dtf_pr1, Period2 = dtf_pr2)
  
  return(res)
  
})


#check all datasets have min sample size (1k observations per period)
all(sapply(Matched_datasets_forest, function(eco) all(sapply(eco, function(prd) nrow(prd) >= 1000L)))) #TRUE


#save Matched_datasets_forest to run GDM in another R project
save(Matched_datasets_forest, file = 'tmp_obj/Matched_dt_forest.RData')

#save elements in Matched_datasets_forest separately

#names(Matched_datasets_forest)

for(nm in names(Matched_datasets_forest)) {
  
  tmp_to_save <- Matched_datasets_forest[[nm]]
  
  save(tmp_to_save, file = paste0("tmp_obj/Separate_matched_dt_forest/", nm, "_for.RData"))
  
}

rm(tmp_to_save, nm)

#-------------------------------------------------check again proportion of lev-2 EUNIS habitat types between prd1 and prd2

#the idea is to check if the proportion of lev-2 EUNIS habitat types within each ecoregion is still highly correlated between periods
#this was already tested before matching period-specific samples in the EVA_in_ecoregions script

#--grasslands

anyNA(Grass_meta$ESy_plus_LLM_lev_two) #FALSE

freq_lev2_hab_grass <- do.call(rbind, lapply(names(Matched_datasets_grass), function(eco_nm) {
  
  #get list for eco_nm
  eco_list <- Matched_datasets_grass[[eco_nm]]
  
  #loop over periods
  res_prd <- do.call(rbind, lapply(names(eco_list), function(prd_nm) {
    
    #get period-specific dataset
    prd <- eco_list[[prd_nm]]
    
    #select only some of the cols
    prd <- prd[c('PlotID')]
    
    #add ESy_plus_LLM_lev_two column to prd
    prd <- dplyr::left_join(prd, Grass_meta[c('PlotID', 'ESy_plus_LLM_lev_two')], by = 'PlotID')
    
    #count lev-2 hab types
    prd_tb <- as.data.frame(table(prd[['ESy_plus_LLM_lev_two']]))
    
    #coerce Var1 to chr
    prd_tb$Var1 <- as.character(prd_tb$Var1)
    
    #compute proportions
    prd_tb$Freq <- prd_tb$Freq/sum(prd_tb$Freq)
    
    #add prd column
    prd_tb$Period <- prd_nm
    
    return(prd_tb)
    
    }))
  
  #add eco_nm
  res_prd$ECO_NAME <- eco_nm
  
  #return res
  return(res_prd)
  
  }))

#updated comparison of proportions between periods
upd_prop_prd1_2_grass <- ggplot(freq_lev2_hab_grass, aes(x = Var1, y = Freq, fill = Period)) +
  geom_col(position = position_dodge(width = .5)) +
  facet_wrap(~ ECO_NAME) +
  theme_pubr()


cor_lev2_hab_grass <- do.call(rbind, lapply(unique(freq_lev2_hab_grass$ECO_NAME), function(eco_nm) {
  
  #eco dt
  eco_dtf <- freq_lev2_hab_grass[freq_lev2_hab_grass$ECO_NAME == eco_nm, ]
  #hab in prd1
  hab_prd1 <- eco_dtf[eco_dtf$Period == 'Period1', 'Var1']
  #hab in prd2
  hab_prd2 <- eco_dtf[eco_dtf$Period == 'Period2', 'Var1']
  
  #check which hab type is missing and where
  prd1_not_in_prd2 <- setdiff(hab_prd1, hab_prd2)
  prd2_not_in_prd1 <- setdiff(hab_prd2, hab_prd1)
  
  #get freqs
  freq_prd1 <- eco_dtf[eco_dtf$Period == 'Period1', 'Freq']
  #add 0 to missing
  freq_prd1 <- c(setNames(freq_prd1, nm = hab_prd1), setNames(rep(0, length(prd2_not_in_prd1)), nm = prd2_not_in_prd1))
  #same for prd2
  freq_prd2 <- eco_dtf[eco_dtf$Period == 'Period2', 'Freq']
  #add 0 to missing
  freq_prd2 <- c(setNames(freq_prd2, nm = hab_prd2), setNames(rep(0, length(prd1_not_in_prd2)), nm = prd1_not_in_prd2))
  #check if vectors have same names
  if(!(all(names(freq_prd1) %in% names(freq_prd2)) && all(names(freq_prd2) %in% names(freq_prd1)))) stop('Hab names do not match')
  #order freq_prd2 so that it matches names in freq_prd1
  freq_prd2 <- freq_prd2[names(freq_prd1)]
  if(!identical(names(freq_prd1), names(freq_prd2))) stop('Hab names are not identical')
  #result
  res <- data.frame(Frq_prd1 = unname(freq_prd1), Frq_prd2 = unname(freq_prd2), Hab_type = names(freq_prd1), ECO_NAME = eco_nm)
  #return result
  return(res)
  
  }))

round(with(cor_lev2_hab_grass, cor(Frq_prd1, Frq_prd2)), digits = 2) #0.93

#correlation among hab proportions between periods
cor_prd1_2_grass <- ggplot(cor_lev2_hab_grass, aes(x = Frq_prd1, y = Frq_prd2, col = Hab_type)) +
  geom_point(size = 2) +
  geom_abline(intercept = 0, slope = 1, col = 'black') +
  facet_wrap(~ ECO_NAME) +
  xlab('Period1') + ylab('Period2') +
  theme_pubr()


#--forests

anyNA(Forest_meta$ESy_plus_LLM_lev_two) #FALSE

freq_lev2_hab_for <- do.call(rbind, lapply(names(Matched_datasets_forest), function(eco_nm) {
  
  #get list for eco_nm
  eco_list <- Matched_datasets_forest[[eco_nm]]
  
  #loop over periods
  res_prd <- do.call(rbind, lapply(names(eco_list), function(prd_nm) {
    
    #get period-specific dataset
    prd <- eco_list[[prd_nm]]
    
    #select only some of the cols
    prd <- prd[c('PlotID')]
    
    #add ESy_plus_LLM_lev_two column to prd
    prd <- dplyr::left_join(prd, Forest_meta[c('PlotID', 'ESy_plus_LLM_lev_two')], by = 'PlotID')
    
    #count lev-2 hab types
    prd_tb <- as.data.frame(table(prd[['ESy_plus_LLM_lev_two']]))
    
    #coerce Var1 to chr
    prd_tb$Var1 <- as.character(prd_tb$Var1)
    
    #compute proportions
    prd_tb$Freq <- prd_tb$Freq/sum(prd_tb$Freq)
    
    #add prd column
    prd_tb$Period <- prd_nm
    
    return(prd_tb)
    
  }))
  
  #add eco_nm
  res_prd$ECO_NAME <- eco_nm
  
  #return res
  return(res_prd)
  
}))

#updated comparison of proportions between periods
upd_prop_prd1_2_for <- ggplot(freq_lev2_hab_for, aes(x = Var1, y = Freq, fill = Period)) +
  geom_col(position = position_dodge(width = .5)) +
  facet_wrap(~ ECO_NAME) +
  theme_pubr()

cor_lev2_hab_for <- do.call(rbind, lapply(unique(freq_lev2_hab_for$ECO_NAME), function(eco_nm) {
  
  #eco dt
  eco_dtf <- freq_lev2_hab_for[freq_lev2_hab_for$ECO_NAME == eco_nm, ]
  #hab in prd1
  hab_prd1 <- eco_dtf[eco_dtf$Period == 'Period1', 'Var1']
  #hab in prd2
  hab_prd2 <- eco_dtf[eco_dtf$Period == 'Period2', 'Var1']
  
  #check which hab type is missing and where
  prd1_not_in_prd2 <- setdiff(hab_prd1, hab_prd2)
  prd2_not_in_prd1 <- setdiff(hab_prd2, hab_prd1)
  
  #get freqs
  freq_prd1 <- eco_dtf[eco_dtf$Period == 'Period1', 'Freq']
  #add 0 to missing
  freq_prd1 <- c(setNames(freq_prd1, nm = hab_prd1), setNames(rep(0, length(prd2_not_in_prd1)), nm = prd2_not_in_prd1))
  #same for prd2
  freq_prd2 <- eco_dtf[eco_dtf$Period == 'Period2', 'Freq']
  #add 0 to missing
  freq_prd2 <- c(setNames(freq_prd2, nm = hab_prd2), setNames(rep(0, length(prd1_not_in_prd2)), nm = prd1_not_in_prd2))
  #check if vectors have same names
  if(!(all(names(freq_prd1) %in% names(freq_prd2)) && all(names(freq_prd2) %in% names(freq_prd1)))) stop('Hab names do not match')
  #order freq_prd2 so that it matches names in freq_prd1
  freq_prd2 <- freq_prd2[names(freq_prd1)]
  if(!identical(names(freq_prd1), names(freq_prd2))) stop('Hab names are not identical')
  #result
  res <- data.frame(Frq_prd1 = unname(freq_prd1), Frq_prd2 = unname(freq_prd2), Hab_type = names(freq_prd1), ECO_NAME = eco_nm)
  #return result
  return(res)
  
}))

round(with(cor_lev2_hab_for, cor(Frq_prd1, Frq_prd2)), digits = 2) #0.97

#correlation among hab proportions between periods
cor_prd1_2_for <- ggplot(cor_lev2_hab_for, aes(x = Frq_prd1, y = Frq_prd2, col = Hab_type)) +
  geom_point(size = 2) +
  geom_abline(intercept = 0, slope = 1, col = 'black') +
  facet_wrap(~ ECO_NAME) +
  xlab('Period1') + ylab('Period2') +
  theme_pubr()


#--save ecoregions long and short names

shared_ecor_names <- intersect(grass_sel_econm, for_sel_econm)

sel_ecor_names <- c(grass_sel_econm[!grass_sel_econm %in% shared_ecor_names], for_sel_econm[!for_sel_econm %in% 'Rodope_montane_mixed_forests'])

sum(duplicated(sel_ecor_names)) #0

sel_ecor_names <- sort(sel_ecor_names)

save(sel_ecor_names, file = 'tmp_obj/Selected_ecor_names.RData')

#-------------------------------------------------create maps showing ecoregions selected for analyses

library(paletteer)

all(names(grass_sel_econm) %in% names(Matched_datasets_grass)) #TRUE
all(names(for_sel_econm[!for_sel_econm %in% "Rodope_montane_mixed_forests"]) %in% names(Matched_datasets_forest)) #TRUE

sel_ecor_analysis <- list(Grass = unname(grass_sel_econm),
                          Forest = unname(for_sel_econm[!for_sel_econm %in% "Rodope_montane_mixed_forests"]))

#drop "_" and add '-' in ecor names to match ECO_NAME in eu_ecoregions.proj
sel_ecor_analysis$Grass <- gsub(pattern = '_', replacement = ' ', x = sel_ecor_analysis$Grass)
sel_ecor_analysis$Forest <- gsub(pattern = '_', replacement = ' ', x = sel_ecor_analysis$Forest)

sel_ecor_analysis$Grass[7] <- "Italian sclerophyllous and semi-deciduous forests"
sel_ecor_analysis$Forest[c(6, 9)] <- c("Italian sclerophyllous and semi-deciduous forests", "Tyrrhenian-Adriatic sclerophyllous and mixed forests")

#create palette for ecoregions
sel_ecor_palette <- unique(unlist(sel_ecor_analysis)) 

sel_ecor_palette <- setNames(as.character(paletteer::paletteer_d("ggsci::default_igv", n = length(sel_ecor_palette))),
                             nm = sel_ecor_palette)

all(names(sel_ecor_palette) %in% eu_ecoregions.proj$ECO_NAME) #TRUE

#create bbox including all ecoregions (both grass and for)
sel_ecor_bbox <- st_bbox(obj = eu_ecoregions.proj[eu_ecoregions.proj$ECO_NAME %in% names(sel_ecor_palette), ])

#not using the palette - I am simply coloring grass in lightgreen and forests in dark green

par(mfrow = c(1, 2))

#grass
plot(st_geometry(st_crop(x = eu_ecoregions.proj, y = sel_ecor_bbox)))
plot(st_geometry(eu_ecoregions.proj[eu_ecoregions.proj$ECO_NAME %in% sel_ecor_analysis$Grass, ]),
     col = 'lightgreen', add = T)


#forest
plot(st_geometry(st_crop(x = eu_ecoregions.proj, y = sel_ecor_bbox)))
plot(st_geometry(eu_ecoregions.proj[eu_ecoregions.proj$ECO_NAME %in% sel_ecor_analysis$Forest, ]),
     col = 'darkgreen', add = T)


#----create a map showing ecoregions selected for analysis within a single plot

#subset eu_ecoregions.proj to only keep selected ecoregions

#all(union(sel_ecor_analysis$Grass, sel_ecor_analysis$Forest) %in% eu_ecoregions.proj$ECO_NAME) #T

exists('eu_ecor_sel') #F

eu_ecor_sel <- eu_ecoregions.proj[eu_ecoregions.proj$ECO_NAME %in% union(sel_ecor_analysis$Grass, sel_ecor_analysis$Forest), 'ECO_NAME']

#create a column to indicate the ecoregions that are either forest or grasslands, and that are included in analyses for both grasslands and forests

eu_ecor_sel$g_f_gANDf <- vector(mode = 'character', length = nrow(eu_ecor_sel))

#both grassland and forests
eu_ecor_sel[eu_ecor_sel$ECO_NAME %in% intersect(sel_ecor_analysis$Grass, sel_ecor_analysis$Forest), 'g_f_gANDf'] <- 'grass_and_for'
#only grasslands
eu_ecor_sel[eu_ecor_sel$ECO_NAME %in% setdiff(sel_ecor_analysis$Grass, sel_ecor_analysis$Forest), 'g_f_gANDf'] <- 'grassland'
#only forests
eu_ecor_sel[eu_ecor_sel$g_f_gANDf == '', 'g_f_gANDf'] <- 'forest'

#order g_f_gANDf levels
eu_ecor_sel$g_f_gANDf <- factor(eu_ecor_sel$g_f_gANDf, levels = c('grassland', 'forest', 'grass_and_for'))

map_of_sel_ecor <- ggplot() +
  geom_sf(data = st_crop(x = eu_ecoregions.proj[, 'ECO_NAME'], y = sel_ecor_bbox)) +
  geom_sf(data = eu_ecor_sel, aes(fill = g_f_gANDf), alpha = .8) +
  geom_sf_label(data = eu_ecor_sel, aes(label = ECO_NAME), size = 5,
                colour = 'black', alpha = .7, label.size = 0) +
  scale_fill_manual(values = c('forest' = 'darkgreen', 'grassland' = 'lightgreen', 'grass_and_for' = 'aquamarine'),
                    labels = c('forest' = 'Forest data', 'grassland' = 'Grassland data',
                               'grass_and_for' = 'Grassland and forest data')) +
  xlab(NULL) + ylab(NULL) +
  theme(legend.position = 'top', legend.text = element_text(size = 12), legend.title = element_blank())

ggsave(plot = map_of_sel_ecor, filename = 'Figures/Appendix_plot_distribution/Map_of_ecoregions.jpeg', device = 'jpeg',
       width = 28, height = 26, units = 'cm', dpi = 300)

#Old version of the plot:
#saving the image to the IAVS2026 folder for the moment
#ggsave(plot = map_of_sel_ecor, filename = 'C:/MOTIVATE/Talks_and_presentations/IAVS_2026/Map_of_ecoregions.jpeg', device = 'jpeg',
#       width = 28, height = 26, units = 'cm', dpi = 300)


#----create a map showing the distribution of vegetation plots within each selected ecoregion

#check existence of new objects
exists('plot_ecor_g') #FALSE
exists('plot_ecor_f') #FALSE
exists('plot_ecor') #FALSE

all(names(Matched_datasets_grass) %in% names(sel_ecor_names)) #T
all(names(Matched_datasets_forest) %in% names(sel_ecor_names)) #T

# -- grasslands

#create a data.frame with plot coordinates and other information for mapping their distribution and attributes

plot_ecor_g <- do.call(rbind, lapply(names(Matched_datasets_grass), function(eco_nm) {
  
  #extract ecoregion long name for plot title
  eco_title <- sel_ecor_names[[eco_nm]]
  
  #make some edits to eco names
  if(eco_title == "Italian_sclerophyllous_and_semi_deciduous_forests") eco_title <- "Italian sclerophyllous and semi-deciduous forests"
  
  if(eco_title == "Tyrrhenian_Adriatic_sclerophyllous_and_mixed_forests") eco_title <- "Tyrrhenian-Adriatic sclerophyllous and mixed forests"
  
  if(all(eco_title != c("Italian_sclerophyllous_and_semi_deciduous_forests", "Tyrrhenian_Adriatic_sclerophyllous_and_mixed_forests"))) {
    
    #remove '_' and add '-' where needed
    eco_title <- gsub(pattern = '_', replacement = ' ', x = eco_title)
    
  }
  
  #rbind period specific datasets after selecting columns for plotting
  
  #extract list with period-specific datasets
  eco_lst <- Matched_datasets_grass[[eco_nm]]
  
  eco_dtf <- do.call(rbind, lapply(eco_lst, function(dtf) {
    
    #select cols relevant for plot
    dtf <- dtf[c('ESy_plus_LLM_lev1', 'X_laea', 'Y_laea', 'Period')]
    
    #return object
    return(dtf)
    
  }))
  
  #add short and long name of ecoregion
  eco_dtf$ECO_NM <- eco_nm
  eco_dtf$ECO_NM_long <- eco_title
  
  #return result
  return(eco_dtf)
  
  }))

#transform to spatial object
plot_ecor_g <- st_as_sf(x = plot_ecor_g, coords = c('X_laea', 'Y_laea'), crs = epsg_proj)

# -- forests

plot_ecor_f <- do.call(rbind, lapply(names(Matched_datasets_forest), function(eco_nm) {
  
  #extract ecoregion long name for plot title
  eco_title <- sel_ecor_names[[eco_nm]]
  
  #make some edits to eco names
  if(eco_title == "Italian_sclerophyllous_and_semi_deciduous_forests") eco_title <- "Italian sclerophyllous and semi-deciduous forests"
  
  if(eco_title == "Tyrrhenian_Adriatic_sclerophyllous_and_mixed_forests") eco_title <- "Tyrrhenian-Adriatic sclerophyllous and mixed forests"
  
  if(all(eco_title != c("Italian_sclerophyllous_and_semi_deciduous_forests", "Tyrrhenian_Adriatic_sclerophyllous_and_mixed_forests"))) {
    
    #remove '_' and add '-' where needed
    eco_title <- gsub(pattern = '_', replacement = ' ', x = eco_title)
    
  }
  
  #rbind period specific datasets after selecting columns for plotting
  
  #extract list with period-specific datasets
  eco_lst <- Matched_datasets_forest[[eco_nm]]
  
  eco_dtf <- do.call(rbind, lapply(eco_lst, function(dtf) {
    
    #select cols relevant for plot
    dtf <- dtf[c('ESy_plus_LLM_lev1', 'X_laea', 'Y_laea', 'Period')]
    
    #return object
    return(dtf)
    
  }))
  
  #add short and long name of ecoregion
  eco_dtf$ECO_NM <- eco_nm
  eco_dtf$ECO_NM_long <- eco_title
  
  #return result
  return(eco_dtf)
  
  }))

#transform to spatial object
plot_ecor_f <- st_as_sf(x = plot_ecor_f, coords = c('X_laea', 'Y_laea'), crs = epsg_proj)

dim(plot_ecor_g); dim(plot_ecor_f) #131,815; 85,657

#rbind grassland and forest data
plot_ecor <- rbind(plot_ecor_g, plot_ecor_f)

dim(plot_ecor) #217,472

#coerce ESy_plus_LLM_lev1 to a factor
class(plot_ecor$ESy_plus_LLM_lev1)

plot_ecor$ESy_plus_LLM_lev1 <- factor(plot_ecor$ESy_plus_LLM_lev1, levels = c('R', 'T'))

#ecoregion specific plot
ecor_spec_plot <- lapply(names(sel_ecor_names), function(eco_nm) {
  
  #split dtf
  dtf <- plot_ecor[plot_ecor$ECO_NM == eco_nm, ]
  
  #extract eco_nm long
  eco_nm_long <- unique(dtf[['ECO_NM_long']])
  
  res <- ggplot() +
    geom_sf(data = eu_ecor_sel[eu_ecor_sel$ECO_NAME == eco_nm_long, ], col = 'black', fill = 'white', lwd = 1) +
    geom_sf(data = dtf, aes(col = Period), size = 1.5, alpha = .4) +
    scale_color_manual(values = c('period1' = 'grey', 'period2' = 'purple'),
                       labels = c('period1' = 'Period1', 'period2' = 'Period2'),
                       name = 'Period') +
    facet_grid(~ ESy_plus_LLM_lev1, labeller = labeller(ESy_plus_LLM_lev1 = c('R' = 'Grassland', 'T' = 'Forest'))) +
    ggtitle(eco_nm_long) +
    theme_pubclean() +
    theme(strip.text = element_text(size = 16), legend.text = element_text(size = 14),
          legend.title = element_blank(), title = element_text(size = 18), legend.position = 'bottom')
  
  return(res)
  
  })

names(ecor_spec_plot) <- names(sel_ecor_names)

#print using different params the ecoregions for which both grassland and forest data were analysed
#shared_ecor_names

#single plot -> impossible to visualise
#ggarrange(plotlist = ecor_spec_plot[c(1, 3, 5, 7, 8, 9, 10, 12)], nrow = 8, ncol = 1, common.legend = T)

for(nm in (names(ecor_spec_plot)[c(1, 3, 5, 7, 8, 9, 10, 12)])) {
  
  ggsave(plot = ecor_spec_plot[[nm]], filename = paste0('Figures/Appendix_plot_distribution/', nm, '.jpeg'),
         device = 'jpeg', width = 28, height = 22, units = 'cm', dpi = 300)
  
}

rm(nm)

#plot of remaining ecoregions, which are unique to either grassland or forest
unq_grass_plot <- ggarrange(ecor_spec_plot$Baltic_mf, ecor_spec_plot$Celtic_bf, nrow = 1, ncol = 2,
                            common.legend = T, legend = 'bottom')

ggsave(plot = unq_grass_plot, filename = 'Figures/Appendix_plot_distribution/Unq_grass.jpeg',
       device = 'jpeg', width = 28, height = 22, units = 'cm', dpi = 300)

unq_forest_plot <- ggarrange(ecor_spec_plot$TyrAdr_smf, ecor_spec_plot$DinMon_mf, nrow = 1, ncol = 2,
                             common.legend = T, legend = 'bottom')

ggsave(plot = unq_forest_plot, filename = 'Figures/Appendix_plot_distribution/Unq_for.jpeg',
       device = 'jpeg', width = 28, height = 22, units = 'cm', dpi = 300)


#-------------------------------------------------rank ecoregions by altitude, longitude and latitude

#the ranking is based on longitude, latitude and altitude of the vegetation plots
#using data for the whole ecoregion would be misleading because the vegetation plots
#occupy only a portion of the entire ecoregion

lon_lat_alt_grass <- do.call(rbind, lapply(Matched_datasets_grass, function(eco) {
  
  dtf <- do.call(rbind, lapply(eco, function(prd) prd[c('X_laea', 'Y_laea', 'Elevation')]))
  
  res <- apply(dtf, 2, median)
  
  }))

#add ranking

ord_lon_grass <- sort(lon_lat_alt_grass[, 'X_laea'], decreasing = F)
ord_lon_grass <- setNames(seq_along(ord_lon_grass), nm = names(ord_lon_grass))

ord_lat_grass <- sort(lon_lat_alt_grass[, 'Y_laea'], decreasing = F)
ord_lat_grass <- setNames(seq_along(ord_lat_grass), nm = names(ord_lat_grass))

ord_alt_grass <- sort(lon_lat_alt_grass[, 'Elevation'], decreasing = F)
ord_alt_grass <- setNames(seq_along(ord_alt_grass), nm = names(ord_alt_grass))


lon_lat_alt_grass <- data.frame(lon_lat_alt_grass,
                                X_ord = ord_lon_grass[rownames(lon_lat_alt_grass)],
                                Y_ord = ord_lat_grass[rownames(lon_lat_alt_grass)],
                                Alt_ord = ord_alt_grass[rownames(lon_lat_alt_grass)])

rm(ord_lon_grass, ord_lat_grass, ord_alt_grass)



lon_lat_alt_for <- do.call(rbind, lapply(Matched_datasets_forest, function(eco) {
  
  dtf <- do.call(rbind, lapply(eco, function(prd) prd[c('X_laea', 'Y_laea', 'Elevation')]))
  
  res <- apply(dtf, 2, median)
  
  }))


#add ranking

ord_lon_for <- sort(lon_lat_alt_for[, 'X_laea'], decreasing = F)
ord_lon_for <- setNames(seq_along(ord_lon_for), nm = names(ord_lon_for))

ord_lat_for <- sort(lon_lat_alt_for[, 'Y_laea'], decreasing = F)
ord_lat_for <- setNames(seq_along(ord_lat_for), nm = names(ord_lat_for))

ord_alt_for <- sort(lon_lat_alt_for[, 'Elevation'], decreasing = F)
ord_alt_for <- setNames(seq_along(ord_alt_for), nm = names(ord_alt_for))


lon_lat_alt_for <- data.frame(lon_lat_alt_for,
                              X_ord = ord_lon_for[rownames(lon_lat_alt_for)],
                              Y_ord = ord_lat_for[rownames(lon_lat_alt_for)],
                              Alt_ord = ord_alt_for[rownames(lon_lat_alt_for)])

rm(ord_lon_for, ord_lat_for, ord_alt_for)

#save objects

save(lon_lat_alt_grass, lon_lat_alt_for, file = 'tmp_obj/Lon_lat_alt_ecoregions.RData')


#-------------------------------------------------additional checks on matched samples


# ---- check location uncertainty associated with plot observations

#--grassland

exists('Grass_loc_unc') #F

Grass_loc_unc <- do.call(rbind, lapply(names(Matched_datasets_grass), function(eco_nm) {
  
  #extract PlotID col for each Period
  all_plot_id <- unlist(lapply(Matched_datasets_grass[[eco_nm]], function(dtf) dtf[['PlotID']]))
  
  #extract corresponding location uncertainty values
  all_loc_unc <- Grass_meta[Grass_meta$PlotID %in% all_plot_id, 'Location_uncertainty_m', drop = F]
  
  #attach eco_nm
  all_loc_unc$ECO_NM <- eco_nm
  
  return(all_loc_unc)
  
  }))


with(Grass_loc_unc, tapply(Location_uncertainty_m, ECO_NM, min, na.rm = T))
with(Grass_loc_unc, tapply(Location_uncertainty_m, ECO_NM, max, na.rm = T))
with(Grass_loc_unc, tapply(Location_uncertainty_m, ECO_NM, median, na.rm = T))
with(Grass_loc_unc, tapply(Location_uncertainty_m, ECO_NM, quantile, probs = .70, na.rm = T))

#add column with location uncertainty in km
Grass_loc_unc$Location_uncertainty_km <- Grass_loc_unc$Location_uncertainty_m/1000

#transform ECO_NM column into a factor
Grass_loc_unc$ECO_NM <- factor(Grass_loc_unc$ECO_NM, levels = sort(unique(Grass_loc_unc$ECO_NM)))

#create column that groups location uncertainty values into classes (bins)

#check range of location uncertainty in km
range(Grass_loc_unc$Location_uncertainty_km, na.rm = T) #0 600

#create vector of loc unc bins
loc_unc_bins <- c(0, 1, 10, 100)

#create vector of bins' names
loc_unc_bins_nm <- c('0-1', '1-10', '10-100', '>100')

#add interval column
Grass_loc_unc$Loc_unc_bins <- findInterval(x = Grass_loc_unc$Location_uncertainty_km, vec = loc_unc_bins)

#check NA position
identical(which(is.na(Grass_loc_unc$Location_uncertainty_km)),
          which(is.na(Grass_loc_unc$Loc_unc_bins))) #TRUE

#loc_unc_bins_nm[c(1, 2, 3, 4, NA, 4, 3, 2, 1)]

#NA will return NA
Grass_loc_unc$Loc_unc_bins_nm <- loc_unc_bins_nm[Grass_loc_unc$Loc_unc_bins]

#check NA position
identical(which(is.na(Grass_loc_unc$Loc_unc_bins)),
          which(is.na(Grass_loc_unc$Loc_unc_bins_nm))) #T

#coerce Loc_unc_bins_nm into a factor
Grass_loc_unc$Loc_unc_bins_f <- factor(Grass_loc_unc$Loc_unc_bins_nm, levels = rev(c("0-1", "1-10", "10-100", ">100", NA)), exclude = NULL)

Grass_loc_unc_plot <- ggplot(Grass_loc_unc, aes(x = ECO_NM, fill = Loc_unc_bins_f)) +
  geom_bar(position = 'fill') +
  scale_fill_manual(name = 'Kilometers', values = c("0-1" = '#24693D', "1-10" = '#7ABC6D',
                                                    "10-100" = '#F19B82', ">100" = '#A3123A')) +
  ylab('Proportion of observations within loc. unc. bins') + xlab(NULL) +
  ggtitle('Grassland') +
  theme_pubr() +
  theme(legend.position = 'right', axis.text.x.bottom = element_text(angle = 45, hjust = 1, vjust = 1))


#--forest

exists('For_loc_unc') #F


For_loc_unc <- do.call(rbind, lapply(names(Matched_datasets_forest), function(eco_nm) {
  
  #extract PlotID for both Periods
  all_plot_id <- unlist(lapply(Matched_datasets_forest[[eco_nm]], function(dtf) dtf[['PlotID']]))
  
  #extract loc unc values
  all_loc_unc <- Forest_meta[Forest_meta$PlotID %in% all_plot_id, 'Location_uncertainty_m', drop = F]
  
  #add ECO_NM col
  all_loc_unc$ECO_NM <- eco_nm
  
  return(all_loc_unc)
  
  }))


with(For_loc_unc, tapply(Location_uncertainty_m, INDEX = ECO_NM, min, na.rm = T))
with(For_loc_unc, tapply(Location_uncertainty_m, INDEX = ECO_NM, max, na.rm = T))
with(For_loc_unc, tapply(Location_uncertainty_m, INDEX = ECO_NM, median, na.rm = T))
with(For_loc_unc, tapply(Location_uncertainty_m, INDEX = ECO_NM, quantile, probs = .70, na.rm = T))

#from m to km
For_loc_unc$Location_uncertainty_km <- For_loc_unc$Location_uncertainty_m/1000

#ECO_NM -> factor
For_loc_unc$ECO_NM <- factor(For_loc_unc$ECO_NM, levels = sort(unique(For_loc_unc$ECO_NM)))

#create column that groups location uncertainty values into classes (bins)

#add interval column
For_loc_unc$Loc_unc_bins <- findInterval(x = For_loc_unc$Location_uncertainty_km, vec = loc_unc_bins)

For_loc_unc$Loc_unc_bins_nm <- loc_unc_bins_nm[For_loc_unc$Loc_unc_bins] 

For_loc_unc$Loc_unc_bins_f <- factor(For_loc_unc$Loc_unc_bins_nm, levels = rev(c("0-1", "1-10", "10-100", ">100", NA)), exclude = NULL)

For_loc_unc_plot <- ggplot(For_loc_unc, aes(x = ECO_NM, fill = Loc_unc_bins_f)) +
  geom_bar(position = 'fill') +
  scale_fill_manual(name = 'Kilometers', values = c("0-1" = '#24693D', "1-10" = '#7ABC6D',
                                                    "10-100" = '#F19B82', ">100" = '#A3123A')) +
  ylab('Proportion of observations within loc. unc. bins') + xlab(NULL) +
  ggtitle('Forest') +
  theme_pubr() +
  theme(legend.position = 'right', axis.text.x.bottom = element_text(angle = 45, hjust = 1, vjust = 1))

ggarrange(Grass_loc_unc_plot, For_loc_unc_plot, nrow = 2)


# ---- check number of plots in matched samples that were surveyed before 1990

#total number of plots in grasslands
sum(sapply(Matched_datasets_grass, function(i) sum(sapply(i, nrow)))) #131,815

#plots sampled before 1990
sum(sapply(Matched_datasets_grass, function(i) sum(sapply(i, function(dtf) sum(as.integer(dtf[['Sampl_year']]) < 1990))))) #20,599
round((20599/131815)*100, digits = 1) #15.6%

#plots sampled before 1985
sum(sapply(Matched_datasets_grass, function(i) sum(sapply(i, function(dtf) sum(as.integer(dtf[['Sampl_year']]) < 1985))))) #8,737
round((8737/131815)*100, digits = 1) #6.6%

#total number of plots in forests
sum(sapply(Matched_datasets_forest, function(i) sum(sapply(i, nrow)))) #85,657

#plots sampled before 1990
sum(sapply(Matched_datasets_forest, function(i) sum(sapply(i, function(dtf) sum(as.integer(dtf[['Sampl_year']]) < 1990))))) #13,305
round((13305/85657)*100, digits = 1) #15.5%

#plots sampled before 1985
sum(sapply(Matched_datasets_forest, function(i) sum(sapply(i, function(dtf) sum(as.integer(dtf[['Sampl_year']]) < 1985))))) #5,807
round((5807/85657)*100, digits = 1) #6.8%

