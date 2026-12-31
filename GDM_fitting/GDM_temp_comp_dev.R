
#This script includes the R code to test temporal differences in explained deviance

#plot data
library(ggplot2)
library(ggpubr)

#fit mixed-effects models
#library(lme4)
#library(lmerTest)
library(glmmTMB)

#check model diagnostics and compute R2
library(performance)
library(DHARMa)

#generate tables
library(flextable)
library(officer)


# ------------------------------ test temporal differences in overall deviance

#merge grassland and forest datasets

#expl_dev_gr_fkn
#expl_dev_for_fkn

identical(colnames(expl_dev_gr_fkn), colnames(expl_dev_for_fkn)) #T

temp_comp_dev_dt <- rbind(data.frame(expl_dev_gr_fkn, Habitat = 'Grassland'),
                          data.frame(expl_dev_for_fkn, Habitat = 'Forest'))

#str(temp_comp_dev_dt)

#exclude EuAtl from the temporal comparison - this ecoregion exhibited total explained deviance < 5% in both periods in all habitats
#in addition, select columns used in the analyses
temp_comp_dev_dt <- temp_comp_dev_dt[temp_comp_dev_dt$ECO_NM != "EuAtl_mf", c("ECO_NM", "Period", "Habitat",
                                                                              "Full", "Expl_dev_clm", "Expl_dev_hmi",
                                                                              "Scaled_expdev_clm", "Scaled_expdev_hmi")]

#transform chr to factor
temp_comp_dev_dt$ECO_NM <- factor(temp_comp_dev_dt$ECO_NM, levels = sort(unique(as.character(temp_comp_dev_dt$ECO_NM)))) #re-order alphabetically
temp_comp_dev_dt$Period <- factor(temp_comp_dev_dt$Period, levels = c('Period1', 'Period2'))
temp_comp_dev_dt$Habitat <- factor(temp_comp_dev_dt$Habitat, levels = c('Grassland', 'Forest'))

#check NAs
anyNA(temp_comp_dev_dt) #FALSE

#scale total explained deviance so that it is bounded between 0 and 1
temp_comp_dev_dt$Full <- with(temp_comp_dev_dt, Full/100)

#exploratory plot
ggplot(temp_comp_dev_dt, aes(x = Period, y = Full*100, col = ECO_NM, group = ECO_NM)) +
  geom_point() +
  geom_line() +
  facet_wrap(~ Habitat) +
  theme_classic()


#test interaction Habitat * Period
tcomp_dev_mod1 <- glmmTMB(Full ~ Period * Habitat + (1 | ECO_NM), data = temp_comp_dev_dt, family = beta_family(link = 'logit'))

#no interaction
tcomp_dev_mod2 <- glmmTMB(Full ~ Period + Habitat + (1 | ECO_NM), data = temp_comp_dev_dt, family = beta_family(link = 'logit'))

#no difference between model including stat interaction or not
anova(tcomp_dev_mod1, tcomp_dev_mod2)
anova(tcomp_dev_mod1, tcomp_dev_mod2, ddf = "satterthwaite")
anova(tcomp_dev_mod1, tcomp_dev_mod2, ddf = "kenward-roger")

# -- inspect model diagnostics and compute R2

#using tcomp_dev_mod2

car::Anova(tcomp_dev_mod2)
performance::r2(tcomp_dev_mod2) #same as Nakagawa
#performance::r2_nakagawa(tcomp_dev_mod2)
check_convergence(tcomp_dev_mod2) #T
check_model(tcomp_dev_mod2)

sim_res_tcomp_dev <- simulateResiduals(tcomp_dev_mod2, plot = F)

plot(sim_res_tcomp_dev)
testDispersion(sim_res_tcomp_dev)
testQuantiles(sim_res_tcomp_dev)
testOutliers(sim_res_tcomp_dev)
testUniformity(sim_res_tcomp_dev)


sim_res_tcomp_dev_rf <- simulateResiduals(tcomp_dev_mod2, plot = F, refit = T)

plot(sim_res_tcomp_dev_rf)


# -- check model predictions - compare unconditioned fixed-effects mean vs. means incorporating random effect
#predict(tcomp_dev_mod2, re.form = NA, type = 'link') computes estimated means conditional on fixed-effects only - w/o raneff - on the link scale)
tcomp_dev_pred <- data.frame(temp_comp_dev_dt[c(1, 2, 3, 4)], Fix_mean_link = predict(tcomp_dev_mod2, re.form = NA, type = 'link'))

#extract raneff
tcomp_dev_reff <- ranef(tcomp_dev_mod2)$cond$ECO_NM
tcomp_dev_reff <- setNames(tcomp_dev_reff$`(Intercept)`, nm = row.names(tcomp_dev_reff))

tcomp_dev_pred$Reff <- tcomp_dev_reff[as.character(tcomp_dev_pred$ECO_NM)]

tcomp_dev_pred$Pred_link <- with(tcomp_dev_pred, Fix_mean_link + Reff)
tcomp_dev_pred$Pred_resp <- with(tcomp_dev_pred, plogis(Pred_link))

#all.equal(tcomp_dev_pred$Pred_link, predict(tcomp_dev_mod2, re.form = NULL, type = 'link')) #T
#all.equal(plogis(tcomp_dev_pred$Pred_link), predict(tcomp_dev_mod2, re.form = NULL, type = 'response')) #T

#plot observed values, predicted means (conditional on raneff) and unconditional means
ggplot(tcomp_dev_pred, aes(x = Period, y = 100*Full, col = Habitat)) +
  geom_point(pch = 1, size = 2, position = position_dodge2(width = 0.2)) + #empty dots
  geom_point(aes(x = Period, y = 100*Pred_resp), pch = 2, size = 2, position = position_dodge2(width = 0.2)) + #triangles
  geom_point(aes(x = Period, y = 100*plogis(Fix_mean_link)), pch = 4, size = 2, position = position_dodge2(width = 0.2)) + #crosses
  #geom_line() +
  facet_wrap(~ ECO_NM) +
  theme_classic()


# ------------------------------ test temporal differences in deviance attributed to climate

#check how many observations per habitat, period and ECO_NM
table(temp_comp_dev_dt$Period, temp_comp_dev_dt$Habitat)
table(temp_comp_dev_dt$Period, temp_comp_dev_dt$Habitat, temp_comp_dev_dt$ECO_NM)

#rescale explained deviances so that they are bounded between 0-1
temp_comp_dev_dt$Expl_dev_clm <- temp_comp_dev_dt$Expl_dev_clm/100
temp_comp_dev_dt$Scaled_expdev_clm <- temp_comp_dev_dt$Scaled_expdev_clm/100

#exploratory plot
ggplot(temp_comp_dev_dt, aes(x = Period, y = 100*Expl_dev_clm, col = ECO_NM, group = ECO_NM)) +
  geom_point() +
  geom_line() +
  facet_wrap(~ Habitat) +
  theme_classic()

ggplot(temp_comp_dev_dt, aes(x = Period, y = 100*Scaled_expdev_clm, col = ECO_NM, group = ECO_NM)) +
  geom_point() +
  geom_line() +
  facet_wrap(~ Habitat) +
  theme_classic()

#check correlation between deviance and scaled deviance
with(temp_comp_dev_dt, plot(Expl_dev_clm, Scaled_expdev_clm))
with(temp_comp_dev_dt, cor(Expl_dev_clm, Scaled_expdev_clm)) #.89

#test interaction
tcomp_dev_climate_mod1 <- glmmTMB(Expl_dev_clm ~ Period * Habitat + (1 | ECO_NM), data = temp_comp_dev_dt, family = beta_family(link = 'logit'))

#no interaction
tcomp_dev_climate_mod2 <- glmmTMB(Expl_dev_clm ~ Period + Habitat + (1 | ECO_NM), data = temp_comp_dev_dt, family = beta_family(link = 'logit'))

#no difference between model including interaction or not
anova(tcomp_dev_climate_mod1, tcomp_dev_climate_mod2)
anova(tcomp_dev_climate_mod2, tcomp_dev_climate_mod1, ddf = "satterthwaite")
anova(tcomp_dev_climate_mod2, tcomp_dev_climate_mod1, ddf = "kenward-roger")

# -- inspect model diagnostics and compute R2

#using tcomp_dev_climate_mod2

car::Anova(tcomp_dev_climate_mod2)
performance::r2(tcomp_dev_climate_mod2) #same as Nakagawa
#performance::r2_nakagawa(tcomp_dev_climate_mod2)
check_convergence(tcomp_dev_climate_mod2) #T
check_model(tcomp_dev_climate_mod2)

sim_res_tcomp_clm1 <- simulateResiduals(fittedModel = tcomp_dev_climate_mod2, plot = F)

plot(sim_res_tcomp_clm1)
testDispersion(sim_res_tcomp_clm1)
testQuantiles(sim_res_tcomp_clm1)
testOutliers(sim_res_tcomp_clm1)
testUniformity(sim_res_tcomp_clm1)

sim_res_tcomp_clm1_rf <- simulateResiduals(tcomp_dev_climate_mod2, plot = F, refit = T)

plot(sim_res_tcomp_clm1_rf)

# -- run the same models using scaled deviance

#test interaction
tcomp_dev_climate_mod3 <- glmmTMB(Scaled_expdev_clm ~ Period * Habitat + (1 | ECO_NM), data = temp_comp_dev_dt, family = beta_family(link = 'logit'))

#no interaction
tcomp_dev_climate_mod4 <- glmmTMB(Scaled_expdev_clm ~ Period + Habitat + (1 | ECO_NM), data = temp_comp_dev_dt, family = beta_family(link = 'logit'))

#no difference between model including interaction or not
anova(tcomp_dev_climate_mod3, tcomp_dev_climate_mod4)

# -- inspect model diagnostics and compute R2

#using tcomp_dev_climate_mod4

car::Anova(tcomp_dev_climate_mod4)
performance::r2(tcomp_dev_climate_mod4) #same as Nakagawa
#performance::r2_nakagawa(tcomp_dev_climate_mod4)
check_convergence(tcomp_dev_climate_mod4) #T
check_model(tcomp_dev_climate_mod4)

sim_res_tcomp_clm2 <- simulateResiduals(fittedModel = tcomp_dev_climate_mod4, plot = F)

plot(sim_res_tcomp_clm2)
testDispersion(sim_res_tcomp_clm2)
testQuantiles(sim_res_tcomp_clm2)
testOutliers(sim_res_tcomp_clm2)
testUniformity(sim_res_tcomp_clm2)

sim_res_tcomp_clm2_rf <- simulateResiduals(tcomp_dev_climate_mod4, plot = F, refit = T)

plot(sim_res_tcomp_clm2_rf)

#sign effect of Habitat detected in model of scaled exp dev
summary(tcomp_dev_climate_mod4) #scaled exp dev for climate is (on average) greater in Forest than in Grassland

with(temp_comp_dev_dt, tapply(Scaled_expdev_clm, INDEX = list(Habitat), mean))
with(temp_comp_dev_dt, tapply(Scaled_expdev_clm, INDEX = list(Period), mean))

# ------------------------------ test temporal differences in deviance attributed to human pressure

#rescale explained deviances so that they are bound between 0-1
temp_comp_dev_dt$Expl_dev_hmi <- temp_comp_dev_dt$Expl_dev_hmi/100
temp_comp_dev_dt$Scaled_expdev_hmi <- temp_comp_dev_dt$Scaled_expdev_hmi/100

#exploratory plot
ggplot(temp_comp_dev_dt, aes(x = Period, y = 100*Expl_dev_hmi, col = ECO_NM, group = ECO_NM)) +
  geom_point() +
  geom_line() +
  facet_wrap(~ Habitat) +
  theme_classic()

ggplot(temp_comp_dev_dt, aes(x = Period, y = 100*Scaled_expdev_hmi, col = ECO_NM, group = ECO_NM)) +
  geom_point() +
  geom_line() +
  facet_wrap(~ Habitat) +
  theme_classic()


#check correlation between deviance and scaled deviance
with(temp_comp_dev_dt, plot(Expl_dev_hmi, Scaled_expdev_hmi))
with(temp_comp_dev_dt, cor(Expl_dev_hmi, Scaled_expdev_hmi)) #.73

#test interaction
tcomp_dev_hmi_mod1 <- glmmTMB(Expl_dev_hmi ~ Period * Habitat + (1 | ECO_NM), data = temp_comp_dev_dt, family = beta_family(link = 'logit'))

#no interaction
tcomp_dev_hmi_mod2 <- glmmTMB(Expl_dev_hmi ~ Period + Habitat + (1 | ECO_NM), data = temp_comp_dev_dt, family = beta_family(link = 'logit'))

#no difference between model including interaction or not
anova(tcomp_dev_hmi_mod1, tcomp_dev_hmi_mod2)
anova(tcomp_dev_hmi_mod2, tcomp_dev_hmi_mod1, ddf = "satterthwaite")
anova(tcomp_dev_hmi_mod2, tcomp_dev_hmi_mod1, ddf = "kenward-roger")

# -- inspect model diagnostics and compute R2

#using tcomp_dev_hmi_mod2

car::Anova(tcomp_dev_hmi_mod2)
performance::r2(tcomp_dev_hmi_mod2) #same as Nakagawa -> model is singular
#performance::r2_nakagawa(tcomp_dev_hmi_mod2)
check_convergence(tcomp_dev_hmi_mod2) #T
check_model(tcomp_dev_hmi_mod2)

#model is singular -> zero variance attributed to the random intercept

# -- try to understand why variance of the random intercept shrinks to 0

#probably too little variation in mean Expl_dev_hmi among ECO_NM and too few data points in each ECO_NM (Habitat and ECO_NM possibly compete for the same variance)

ranef(tcomp_dev_hmi_mod2) #these are obviously all zero

#the singularity occurs also when excluding both Habitat and Period (null model)
tcomp_dev_hmi_mod2; update(tcomp_dev_hmi_mod2, . ~ . - Habitat); update(tcomp_dev_hmi_mod2, . ~ . - Period - Habitat) 

#variation across ECO_NM means (in sd units)
sd(with(temp_comp_dev_dt, tapply(Expl_dev_hmi, INDEX = list(ECO_NM), mean)), na.rm = T) #average scatter about the mean is +- .2%
sd(with(temp_comp_dev_dt, tapply(Expl_dev_clm, INDEX = list(ECO_NM), mean)), na.rm = T) #average scatter about the mean is +- 2%

# -- re-fit model w/o random intercept

#test interaction
tcomp_dev_hmi_mod3 <- glmmTMB(Expl_dev_hmi ~ Period * Habitat, data = temp_comp_dev_dt, family = beta_family(link = 'logit'))

#no interaction
tcomp_dev_hmi_mod4 <- glmmTMB(Expl_dev_hmi ~ Period + Habitat, data = temp_comp_dev_dt, family = beta_family(link = 'logit'))

#no difference between model including interaction or not
anova(tcomp_dev_hmi_mod3, tcomp_dev_hmi_mod4)
anova(tcomp_dev_hmi_mod3, tcomp_dev_hmi_mod4, ddf = "satterthwaite")
anova(tcomp_dev_hmi_mod3, tcomp_dev_hmi_mod4, ddf = "kenward-roger")

# -- inspect model diagnostics and compute R2

#using tcomp_dev_hmi_mod4

car::Anova(tcomp_dev_hmi_mod4)
performance::r2(tcomp_dev_hmi_mod4) #Ferrari's R2
check_convergence(tcomp_dev_hmi_mod4) #T
check_model(tcomp_dev_hmi_mod4)

sim_res_tcomp_hmi1 <- simulateResiduals(tcomp_dev_hmi_mod4, plot = F)

plot(sim_res_tcomp_hmi1)
testDispersion(sim_res_tcomp_hmi1)
#testQuantiles(sim_res_tcomp_hmi1)
testOutliers(sim_res_tcomp_hmi1)
testUniformity(sim_res_tcomp_hmi1)

sim_res_tcomp_hmi1_rf <- simulateResiduals(tcomp_dev_hmi_mod4, plot = F, refit = T)

plot(sim_res_tcomp_hmi1_rf)

#sign differences in exp dev for both Period and Habitat
summary(tcomp_dev_hmi_mod4) #greater mean exp dev in Period2, and lower exp dev in Forest

with(temp_comp_dev_dt, tapply(Expl_dev_hmi, INDEX = list(Habitat), mean))
with(temp_comp_dev_dt, tapply(Expl_dev_hmi, INDEX = list(Period), mean))

# -- run the same models using scaled deviance

#test interaction
tcomp_dev_hmi_mod5 <- glmmTMB(Scaled_expdev_hmi ~ Period * Habitat + (1 | ECO_NM), data = temp_comp_dev_dt, family = beta_family(link = 'logit'))

#no interaction
tcomp_dev_hmi_mod6 <- glmmTMB(Scaled_expdev_hmi ~ Period + Habitat + (1 | ECO_NM), data = temp_comp_dev_dt, family = beta_family(link = 'logit'))

#no difference between model including interaction or not
anova(tcomp_dev_hmi_mod5, tcomp_dev_hmi_mod6)

# -- inspect model diagnostics and compute R2

#using tcomp_dev_hmi_mod6

car::Anova(tcomp_dev_hmi_mod6)
performance::r2(tcomp_dev_hmi_mod6) #
#performance::r2_nakagawa(tcomp_dev_hmi_mod6)
check_convergence(tcomp_dev_hmi_mod6) #T
check_model(tcomp_dev_hmi_mod6)

#model is singular -> zero variance attributed to the random intercept

# -- re-fit model w/o random intercept

#test interaction
tcomp_dev_hmi_mod7 <- glmmTMB(Scaled_expdev_hmi ~ Period * Habitat, data = temp_comp_dev_dt, family = beta_family(link = 'logit'))

#no interaction
tcomp_dev_hmi_mod8 <- glmmTMB(Scaled_expdev_hmi ~ Period + Habitat, data = temp_comp_dev_dt, family = beta_family(link = 'logit'))

#no difference between model including interaction or not
anova(tcomp_dev_hmi_mod7, tcomp_dev_hmi_mod8)
anova(tcomp_dev_hmi_mod7, tcomp_dev_hmi_mod8, ddf = "satterthwaite")
anova(tcomp_dev_hmi_mod7, tcomp_dev_hmi_mod8, ddf = "kenward-roger")

# -- inspect model diagnostics and compute R2

#using tcomp_dev_hmi_mod8

car::Anova(tcomp_dev_hmi_mod8)
performance::r2(tcomp_dev_hmi_mod8) #Ferrari's R2
check_convergence(tcomp_dev_hmi_mod8) #T
check_model(tcomp_dev_hmi_mod8)

sim_res_tcomp_hmi2 <- simulateResiduals(tcomp_dev_hmi_mod8, plot = F)

plot(sim_res_tcomp_hmi2)
testDispersion(sim_res_tcomp_hmi2)
#testQuantiles(sim_res_tcomp_hmi2)
testOutliers(sim_res_tcomp_hmi2)
testUniformity(sim_res_tcomp_hmi2)

sim_res_tcomp_hmi2_rf <- simulateResiduals(tcomp_dev_hmi_mod8, plot = F, refit = T)

plot(sim_res_tcomp_hmi2_rf)

#marg sign diff in both Period and Habitat
summary(tcomp_dev_hmi_mod8) #greater mean sc exp dev in Period2, lower mean sc exp dev in Forest

with(temp_comp_dev_dt, tapply(Scaled_expdev_hmi, INDEX = list(Habitat), mean))
with(temp_comp_dev_dt, tapply(Scaled_expdev_hmi, INDEX = list(Period), mean))


# ----------------- generate Analysis of Deviance tables

#to_del <- car::Anova(tcomp_dev_mod2)
#as.data.frame(to_del)

#tot expl deviance: tcomp_dev_mod2
res_tot_dev <- as.data.frame(car::Anova(tcomp_dev_mod2))
res_tot_dev$Response <- 'Total'

# -- climate

#expl dev clm: tcomp_dev_climate_mod2
res_expdev_clm <- as.data.frame(car::Anova(tcomp_dev_climate_mod2))
res_expdev_clm$Response <- 'Exp. dev. Climate'

#sc expl dev clm: tcomp_dev_climate_mod4
res_scdev_clm <- as.data.frame(car::Anova(tcomp_dev_climate_mod4))
res_scdev_clm$Response <- 'Sc. dev. Climate'

# -- hmi

#expl dev hmi: tcomp_dev_hmi_mod4
res_expdev_hmi <- as.data.frame(car::Anova(tcomp_dev_hmi_mod4))
res_expdev_hmi$Response <- 'Exp. dev. H.pres.'

#sc expl dev hmi: tcomp_dev_hmi_mod8
res_scdev_hmi <- as.data.frame(car::Anova(tcomp_dev_hmi_mod8))
res_scdev_hmi$Response <- 'Sc. dev. H.pres.'

#combine tables and re-order columns
res_mod_table <- do.call(rbind, lapply(list(res_tot_dev, res_expdev_clm, res_scdev_clm, res_expdev_hmi, res_scdev_hmi), function(dtf) {
  
  #add Predictor column
  dtf$Predictor <- row.names(dtf)
  
  #re-order cols
  dtf <- dtf[c('Response', 'Predictor', 'Chisq', 'Df', 'Pr(>Chisq)')]
  
  return(dtf)
  
  }))

row.names(res_mod_table) <- as.character(seq_len(nrow(res_mod_table)))

#compute R2

#total
r2_tot_dev <- performance::r2(tcomp_dev_mod2)

#expl dev clm
r2_expdev_clm <- performance::r2(tcomp_dev_climate_mod2)
#sc dev clm
r2_scdev_clm <- performance::r2(tcomp_dev_climate_mod4)

#expl dev hmi
r2_expdev_hmi <- performance::r2(tcomp_dev_hmi_mod4)
#sc dev hmi
r2_scdev_hmi <- performance::r2(tcomp_dev_hmi_mod8)

#add R2 to res_mod_table
res_mod_table[['Marginal R2']] <- NA
res_mod_table[['Conditional R2']] <- NA

res_mod_table[res_mod_table$Response == 'Total', 'Marginal R2'] <- unname(r2_tot_dev$R2_marginal)
res_mod_table[res_mod_table$Response == 'Total', 'Conditional R2'] <- unname(r2_tot_dev$R2_conditional)

res_mod_table[res_mod_table$Response == 'Exp. dev. Climate', 'Marginal R2'] <- unname(r2_expdev_clm$R2_marginal)
res_mod_table[res_mod_table$Response == 'Exp. dev. Climate', 'Conditional R2'] <- unname(r2_expdev_clm$R2_conditional)

res_mod_table[res_mod_table$Response == 'Sc. dev. Climate', 'Marginal R2'] <- unname(r2_scdev_clm$R2_marginal)
res_mod_table[res_mod_table$Response == 'Sc. dev. Climate', 'Conditional R2'] <- unname(r2_scdev_clm$R2_conditional)

res_mod_table[res_mod_table$Response == 'Exp. dev. H.pres.', 'Marginal R2'] <- unname(r2_expdev_hmi$R2)
res_mod_table[res_mod_table$Response == 'Sc. dev. H.pres.', 'Marginal R2'] <- unname(r2_scdev_hmi$R2)

#R2 expressed in %
res_mod_table[['Marginal R2']] <- res_mod_table[['Marginal R2']]*100
res_mod_table[['Conditional R2']] <- res_mod_table[['Conditional R2']]*100


#save table

#transform to flextable
res_mod_table <- flextable(res_mod_table)
#round to 1st digit R2 values
res_mod_table <- colformat_double(res_mod_table, j = c('Marginal R2', 'Conditional R2'), digits = 1)
#round to third digit test values and p-values
res_mod_table <- colformat_double(res_mod_table, j = c('Chisq', 'Pr(>Chisq)'), digits = 3)
#bold header
res_mod_table <- bold(res_mod_table, bold = T, part = 'header')
#cell merging
res_mod_table <- merge_v(res_mod_table, j = ~ Response)
#bottom border
res_mod_table <- border_inner_h(res_mod_table, border = fp_border(color="gray", width = 1), part = 'body')
#autofit
res_mod_table <- set_table_properties(x = res_mod_table, layout = 'autofit', width = 1)
#save output
save_as_docx(res_mod_table, path = 'Results_tabs/Mod_res.docx')


# ----------------- generate summary of models

# summaries also provides information on parameters measuring difference in mean expl dev between contrasts (on the link scale)

#note that tests in Analysis of Deviance tables are essentially equivalent to squared z-test shown in model summaries
#Type II Wald's test are build for testing GLH.

#car::Anova(tcomp_dev_mod2)
#fixef(tcomp_dev_mod2)

#(fixef(tcomp_dev_mod2)[[1]][2])^2/vcov(tcomp_dev_mod2)[[1]][2, 2] #0.172416
#1 - pchisq(0.172416, df = 1) #p-value
#to_del <- summary(tcomp_dev_mod2)
#to_del$coefficients$cond[2, 3]^2 #0.172416
#rm(to_del)

#final models
#tot dev: tcomp_dev_mod2
#--climate
#exp dev: tcomp_dev_climate_mod2
#sc dev: tcomp_dev_climate_mod4
#--hmi
#exp dev: tcomp_dev_hmi_mod4
#sc dev: tcomp_dev_hmi_mod8

res_mod_summary <- list('Total' = tcomp_dev_mod2, 'Exp. dev. Climate' = tcomp_dev_climate_mod2,
                        'Sc. dev. Climate' = tcomp_dev_climate_mod4, 'Exp. dev. H.pres.' = tcomp_dev_hmi_mod4,
                        'Sc. dev. H.pres.' = tcomp_dev_hmi_mod8)

#check mod table structure is the same for a glmmTMB obj that doesn't include random effects
#summary(tcomp_dev_hmi_mod4)$coefficients$cond

res_mod_summary <- do.call(rbind, lapply(names(res_mod_summary), function(mod_nm) {
  
  #extract model
  mod <- res_mod_summary[[mod_nm]]
  #extract coefficients table
  mod_tab <- as.data.frame(summary(mod)$coefficients$cond)
  #add terms names as a column
  mod_tab$Predictor <- row.names(mod_tab)
  #add Response
  mod_tab$Response <- mod_nm
  #re-order column
  mod_tab <- mod_tab[c('Response', 'Predictor', setdiff(colnames(mod_tab), c('Response', 'Predictor')))]
  #return result
  return(mod_tab)
  
  }))

row.names(res_mod_summary) <- as.character(seq_len(nrow(res_mod_summary)))

#save table

#transform into flextable
res_mod_summary <- flextable(res_mod_summary)
#round to third digit numeric columns
res_mod_summary <- colformat_double(res_mod_summary, digits = 3)
#bold header
res_mod_summary <- bold(res_mod_summary, bold = TRUE, part = 'header')
#cell merging
res_mod_summary <- merge_v(res_mod_summary, j = ~ Response)
#bottom border
res_mod_summary <- border_inner_h(res_mod_summary, border = fp_border(color="gray", width = 1), part = 'body')
#autofit
res_mod_summary <- set_table_properties(x = res_mod_summary, layout = 'autofit', width = 1)
#save output
save_as_docx(res_mod_summary, path = 'Results_tabs/Mod_summary.docx')

