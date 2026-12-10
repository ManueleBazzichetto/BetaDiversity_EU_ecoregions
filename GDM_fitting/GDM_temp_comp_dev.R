
#This script includes the R code to test temporal differences in explained deviance

#plot data
library(ggplot2)
library(ggpubr)

#fit mixed-effects models using altrnative algorithms
library(lme4)
library(lmerTest)
library(glmmTMB)

#check model diagnostics and compute R2
library(performance)


# ------------------------------ test temporal differences in overall deviance

#merge grassland and forest datasets

#expl_dev_grass_long
#expl_dev_for_long

temp_comp_dev_dt <- rbind(data.frame(expl_dev_grass_long, Habitat = 'Grassland'),
                          data.frame(expl_dev_for_long, Habitat = 'Forest'))


#str(temp_comp_dev_dt)

temp_comp_dev_dt$ECO_NM <- factor(temp_comp_dev_dt$ECO_NM, levels = sort(unique(as.character(temp_comp_dev_dt$ECO_NM))))
temp_comp_dev_dt$Period <- factor(temp_comp_dev_dt$Period, levels = c('Period1', 'Period2'))
temp_comp_dev_dt$Habitat <- factor(temp_comp_dev_dt$Habitat, levels = c('Grassland', 'Forest'))

anyNA(temp_comp_dev_dt) #FALSE

#exclude EuAtl from the temporal comparison - this ecoregions exhibited explained deviance < 5% in both periods in all habitats
#!! -> this can be removed when chr to avoid having empty lev in the factor (or use drop levels)
temp_comp_dev_dt <- temp_comp_dev_dt[temp_comp_dev_dt$ECO_NM != "EuAtl_mf", ]

#scale explained deviance so that it is bouned between 0 and 1
temp_comp_dev_dt$Expl_dev_scaled <- with(temp_comp_dev_dt, Expl_dev/100)

#exploratory plot
ggplot(temp_comp_dev_dt, aes(x = Period, y = 100*Expl_dev_scaled, col = ECO_NM, group = ECO_NM)) +
  geom_point() +
  geom_line() +
  facet_wrap(~ Habitat) +
  theme_classic()

#tcomp_dev_mod1 <- lmer(Expl_dev_scaled ~ Period * Habitat + (1 | ECO_NM), data = temp_comp_dev_dt)
#car::Anova(tcomp_dev_mod1)
#lme4::allFit(tcomp_dev_mod1)
#tcomp_dev_mod1_bis <- glmmTMB(Expl_dev_scaled ~ Period * Habitat + (1 | ECO_NM), data = temp_comp_dev_dt, family = gaussian(link = 'identity'))
#rm(tcomp_dev_mod1, tcomp_dev_mod1_bis)

tcomp_dev_mod2 <- glmmTMB(Expl_dev_scaled ~ Period * Habitat + (1 | ECO_NM), data = temp_comp_dev_dt, family = beta_family(link = 'logit'))

tcomp_dev_mod3 <- glmmTMB(Expl_dev_scaled ~ Period + Habitat + (1 | ECO_NM), data = temp_comp_dev_dt, family = beta_family(link = 'logit'))

#no difference between model including stat interaction or not
anova(tcomp_dev_mod3, tcomp_dev_mod2)
anova(tcomp_dev_mod3, tcomp_dev_mod2, ddf = "satterthwaite")
anova(tcomp_dev_mod3, tcomp_dev_mod2, ddf = "kenward-roger")

# -- test interaction, inspect model diagnostics and compute R2

#using tcomp_dev_mod2 (largely comparable with tcomp_dev_mod3)

car::Anova(tcomp_dev_mod2)
performance::r2(tcomp_dev_mod2) #same as Nakagawa
#performance::r2_nakagawa(tcomp_dev_mod2)
check_convergence(tcomp_dev_mod2) #T
check_model(tcomp_dev_mod2)

# -- check predictions
#(predict(tcomp_dev_mod2, re.form = NA, type = 'link') computes estimated means due to fixed-effects - w/o raneff - on the link scale)
tcomp_dev_pred <- data.frame(temp_comp_dev_dt, Fix_mean_link = predict(tcomp_dev_mod2, re.form = NA, type = 'link'))

#extract raneff
tcomp_dev_reff <- ranef(tcomp_dev_mod2)$cond$ECO_NM
tcomp_dev_reff <- setNames(tcomp_dev_reff$`(Intercept)`, nm = row.names(tcomp_dev_reff))

tcomp_dev_pred$Reff <- tcomp_dev_reff[as.character(tcomp_dev_pred$ECO_NM)]

tcomp_dev_pred$Pred_link <- with(tcomp_dev_pred, Fix_mean_link + Reff)
tcomp_dev_pred$Pred_resp <- with(tcomp_dev_pred, plogis(Pred_link))

#all.equal(tcomp_dev_pred$Pred_link, predict(tcomp_dev_mod2, re.form = NULL, type = 'link')) #T
#all.equal(plogis(tcomp_dev_pred$Pred_link), predict(tcomp_dev_mod2, re.form = NULL, type = 'response')) #T

#compare model predictions against observed values
ggplot(tcomp_dev_pred, aes(x = Period, y = 100*Expl_dev_scaled, col = Habitat)) +
  geom_point(pch = 1, size = 2, position = position_dodge2(width = 0.2)) + #empty dots
  geom_point(aes(x = Period, y = 100*Pred_resp), pch = 2, size = 2, position = position_dodge2(width = 0.2)) + #triangles
  geom_point(aes(x = Period, y = 100*plogis(Fix_mean_link)), pch = 4, size = 2, position = position_dodge2(width = 0.2)) + #crosses
  #geom_line() +
  facet_wrap(~ ECO_NM) +
  theme_classic()


# ------------------------------ test temporal differences in deviance attributed to climate

#str(dev_part_grass)

#combine datasets including deviance explained by climate alone in grassland and forest
temp_comp_dev_climate_dt <- rbind(data.frame(dev_part_grass[dev_part_grass$VARIABLE_SET %in% c('climate alone'), ], Habitat = 'Grassland'),
                                 data.frame(dev_part_for[dev_part_for$VARIABLE_SET %in% c('climate alone'), ], Habitat = 'Forest'))


anyNA(temp_comp_dev_climate_dt) #F

#check how many observations per habitat, period and ECO_NM
table(temp_comp_dev_climate_dt$Period, temp_comp_dev_climate_dt$Habitat)
table(temp_comp_dev_climate_dt$Period, temp_comp_dev_climate_dt$Habitat, temp_comp_dev_climate_dt$ECO_NM)


#transform chr to factor
temp_comp_dev_climate_dt$ECO_NM <- factor(temp_comp_dev_climate_dt$ECO_NM, levels = sort(unique(temp_comp_dev_climate_dt$ECO_NM)))
temp_comp_dev_climate_dt$Period <- factor(temp_comp_dev_climate_dt$Period, levels = c('Period1', 'Period2'))
temp_comp_dev_climate_dt$Habitat <- factor(temp_comp_dev_climate_dt$Habitat, levels = c('Grassland', 'Forest'))

str(temp_comp_dev_climate_dt)

#exclude EuAtl_mf from the comparison -> this can be removed when chr to avoid having empty lev in the factor (or use drop levels)
temp_comp_dev_climate_dt <- temp_comp_dev_climate_dt[temp_comp_dev_climate_dt$ECO_NM != 'EuAtl_mf', ]

#rescale explained deviances so that they are bound between 0-1
temp_comp_dev_climate_dt$DEVIANCE <- temp_comp_dev_climate_dt$DEVIANCE/100
temp_comp_dev_climate_dt$DEVIANCE_scaled <- temp_comp_dev_climate_dt$DEVIANCE_scaled/100

#exploratory plot
ggplot(temp_comp_dev_climate_dt, aes(x = Period, y = 100*DEVIANCE_scaled, col = ECO_NM, group = ECO_NM)) +
  geom_point() +
  geom_line() +
  facet_wrap(~ Habitat) +
  theme_classic()


tcomp_dev_climate_mod1 <- glmmTMB(DEVIANCE_scaled ~ Period * Habitat + (1 | ECO_NM), data = temp_comp_dev_climate_dt, family = beta_family(link = 'logit'))

tcomp_dev_climate_mod2 <- glmmTMB(DEVIANCE_scaled ~ Period + Habitat + (1 | ECO_NM), data = temp_comp_dev_climate_dt, family = beta_family(link = 'logit'))

#no difference between model including interaction or not
anova(tcomp_dev_climate_mod2, tcomp_dev_climate_mod1)
anova(tcomp_dev_climate_mod2, tcomp_dev_climate_mod1, ddf = "satterthwaite")
anova(tcomp_dev_climate_mod2, tcomp_dev_climate_mod1, ddf = "kenward-roger")

# -- test interaction, inspect model diagnostics and compute R2

#

car::Anova(tcomp_dev_climate_mod2)
performance::r2(tcomp_dev_climate_mod2) #same as Nakagawa
#performance::r2_nakagawa(tcomp_dev_climate_mod2)
check_convergence(tcomp_dev_climate_mod2) #T
check_model(tcomp_dev_climate_mod2)


#it looks like the mean explained deviance by climate in forests is larger than that in grassland, regardless of the period
with(temp_comp_dev_climate_dt, tapply(DEVIANCE_scaled, INDEX = list(Habitat), mean))

#does using DEVIANCE instead of DEVIANCE_scaled change results?

tcomp_dev_climate_mod3 <- glmmTMB(DEVIANCE ~ Period * Habitat + (1 | ECO_NM), data = temp_comp_dev_climate_dt, family = beta_family(link = 'logit'))

car::Anova(tcomp_dev_climate_mod3)
summary(tcomp_dev_climate_mod3) #yes, the effect of Habitat is no longer significant (only marginally significant

tcomp_dev_climate_mod4 <- glmmTMB(DEVIANCE ~ Period + Habitat + (1 | ECO_NM), data = temp_comp_dev_climate_dt, family = beta_family(link = 'logit'))

car::Anova(tcomp_dev_climate_mod4)
summary(tcomp_dev_climate_mod4) #yes, the effect of Habitat is no longer significant (only marginally significant)


# ------------------------------ test temporal differences in deviance attributed to human pressure

#combine datasets including deviance explained by human alone in grassland and forest
temp_comp_dev_hmi_dt <- rbind(data.frame(dev_part_grass[dev_part_grass$VARIABLE_SET %in% c('human alone'), ], Habitat = 'Grassland'),
                                  data.frame(dev_part_for[dev_part_for$VARIABLE_SET %in% c('human alone'), ], Habitat = 'Forest'))


anyNA(temp_comp_dev_hmi_dt) #F

#transform chr to factor
temp_comp_dev_hmi_dt$ECO_NM <- factor(temp_comp_dev_hmi_dt$ECO_NM, levels = sort(unique(temp_comp_dev_hmi_dt$ECO_NM)))
temp_comp_dev_hmi_dt$Period <- factor(temp_comp_dev_hmi_dt$Period, levels = c('Period1', 'Period2'))
temp_comp_dev_hmi_dt$Habitat <- factor(temp_comp_dev_hmi_dt$Habitat, levels = c('Grassland', 'Forest'))

str(temp_comp_dev_hmi_dt)

#exclude EuAtl_mf from the comparison -> this can be removed when chr to avoid having empty lev in the factor (or use drop levels)
temp_comp_dev_hmi_dt <- temp_comp_dev_hmi_dt[temp_comp_dev_hmi_dt$ECO_NM != 'EuAtl_mf', ]

#rescale explained deviances so that they are bound between 0-1
temp_comp_dev_hmi_dt$DEVIANCE <- temp_comp_dev_hmi_dt$DEVIANCE/100
temp_comp_dev_hmi_dt$DEVIANCE_scaled <- temp_comp_dev_hmi_dt$DEVIANCE_scaled/100

#exploratory plot
ggplot(temp_comp_dev_hmi_dt, aes(x = Period, y = 100*DEVIANCE_scaled, col = ECO_NM, group = ECO_NM)) +
  geom_point() +
  geom_line() +
  facet_wrap(~ Habitat) +
  theme_classic()


tcomp_dev_hmi_mod1 <- glmmTMB(DEVIANCE_scaled ~ Period * Habitat + (1 | ECO_NM), data = temp_comp_dev_hmi_dt, family = beta_family(link = 'logit'))

tcomp_dev_hmi_mod2 <- glmmTMB(DEVIANCE_scaled ~ Period + Habitat + (1 | ECO_NM), data = temp_comp_dev_hmi_dt, family = beta_family(link = 'logit'))

#no difference between model including interaction or not
anova(tcomp_dev_hmi_mod2, tcomp_dev_hmi_mod1)
anova(tcomp_dev_hmi_mod2, tcomp_dev_hmi_mod1, ddf = "satterthwaite")
anova(tcomp_dev_hmi_mod2, tcomp_dev_hmi_mod1, ddf = "kenward-roger")

# -- test interaction, inspect model diagnostics and compute R2

#

car::Anova(tcomp_dev_hmi_mod2)
performance::r2(tcomp_dev_hmi_mod2) #same as Nakagawa
#performance::r2_nakagawa(tcomp_dev_hmi_mod2)
check_convergence(tcomp_dev_hmi_mod2) #T
check_model(tcomp_dev_hmi_mod2)

#model is singular -> zero variance attributed to the random intercept

#check correlation between deviance and scaled deviance
with(temp_comp_dev_hmi_dt, plot(DEVIANCE_scaled, DEVIANCE))
with(temp_comp_dev_hmi_dt, cor(DEVIANCE_scaled, DEVIANCE)) #.608

# -- try to understand why zero variance of the random intercept

#too few data points in each ECO_NM and too little variation of DEVIANCE_explained (?)

ranef(tcomp_dev_hmi_mod2) #these are obviously all zero

#the issue arises when entering Habitat in the model

#with(temp_comp_dev_hmi_dt, tapply(DEVIANCE_scaled, INDEX = list(Period, Habitat, ECO_NM), mean))
with(temp_comp_dev_hmi_dt, table(Habitat, ECO_NM)) #4 out of 11 ecoregions have observations only for 1 habitat type

#variation across ECO_NM means (in sd units)
sd(with(temp_comp_dev_hmi_dt, tapply(DEVIANCE_scaled, INDEX = list(ECO_NM), mean)), na.rm = T) #average scatter about the mean is +- 3%
#sd(with(temp_comp_dev_climate_dt, tapply(DEVIANCE_scaled, INDEX = list(ECO_NM), mean)), na.rm = T)

# -- re-fit model w/o random intercept

tcomp_dev_hmi_mod3 <- glmmTMB(DEVIANCE_scaled ~ Period + Habitat, data = temp_comp_dev_hmi_dt, family = beta_family(link = 'logit'))

summary(tcomp_dev_hmi_mod3)
performance::r2(tcomp_dev_hmi_mod3)

#does using DEVIANCE instead of DEVIANCE_scaled change results?

tcomp_dev_hmi_mod4 <- glmmTMB(DEVIANCE ~ Period * Habitat + (1 | ECO_NM), data = temp_comp_dev_hmi_dt, family = beta_family(link = 'logit'))

car::Anova(tcomp_dev_hmi_mod4)
summary(tcomp_dev_hmi_mod4)

tcomp_dev_hmi_mod5 <- glmmTMB(DEVIANCE ~ Period + Habitat + (1 | ECO_NM), data = temp_comp_dev_hmi_dt, family = beta_family(link = 'logit'))

car::Anova(tcomp_dev_hmi_mod5)
summary(tcomp_dev_hmi_mod5)

performance::r2(tcomp_dev_hmi_mod5)
performance::check_model(tcomp_dev_hmi_mod5)
