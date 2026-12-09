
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


# ------------------------------ test temporal differences in deviance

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
temp_comp_dev_dt <- temp_comp_dev_dt[temp_comp_dev_dt$ECO_NM != "EuAtl_mf", ]

#scale explained deviance so that it is bouned between 0 and 1
temp_comp_dev_dt$Expl_dev_scaled <- with(temp_comp_dev_dt, Expl_dev/100)

#exploratory analysis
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

#-- test interaction, inspect model diagnostics and compute R2

#using tcomp_dev_mod2 (largely comparable with tcomp_dev_mod3)

car::Anova(tcomp_dev_mod2)
performance::r2(tcomp_dev_mod2) #same as Nakagawa
#performance::r2_nakagawa(tcomp_dev_mod2)
check_convergence(tcomp_dev_mod2) #T
check_model(tcomp_dev_mod2)

#check predictions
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







