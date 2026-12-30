

#This script includes the R code to process and plot GDMs output.

#plot data
library(ggplot2)
library(ggpubr)

#generate tables
library(flextable)
library(officer)


# ---- objects used in plots

#load data.frame with information on ecoregion position along elevation, long and lat gradients
load('/MOTIVATE/GDM_EuropeanEcoregions/tmp_obj/Lon_lat_alt_ecoregions.RData')

#add ECO_NM col to lon_lat_alt_* data.frames
lon_lat_alt_grass$ECO_NM <- row.names(lon_lat_alt_grass)
lon_lat_alt_for$ECO_NM <- row.names(lon_lat_alt_for)

#check ecor names match
identical(expl_dev_gr_def$ECO_NM, expl_dev_gr_fkn$ECO_NM) #T
setdiff(x = lon_lat_alt_grass$ECO_NM, y = unique(expl_dev_gr_def$ECO_NM)) #chr(0)
setdiff(x = unique(expl_dev_gr_def$ECO_NM), y = lon_lat_alt_grass$ECO_NM) #chr(0)

identical(expl_dev_for_def$ECO_NM, expl_dev_for_fkn$ECO_NM) #T
setdiff(x = lon_lat_alt_for$ECO_NM, y = unique(expl_dev_for_def$ECO_NM)) #chr(0)
setdiff(x = unique(expl_dev_for_def$ECO_NM), y = lon_lat_alt_for$ECO_NM) #chr(0)

#get vector of names of ecoregions shared between grassland and forest
ecor_union_nm <- intersect(ecor_grass_nm, ecor_for_nm)
#ecoregions unique to grass
ecor_unq_grass_nm <- setdiff(ecor_grass_nm, ecor_for_nm)
#ecoregions unique to for
ecor_unq_for_nm <- setdiff(ecor_for_nm, ecor_grass_nm)

#levels for ECO_NM
ecor_lev_grass <- c(sort(ecor_union_nm), sort(ecor_unq_grass_nm))
ecor_lev_for <- c(sort(ecor_union_nm), sort(ecor_unq_for_nm))

#create label for manuscript
ecor_grass_label <- setNames(sapply(strsplit(x = ecor_grass_nm, split = '_'), function(i) i[1]), nm = ecor_grass_nm)

ecor_for_label <- setNames(sapply(strsplit(ecor_for_nm, split = '_'), function(i) i[1]), nm = ecor_for_nm)


# ------------------------------ grasslands

# --------------- change in explained deviance

#check explained deviance of the full model is never lower than the deviance explained by reduced models
all(expl_dev_gr_def$Full >= expl_dev_gr_def$NoClimate); all(expl_dev_gr_def$Full >= expl_dev_gr_def$NoHMI) 
all(expl_dev_gr_fkn$Full >= expl_dev_gr_fkn$NoClimate); all(expl_dev_gr_fkn$Full >= expl_dev_gr_fkn$NoHMI) 

#-- default settings

#compute difference between expl dev of the full vs. reduced model
expl_dev_gr_def$Expl_dev_clm <- with(expl_dev_gr_def, Full - NoClimate)
expl_dev_gr_def$Expl_dev_hmi <- with(expl_dev_gr_def, Full - NoHMI)

#compute ratio between dev expl by climate or hmi and total explained deviance (full model)
expl_dev_gr_def$Scaled_expdev_clm <- with(expl_dev_gr_def, Expl_dev_clm/Full)
expl_dev_gr_def$Scaled_expdev_hmi <- with(expl_dev_gr_def, Expl_dev_hmi/Full)

expl_dev_gr_def$Scaled_expdev_clm <- expl_dev_gr_def$Scaled_expdev_clm*100
expl_dev_gr_def$Scaled_expdev_hmi <- expl_dev_gr_def$Scaled_expdev_hmi*100

#-- fixed knots

#compute difference between expl dev of the full vs. reduced model
expl_dev_gr_fkn$Expl_dev_clm <- with(expl_dev_gr_fkn, Full - NoClimate)
expl_dev_gr_fkn$Expl_dev_hmi <- with(expl_dev_gr_fkn, Full - NoHMI)

#compute ratio between dev expl by climate or hmi and total explained deviance (full model)
expl_dev_gr_fkn$Scaled_expdev_clm <- with(expl_dev_gr_fkn, (Expl_dev_clm/Full)*100)
expl_dev_gr_fkn$Scaled_expdev_hmi <- with(expl_dev_gr_fkn, (Expl_dev_hmi/Full)*100)

#-- check correlation between explained deviance under different knots settings
identical(expl_dev_gr_def$Period, expl_dev_gr_fkn$Period) #T

#check range of values
range(expl_dev_gr_def$Full); range(expl_dev_gr_fkn$Full)
range(expl_dev_gr_def$Expl_dev_clm); range(expl_dev_gr_fkn$Expl_dev_clm)
range(expl_dev_gr_def$Expl_dev_hmi); range(expl_dev_gr_fkn$Expl_dev_hmi)

cor(expl_dev_gr_def$Full, expl_dev_gr_fkn$Full) #0.99
cor(expl_dev_gr_def$Expl_dev_clm, expl_dev_gr_fkn$Expl_dev_clm) #0.99
cor(expl_dev_gr_def$Expl_dev_hmi, expl_dev_gr_fkn$Expl_dev_hmi) #0.99

#-- plots difference in explained deviance between Period2 and Period1

#use explained deviance computed under fixed knots settings
P1_exp_dev_gr_fkn <- expl_dev_gr_fkn[expl_dev_gr_fkn$Period == 'Period1', 4:9]
P2_exp_dev_gr_fkn <- expl_dev_gr_fkn[expl_dev_gr_fkn$Period == 'Period2', 4:9]

identical(P1_exp_dev_gr_fkn$ECO_NM, P2_exp_dev_gr_fkn$ECO_NM) #T

Diff_expl_dev_gr <- data.frame(ECO_NM = P1_exp_dev_gr_fkn$ECO_NM,
                               Diff_expdev_clm = P2_exp_dev_gr_fkn$Expl_dev_clm - P1_exp_dev_gr_fkn$Expl_dev_clm,
                               Diff_expdev_hmi = P2_exp_dev_gr_fkn$Expl_dev_hmi - P1_exp_dev_gr_fkn$Expl_dev_hmi,
                               Diff_scdev_clm = P2_exp_dev_gr_fkn$Scaled_expdev_clm - P1_exp_dev_gr_fkn$Scaled_expdev_clm,
                               Diff_scdev_hmi = P2_exp_dev_gr_fkn$Scaled_expdev_hmi - P1_exp_dev_gr_fkn$Scaled_expdev_hmi)

#check ecoregions for which Full explained deviance is < 5% in both periods
which(with(expl_dev_gr_def, tapply(Full, INDEX = list(ECO_NM), max)) < 5) #EuAtl_mf
which(with(expl_dev_gr_fkn, tapply(Full, INDEX = list(ECO_NM), max)) < 5) #EuAtl_mf

#drop results for EuAtl_mf
Diff_expl_dev_gr <- Diff_expl_dev_gr[Diff_expl_dev_gr$ECO_NM != 'EuAtl_mf', ]

Diff_expl_dev_gr$ECO_NM <- factor(Diff_expl_dev_gr$ECO_NM, levels = rev(ecor_lev_grass[ecor_lev_grass != 'EuAtl_mf']))

# -- plot differences in 'raw' and scaled explained deviance

raw_expdev_cl_gr_plot <- ggplot(Diff_expl_dev_gr, aes(x = Diff_expdev_clm, y = ECO_NM)) +
  geom_vline(xintercept = 0, col = 'gray', linetype = 'dashed') +
  geom_segment(aes(x = 0, xend = Diff_expdev_clm, yend = ECO_NM)) +
  geom_point(col = "#009E73", size = 4) +
  scale_y_discrete(labels = ecor_grass_label) +
  ylab(NULL) + xlab('Temporal difference in explained deviance') +
  ggtitle('Climate') +
  theme_pubr() +
  theme(title = element_text(size = 18), axis.title.x = element_text(size = 16), axis.text.y.left = element_text(size = 16))

scl_expdev_cl_gr_plot <- ggplot(Diff_expl_dev_gr, aes(x = Diff_scdev_clm, y = ECO_NM)) +
  geom_vline(xintercept = 0, col = 'gray', linetype = 'dashed') +
  geom_segment(aes(x = 0, xend = Diff_scdev_clm, yend = ECO_NM)) +
  geom_point(col = "#009E73", size = 4) +
  scale_y_discrete(labels = ecor_grass_label) +
  ylab(NULL) + xlab('Temporal difference in scaled exp. dev.') +
  ggtitle('Climate') +
  theme_pubr() +
  theme(title = element_text(size = 18), axis.title.x = element_text(size = 16), axis.text.y.left = element_text(size = 16))

raw_expdev_hmi_gr_plot <- ggplot(Diff_expl_dev_gr, aes(x = Diff_expdev_hmi, y = ECO_NM)) +
  geom_vline(xintercept = 0, col = 'gray', linetype = 'dashed') +
  geom_segment(aes(x = 0, xend = Diff_expdev_hmi, yend = ECO_NM)) +
  geom_point(col = "#009E73", size = 4) +
  scale_y_discrete(labels = ecor_grass_label) +
  ylab(NULL) + xlab('Temporal difference in explained deviance') +
  ggtitle('Human pressures') +
  theme_pubr() +
  theme(title = element_text(size = 18), axis.title.x = element_text(size = 16), axis.text.y.left = element_text(size = 16))

scl_expdev_hmi_gr_plot <- ggplot(Diff_expl_dev_gr, aes(x = Diff_scdev_hmi, y = ECO_NM)) +
  geom_vline(xintercept = 0, col = 'gray', linetype = 'dashed') +
  geom_segment(aes(x = 0, xend = Diff_scdev_hmi, yend = ECO_NM)) +
  geom_point(col = "#009E73", size = 4) +
  scale_y_discrete(labels = ecor_grass_label) +
  ylab(NULL) + xlab('Temporal difference in scaled exp. dev.') +
  ggtitle('Human pressures') +
  theme_pubr() +
  theme(title = element_text(size = 18), axis.title.x = element_text(size = 16), axis.text.y.left = element_text(size = 16))

ggarrange(raw_expdev_cl_gr_plot, raw_expdev_hmi_gr_plot, nrow = 1)

ggarrange(scl_expdev_cl_gr_plot, scl_expdev_hmi_gr_plot, nrow = 1)


# --------------- temporal change in splines' shape


#scale splines' value of a given predictor by the max observed across periods for that predictor

#default settings

isplines_def_grass_dtf <- do.call(rbind, lapply(isplines_grass_def, function(dtf) {
  
  #compute max value of estimated spline for each variable
  max_ispl <- tapply(dtf[['Values_y']], INDEX = list(dtf[['Variable_x']]), max)
  
  #add column with max estimated value of isplines
  dtf[['Max_y_value']] <- as.double(unname(max_ispl[dtf[['Variable_x']]]))
  
  #add column with scaled values of estimated splines
  dtf[['Scaled_y_values']] <- dtf[['Values_y']]/dtf[['Max_y_value']]
  
  #return result
  return(dtf)
  
}))

row.names(isplines_def_grass_dtf) <- as.character(seq_len(nrow(isplines_def_grass_dtf)))

#fixed knots

isplines_fkn_grass_dtf <- do.call(rbind, lapply(isplines_grass_fkn, function(dtf) {
  
  #compute max value of estimated spline for each variable
  max_ispl <- tapply(dtf[['Values_y']], INDEX = list(dtf[['Variable_x']]), max)
  
  #add column with max estimated value of isplines
  dtf[['Max_y_value']] <- as.double(unname(max_ispl[dtf[['Variable_x']]]))
  
  #add column with scaled values of estimated splines
  dtf[['Scaled_y_values']] <- dtf[['Values_y']]/dtf[['Max_y_value']]
  
  #return result
  return(dtf)
  
}))

row.names(isplines_fkn_grass_dtf) <- as.character(seq_len(nrow(isplines_fkn_grass_dtf)))


#compare splines' shape between default and fixed knots settings

isplines_grass_comp <- rbind(data.frame(isplines_def_grass_dtf, Setting = 'Default'),
                             data.frame(isplines_fkn_grass_dtf, Setting = 'Fixed_knots'))

#check NAs or NaN
anyNA(isplines_grass_comp) #F
any(is.nan(isplines_grass_comp$Values_y)) #F
any(is.nan(isplines_grass_comp$Scaled_y_values)) #F
any(is.infinite(isplines_grass_comp$Scaled_y_values)) #F

ggplot(isplines_grass_comp, aes(x = Values_x, y = Values_y, col = Period)) +
  geom_line(aes(linetype = Setting)) +
  scale_color_manual(values = c('Period1' = 'gray', 'Period2' = 'purple')) +
  facet_grid(ECO_NM ~ Variable_x, scales = 'free') +
  theme_pubr()

#in this case, splines are not comparable because they are scaled by a different maximum
ggplot(isplines_grass_comp, aes(x = Values_x, y = Scaled_y_values, col = Period)) +
  geom_line(aes(linetype = Setting)) +
  scale_color_manual(values = c('Period1' = 'gray', 'Period2' = 'purple')) +
  facet_grid(ECO_NM ~ Variable_x, scales = 'free') +
  theme_pubr()
  

#plot splines computed with fixed knots and highlight the area within which they can be compared

#combine the 'common range' of the different ecoregions into a single data.frame

com_rng_gr_dtf <- do.call(rbind, lapply(names(com_rng_gr), function(eco_nm) {
  
  dtf <- com_rng_gr[[eco_nm]]
  
  dtf$ECO_NM <- eco_nm
  
  return(dtf)
  
  }))


com_rng_gr_dtf <- tidyr::pivot_longer(data = com_rng_gr_dtf, cols = -c(Stats, ECO_NM), names_to = 'Variable_x', values_to = 'Value')

com_rng_gr_dtf <- as.data.frame(tidyr::pivot_wider(com_rng_gr_dtf, names_from = Stats, values_from = Value))

#check differences in names' variables between com_rng_gr_dtf and isplines_fkn_grass_dtf
setdiff(unique(com_rng_gr_dtf$Variable_x), unique(isplines_fkn_grass_dtf$Variable_x)) #Geo_dist
setdiff(unique(isplines_fkn_grass_dtf$Variable_x), unique(com_rng_gr_dtf$Variable_x)) #Geographic

#modify Geo_dist
com_rng_gr_dtf$Variable_x[com_rng_gr_dtf$Variable_x == 'Geo_dist'] <- "Geographic"

#drop EuAtl_mf
com_rng_gr_dtf <- com_rng_gr_dtf[com_rng_gr_dtf$ECO_NM != "EuAtl_mf", ]
isplines_fkn_grass_dtf <- isplines_fkn_grass_dtf[isplines_fkn_grass_dtf$ECO_NM != "EuAtl_mf", ]

#transf ECO_NM to factor
com_rng_gr_dtf$ECO_NM <- factor(com_rng_gr_dtf$ECO_NM, levels = unique(com_rng_gr_dtf$ECO_NM))
isplines_fkn_grass_dtf$ECO_NM <- factor(isplines_fkn_grass_dtf$ECO_NM, levels = unique(isplines_fkn_grass_dtf$ECO_NM))

#create two plots: one including climate and hmi and another for the other predictors

# -- climate and hmi
com_rng_gr_cl_hmi_dtf <- com_rng_gr_dtf[com_rng_gr_dtf$Variable_x %in% c('Prcp', 'Tavg', 'Hmi_value'), ]
isplfkn_clhmi_grass_dtf <- isplines_fkn_grass_dtf[isplines_fkn_grass_dtf$Variable_x %in% c('Prcp', 'Tavg', 'Hmi_value'), ]

com_rng_gr_cl_hmi_dtf$Variable_x <- factor(com_rng_gr_cl_hmi_dtf$Variable_x, levels = c('Tavg', 'Prcp', 'Hmi_value'))
isplfkn_clhmi_grass_dtf$Variable_x <- factor(isplfkn_clhmi_grass_dtf$Variable_x, levels = c('Tavg', 'Prcp', 'Hmi_value'))

spl_cl_hmi_grass_plot <- ggplot(isplfkn_clhmi_grass_dtf, aes(x = Values_x, y = Scaled_y_values, col = Period, group = Period)) +
  geom_rect(data = com_rng_gr_cl_hmi_dtf,
            aes(xmin = Min, xmax = Max, ymin = -Inf, ymax = Inf), inherit.aes = F, fill = 'lightsalmon', alpha = 0.15) +
  geom_line(lwd = 1.5) +
  scale_color_manual(values = c('Period1' = 'gray', 'Period2' = 'purple'),
                     labels = c('Period1' = '1980-1999', 'Period2' = '2000-2022')) +
  facet_grid(ECO_NM ~ Variable_x, scales = 'free', 
             labeller = labeller(Variable_x = c('Tavg' = 'Temperature (C°)',
                                                'Prcp' = 'Precipitation (mm)',
                                                'Hmi_value' = 'Human pressures'),
                                 ECO_NM = ecor_grass_label[ecor_grass_label != 'EuAtl'])) +
  ylab('Partial ecological distance (scaled)') + xlab(NULL) + ggtitle('Grassland') +
  theme_pubr() +
  theme(legend.text = element_text(size = 16), legend.title = element_text(size = 18),
        axis.title.y = element_text(size = 16), strip.text.y.right = element_text(size = 14),
        strip.text.x.top = element_text(size = 16), legend.position = 'bottom', plot.title = element_text(size = 20))


ggsave(plot = spl_cl_hmi_grass_plot, filename = 'Results_figs/Splines_cl_hmi_grass.jpeg', device = 'jpeg',
       width = 26, height = 32, units = 'cm', dpi = 300)


# -- remaining predictors
com_rng_gr_rem_dtf <- com_rng_gr_dtf[!com_rng_gr_dtf$Variable_x %in% c('Prcp', 'Tavg', 'Hmi_value'), ]
isplfkn_rem_grass_dtf <- isplines_fkn_grass_dtf[!isplines_fkn_grass_dtf$Variable_x %in% c('Prcp', 'Tavg', 'Hmi_value'), ]

com_rng_gr_rem_dtf$Variable_x <- factor(com_rng_gr_rem_dtf$Variable_x, levels = unique(com_rng_gr_rem_dtf$Variable_x))
isplfkn_rem_grass_dtf$Variable_x <- factor(isplfkn_rem_grass_dtf$Variable_x, levels = unique(com_rng_gr_rem_dtf$Variable_x))


spl_rem_grass_plot <- ggplot(isplfkn_rem_grass_dtf, aes(x = Values_x, y = Scaled_y_values, col = Period, group = Period)) +
  geom_rect(data = com_rng_gr_rem_dtf,
            aes(xmin = Min, xmax = Max, ymin = -Inf, ymax = Inf), inherit.aes = F, fill = 'lightsalmon', alpha = 0.15) +
  geom_line(lwd = 1.5) +
  scale_color_manual(values = c('Period1' = 'gray', 'Period2' = 'purple'),
                     labels = c('Period1' = '1980-1999', 'Period2' = '2000-2022')) +
  facet_grid(ECO_NM ~ Variable_x, scales = 'free', 
             labeller = labeller(Variable_x = c('Geographic' = 'Geo. distance (m)',
                                                'Releve_area_m2' = 'Plot size (m^2)',
                                                'Roughness' = 'Surface ruggedness'),
                                 ECO_NM = ecor_grass_label[ecor_grass_label != 'EuAtl'])) +
  ylab('Partial ecological distance (scaled)') + xlab(NULL) + ggtitle('Grassland') +
  theme_pubr() +
  theme(legend.text = element_text(size = 16), legend.title = element_text(size = 18),
        axis.title.y = element_text(size = 16), strip.text.y.right = element_text(size = 14),
        strip.text.x.top = element_text(size = 16), legend.position = 'bottom', plot.title = element_text(size = 20))


ggsave(plot = spl_rem_grass_plot, filename = 'Results_figs/Splines_rem_grass.jpeg', device = 'jpeg',
       width = 26, height = 32, units = 'cm', dpi = 300)


# ------------------------------ forests

# --------------- change in explained deviance

#check explained deviance of the full model is never lower than the deviance explained by reduced models
all(expl_dev_for_def$Full >= expl_dev_for_def$NoClimate); all(expl_dev_for_def$Full >= expl_dev_for_def$NoHMI) 
all(expl_dev_for_fkn$Full >= expl_dev_for_fkn$NoClimate); all(expl_dev_for_fkn$Full >= expl_dev_for_fkn$NoHMI)

#-- default settings

#compute difference between expl dev of the full vs. reduced model
expl_dev_for_def$Expl_dev_clm <- with(expl_dev_for_def, Full - NoClimate)
expl_dev_for_def$Expl_dev_hmi <- with(expl_dev_for_def, Full - NoHMI)

#compute ratio between dev expl by climate or hmi and total explained deviance (full model)
expl_dev_for_def$Scaled_expdev_clm <- with(expl_dev_for_def, (Expl_dev_clm/Full)*100)
expl_dev_for_def$Scaled_expdev_hmi <- with(expl_dev_for_def, (Expl_dev_hmi/Full)*100)

#-- fixed knots

#compute difference between expl dev of the full vs. reduced model
expl_dev_for_fkn$Expl_dev_clm <- with(expl_dev_for_fkn, Full - NoClimate)
expl_dev_for_fkn$Expl_dev_hmi <- with(expl_dev_for_fkn, Full - NoHMI)

#compute ratio between dev expl by climate or hmi and total explained deviance (full model)
expl_dev_for_fkn$Scaled_expdev_clm <- with(expl_dev_for_fkn, (Expl_dev_clm/Full)*100)
expl_dev_for_fkn$Scaled_expdev_hmi <- with(expl_dev_for_fkn, (Expl_dev_hmi/Full)*100)

#-- check correlation between explained deviance under different knots settings
identical(expl_dev_for_def$Period, expl_dev_for_fkn$Period) #T

#check range of values
range(expl_dev_for_def$Full); range(expl_dev_for_fkn$Full)
range(expl_dev_for_def$Expl_dev_clm); range(expl_dev_for_fkn$Expl_dev_clm)
range(expl_dev_for_def$Expl_dev_hmi); range(expl_dev_for_fkn$Expl_dev_hmi)

cor(expl_dev_for_def$Full, expl_dev_for_fkn$Full) #0.99
cor(expl_dev_for_def$Expl_dev_clm, expl_dev_for_fkn$Expl_dev_clm) #0.99
cor(expl_dev_for_def$Expl_dev_hmi, expl_dev_for_fkn$Expl_dev_hmi) #0.99

#-- plots difference in explained deviance between Period2 and Period1

#use explained deviance computed under fixed knots settings
P1_exp_dev_for_fkn <- expl_dev_for_fkn[expl_dev_for_fkn$Period == 'Period1', 4:9]
P2_exp_dev_for_fkn <- expl_dev_for_fkn[expl_dev_for_fkn$Period == 'Period2', 4:9]

identical(P1_exp_dev_for_fkn$ECO_NM, P2_exp_dev_for_fkn$ECO_NM) #T

Diff_expl_dev_for <- data.frame(ECO_NM = P1_exp_dev_for_fkn$ECO_NM,
                                Diff_expdev_clm = P2_exp_dev_for_fkn$Expl_dev_clm - P1_exp_dev_for_fkn$Expl_dev_clm,
                                Diff_expdev_hmi = P2_exp_dev_for_fkn$Expl_dev_hmi - P1_exp_dev_for_fkn$Expl_dev_hmi,
                                Diff_scdev_clm = P2_exp_dev_for_fkn$Scaled_expdev_clm - P1_exp_dev_for_fkn$Scaled_expdev_clm,
                                Diff_scdev_hmi = P2_exp_dev_for_fkn$Scaled_expdev_hmi - P1_exp_dev_for_fkn$Scaled_expdev_hmi
                                )

#check ecoregions for which Full explained deviance is < 5% in both periods
which(with(expl_dev_for_def, tapply(Full, INDEX = list(ECO_NM), max)) < 5) #EuAtl_mf
which(with(expl_dev_for_fkn, tapply(Full, INDEX = list(ECO_NM), max)) < 5) #EuAtl_mf

#drop results for EuAtl_mf
Diff_expl_dev_for <- Diff_expl_dev_for[Diff_expl_dev_for$ECO_NM != 'EuAtl_mf', ]

Diff_expl_dev_for$ECO_NM <- factor(Diff_expl_dev_for$ECO_NM, levels = rev(ecor_lev_for[ecor_lev_for != 'EuAtl_mf']))

# -- plot differences in 'raw' and scaled explained deviance

raw_expdev_cl_for_plot <- ggplot(Diff_expl_dev_for, aes(x = Diff_expdev_clm, y = ECO_NM)) +
  geom_vline(xintercept = 0, col = 'gray', linetype = 'dashed') +
  geom_segment(aes(x = 0, xend = Diff_expdev_clm, yend = ECO_NM)) +
  geom_point(col = "#A6761D", size = 4) +
  scale_y_discrete(labels = ecor_for_label) +
  ylab(NULL) + xlab('Temporal difference in explained deviance') +
  ggtitle('Climate') +
  theme_pubr() +
  theme(title = element_text(size = 18), axis.title.x = element_text(size = 16), axis.text.y.left = element_text(size = 16))

scl_expdev_cl_for_plot <- ggplot(Diff_expl_dev_for, aes(x = Diff_scdev_clm, y = ECO_NM)) +
  geom_vline(xintercept = 0, col = 'gray', linetype = 'dashed') +
  geom_segment(aes(x = 0, xend = Diff_scdev_clm, yend = ECO_NM)) +
  geom_point(col = "#A6761D", size = 4) +
  scale_y_discrete(labels = ecor_for_label) +
  ylab(NULL) + xlab('Temporal difference in scaled exp. dev.') +
  ggtitle('Climate') +
  theme_pubr() +
  theme(title = element_text(size = 18), axis.title.x = element_text(size = 16), axis.text.y.left = element_text(size = 16))

raw_expdev_hmi_for_plot <- ggplot(Diff_expl_dev_for, aes(x = Diff_expdev_hmi, y = ECO_NM)) +
  geom_vline(xintercept = 0, col = 'gray', linetype = 'dashed') +
  geom_segment(aes(x = 0, xend = Diff_expdev_hmi, yend = ECO_NM)) +
  geom_point(col = "#A6761D", size = 4) +
  scale_y_discrete(labels = ecor_for_label) +
  ylab(NULL) + xlab('Temporal difference in explained deviance') +
  ggtitle('Human pressures') +
  theme_pubr() +
  theme(title = element_text(size = 18), axis.title.x = element_text(size = 16), axis.text.y.left = element_text(size = 16))

scl_expdev_hmi_for_plot <- ggplot(Diff_expl_dev_for, aes(x = Diff_scdev_hmi, y = ECO_NM)) +
  geom_vline(xintercept = 0, col = 'gray', linetype = 'dashed') +
  geom_segment(aes(x = 0, xend = Diff_scdev_hmi, yend = ECO_NM)) +
  geom_point(col = "#A6761D", size = 4) +
  scale_y_discrete(labels = ecor_for_label) +
  ylab(NULL) + xlab('Temporal difference in scaled exp. dev.') +
  ggtitle('Human pressures') +
  theme_pubr() +
  theme(title = element_text(size = 18), axis.title.x = element_text(size = 16), axis.text.y.left = element_text(size = 16))

ggarrange(raw_expdev_cl_for_plot, scl_expdev_cl_for_plot, nrow = 1)

ggarrange(raw_expdev_hmi_for_plot, scl_expdev_hmi_for_plot)

# --------------- temporal change in splines' shape


#scale splines' value of a given predictor by the max observed across periods for that predictor

#default settings

isplines_def_for_dtf <- do.call(rbind, lapply(isplines_for_def, function(dtf) {
  
  #compute max value of estimated spline for each variable
  max_ispl <- tapply(dtf[['Values_y']], INDEX = list(dtf[['Variable_x']]), max)
  
  #add column with max estimated value of isplines
  dtf[['Max_y_value']] <- as.double(unname(max_ispl[dtf[['Variable_x']]]))
  
  #add column with scaled values of estimated splines
  dtf[['Scaled_y_values']] <- dtf[['Values_y']]/dtf[['Max_y_value']]
  
  #return result
  return(dtf)
  
}))

row.names(isplines_def_for_dtf) <- as.character(seq_len(nrow(isplines_def_for_dtf)))

#fixed knots

isplines_fkn_for_dtf <- do.call(rbind, lapply(isplines_for_fkn, function(dtf) {
  
  #compute max value of estimated spline for each variable
  max_ispl <- tapply(dtf[['Values_y']], INDEX = list(dtf[['Variable_x']]), max)
  
  #add column with max estimated value of isplines
  dtf[['Max_y_value']] <- as.double(unname(max_ispl[dtf[['Variable_x']]]))
  
  #add column with scaled values of estimated splines
  dtf[['Scaled_y_values']] <- dtf[['Values_y']]/dtf[['Max_y_value']]
  
  #return result
  return(dtf)
  
}))

row.names(isplines_fkn_for_dtf) <- as.character(seq_len(nrow(isplines_fkn_for_dtf)))

#compare splines' shape between default and fixed knots settings

isplines_for_comp <- rbind(data.frame(isplines_def_for_dtf, Setting = 'Default'),
                           data.frame(isplines_fkn_for_dtf, Setting = 'Fixed_knots'))

#check NAs or NaN
anyNA(isplines_for_comp) #F
any(is.nan(isplines_for_comp$Values_y)) #F
any(is.nan(isplines_for_comp$Scaled_y_values)) #F
any(is.infinite(isplines_for_comp$Scaled_y_values)) #F

ggplot(isplines_for_comp, aes(x = Values_x, y = Values_y, col = Period)) +
  geom_line(aes(linetype = Setting)) +
  scale_color_manual(values = c('Period1' = 'gray', 'Period2' = 'purple')) +
  facet_grid(ECO_NM ~ Variable_x, scales = 'free') +
  theme_pubr()


#plot splines computed with fixed knots and highlight the area within which they can be compared

#combine the 'common range' of the different ecoregions into a single data.frame

com_rng_for_dtf <- do.call(rbind, lapply(names(com_rng_for), function(eco_nm) {
  
  dtf <- com_rng_for[[eco_nm]]
  
  dtf$ECO_NM <- eco_nm
  
  return(dtf)
  
  }))

com_rng_for_dtf <- tidyr::pivot_longer(data = com_rng_for_dtf, cols = -c(Stats, ECO_NM), names_to = 'Variable_x',
                                       values_to = 'Value')


com_rng_for_dtf <- as.data.frame(tidyr::pivot_wider(data = com_rng_for_dtf, names_from = Stats, values_from = Value))

#modify Geo_dist
com_rng_for_dtf$Variable_x[com_rng_for_dtf$Variable_x == 'Geo_dist'] <- 'Geographic'

#drop EuAtl_mf
com_rng_for_dtf <- com_rng_for_dtf[com_rng_for_dtf$ECO_NM != 'EuAtl_mf', ]
isplines_fkn_for_dtf <- isplines_fkn_for_dtf[isplines_fkn_for_dtf$ECO_NM != 'EuAtl_mf', ]

#transform ECO_NM to factor
com_rng_for_dtf$ECO_NM <- factor(com_rng_for_dtf$ECO_NM, levels = unique(com_rng_for_dtf$ECO_NM))
isplines_fkn_for_dtf$ECO_NM <- factor(isplines_fkn_for_dtf$ECO_NM, levels = unique(isplines_fkn_for_dtf$ECO_NM))

#create two plots: one including climate and hmi and another for the other predictors

# -- climate and hmi
com_rng_for_cl_hmi_dtf <- com_rng_for_dtf[com_rng_for_dtf$Variable_x %in% c('Prcp', 'Tavg', 'Hmi_value'), ]
isplfkn_clhmi_for_dtf <- isplines_fkn_for_dtf[isplines_fkn_for_dtf$Variable_x %in% c('Prcp', 'Tavg', 'Hmi_value'), ]

com_rng_for_cl_hmi_dtf$Variable_x <- factor(com_rng_for_cl_hmi_dtf$Variable_x, levels = c('Tavg', 'Prcp', 'Hmi_value'))
isplfkn_clhmi_for_dtf$Variable_x <- factor(isplfkn_clhmi_for_dtf$Variable_x, levels = c('Tavg', 'Prcp', 'Hmi_value')) 

spl_cl_hmi_for_plot <- ggplot(isplfkn_clhmi_for_dtf, aes(x = Values_x, y = Scaled_y_values, col = Period, group = Period)) +
  geom_rect(data = com_rng_for_cl_hmi_dtf,
            aes(xmin = Min, xmax = Max, ymin = -Inf, ymax = Inf), inherit.aes = F, fill = 'lightsalmon', alpha = 0.15) +
  geom_line(lwd = 1.5) +
  scale_color_manual(values = c('Period1' = 'gray', 'Period2' = 'purple'),
                     labels = c('Period1' = '1980-1999', 'Period2' = '2000-2022')) +
  facet_grid(ECO_NM ~ Variable_x, scales = 'free', 
             labeller = labeller(Variable_x = c('Tavg' = 'Temperature (C°)',
                                                'Prcp' = 'Precipitation (mm)',
                                                'Hmi_value' = 'Human pressures'),
                                 ECO_NM = ecor_for_label[ecor_for_label != 'EuAtl'])) +
  ylab('Partial ecological distance (scaled)') + xlab(NULL) + ggtitle('Forest') +
  theme_pubr() +
  theme(legend.text = element_text(size = 16), legend.title = element_text(size = 18),
        axis.title.y = element_text(size = 16), strip.text.y.right = element_text(size = 14),
        strip.text.x.top = element_text(size = 16), legend.position = 'bottom', plot.title = element_text(size = 20))

ggsave(plot = spl_cl_hmi_for_plot, filename = 'Results_figs/Splines_cl_hmi_for.jpeg', device = 'jpeg',
       width = 26, height = 32, units = 'cm', dpi = 300)


# -- remaining predictors
com_rng_for_rem_dtf <- com_rng_for_dtf[!com_rng_for_dtf$Variable_x %in% c('Prcp', 'Tavg', 'Hmi_value'), ]
isplfkn_rem_for_dtf <- isplines_fkn_for_dtf[!isplines_fkn_for_dtf$Variable_x %in% c('Prcp', 'Tavg', 'Hmi_value'), ]

com_rng_for_rem_dtf$Variable_x <- factor(com_rng_for_rem_dtf$Variable_x, levels = unique(com_rng_for_rem_dtf$Variable_x))
isplfkn_rem_for_dtf$Variable_x <- factor(isplfkn_rem_for_dtf$Variable_x, levels = unique(isplfkn_rem_for_dtf$Variable_x))


spl_rem_for_plot <- ggplot(isplfkn_rem_for_dtf, aes(x = Values_x, y = Scaled_y_values, col = Period, group = Period)) +
  geom_rect(data = com_rng_for_rem_dtf,
            aes(xmin = Min, xmax = Max, ymin = -Inf, ymax = Inf), inherit.aes = F, fill = 'lightsalmon', alpha = 0.15) +
  geom_line(lwd = 1.5) +
  scale_color_manual(values = c('Period1' = 'gray', 'Period2' = 'purple'),
                     labels = c('Period1' = '1980-1999', 'Period2' = '2000-2022')) +
  facet_grid(ECO_NM ~ Variable_x, scales = 'free', 
             labeller = labeller(Variable_x = c('Geographic' = 'Geo. distance (m)',
                                                'Releve_area_m2' = 'Plot size (m^2)',
                                                'Roughness' = 'Surface ruggedness'),
                                 ECO_NM = ecor_for_label[ecor_for_label != 'EuAtl'])) +
  ylab('Partial ecological distance (scaled)') + xlab(NULL) + ggtitle('Forest') +
  theme_pubr() +
  theme(legend.text = element_text(size = 16), legend.title = element_text(size = 18),
        axis.title.y = element_text(size = 16), strip.text.y.right = element_text(size = 14),
        strip.text.x.top = element_text(size = 16), legend.position = 'bottom', plot.title = element_text(size = 20))


ggsave(plot = spl_rem_for_plot, filename = 'Results_figs/Splines_rem_for.jpeg', device = 'jpeg',
       width = 26, height = 32, units = 'cm', dpi = 300)


# ----------------- combine plots of explained deviance for the two habitats

#raw explained deviance

raw_xlim_cl <- c(-7.5, 3.5)
raw_xlim_hmi <- c(-0.5, 2)

comb_raw_gr <- ggarrange(raw_expdev_cl_gr_plot +
                           xlab(NULL) +
                           xlim(raw_xlim_cl),
                         raw_expdev_hmi_gr_plot +
                           xlab(NULL) +
                           xlim(raw_xlim_hmi), nrow = 1)

comb_raw_gr <- annotate_figure(comb_raw_gr, top = text_grob('Grassland', size = 24))

comb_raw_for <- ggarrange(raw_expdev_cl_for_plot +
                            xlim(raw_xlim_cl) + xlab(NULL),
                          raw_expdev_hmi_for_plot +
                            xlim(raw_xlim_hmi) + xlab(NULL), nrow = 1)

comb_raw_for <- annotate_figure(comb_raw_for, top = text_grob('Forest', size = 24),
                                bottom = text_grob('Change in explained deviance between periods', size = 22))

comb_raw_gr_for <- ggarrange(comb_raw_gr, comb_raw_for, ncol = 1)

ggsave(plot = comb_raw_gr_for, filename = 'Results_figs/Raw_exp_dev_comb.jpeg', device = 'jpeg',
       width = 26, height = 32, units = 'cm', dpi = 300)

#scaled explained deviance

sc_xlim_cl <- c(-48, 9)
sc_xlim_hmi <- c(-9, 21)

comb_sc_gr <- ggarrange(scl_expdev_cl_gr_plot +
                          xlab(NULL) +
                          xlim(sc_xlim_cl),
                        scl_expdev_hmi_gr_plot +
                          xlab(NULL) +
                          xlim(sc_xlim_hmi), nrow = 1)


comb_sc_gr <- annotate_figure(comb_sc_gr, top = text_grob('Grassland', size = 24))

comb_sc_for <- ggarrange(scl_expdev_cl_for_plot +
                           xlim(sc_xlim_cl) + xlab(NULL),
                         scl_expdev_hmi_for_plot +
                           xlim(sc_xlim_hmi) + xlab(NULL), nrow = 1)

comb_sc_for <- annotate_figure(comb_sc_for, top = text_grob('Forest', size = 24),
                               bottom = text_grob('Change in (scaled) explained deviance between periods', size = 22))

comb_sc_gr_for <- ggarrange(comb_sc_gr, comb_sc_for, ncol = 1)

ggsave(plot = comb_sc_gr_for, filename = 'Results_figs/Scl_exp_dev_comb.jpeg', device = 'jpeg',
       width = 26, height = 32, units = 'cm', dpi = 300)


# ----------------- generate tables with explained deviance

# -- grassland

exp_dev_gr_tab <- expl_dev_gr_fkn[c('ECO_NM', 'Period', 'Full', 'Expl_dev_clm', 'Expl_dev_hmi', 'Scaled_expdev_clm', 'Scaled_expdev_hmi')]

#cbind(exp_dev_gr_tab$ECO_NM, unname(ecor_grass_label[exp_dev_gr_tab$ECO_NM]))
exp_dev_gr_tab$ECO_NM <- unname(ecor_grass_label[exp_dev_gr_tab$ECO_NM])

colnames(exp_dev_gr_tab) <- c('Ecoregion', 'Period', 'Total expl. dev.',
                              'Expl. dev. - Clim.', 'Expl. dev. - H.Pr.',
                              'Sc. dev. - Clim.', 'Sc. dev. - H.Pr.')


#transform to flextable
exp_dev_gr_tab <- flextable(exp_dev_gr_tab)
#round to 1st digit
exp_dev_gr_tab <- colformat_double(exp_dev_gr_tab, digits = 1)
#bold header
exp_dev_gr_tab <- bold(exp_dev_gr_tab, bold = TRUE, part = 'header')
#cell merging
exp_dev_gr_tab <- merge_v(exp_dev_gr_tab, j = ~ Ecoregion)
#bottom border
exp_dev_gr_tab <- border_inner_h(exp_dev_gr_tab, border = fp_border(color="gray", width = 1), part = 'body')
#autofit
exp_dev_gr_tab <- set_table_properties(x = exp_dev_gr_tab, layout = 'autofit', width = 1)
#save output
save_as_docx(exp_dev_gr_tab, path = 'Results_tabs/Exp_dev_grass.docx')

# -- forest

exp_dev_for_tab <- expl_dev_for_fkn[c('ECO_NM', 'Period', 'Full', 'Expl_dev_clm', 'Expl_dev_hmi', 'Scaled_expdev_clm', 'Scaled_expdev_hmi')]

#cbind(exp_dev_for_tab$ECO_NM, unname(ecor_for_label[exp_dev_for_tab$ECO_NM]))
exp_dev_for_tab$ECO_NM <- unname(ecor_for_label[exp_dev_for_tab$ECO_NM])

colnames(exp_dev_for_tab) <- c('Ecoregion', 'Period', 'Total expl. dev.',
                               'Expl. dev. - Clim.', 'Expl. dev. - H.Pr.',
                               'Sc. dev. - Clim.', 'Sc. dev. - H.Pr.')

#transform to flextable
exp_dev_for_tab <- flextable(exp_dev_for_tab)
#round to 1st digit
exp_dev_for_tab <- colformat_double(exp_dev_for_tab, digits = 1)
#bold header
exp_dev_for_tab <- bold(exp_dev_for_tab, bold = T, part = 'header')
#cell merging
exp_dev_for_tab <- merge_v(exp_dev_for_tab, j = ~ Ecoregion)
#bottom border
exp_dev_for_tab <- border_inner_h(exp_dev_for_tab, border = fp_border(color="gray", width = 1), part = 'body')
#autofit
exp_dev_for_tab <- set_table_properties(x = exp_dev_for_tab, layout = 'autofit', width = 1)
#save output
save_as_docx(exp_dev_for_tab, path = 'Results_tabs/Exp_dev_for.docx')


