
#This script includes the R code to fit GDMs and compute deviance partitions for climate and HMI for each grassland and forest ecoregion

#GDMs are fitted using the gdm function (gdm R package) and including the following predictors:
#Temperature, Precipitation, Human Modification Index, Topographic Roughness, Geographic Distance and (difference) in Plot Size

#GDMs are fitted leaving arguments for number of splines basis functions and knots at their default values (3 basis functions and 3 knots, min, median and max of the predictor),
#as well as fixing the knots positions between periods (knots were computed in the R project for data preparation)

#Explained deviance of the fitted GDMs is partitioned among the following components:
#climate (temp and prcp) and human (hmi)
#The gdm.partition.deviance function does not allow specifying more than 3 partitions, and only predictors included in the partitions are used to re-fit the GDMs!
#For this reason, the individual contributions of climate and human in explaining deviance are computed by dropping these predictors from the full model
#and computing the change in deviance explained comparing full and reduced GDMs

#version 1.6-0-7
library(gdm)

#--------------

#create vector of colnames to retain when fitting GDM that excludes climatic variables or the HMI

#save vector of colnames from the table formatted for GDMs - using an ecoregion as example (formatted tables for all ecoregions have same colnames)
load('/MOTIVATE/GDM_EuropeanEcoregions/Data_for_analyses/tables_for_gdm_grassland/ItaScl_sdf_grass.RData')

#identical(colnames(tmp_list$Period1), colnames(tmp_list$Period2)) #T
all_pred_colnm <- colnames(tmp_list$Period1)

#exclude climatic variables
pred_no_climate <- all_pred_colnm[!all_pred_colnm %in% c("s1.Prcp", "s2.Prcp", "s1.Tavg", "s2.Tavg")]

#exclude HMI
pred_no_hmi <- all_pred_colnm[!all_pred_colnm %in% c("s1.Hmi_value", "s2.Hmi_value")]

#ensure that knots are in the correct order - they should follow the order in which predictors appear in the table formatted for GDMs
#geographical distance is always the first predictor when geo = T
#notice that the order of the predictors in the formatted tables is always the same across all ecoregions,
#meaning that the knots ids (positions) computed below are valid for all ecoregions

#check order of predictors' knots is preserved across habitats
identical(names(knots_final_gr$Alps_cmf), names(knots_final_for$Alps_cmf)) #T
all(sapply(knots_final_gr[-1], function(kn_ps) identical(names(kn_ps), names(knots_final_gr$Alps_cmf)))) #T
all(sapply(knots_final_for[-1], function(kn_ps) identical(names(kn_ps), names(knots_final_for$Alps_cmf)))) #T


all_pred_colnm[7:16] #Releve_area_m2, Prcp, Tavg, Roughness, HMI
unique(names(knots_final_gr$ItaScl_sdf)) #["Geo_dist"], "Releve_area_m2", "Prcp", "Tavg", "Roughness", "Hmi_value"

#Prcp and Tavg positions in knots_final_gr
kn_clim_ids <- which(names(knots_final_gr$ItaScl_sdf) %in% c('Prcp', 'Tavg'))
knots_final_gr$ItaScl_sdf[-kn_clim_ids]
#check order - order of knots must match order of predictors in table for GDM
pred_no_climate[-c(1:6)]

#HMI position in knots_final_gr
kn_hmi_ids <- which(names(knots_final_gr$ItaScl_sdf) %in% 'Hmi_value')
knots_final_gr$ItaScl_sdf[-kn_hmi_ids]
#check order
pred_no_hmi[-c(1:6)]

#rm tmp_list
rm(tmp_list)

# ------------------------------ grasslands

exists('tmp_list') #FALSE

#create vector including period names matching names of elements in tmp_list (object's name of tables formatted for GDMs)
#names(tmp_list) #"Period1" "Period2"
period_nms <- c("Period1", "Period2")

#the loop runs across ecoregion names and computes GDMs and dev partitions separately for each period.
#outputs are then stored in period-specific element of already existing tmp_list object, so that tables formatted for GDMs
#are replaced with outputs.

# -- default settings for knots

for(nm in ecor_grass_nm) {
  
  #load tmp_list
  load(paste0(path_to_grass_tables, nm, '_grass.RData'))
  
  #fit GDMs separately for period
  for(prd_nm in period_nms) {
    
    #fit the gdm
    gdm_output <- gdm::gdm(data = tmp_list[[prd_nm]], geo = TRUE)
    
    #call gc to free memory
    gc()
    
    #fit the gdm w/o climate and extract explained deviance
    expldev_no_climate <- gdm::gdm(data = tmp_list[[prd_nm]][pred_no_climate], geo = T)$explained
    
    gc()
    
    #fit the gdm w/o HMI and extract explained deviance
    expldev_no_hmi <- gdm::gdm(data = tmp_list[[prd_nm]][pred_no_hmi], geo = T)$explained
    
    gc()
    
    #save output (a list) in period-specific position of tmp_list
    tmp_list[[prd_nm]] <- list(GDM_out = gdm_output,
                               Expl_dev = c('Full' = gdm_output$explained, 'NoClimate' = expldev_no_climate, 'NoHMI' = expldev_no_hmi))
    
    rm(gdm_output, expldev_no_climate, expldev_no_hmi)
    
    }
  
  #save tmp_list to disk
  save(tmp_list, file = paste0('GDM_output_grassland/', nm, '_gdm_out_gr_default.RData'))
  
  #message
  message(paste('Done with', nm))
  
  #rm tmp_list
  rm(tmp_list)
  
  #call gc
  gc()
  
}

rm(nm, prd_nm)


# -- keeping knots fixed

for(nm in ecor_grass_nm) {
  
  #load tmp_list
  load(paste0(path_to_grass_tables, nm, '_grass.RData'))
  
  #fit GDMs separately for period
  for(prd_nm in period_nms) {
    
    #fit the gdm
    gdm_output <- gdm::gdm(data = tmp_list[[prd_nm]], geo = TRUE, knots = unname(knots_final_gr[[nm]]))
    
    #call gc to free memory
    gc()
    
    #fit the gdm w/o climate and extract explained deviance
    expldev_no_climate <- gdm::gdm(data = tmp_list[[prd_nm]][pred_no_climate], geo = T,
                                   knots = unname(knots_final_gr[[nm]][-kn_clim_ids]))$explained
    
    gc()
    
    #fit the gdm w/o HMI and extract explained deviance
    expldev_no_hmi <- gdm::gdm(data = tmp_list[[prd_nm]][pred_no_hmi], geo = T,
                               knots = unname(knots_final_gr[[nm]][-kn_hmi_ids]))$explained
    
    gc()
    
    #save output (a list) in period-specific position of tmp_list
    tmp_list[[prd_nm]] <- list(GDM_out = gdm_output,
                               Expl_dev = c('Full' = gdm_output$explained, 'NoClimate' = expldev_no_climate, 'NoHMI' = expldev_no_hmi))
    
    rm(gdm_output, expldev_no_climate, expldev_no_hmi)
    
  }
  
  #save tmp_list to disk
  save(tmp_list, file = paste0('GDM_output_grassland/', nm, '_gdm_out_gr_fix_knots.RData'))
  
  #message
  message(paste('Done with', nm))
  
  #rm tmp_list
  rm(tmp_list)
  
  #call gc
  gc()
  
}

rm(nm, prd_nm)


# ------------------------------ forests

exists('tmp_list') #F

#create vector including period names matching names of elements in tmp_list (object's name of tables formatted for GDMs)
#names(tmp_list) #"Period1" "Period2"
#period_nms <- c("Period1", "Period2")

# -- default settings for knots

for(nm in ecor_for_nm) {
  
  #load tmp_list
  load(paste0(path_to_for_tables, nm, '_forest.RData'))
  
  #fit GDMs separately for period
  for(prd_nm in period_nms) {
    
    #fit the gdm
    gdm_output <- gdm::gdm(data = tmp_list[[prd_nm]], geo = TRUE)
    
    #call gc to free memory
    gc()
    
    #fit the gdm w/o climate and extract explained deviance
    expldev_no_climate <- gdm::gdm(data = tmp_list[[prd_nm]][pred_no_climate], geo = T)$explained
    
    gc()
    
    #fit the gdm w/o HMI and extract explained deviance
    expldev_no_hmi <- gdm::gdm(data = tmp_list[[prd_nm]][pred_no_hmi], geo = T)$explained
    
    gc()
    
    #save output (a list) in period-specific position of tmp_list
    tmp_list[[prd_nm]] <- list(GDM_out = gdm_output,
                               Expl_dev = c('Full' = gdm_output$explained, 'NoClimate' = expldev_no_climate, 'NoHMI' = expldev_no_hmi))
    
    rm(gdm_output, expldev_no_climate, expldev_no_hmi)
    
  }
  
  #save tmp_list to disk
  save(tmp_list, file = paste0('GDM_output_forest/', nm, '_gdm_out_for_default.RData'))
  
  #message
  message(paste('Done with', nm))
  
  #rm tmp_list
  rm(tmp_list)
  
  #call gc
  gc()
  
}

rm(nm, prd_nm)


# -- keeping knots fixed


for(nm in ecor_for_nm) {
  
  #load tmp_list
  load(paste0(path_to_for_tables, nm, '_forest.RData'))
  
  #fit GDMs separately for period
  for(prd_nm in period_nms) {
    
    #fit the gdm
    gdm_output <- gdm::gdm(data = tmp_list[[prd_nm]], geo = TRUE, knots = unname(knots_final_for[[nm]]))
    
    #call gc to free memory
    gc()
    
    #fit the gdm w/o climate and extract explained deviance
    expldev_no_climate <- gdm::gdm(data = tmp_list[[prd_nm]][pred_no_climate], geo = T,
                                   knots = unname(knots_final_for[[nm]][-kn_clim_ids]))$explained
    
    gc()
    
    #fit the gdm w/o HMI and extract explained deviance
    expldev_no_hmi <- gdm::gdm(data = tmp_list[[prd_nm]][pred_no_hmi], geo = T,
                               knots = unname(knots_final_for[[nm]][-kn_hmi_ids]))$explained
    
    gc()
    
    #save output (a list) in period-specific position of tmp_list
    tmp_list[[prd_nm]] <- list(GDM_out = gdm_output,
                               Expl_dev = c('Full' = gdm_output$explained, 'NoClimate' = expldev_no_climate, 'NoHMI' = expldev_no_hmi))
    
    rm(gdm_output, expldev_no_climate, expldev_no_hmi)
    
  }
  
  #save tmp_list to disk
  save(tmp_list, file = paste0('GDM_output_forest/', nm, '_gdm_out_for_fix_knots.RData'))
  
  #message
  message(paste('Done with', nm))
  
  #rm tmp_list
  rm(tmp_list)
  
  #call gc
  gc()
  
}

rm(nm, prd_nm)







