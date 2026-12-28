
#This script includes the R code to extract and process GDMs output.

library(gdm)


#loop across objects containing GDMs outputs and extract results (deviance partitions and isplines)


# ------------------------------ grasslands


#create object including path to GDMs outputs
path_to_grass_out <- '/MOTIVATE/GDM_EuropeanEcoregions/GDM_fitting/GDM_output_grassland/'

#retrieve object names of GDMs outputs
#ecor_grass_obj <- list.files(path = path_to_grass_out, pattern = '_gdm_out_gr_', full.names = F)
#extract ecoregion names
#ecor_grass_nm <- unique(sapply(strsplit(x = ecor_grass_obj, split = '_', fixed = T), function(i) paste(i[1], i[2], sep = '_')))

#create empty dtf for storing explained deviances
expl_dev_gr_def <- data.frame()
expl_dev_gr_fkn <- data.frame()

#create empty list for storing isplines
isplines_grass_def <- vector(mode = 'list', length = length(ecor_grass_nm))
isplines_grass_fkn <- vector(mode = 'list', length = length(ecor_grass_nm))

names(isplines_grass_def) <- names(isplines_grass_fkn) <- ecor_grass_nm

#!!The reformat_ispl_obj function is in the Test_code script
exists('reformat_ispl_obj') #TRUE

#run the for loop to extract results

for(nm in ecor_grass_nm) {
  
  # -- default settings
  
  load(paste0(path_to_grass_out, nm, '_gdm_out_gr_default.RData')) 
  
  for(prd_nm in period_nms) {
    
    # ----- DEVIANCE PARTITIONS
    
    expl_dev <- tmp_list[[prd_nm]][['Expl_dev']]
    
    expl_dev <- data.frame(as.list(expl_dev), ECO_NM = nm, Period = prd_nm)
    
    expl_dev_gr_def <- rbind(expl_dev_gr_def, expl_dev)
    
    rm(expl_dev)
    
    # ----- EXTRACT ISPLINES
    
    isplines_grass_def[[nm]][[prd_nm]] <- reformat_ispl_obj(x = tmp_list[[c(prd_nm, 'GDM_out')]], eco_nm = nm, prd_nm = prd_nm)
    
  }
  
  isplines_grass_def[[nm]] <- do.call(rbind, isplines_grass_def[[nm]])
  
  rm(tmp_list)
  
  gc()
  
  # -- fix knots
  
  load(paste0(path_to_grass_out, nm, '_gdm_out_gr_fix_knots.RData')) 
  
  for(prd_nm in period_nms) {
    
    # ----- DEVIANCE PARTITIONS
    
    expl_dev <- tmp_list[[prd_nm]][['Expl_dev']]
    
    expl_dev <- data.frame(as.list(expl_dev), ECO_NM = nm, Period = prd_nm)
    
    expl_dev_gr_fkn <- rbind(expl_dev_gr_fkn, expl_dev)
    
    rm(expl_dev)
    
    # ----- EXTRACT ISPLINES
    
    isplines_grass_fkn[[nm]][[prd_nm]] <- reformat_ispl_obj(x = tmp_list[[c(prd_nm, 'GDM_out')]], eco_nm = nm, prd_nm = prd_nm)
    
  }
  
  isplines_grass_fkn[[nm]] <- do.call(rbind, isplines_grass_fkn[[nm]])
  
  rm(tmp_list)
  
  gc()
  
  }

rm(nm, prd_nm)


# ------------------------------ forests

exists('tmp_list') #FALSE
exists('expl_dev')


#create object including path to GDMs outputs
path_to_for_out <- '/MOTIVATE/GDM_EuropeanEcoregions/GDM_fitting/GDM_output_forest/'

#retrieve object names of GDMs outputs
#ecor_for_obj <- list.files(path = path_to_for_out, pattern = '_gdm_out_for_', full.names = F)
#extract ecoregion names
#ecor_for_nm <- unique(sapply(strsplit(x = ecor_for_obj, split = '_', fixed = T), function(i) paste(i[1], i[2], sep = '_')))

#create vector including period names matching names of elements in tmp_list
#period_nms <- c("Period1", "Period2")

#create empty dtf for storing explained deviances
expl_dev_for_def <- data.frame()
expl_dev_for_fkn <- data.frame()

#create empty list for storing isplines
isplines_for_def <- vector(mode = 'list', length = length(ecor_for_nm))
isplines_for_fkn <- vector(mode = 'list', length = length(ecor_for_nm))

names(isplines_for_def) <- names(isplines_for_fkn) <- ecor_for_nm


#run the for loop to extract results

for(nm in ecor_for_nm) {
  
  # -- default settings
  
  load(paste0(path_to_for_out, nm, '_gdm_out_for_default.RData'))
  
  for(prd_nm in period_nms) {
    
    # ----- DEVIANCE PARTITIONS
    
    expl_dev <- tmp_list[[prd_nm]][['Expl_dev']]
    
    expl_dev <- data.frame(as.list(expl_dev), ECO_NM = nm, Period = prd_nm)
    
    expl_dev_for_def <- rbind(expl_dev_for_def, expl_dev)
    
    rm(expl_dev)
    
    # ----- EXTRACT ISPLINES
    
    isplines_for_def[[nm]][[prd_nm]] <- reformat_ispl_obj(x = tmp_list[[c(prd_nm, 'GDM_out')]], eco_nm = nm, prd_nm = prd_nm)
    
  }
  
  isplines_for_def[[nm]] <- do.call(rbind, isplines_for_def[[nm]])
  
  rm(tmp_list)
  
  gc()
  
  # -- fix knots
  
  load(paste0(path_to_for_out, nm, '_gdm_out_for_fix_knots.RData'))
  
  for(prd_nm in period_nms) {
    
    # ----- DEVIANCE PARTITIONS
    
    expl_dev <- tmp_list[[prd_nm]][['Expl_dev']]
    
    expl_dev <- data.frame(as.list(expl_dev), ECO_NM = nm, Period = prd_nm)
    
    expl_dev_for_fkn <- rbind(expl_dev_for_fkn, expl_dev)
    
    rm(expl_dev)
    
    # ----- EXTRACT ISPLINES
    
    isplines_for_fkn[[nm]][[prd_nm]] <- reformat_ispl_obj(x = tmp_list[[c(prd_nm, 'GDM_out')]], eco_nm = nm, prd_nm = prd_nm)
    
  }
  
  isplines_for_fkn[[nm]] <- do.call(rbind, isplines_for_fkn[[nm]])
  
  rm(tmp_list)
  
  gc()
  
  
  
}

rm(nm, prd_nm)




