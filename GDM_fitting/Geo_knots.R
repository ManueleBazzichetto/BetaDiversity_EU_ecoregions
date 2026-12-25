
#This script includes the R code to compute knots positions for building the GDM-spline relative to the geographical distance between plot-pairs



#Knots positions are kept fixed when fitting period-specific GDMs, so that the shape of the splines can be compared between periods.
#Using the same knots ensures that the splines' basis functions for the two periods are identical, and that the difference in coefficients'
#value is what determines the change in shape of the spline over time. The shapes of the splines should be compared only within the 'common range' of a given predictor,
#that is the range of the predictor's values that are covered in both periods.


#load knots positions and common range for all predictors (except for geo distance) and for both grasslands and forests
#import two objects: knots_final_* and com_rng_*

#grassland
load('/MOTIVATE/GDM_EuropeanEcoregions/Data_for_analyses/knots_for_gdm_grassland/knots_pos_cmnrng_grass.RData')

#forest
load('/MOTIVATE/GDM_EuropeanEcoregions/Data_for_analyses/knots_for_gdm_forest/knots_pos_cmnrng_forest.RData')

# ------------------------------ grasslands

# -- compute knots positions of geographical distance for grasslands


#create object including path to tables formatted for GDMs
path_to_grass_tables <- '/MOTIVATE/GDM_EuropeanEcoregions/Data_for_analyses/tables_for_gdm_grassland/'

#retrieve object names of tables formatted for GDMs
ecor_grass_obj <- list.files(path = path_to_grass_tables, pattern = 'grass.RData', full.names = F)

#extract ecoregion names
ecor_grass_nm <- sapply(strsplit(x = ecor_grass_obj, split = '_', fixed = T), function(i) paste(i[1], i[2], sep = '_'))

#create empty list to store stats on the Euclidean distance for each ecoregion
eu_dist_gr <- setNames(vector(mode = 'list', length = length(ecor_grass_nm)), nm = ecor_grass_nm)


for(nm in ecor_grass_nm) {
  
  #load tmp_list
  load(paste0(path_to_grass_tables, nm, '_grass.RData'))
  
  #compute euc dist stats
  eu_dist_gr[[nm]] <- dist_knots(tmp_list) 
  
  #rm tmp_list to free memory
  rm(tmp_list)
  
  #garbage collector
  gc()
  
}

rm(nm)


#compute knots position and common range
dist_kn_pos_gr <- lapply(eu_dist_gr, function(dtf) {
  
  kn_pos <- c(min(dtf[['Min']]), mean(dtf[['Med']]), max(dtf[['Max']]))
  
  names(kn_pos) <- rep('Geo_dist', 3)
  
  return(kn_pos)
  
})

dist_cmrng_gr <- lapply(eu_dist_gr, function(dtf) {
  
  cm_rng <- data.frame(Geo_dist = c(max(dtf[['Min']]), min(dtf[['Max']])),
                       row.names = c('com_min', 'com_max'))
  
  return(cm_rng)
  
  })


#check
identical(names(knots_final_gr), names(dist_kn_pos_gr)) #T
identical(names(com_rng_gr), names(dist_kn_pos_gr)) #T
identical(names(dist_kn_pos_gr), names(dist_cmrng_gr)) #T

#combine knots positions and common range for all predictors
knots_final_gr <- lapply(names(knots_final_gr), function(eco_nm) {
  
  #geo distance is the first predictor when geo = T
  res <- c(dist_kn_pos_gr[[eco_nm]], knots_final_gr[[eco_nm]])
  
  return(res)
  
  })

com_rng_gr <- lapply(names(com_rng_gr), function(eco_nm) {
  
  res <- cbind(dist_cmrng_gr[[eco_nm]], com_rng_gr[[eco_nm]])
  
  return(res)
  
  })

names(knots_final_gr) <- names(com_rng_gr) <- names(dist_kn_pos_gr)

rm(dist_kn_pos_gr, dist_cmrng_gr)

# ------------------------------ forests

# -- compute knots positions of geographical distance for forests

#create object including path to tables formatted for GDMs
path_to_for_tables <- '/MOTIVATE/GDM_EuropeanEcoregions/Data_for_analyses/tables_for_gdm_forest/'

#retrieve object names of tables formatted for GDMs
ecor_for_obj <- list.files(path = path_to_for_tables, pattern = 'forest.RData', full.names = F)

#extract ecoregion names
ecor_for_nm <- sapply(strsplit(x = ecor_for_obj, split = '_', fixed = T), function(i) paste(i[1], i[2], sep = '_'))

#create empty list to store stats on the Euclidean distance for each ecoregion
eu_dist_for <- setNames(vector(mode = 'list', length = length(ecor_for_nm)), nm = ecor_for_nm)


for(nm in ecor_for_nm) {
  
  #load tmp_list
  load(paste0(path_to_for_tables, nm, '_forest.RData'))
  
  #compute euc dist stats
  eu_dist_for[[nm]] <- dist_knots(tmp_list) 
  
  #rm tmp_list to free memory
  rm(tmp_list)
  
  #garbage collector
  gc()
  
}

rm(nm)


#compute knots position and common range
dist_kn_pos_for <- lapply(eu_dist_for, function(dtf) {
  
  kn_pos <- c(min(dtf[['Min']]), mean(dtf[['Med']]), max(dtf[['Max']]))
  
  names(kn_pos) <- rep('Geo_dist', 3)
  
  return(kn_pos)
  
})

dist_cmrng_for <- lapply(eu_dist_for, function(dtf) {
  
  cm_rng <- data.frame(Geo_dist = c(max(dtf[['Min']]), min(dtf[['Max']])),
                       row.names = c('com_min', 'com_max'))
  
  return(cm_rng)
  
})


#check
identical(names(knots_final_for), names(dist_kn_pos_for)) #T
identical(names(com_rng_for), names(dist_kn_pos_for)) #T
identical(names(dist_kn_pos_for), names(dist_cmrng_for)) #T

#combine knots positions and common range for all predictors
knots_final_for <- lapply(names(knots_final_for), function(eco_nm) {
  
  res <- c(dist_kn_pos_for[[eco_nm]], knots_final_for[[eco_nm]])
  
  return(res)
  
  })

com_rng_for <- lapply(names(com_rng_for), function(eco_nm) {
  
  res <- cbind(dist_cmrng_for[[eco_nm]], com_rng_for[[eco_nm]])
  
  return(res)
  
  })

names(knots_final_for) <- names(com_rng_for) <- names(dist_kn_pos_for)

rm(dist_kn_pos_for, dist_cmrng_for)


