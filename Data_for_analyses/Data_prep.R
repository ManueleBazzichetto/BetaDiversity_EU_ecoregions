#This script includes code to process matched datasets, that is datasets including matched samples between periods, and obtain
#the input data for running gdms and other analyses (e.g., distance-decay model for beta diversity between periods)

library(gdm) #updated to version 1.6.0-7 on August 6th 2026

library(mapview)
library(sf)
library(ggplot2)
library(ggpubr)
library(ggtext) #installed on Jan, 28, 2026
library(vegan)
library(data.table)
library(car) #for VIF

## ------------------------------------------------- 1) TABLES FORMATTED FOR GDMS

#NOTES:

#it is not possible to run GDMs for all ecoregions simultaneously, as objects would overwhelm the memory

#the comparisons (dissimilarities) between sites having the same coordinates (spatial duplicates) should be dropped out from
#the table formatted as input data for GDMs (sitePairTable)
#to this aim, I'm using the EVA_duply list to create all possible pairs between PlotIDs of duplicates,
#and I'm excluding these pairs from the table that will be used as input data for GDMs

#the step described above removes dissimilarities among spatial duplicates.
#However, dissimilarities among non-duplicates are kept, meaning that plots with identical coordinates will
#be included in the sitePairTable.
#This is a problem, because the table used as input for the GDMs should not include plots with identical coordinates.
#For this reason, I am adding a small amount of noise to the coordinates of spatial duplicates.
#This create fake coordinates, that are not used for any practical reason, except for computing the geographic distance
#between plots (the noise involves pairs where at least one of the plots is a spatial duplicate).
#The amount of noise is very small, though, meaning that it does not significantly alter the computed geographic distance between plots

#in case geo = TRUE in the gdms, check effect of distance on intercept - if duplicate pairs are excluded (see below)
#the effect should be reduced


#-----load data

#load Matched datasets for grasslands
load(file = '/MOTIVATE/GDM_EuropeanEcoregions/tmp_obj/Matched_dt_grass.RData')

#load Matched datasets for forests
load(file = '/MOTIVATE/GDM_EuropeanEcoregions/tmp_obj/Matched_dt_forest.RData')

#load vegetation data
load(file = '/MOTIVATE/GDM_EuropeanEcoregions/tmp_obj/EVA_veg_data.RData')

#load EVA_duply - a list including, for each ecoregion and period, the groups of duplicated plots
load(file = '/MOTIVATE/GDM_EuropeanEcoregions/tmp_obj/EVA_duply_list.RData')

#load ecoregion names
load(file = '/MOTIVATE/GDM_EuropeanEcoregions/tmp_obj/Selected_ecor_names.RData')

#check number of groups of duplicates for ecoregion and period
do.call(rbind, lapply(EVA_duply, function(i) sapply(i, length)))


##Steps for computing tables formatted for GDMs

#1) prepare data for gdm::formatsitepair()

#2) data prepared for gdm::formatsitepair() should be saved separately so that they can be used in a for loop

#3) The idea is to loop across ecoregions and run a series of functions on single ecoregions and save outputs [ideally on Prague's or any other available server]

#!Note that I am applying a cap (max) to the number of dissimilarities to be analysed to allow running gdms without overwhelming the memory. The cap is set to 100 million pairs (1e+8). 
#The cap is applied after excluding spatial duplicates.

#--------------------------------------------------------------operations to execute before splitting grasslands and forests

#check that there are no duplicated PlotIDs in Matched_datasets_grass and Matched_datasets_forest
sum(duplicated(unname(unlist(lapply(Matched_datasets_grass, function(eco) unlist(lapply(eco, function(prd) prd[['PlotID']]))))))) #0
sum(duplicated(unname(unlist(lapply(Matched_datasets_forest, function(eco) unlist(lapply(eco, function(prd) prd[['PlotID']]))))))) #0

#check hab type is unique
unique(do.call(rbind, lapply(Matched_datasets_grass, function(eco) do.call(rbind, eco)))[['EunisVerbose_lev1']]) #grasslands
unique(do.call(rbind, lapply(Matched_datasets_forest, function(eco) do.call(rbind, eco)))[['EunisVerbose_lev1']]) #forests

#check that there are no NAs left
all(sapply(Matched_datasets_grass, function(eco) all(!sapply(eco, anyNA))))
all(sapply(Matched_datasets_forest, function(eco) all(!sapply(eco, anyNA))))

#subset EVA_duply to keep only duplicates of selected ecoregions

all(names(sel_ecor_names) %in% unique(c(names(Matched_datasets_grass), names(Matched_datasets_forest)))) #TRUE
setdiff(names(sel_ecor_names), union(names(Matched_datasets_grass), names(Matched_datasets_forest))) #empty chr

all(sel_ecor_names %in% names(EVA_duply)) #TRUE

EVA_duply <- EVA_duply[sel_ecor_names]

#rename EVA_duply elements from lower-case period to upper-case Period

#https://stackoverflow.com/questions/18509527/first-letter-to-upper-case
#test_to_del <- c('period1', 'period2')
#substr(test_to_del, 1, 1) <- toupper(substr(test_to_del, 1, 1))
#test_to_del

for(i in seq_along(EVA_duply)) {
  
  prd_names <- names(EVA_duply[[i]])
  
  substr(prd_names, start = 1, stop = 1) <- toupper(substr(prd_names, start = 1, stop = 1))
  
  names(EVA_duply[[i]]) <- prd_names
  
  }

rm(prd_names)

unique(unlist(lapply(EVA_duply, names))) #"Period1" "Period2"

#rename EVA_duply elements: from long eco names to shortened versions
identical(names(EVA_duply), unname(sel_ecor_names))

names(EVA_duply) <- names(sel_ecor_names)

#--lists of PlotIDs of spatial duplicates

#get all possible pairs of spatial duplicates' PlotIDs (separately for each ecoregion and period)
#and an integer vector including unique PlotIDs of the spatial duplicates (again, separately for each ecoregion and period)

#the possible pairs will be used to filter out dissimilarities between spatial duplicates in the table generated using gdm::formatsitepair
#while the integer vector of PlotIDs will be used to add a small noise to the coordinates of the spatial duplicates (before generating the sitepair table)
#adding this noise is important because some functions (e.g., the function for computing variable importance)
#of the GDM R package assume sites are unique in terms of spatial location (see Fitzpatrick's email)

#--pairs of duplicates

#check number of groups of duplicates
do.call(rbind, lapply(EVA_duply, function(eco) sapply(eco, length)))

#create EVA_duply_pairs, which will include all possible pairs of spatial duplicates' PlotIDs
#run combo_of_plotIDs on all ecoregions to obtain all possible pairs of PlotIDs

EVA_duply_pairs <- lapply(EVA_duply, function(eco) {
  
  res <- lapply(eco, function(prd) unlist(lapply(prd, combo_of_plotIDs)))
  
  return(res)
  
})

#--obtain lists of PlotIDs having at least one duplicate

EVA_duply_unique <- lapply(EVA_duply, function(eco) {
  
  res <- lapply(eco, function(prd) {
    
    prd_int <- unlist(strsplit(prd, split = '-'))
    
    prd_int <- as.integer(prd_int)
    
    if(sum(duplicated(prd_int)) > 0) stop('Found duplicated PlotIDs')
    
    return(prd_int)
    
  })
  
  return(res)
  
  })


#--subset EVA_veg to keep only PlotIDs in Matched_datasets_grass and Matched_datasets_forest

anyNA(EVA_veg$Cover_perc) #FALSE

#check if there are PlotID including only zero-cover plants - no plots are lost due to all species having zero cover
EVA_veg[, .(All_zero = all(Cover_perc == 0)), by = PlotID][(All_zero), PlotID] #empty integer - notice that All_zero is in brackets to subset rows == TRUE

#--grass

EVA_veg_grass <- lapply(Matched_datasets_grass, function(eco) {
  
  #loop over periods
  res <- lapply(eco, function(prd) {
    
    #get PlotIDs for the period
    plot_ids_vec <- prd[['PlotID']]
    
    #extract vegetation data for these plots
    veg_data <- as.data.frame(EVA_veg[PlotID %in% plot_ids_vec])
    
    #count number of zero-cover observations
    zero_cov <- sum(veg_data[['Cover_perc']] == 0)
    
    #print the number
    message(paste('Dropping', zero_cov, 'rows', sep = ' '))
    
    #drop zero-cover observations
    veg_data <- veg_data[veg_data[['Cover_perc']] > 0, ]
    
    #order PlotIDs
    veg_data <- veg_data[order(veg_data[['PlotID']], decreasing = FALSE), ]
    
    return(veg_data)
    
    })
  
  #return result
  return(res)
  
  })


#--for

EVA_veg_forest <- lapply(Matched_datasets_forest, function(eco) {
  
  #loop over periods
  res <- lapply(eco, function(prd) {
    
    #get PlotIDs for the period
    plot_ids_vec <- prd[['PlotID']]
    
    #extract vegetation data for these plots
    veg_data <- as.data.frame(EVA_veg[PlotID %in% plot_ids_vec])
    
    #count number of zero-cover observations
    zero_cov <- sum(veg_data[['Cover_perc']] == 0)
    
    #print the number
    message(paste('Dropping', zero_cov, 'rows', sep = ' '))
    
    #drop zero-cover observations
    veg_data <- veg_data[veg_data[['Cover_perc']] > 0, ]
    
    #order PlotIDs
    veg_data <- veg_data[order(veg_data[['PlotID']], decreasing = FALSE), ]
    
    return(veg_data)
    
  })
  
  #return result
  return(res)
  
})

#rm EVA_veg to free memory
rm(EVA_veg)

gc()

#sanity check on remaining zero-cover rows
sum(unlist(lapply(EVA_veg_grass, function(eco) sapply(eco, function(prd) sum(prd[['Cover_perc']] == 0)))))
sum(unlist(lapply(EVA_veg_forest, function(eco) sapply(eco, function(prd) sum(prd[['Cover_perc']] == 0)))))

#check class of EVA_veg_grass and forest
unique(sapply(EVA_veg_grass, function(eco) unique(sapply(eco, class)))) #data.frame
unique(sapply(EVA_veg_forest, function(eco) unique(sapply(eco, class)))) #data.frame

#--create vector with colnames to use in the formatsite table

#dropping Slope because this won't be used in the GDMs
col_to_keep <- c('PlotID', 'Releve_area_m2', 'Prcp', 'Tavg', 'Elevation', 'Roughness', 'Hmi_value', 'X_laea', 'Y_laea')

#--------------------------------------------------------------grasslands

#order datasets included in Matched_datasets_grass by PlotID and add a PlotID_cov column
#the PlotID_cov col, which is a copy of PlotID, will be used to keep track of the combinations of PlotIDs in the
#formatsite table for fitting GDMs
#finally, select columns that will be used for deriving the formatsite table

Matched_datasets_grass <- lapply(Matched_datasets_grass, function(eco) {
  
  #loop across periods
  res <- lapply(eco, function(prd) {
    
    #order by PlotID and select cols
    prd_ord <- prd[order(prd[['PlotID']], decreasing = FALSE), col_to_keep]
    #add PlotID_cov col
    prd_ord$PlotID_cov <- prd_ord[['PlotID']]
    #return period-specific result
    return(prd_ord)
    
  })
  #return result
  return(res)
  
})

#check order of PlotIDs in Matched_datasets_grass and EVA_veg_grass actually matches

all(mapply(function(x, y) {
  
  #extract PlotIDs in Matched_dataset_* for each eco
  plot_in_matched <- unlist(lapply(x, function(prd) prd[['PlotID']]))
  #extract PlotIDs in EVA_veg_*
  plot_in_veg <- unlist(lapply(y, function(prd) unique(prd[['PlotID']])))
  
  res <- identical(plot_in_matched, plot_in_veg)
  
  return(res)
  
}, x = Matched_datasets_grass, y = EVA_veg_grass)) #TRUE

#add a small amount of noise to coordinates of duplicates in Matched_datasets_grass

#check reproducibility
#set.seed(48)
#to_del <- add_noise_coords(mtch_lst = Matched_datasets_grass, duply_ids = EVA_duply_unique, eps_sd = 1, crs_proj = 3035)

set.seed(48)
Matched_datasets_grass <- add_noise_coords(mtch_lst = Matched_datasets_grass, duply_ids = EVA_duply_unique, eps_sd = 1, crs_proj = 3035)

#check reproducibility
#identical(to_del, Matched_datasets_grass) #TRUE
#rm(to_del)


#reformat EVA_veg data from long to wide format and add plot coordinates

EVA_veg_grass <- veg_longtowide(veg_lst = EVA_veg_grass, mtch_lst = Matched_datasets_grass)


#check potential NAs remaining in the list
any(sapply(Matched_datasets_grass, function(eco) sapply(eco, anyNA)))
any(sapply(EVA_veg_grass, function(eco) sapply(eco, anyNA)))

#check correlation (vif) among predictors

#probably not so useful to set a hard threshold (e.g., 2) since it's hard to predict effect of vif on coef's variance and CIs..
#simply report max vif observed among ecoregions (and periods)

#drop Elevation and keep Roughness in
#note that Elevation has a low vif in some ecoregions, however I want to use the same predictors for all ecoregions - this is why I'm dropping only Elevation
check_multicoll(mtch_lst = Matched_datasets_grass, vars = c('Prcp', 'Tavg', 'Elevation', 'Roughness', 'Hmi_value', 'Releve_area_m2'), vif_thr = 2)
check_multicoll(mtch_lst = Matched_datasets_grass, vars = c('Prcp', 'Tavg', 'Roughness', 'Hmi_value', 'Releve_area_m2'), vif_thr = 2)
#check_multicoll(mtch_lst = Matched_datasets_grass, vars = c('Prcp', 'Tavg', 'Hmi_value', 'Releve_area_m2'), vif_thr = 2)

#drop Elevation

Matched_datasets_grass <- lapply(Matched_datasets_grass, function(eco) {
  
  res_prd <- lapply(eco, function(prd) {
    
    prd <- prd[setdiff(colnames(prd), 'Elevation')]
    
    return(prd)
    
    
  })
  
  return(res_prd)
  
})


#--check sample size of matched datasets

Smp_size_datasets_gr <- as.data.frame(do.call(rbind, lapply(Matched_datasets_grass, function(eco) {
  
  res <- sapply(eco, nrow)
  
  return(res)
  
  })))

#add column with total sample size

Smp_size_datasets_gr$Total <- with(Smp_size_datasets_gr, Period1 + Period2)

#identify ecoregions that have, for one or both periods, a number of dissimilarity pairs that is above the cap of 1e+8
#Important! Note that the number of dissimilarity pairs computed below includes comparisons among spatial duplicates,
#which are yet to be excluded (note that EVA_duply_pairs may include pairs with PlotIDs already excluded from the Matched_datasets_*)

#Period1
which(with(Smp_size_datasets_gr, (Period1*(Period1 - 1)/2)) > 1e+08) #10

#Period2
which(with(Smp_size_datasets_gr, (Period2*(Period2 - 1)/2) > 1e+08)) #6, 10

Smp_size_datasets_gr[c(6, 10), ] #EuAtl_mf for Period2 and WesEu_bf for both Periods

#--create table formatted as input data for GDMs, drop dissimilarities between spatial duplicates and save data in local

#save ecoregion-specific lists including data for each period

#check eco and periods match among matched datasets, veg data and EVA_duply_pairs
identical(names(Matched_datasets_grass), names(EVA_veg_grass)) #TRUE
identical(names(Matched_datasets_grass), names(EVA_duply_pairs)) #FALSE (this is correct, as EVA_duply_pairs include forest ecoregions too)
identical(lapply(Matched_datasets_grass, names), lapply(EVA_veg_grass, names)) #TRUE
identical(lapply(Matched_datasets_grass, names), lapply(EVA_duply_pairs[names(Matched_datasets_grass)], names)) #TRUE

#check PlotID match between matched datasets and veg data
all(sapply(names(Matched_datasets_grass), function(nm) {
  
  all(sapply(names(Matched_datasets_grass[[nm]]), function(prd_nm) {
    
    identical(Matched_datasets_grass[[c(nm, prd_nm, 'PlotID')]], EVA_veg_grass[[c(nm, prd_nm, 'PlotID')]])
    
  }))
  
  })) #TRUE

#process data and save objects

#note that when the number of pairs exceeds the cap (1e+08), the plot pairs belonging to spatial duplicates are excluded before reducing the number of pairs to cap
#for two main reasons: 1) removing pairs belonging to spatial duplicates may reduce total number of pairs to < cap (unlikely); and
#2) removing pairs belonging to spatial duplicates after reducing number of pairs to cap may decrease the final number of pairs to < cap

#cap for max dissimilarities - this value is valid for both grasslands and forests
cap_for_diss <- 1e+08

grass_names <- names(Matched_datasets_grass)

prd_names <- names(Matched_datasets_grass[[1]])

pos_to_drop_grass <- vector(mode = 'list') #this list won't grow large, so it is ok to leave it empty

tmp_list <- setNames(vector(mode = 'list', length = length(prd_names)), nm = prd_names)

#set seed for reproducibility
set.seed(48575)

for(nm in grass_names) {
  
  for(prd in prd_names) {
    
    #format vegetation and environmental data for gdms
    
    tmp_list[[prd]] <- gdm::formatsitepair(bioData = EVA_veg_grass[[nm]][[prd]], bioFormat = 1, abundance = TRUE, siteColumn = 'PlotID',
                                   XColumn = 'X_laea', YColumn = 'Y_laea', predData = Matched_datasets_grass[[nm]][[prd]])
    
    #drop unwanted combos (spatial duplicates)
    
    tmp_list[[prd]] <- drop_unwanted_combos(x = tmp_list[[prd]], combos = EVA_duply_pairs[[nm]][[prd]], col1 = 's1.PlotID_cov', col2 = 's2.PlotID_cov')
    
    #save cols to keep in the final SitePair table
    tmp_cols <- setdiff(colnames(tmp_list[[prd]]), c('s1.PlotID_cov', 's2.PlotID_cov'))
    
    if(nrow(tmp_list[[prd]]) > cap_for_diss) {
      
      #save all plot (not plot pairs!) ids
      tmp_plot_ids <- union(x = tmp_list[[prd]][['s1.PlotID_cov']], y = tmp_list[[prd]][['s2.PlotID_cov']])
      
      #sample positions of pairs to exclude
      tmp_pairs_pos_to_excl <- sample(x = nrow(tmp_list[[prd]]), size = (nrow(tmp_list[[prd]]) - cap_for_diss), replace = FALSE)
      
      #drop exceeding plot pairs
      tmp_list[[prd]] <- tmp_list[[prd]][-tmp_pairs_pos_to_excl, ]
      
      #save remaining plot ids
      tmp_left_plot_ids <- union(x = tmp_list[[prd]][['s1.PlotID_cov']], y = tmp_list[[prd]][['s2.PlotID_cov']])
      
      #keep tmp_cols
      tmp_list[[prd]] <- tmp_list[[prd]][, tmp_cols]
      
      #count number of plots eventually excluded
      num_plot_excl <- (length(tmp_plot_ids) - length(tmp_left_plot_ids))
      
      #print a message
      message(paste(num_plot_excl, 'plots were excluded for', nm, 'in', prd, sep = ' '))
      
      #save position of final selection of plots
      pos_to_drop_grass[[nm]][[prd]] <- tmp_pairs_pos_to_excl
      
      #rm objects no longer used
      rm(tmp_plot_ids, tmp_pairs_pos_to_excl, tmp_left_plot_ids, num_plot_excl)
      
      gc()
      
    } else {
      
      #keep tmp_cols
      tmp_list[[prd]] <- tmp_list[[prd]][, tmp_cols]
      
    }
    
  }
  
  save(tmp_list, file = paste('tables_for_gdm_grassland/', nm, '_grass.RData', sep = ''))
  
  tmp_list <- setNames(vector(mode = 'list', length = length(prd_names)), nm = prd_names)
  
  gc()
  
  }

#rm objects created in the loop
rm(nm, prd, tmp_cols, tmp_list)

#final samples size of formatted tables for GDMs before excluding dissimilarities among spatial duplicates
#and reducing max number of plot pairs to cap in case sample size is above cap (1e+08)
#I am creating this table to evaluate range of sample sizes

diss_size_grass <- do.call(rbind, lapply(Matched_datasets_grass, function(eco) {
  
  res <- sapply(eco, nrow)
  
  res <- (res*(res - 1))/2
  
  if(any(res > cap_for_diss)) res[which(res > cap_for_diss)] <- 1e+08
  
  return(res)
  
  }))


quantile(as.vector(diss_size_grass), probs = c(.25, .5, .75))

#---------- check predictors' distribution and compute knots positions

#predictors with highly skewed distributions may reduce GDM fit (see Appendix 1 Mokany et al. 2022)
#evaluate predictors' skeweness and consider transformations to 'normalise' the distribution
#however, applying ecoregion-specific transformations would be complicated. Therefore, only consider
#transformation when a predictor consistently shows a skewed distribution across all ecoregions

#visualize predictors' distribution
exists('pred_dist_plots_gr') #F

pred_dist_plots_gr <- lapply(names(Matched_datasets_grass), function(eco_nm) {
  
  #rbind period-specific datasets
  dtf_eco <- do.call(rbind, lapply(names(Matched_datasets_grass[[eco_nm]]), function(prd) {
    
    #extract period-specific dataset
    dtf <- Matched_datasets_grass[[c(eco_nm, prd)]]
    #drop cols that won't be used
    dtf <- dtf[setdiff(colnames(dtf), c('PlotID', 'X_laea', 'Y_laea', 'PlotID_cov'))]
    #add Period column
    dtf$Period <- prd
    #return the dtf
    return(dtf)
    
  }))
  
  #loop across colnames and create plot of the histogram
  pred_plots <- lapply(colnames(dtf_eco)[-length(colnames(dtf_eco))], function(cl_nm) {
    
    res <- ggplot(dtf_eco, aes(x = .data[[cl_nm]], fill = Period)) +
      geom_histogram(position = 'dodge', alpha = .8) +
      scale_fill_manual(values = c('Period1' = 'grey', 'Period2' = 'purple')) +
      ggtitle(eco_nm) +
      theme_pubr()
    
    return(res)
    
  })
  #assign names to list of predictor-specific plots
  names(pred_plots) <- colnames(dtf_eco)[-length(colnames(dtf_eco))]
  
  return(pred_plots)
  
})

names(pred_dist_plots_gr) <- names(Matched_datasets_grass)

ggarrange(plotlist = lapply(pred_dist_plots_gr, function(i) i[['Releve_area_m2']]), common.legend = T, legend = 'bottom')
ggarrange(plotlist = lapply(pred_dist_plots_gr, function(i) i[['Prcp']]), common.legend = T, legend = 'bottom')
ggarrange(plotlist = lapply(pred_dist_plots_gr, function(i) i[['Tavg']]), common.legend = T, legend = 'bottom')
ggarrange(plotlist = lapply(pred_dist_plots_gr, function(i) i[['Roughness']]), common.legend = T, legend = 'bottom')
ggarrange(plotlist = lapply(pred_dist_plots_gr, function(i) i[['Hmi_value']]), common.legend = T, legend = 'bottom')

#period-specific GDMs should be fitted using the same knots (positions along the predictor's gradient) to allow comparison among spline's shapes
#compute min, max, and median value of each predictor across period-specific datasets (aggregated)
#all sites will be eventually considered for the analyses in the tables formatted for the GDMs
#in turn, all predictor values are included in the formatted tables, which means that I can compute the knots' position using the matched samples datasets
#on the contrary, not all geographical distances among plots will be considered in the analyses, so the knots for geo dist 
#will be computed on the tables formatted for GDMs

exists('knots_pos_gr') #F

knots_pos_gr <- lapply(names(Matched_datasets_grass), function(eco_nm) {
  
  res <- do.call(rbind, lapply(names(Matched_datasets_grass[[eco_nm]]), function(prd_nm) {
    
    dtf <- Matched_datasets_grass[[c(eco_nm, prd_nm)]]
    
    dtf <- dtf[setdiff(colnames(dtf), c('PlotID', 'X_laea', 'Y_laea', 'PlotID_cov'))]
    
    min_val <- sapply(dtf, min) 
    max_val <- sapply(dtf, max)
    med_val <- sapply(dtf, median)
    
    prd_val <- as.data.frame(rbind(min_val, max_val, med_val))
    
    prd_val$Stats <- c('Min', 'Max', 'Med')
    prd_val$Period <- prd_nm
    prd_val$ECO_NM <- eco_nm
    
    return(prd_val)
    
    }))
  
  return(res)
  
  })

names(knots_pos_gr) <- names(Matched_datasets_grass)

#compute knots position for each ecoregion
#take the min of the minimum values between periods, the max of the max values and the mean of the median values
exists('knots_final_gr') #F

knots_final_gr <- lapply(knots_pos_gr, function(dtf_stats) {
  
  res <- unlist(lapply(dtf_stats[1:5], function(cl) {
    
    res <- c(min(cl), mean(cl[c(3, 6)]), max(cl))
    
    }))
  
  })

#drop last chr from names of knots positions
knots_final_gr <- lapply(knots_final_gr, function(i) {
  
  names(i) <- substr(names(i), start = 1, stop = nchar(names(i)) - 1)
  
  return(i)
  
})

#check
#knots_pos_gr$WesEu_bf
#knots_final_gr$WesEu_bf

#compute common range, that is the range (min, max) for each predictor that covers both periods
#these values will delimit the area in which to compare the shape of the splines

exists('com_rng_gr') #F

com_rng_gr <- lapply(knots_pos_gr, function(dtf_stats) {
  
  #filter rows with min values
  dtf_min <- dtf_stats[dtf_stats[['Stats']] == 'Min', 1:5]
  #take the max of the min values
  com_min <- sapply(dtf_min, max)
  #filter rows with max values
  dtf_max <- dtf_stats[dtf_stats[['Stats']] == 'Max', 1:5]
  #take the min of the max values
  com_max <- sapply(dtf_max, min)
  #rbind min and max values
  com_vals <- as.data.frame(rbind(com_min, com_max))
  #add Stats col
  com_vals$Stats <- c('Min', 'Max')
  
  return(com_vals)
  
}) 

#check
knots_pos_gr$Alps_cmf
com_rng_gr$Alps_cmf

#save knots positions and common range to disk
save(knots_final_gr, com_rng_gr, file = 'knots_for_gdm_grassland/knots_pos_cmnrng_grass.RData')


#--------------------------------------------------------------forests


#order datasets included in Matched_datasets_forest by PlotID and add a PlotID_cov column
#the PlotID_cov col, which is a copy of PlotID, will be used to keep track of the combinations of PlotIDs in the
#formatsite table for fitting GDMs
#finally, select columns that will be used for deriving the formatsite table

Matched_datasets_forest <- lapply(Matched_datasets_forest, function(eco) {
  
  #loop across periods
  res <- lapply(eco, function(prd) {
    
    #order by PlotID and select cols
    prd_ord <- prd[order(prd[['PlotID']], decreasing = FALSE), col_to_keep]
    #add PlotID_cov col
    prd_ord$PlotID_cov <- prd_ord[['PlotID']]
    #return period-specific result
    return(prd_ord)
    
  })
  #return result
  return(res)
  
})


#check order of PlotIDs in Matched_datasets_forest and EVA_veg_forest actually matches

all(mapply(function(x, y) {
  
  #extract PlotIDs in Matched_dataset_* for each eco
  plot_in_matched <- unlist(lapply(x, function(prd) prd[['PlotID']]))
  #extract PlotIDs in EVA_veg_*
  plot_in_veg <- unlist(lapply(y, function(prd) unique(prd[['PlotID']])))
  
  res <- identical(plot_in_matched, plot_in_veg)
  
  return(res)
  
}, x = Matched_datasets_forest, y = EVA_veg_forest)) #TRUE


#add a small amount of noise to coordinates of duplicates in Matched_datasets_forest

set.seed(58)
Matched_datasets_forest <- add_noise_coords(mtch_lst = Matched_datasets_forest, duply_ids = EVA_duply_unique, eps_sd = 1, crs_proj = 3035)


#reformat EVA_veg data from long to wide format and add plot coordinates

EVA_veg_forest <- veg_longtowide(veg_lst = EVA_veg_forest, mtch_lst = Matched_datasets_forest)


#check potential NAs remaining in the list
any(sapply(Matched_datasets_forest, function(eco) sapply(eco, anyNA)))
any(sapply(EVA_veg_forest, function(eco) sapply(eco, anyNA)))


#check correlation (vif) among predictors

#probably not so useful to set a hard threshold (e.g., 2) since it's hard to predict effect of vif on coef's variance and CIs..
#simply report max vif observed among ecoregions (and periods)

#dropping only Elevation for same reasons as reported for grasslands
check_multicoll(mtch_lst = Matched_datasets_forest, vars = c('Prcp', 'Tavg', 'Elevation', 'Roughness', 'Hmi_value', 'Releve_area_m2'), vif_thr = 2)
check_multicoll(mtch_lst = Matched_datasets_forest, vars = c('Prcp', 'Tavg', 'Roughness', 'Hmi_value', 'Releve_area_m2'), vif_thr = 2)
#check_multicoll(mtch_lst = Matched_datasets_forest, vars = c('Prcp', 'Tavg', 'Hmi_value', 'Releve_area_m2'), vif_thr = 2)

#drop Elevation

Matched_datasets_forest <- lapply(Matched_datasets_forest, function(eco) {
  
  res_prd <- lapply(eco, function(prd) {
    
    prd <- prd[setdiff(colnames(prd), 'Elevation')]
    
    return(prd)
    
    
  })
  
  return(res_prd)
  
})


#--check sample size of matched datasets

Smp_size_datasets_for <- as.data.frame(do.call(rbind, lapply(Matched_datasets_forest, function(eco) {
  
  res <- sapply(eco, nrow)
  
  return(res)
  
})))

#add column with total sample size

Smp_size_datasets_for$Total <- with(Smp_size_datasets_for, Period1 + Period2)

#no ecoregion will have period-specific sample size greater than cap
sapply(Smp_size_datasets_for, max) #10054*(10054-1)/2 (50,536,431)

#--create table formatted as input data for GDMs, drop dissimilarities between spatial duplicates and save data in local

#save ecoregion specific lists including data for each period

#check eco and periods match among matched datasets, veg data and EVA_duply_pairs
identical(names(Matched_datasets_forest), names(EVA_veg_forest)) #TRUE
identical(names(Matched_datasets_forest), names(EVA_duply_pairs)) #FALSE (this is correct, as EVA_duply_pairs include grass ecoregions too)
identical(lapply(Matched_datasets_forest, names), lapply(EVA_veg_forest, names)) #TRUE
identical(lapply(Matched_datasets_forest, names), lapply(EVA_duply_pairs[names(Matched_datasets_forest)], names)) #TRUE

#check PlotID match between matched datasets and veg data
all(sapply(names(Matched_datasets_forest), function(nm) {
  
  all(sapply(names(Matched_datasets_forest[[nm]]), function(prd_nm) {
    
    identical(Matched_datasets_forest[[c(nm, prd_nm, 'PlotID')]], EVA_veg_forest[[c(nm, prd_nm, 'PlotID')]])
    
  }))
  
})) #TRUE


#process data and save objects

exists(x = 'nm'); exists(x = 'prd'); exists(x = 'tmp_list') #FALSE*3

#notice that as no ecoregion has a period-specific sample size greater than cap, there is no need to add
#code for dropping a random number of plot pairs in the for loop below

forest_names <- names(Matched_datasets_forest)

#using prd_names created for grasslands
#prd_names <- names(Matched_datasets_forest[[1]])

tmp_list <- setNames(vector(mode = 'list', length = length(prd_names)), nm = prd_names)

for(nm in forest_names) {
  
  for(prd in prd_names) {
    
    tmp_list[[prd]] <- gdm::formatsitepair(bioData = EVA_veg_forest[[nm]][[prd]], bioFormat = 1, abundance = TRUE, siteColumn = 'PlotID',
                                           XColumn = 'X_laea', YColumn = 'Y_laea', predData = Matched_datasets_forest[[nm]][[prd]])
    
    tmp_list[[prd]] <- drop_unwanted_combos(x = tmp_list[[prd]], combos = EVA_duply_pairs[[nm]][[prd]], col1 = 's1.PlotID_cov', col2 = 's2.PlotID_cov')
    
    #drop PlotID_cov columns
    tmp_list[[prd]] <- tmp_list[[prd]][, setdiff(colnames(tmp_list[[prd]]), c('s1.PlotID_cov', 's2.PlotID_cov'))]
    
  }
  
  save(tmp_list, file = paste('tables_for_gdm_forest/', nm, '_forest.RData', sep = ''))
  
  tmp_list <- setNames(vector(mode = 'list', length = length(prd_names)), nm = prd_names)
  
  gc()
  
}

rm(nm, prd, tmp_list)


#samples size of formatted tables for GDMs before excluding dissimilarities among spatial duplicates
#I am creating this table to evaluate range of sample sizes

diss_size_for <- do.call(rbind, lapply(Matched_datasets_forest, function(eco) {
  
  res <- sapply(eco, nrow)
  
  res <- (res*(res - 1))/2
  
  return(res)
  
}))


quantile(as.vector(diss_size_for), probs = c(.25, .5, .75))


#---------- check predictors' distribution and compute knots positions

#--check predictors' distribution

#visualize predictors' distribution
exists('pred_dist_plots_for') #F

pred_dist_plots_for <- lapply(names(Matched_datasets_forest), function(eco_nm) {
  
  #rbind period-specific datasets
  dtf_eco <- do.call(rbind, lapply(names(Matched_datasets_forest[[eco_nm]]), function(prd) {
    
    #extract period-specific dataset
    dtf <- Matched_datasets_forest[[c(eco_nm, prd)]]
    #drop cols that won't be used
    dtf <- dtf[setdiff(colnames(dtf), c('PlotID', 'X_laea', 'Y_laea', 'PlotID_cov'))]
    #add Period column
    dtf$Period <- prd
    #return the dtf
    return(dtf)
    
  }))
  
  #loop across colnames and create plot of the histogram
  pred_plots <- lapply(colnames(dtf_eco)[-length(colnames(dtf_eco))], function(cl_nm) {
    
    res <- ggplot(dtf_eco, aes(x = .data[[cl_nm]], fill = Period)) +
      geom_histogram(position = 'dodge', alpha = .8) +
      scale_fill_manual(values = c('Period1' = 'grey', 'Period2' = 'purple')) +
      ggtitle(eco_nm) +
      theme_pubr()
    
    return(res)
    
  })
  #assign names to list of predictor-specific plots
  names(pred_plots) <- colnames(dtf_eco)[-length(colnames(dtf_eco))]
  
  return(pred_plots)
  
})

names(pred_dist_plots_for) <- names(Matched_datasets_forest)

ggarrange(plotlist = lapply(pred_dist_plots_for, function(i) i[['Releve_area_m2']]), common.legend = T, legend = 'bottom')
ggarrange(plotlist = lapply(pred_dist_plots_for, function(i) i[['Prcp']]), common.legend = T, legend = 'bottom')
ggarrange(plotlist = lapply(pred_dist_plots_for, function(i) i[['Tavg']]), common.legend = T, legend = 'bottom')
ggarrange(plotlist = lapply(pred_dist_plots_for, function(i) i[['Roughness']]), common.legend = T, legend = 'bottom')
ggarrange(plotlist = lapply(pred_dist_plots_for, function(i) i[['Hmi_value']]), common.legend = T, legend = 'bottom')

#--compute knots' position

exists('knots_pos_for') #F

knots_pos_for <- lapply(names(Matched_datasets_forest), function(eco_nm) {
  
  res <- do.call(rbind, lapply(names(Matched_datasets_forest[[eco_nm]]), function(prd_nm) {
    
    dtf <- Matched_datasets_forest[[c(eco_nm, prd_nm)]]
    
    dtf <- dtf[setdiff(colnames(dtf), c('PlotID', 'X_laea', 'Y_laea', 'PlotID_cov'))]
    
    min_val <- sapply(dtf, min) 
    max_val <- sapply(dtf, max)
    med_val <- sapply(dtf, median)
    
    prd_val <- as.data.frame(rbind(min_val, max_val, med_val))
    
    prd_val$Stats <- c('Min', 'Max', 'Med')
    prd_val$Period <- prd_nm
    prd_val$ECO_NM <- eco_nm
    
    return(prd_val)
    
  }))
  
  return(res)
  
})

names(knots_pos_for) <- names(Matched_datasets_forest)

#compute knots position for each ecoregion
#take the min of the minimum values between periods, the max of the max values and the mean of the median values
exists('knots_final_for') #F

knots_final_for <- lapply(knots_pos_for, function(dtf_stats) {
  
  res <- unlist(lapply(dtf_stats[1:5], function(cl) {
    
    res <- c(min(cl), mean(cl[c(3, 6)]), max(cl))
    
  }))
  
})

#drop last chr from names of knots positions
knots_final_for <- lapply(knots_final_for, function(i) {
  
  names(i) <- substr(names(i), start = 1, stop = nchar(names(i)) - 1)
  
  return(i)
  
})

#check
knots_pos_for$WesEu_bf
knots_final_for$WesEu_bf

#--compute common range

exists('com_rng_for') #F

com_rng_for <- lapply(knots_pos_for, function(dtf_stats) {
  
  #filter rows with min values
  dtf_min <- dtf_stats[dtf_stats[['Stats']] == 'Min', 1:5]
  #take the max of the min values
  com_min <- sapply(dtf_min, max)
  #filter rows with max values
  dtf_max <- dtf_stats[dtf_stats[['Stats']] == 'Max', 1:5]
  #take the min of the max values
  com_max <- sapply(dtf_max, min)
  #rbind min and max values
  com_vals <- as.data.frame(rbind(com_min, com_max))
  #add Stats col
  com_vals$Stats <- c('Min', 'Max')
  
  return(com_vals)
  
}) 

#check
knots_pos_for$Alps_cmf
com_rng_for$Alps_cmf

#save knots positions and common range to disk
save(knots_final_for, com_rng_for, file = 'knots_for_gdm_forest/knots_pos_cmnrng_forest.RData')


## ------------------------------------------------- 2) TABLES FORMATTED FOR DISTANCE-DECAY MODELS

#The code below is used to compute datasets to be used for fitting distance-decay models for different dissimilarity indices (Bray-Curtis, Jaccard and Horn-Morisita).
#The models are used to estimate how average dissimilarity at short distances between plots differs between periods.
#The models will also control for the difference between plot sizes.

#IMPORTANT! EVA_veg_* and Matched_datasets_* include spatial duplicates moved a little bit over space by adding a small amount of noise to their geo coordinates (see code above).
#This is done to simulate that they are different sites - formatsitepair assumes sites have unique geo coordinates.
#As done above, spatial duplicates are excluded from the final datasets (tables for fitting distance-decay models).

#The process to obtain the different distance indices should proceed as follows:

#1) Obtain a site x species data.frame to be used as input for gdm::formatsitepair (use EVA_veg_* for this).
#Here, notice that EVA_veg_* includes a column with the PlotID (1st column) and the last two columns include the coordinates.
#Also notice that the columns including the coordinates can be excluded from the site x species matrix if they are already present in the predData (!)

#2) The following indices are then computed: Bray-Curtis, Horn (notice that in vegan::vegdist 'horn' means 'Morisita-Horn - https://github.com/vegandevs/vegan/issues/444),
#Jaccard (after having transforming the abundance matrix into a 1/0 matrix using decostand with method 'pa').

#3) Finally, the Euclidean distance between plots is computed using the geo coordinates.

# ------ grasslands

exists('tmp_list') #FALSE

tmp_list <- setNames(object = vector(mode = 'list', length = length(prd_names)), nm = prd_names)


for(nm in grass_names) {
  
  for(prd in prd_names) {
    
    #compute indices and geo distance
    tmp_list[[prd]] <- get_distances_ind(veg_mat = EVA_veg_grass[[nm]][[prd]], pred_mat = Matched_datasets_grass[[nm]][[prd]])
    
    #drop spatial duplicates
    tmp_list[[prd]] <- drop_unwanted_combos(x = tmp_list[[prd]], combos = EVA_duply_pairs[[nm]][[prd]], col1 = 's1.PlotID_cov', col2 = 's2.PlotID_cov')
    
    #if processing an ecoregion exceeding cap, exclude pairs at the same positions excluded above when deriving tables formatted for GDMs
    if(!is.null(pos_to_drop_grass[[nm]][[prd]])) {
      
      tmp_list[[prd]] <- tmp_list[[prd]][-pos_to_drop_grass[[nm]][[prd]], ]
      
    }
    
  }
  
  #save output - list with, for each period, the table for fitting the distance-decay models
  save(tmp_list, file = paste0('tables_for_ddmodels_grassland/', nm, '_ddmod_grass.RData'))
  
  #reset tmp_list
  tmp_list <- setNames(object = vector(mode = 'list', length = length(prd_names)), nm = prd_names)
  
  gc()
  
  }

rm(nm, prd, tmp_list)


# ------ forests

exists('tmp_list') #FALSE

tmp_list <- setNames(object = vector(mode = 'list', length = length(prd_names)), nm = prd_names)


for(nm in forest_names) {
  
  for(prd in prd_names) {
    
    #compute indices and geo distance
    tmp_list[[prd]] <- get_distances_ind(veg_mat = EVA_veg_forest[[nm]][[prd]], pred_mat = Matched_datasets_forest[[nm]][[prd]])
    
    #drop spatial duplicates
    tmp_list[[prd]] <- drop_unwanted_combos(x = tmp_list[[prd]], combos = EVA_duply_pairs[[nm]][[prd]], col1 = 's1.PlotID_cov', col2 = 's2.PlotID_cov')
    
    }
  
  #save output - list with, for each period, the table for fitting the distance-decay models
  save(tmp_list, file = paste0('tables_for_ddmodels_forest/', nm, '_ddmod_forest.RData'))
  
  #reset tmp_list
  tmp_list <- setNames(object = vector(mode = 'list', length = length(prd_names)), nm = prd_names)
  
  gc()
  
  }

rm(nm, prd, tmp_list)

