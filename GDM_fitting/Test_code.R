
#Test code for fitting GDMs and computing deviance partitions using the gdm R package.

library(gdm)

rm(list = ls())

gc()

#load example of tables formatted for GDMs

load('/MOTIVATE/GDM_EuropeanEcoregions/Data_for_analyses/tables_for_gdm_grassland/Alps_cmf_grass.RData')

#the object loaded in the environment is named 'tmp_list'

class(tmp_list) #list
length(tmp_list) #2
names(tmp_list) #"Period1" "Period2"

sapply(tmp_list, nrow)

head(tmp_list$Period1)

# ---------------- compute Euclidean distance between plot-pairs

#geographical distances are computed to define knots positions for the I-splines

dist_knots <- function(x) {
  
  stats_val <- do.call(rbind, lapply(names(x), function(prd_nm) {
    
    dtf <- x[[prd_nm]]
    
    #compute Euc distances
    euc_dist <- sqrt( (dtf[['s1.xCoord']] - dtf[['s2.xCoord']])^2 + (dtf[['s1.yCoord']] - dtf[['s2.yCoord']])^2 )
    
    #compute min, median and max
    euc_dist <- data.frame(Min = min(euc_dist), Med = median(euc_dist), Max = max(euc_dist), Period = prd_nm)
    
    return(euc_dist)
    
  }))
  
  return(stats_val)
  
  }


dist_knots(x = tmp_list)

#check
quantile(with(tmp_list$Period1, sqrt( (s1.xCoord - s2.xCoord)^2 + (s1.yCoord - s2.yCoord)^2 )), probs = c(0, 0.5, 1))
quantile(with(tmp_list$Period2, sqrt( (s1.xCoord - s2.xCoord)^2 + (s1.yCoord - s2.yCoord)^2 )), probs = c(0, 0.5, 1))

#compute knots position
test_dist_val <- dist_knots(x = tmp_list)

test_dist_pos <- c(min(test_dist_val$Min), mean(test_dist_val$Med), max(test_dist_val$Max))
test_com_rng <- c(max(test_dist_val$Min), min(test_dist_val$Max))

# ---------------- fit gdm

#period 1
test_run_prd1 <- gdm::gdm(data = tmp_list$Period1, geo = T)

gc()

#period 2
test_run_prd2 <- gdm::gdm(data = tmp_list$Period2, geo = T)

gc()

#check summary
summary(test_run_prd1)
summary(test_run_prd2)

#expl. deviance
test_run_prd1$explained
(1 - (test_run_prd1$gdmdeviance/test_run_prd1$nulldeviance))*100

#is geo included as a predictor?
test_run_prd1$geo

#test_run_prd1$sample
#test_run_prd1$sumCoeff


# ---------------- compute deviance partitions

#!!Notice that the total deviance explained (and unexplained) returned with the deviance partitioning considers only the contribution
#of the variables used as components/groups for the partitions.

#create list of variables' groups to be used for deviance partitioning
#note that if env = c('Roughness'), or any other fourth predictor, is included, the function will return the following error: Cannot partition more than three variables sets
#for this reason, I'm only including climatic variables, the human modification index and geographic distance (setting partSpace = T)
test_part_vars <- list(climate = c('Prcp', 'Tavg'), human = c('Hmi_value')) #notice that geo dist is included by setting the partSpace = TRUE

test_period_devpart <- gdm::gdm.partition.deviance(sitePairTable = tmp_list$Period1, varSets = test_part_vars, partSpace = TRUE)

test_period_devpart


# ---------------- extract iSplines from fitted GDMs

#extract an example of a gdm fitted object for testing

#imported as tmp_list
load('/MOTIVATE/GDM_EuropeanEcoregions/GDM_fitting/GDM_output_grassland/Alps_cmf_gdm_out_default.RData')

#tmp_list (gdm output) has 2 period-specific elements
length(tmp_list)
names(tmp_list)

#each element is a list with 2 elements: "GDM_out" "Expl_dev"
names(tmp_list$Period1)

#extract fitted obj for Period1
test_gdm_obj <- tmp_list$Period1$GDM_out

#extract ispline using the gdm::isplineExtract function
#test_ispl_obj is a list with 2 elements: x (matrix with 200 values of each predictor) and y (fitted value of the spline)
test_ispl_obj <- gdm::isplineExtract(model = test_gdm_obj)

length(test_ispl_obj)
names(test_ispl_obj) #"x" "y"
nrow(test_ispl_obj$x) #200
nrow(test_ispl_obj$y) #200
class(test_ispl_obj$x) #matrix

#test identity numeric values after stacking
identical(as.vector(test_ispl_obj$x), stack(as.data.frame(test_ispl_obj$x))[['values']]) #TRUE

#coerce each element to a data.frame and use the stack function to concatenate values
test_ispl_obj <- lapply(test_ispl_obj, function(dtf) stack(as.data.frame(dtf)))

head(test_ispl_obj$x)

#extract ind column -> it's a factor
test_ispl_obj[[c(1, 2)]]

#coerce test_ispl_obj to a dtf
test_ispl_obj <- as.data.frame(test_ispl_obj)

#check x.ind and y.ind are identical
identical(test_ispl_obj$x.ind, test_ispl_obj$y.ind) #TRUE

#drop y.ind
test_ispl_obj$y.ind <- NULL

#coerce x.ind to a chr
test_ispl_obj$x.ind <- as.character(test_ispl_obj$x.ind)

#modify colnames
colnames(test_ispl_obj) <- c('Values_x', 'Variable_x', 'Values_y')

#add ECO_NM and Period cols
test_ispl_obj$ECO_NM <- 'Alps_cmf'
test_ispl_obj$Period <- 'Period1'

head(test_ispl_obj)

#test whether splines are computed for the same x values between periods when setting fixed knots
load('/MOTIVATE/GDM_EuropeanEcoregions/GDM_fitting/GDM_output_grassland/Alps_cmf_gdm_out_fix_knots.RData')

#extract isplines based on fix knots
test_ispl_obj_fkn_prd1 <- gdm::isplineExtract(model = tmp_list$Period1$GDM_out)
test_ispl_obj_fkn_prd2 <- gdm::isplineExtract(model = tmp_list$Period2$GDM_out)

identical(test_ispl_obj_fkn_prd1$x, test_ispl_obj_fkn_prd2$x) #TRUE

# --

#write a function that replicates what achieved above

#x is the fitted GDM for a given ecoregion x period combo

reformat_ispl_obj <- function(x, eco_nm, prd_nm) {
  
  require(gdm)
  
  #extract iSplines from fitted GDM
  isplines_obj <- gdm::isplineExtract(model = x)
  
  #reformat x and y elements included in isplines_obj
  isplines_obj <- lapply(names(isplines_obj), function(nm) {
    
    #coerce to a data.frame
    ispl_el <- as.data.frame(isplines_obj[[nm]])
    
    #stack ispl_el
    ispl_el <- stack(ispl_el)
    
    #coerce ind col to chr
    ispl_el$ind <- as.character(ispl_el$ind)
    
    #modify colnames
    colnames(ispl_el) <- paste(c('Values', 'Variable'), nm, sep = '_')
    
    return(ispl_el)
    
  })
  
  #if Variables_* cols match, cbind ispl_el(s)
  
  if(identical(isplines_obj[[c(1, 2)]], isplines_obj[[c(2, 2)]])) {
    
    isplines_obj <- as.data.frame(isplines_obj)
    
    #drop Variable_y, which is a duplicate
    isplines_obj$Variable_y <- NULL
    
    #add ECO_NM and Period columns
    isplines_obj$ECO_NM <- eco_nm
    
    isplines_obj$Period <- prd_nm
    
    return(isplines_obj)
    
  } else {
    
    stop("Variable names do not match between x and y objects")
    
  }
  
}


#compare results
test_ispl_obj_v2 <- reformat_ispl_obj(x = test_gdm_obj, eco_nm = 'Alps_cmf', prd_nm = 'Period1')

identical(test_ispl_obj, test_ispl_obj_v2) #TRUE


# ---------------- scaling iSplines by their max estimated value for each predictor

to_del_ispl <- isplines_grass_def$Alps_cmf

to_del_max_ispl <- tapply(to_del_ispl$Values_y, INDEX = list(to_del_ispl$Variable_x), max)

to_del_ispl$max_y_val <- unname(to_del_max_ispl[to_del_ispl$Variable_x])

to_del_ispl$Scaled_values_y <- to_del_ispl$Values_y/to_del_ispl$max_y_val

all.equal(to_del_ispl[to_del_ispl$Variable_x == 'Geographic', 'Values_y']/to_del_max_ispl[['Geographic']],
          as.double(to_del_ispl[to_del_ispl$Variable_x == 'Geographic', 'Scaled_values_y'])) #TRUE

plot(to_del_ispl[to_del_ispl$Variable_x == 'Geographic', 'Values_y']/to_del_max_ispl[['Geographic']],
          to_del_ispl[to_del_ispl$Variable_x == 'Geographic', 'Scaled_values_y'])

all.equal(to_del_ispl[to_del_ispl$Variable_x == 'Tavg', 'Values_y']/to_del_max_ispl[['Tavg']],
          as.double(to_del_ispl[to_del_ispl$Variable_x == 'Tavg', 'Scaled_values_y'])) #TRUE

rm(to_del_ispl, to_del_max_ispl)



