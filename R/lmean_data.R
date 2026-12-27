# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 21/08/2026

#### Function to create the dataList ####

create_lmean_dataList <- function(data, control) {

  #### Data information ####

  dataList <- list(
    data = data,
    nobs = nrow(data),
    nitems = ncol(data),
    npatterns = nrow(data),
    item_names = colnames(data)
  )

  #### Result ####

  return(dataList)

}
