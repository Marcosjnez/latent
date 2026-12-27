# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 17/08/2026

#### Function to create the dataList ####

create_lyule_dataList <- function(data, control) {

  #### Result ####

  result <- list(data = data,
                 nobs = nrow(data),
                 nitems = ncol(data),
                 npatterns = nrow(data),
                 item_names = colnames(data))

  return(result)

}
