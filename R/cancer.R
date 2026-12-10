#' Clinical indicators in a prostate cancer example
#'
#' Clinical measurements and coded indicators for 475 patients. The
#' continuous measurements and categorical indicators can be used together
#' in a latent class model.
#'
#' @format A data frame with 475 rows and 13 variables:
#' \describe{
#'   \item{Age, WeightIndex, PerformanceRating}{Patient age, weight index, and performance rating.}
#'   \item{CardiovascularDiseaseHistory, ElectrocardiogramCode}{Cardiovascular history and electrocardiogram code.}
#'   \item{SystolicBloodPressure, DiastolicBloodPressure}{Blood pressure measurements.}
#'   \item{SerumHaemoglobin, SerumProstaticAcidPhosphatase}{Serum measurements.}
#'   \item{SizePrimaryTumor, TumorStage}{Primary tumor size and stage.}
#'   \item{BoneMethasatases, Covariate_BoneMethasatases}{Two identical copies
#'     of the bone metastasis indicator, both coded 1 or 2.}
#' }
#' @examples
#' with(cancer, table(PerformanceRating, BoneMethasatases))
#' colMeans(cancer[c("Age", "WeightIndex")])
"cancer"
