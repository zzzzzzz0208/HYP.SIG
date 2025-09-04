
#' Title Calculate hypoxia score
#' @description This function allows users to select different hypoxia gene sets to calculate the hypoxia score per sample, and the default parameter is HYP.SIG.
#'
#' @param expr should be a data.frame or matrix
#' @param class "continuous" or "count"
#' @param selected_set_index from 1 and 10, and the default value is 1
#'
#' @return hypoxia score, high group, low group and median score
#' @export
#' @importFrom GSVA gsva
#'
#' @examples
#' hypscore(ExpMatrix, class='count', index = 1)
hypscore <- function(expr, class, selected_set_index = 1, geneset = Hypoxia.Sig) {
  library(GSVA)
  selected_gene_set <- geneset[[selected_set_index]]

  cat("calculate GSVA score, the hypoxia gene set is:", names(geneset)[selected_set_index], "\n")

  if (class == 'count') {
    cat("input expression values are integer counts, kcdf = 'Poisson'\n")
    kcdf_value <- "Poisson"
  } else if (class == "continuous") {
    cat("input expression values are continuous, kcdf = 'Gaussian'\n")
    kcdf_value <- "Gaussian"
  }

  score <- gsva(as.matrix(expr), list(selected_gene_set),
                method = "gsva",kcdf = kcdf_value)
  rownames(score) <- names(geneset)[selected_set_index]

  median_score <- median(score)
  high_group <- colnames(score)[which(score >= median_score)]
  low_group <- colnames(score)[which(score < median_score)]

  return(list(
    score = score,
    high_group = high_group,
    low_group = low_group,
    median_score = median_score
  ))
}
