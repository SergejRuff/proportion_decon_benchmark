hp_build_signature_matrix <- function(train_reference, cell_types) {
  cell_type_vector <- train_reference$cell_metadata$cell_type
  if (!all(cell_types %in% cell_type_vector)) stop("Training reference lacks some main cell types")
  membership <- Matrix::sparseMatrix(
    i = seq_along(cell_type_vector)[cell_type_vector %in% cell_types],
    j = match(cell_type_vector[cell_type_vector %in% cell_types], cell_types),
    x = 1,
    dims = c(length(cell_type_vector), length(cell_types))
  )
  cells_per_type <- Matrix::colSums(membership)
  signature <- as.matrix(train_reference$counts %*% membership)
  signature <- sweep(signature, 2, cells_per_type, "/")
  dimnames(signature) <- list(rownames(train_reference$counts), cell_types)
  attr(signature, "cells_per_type") <- stats::setNames(as.integer(cells_per_type), cell_types)
  attr(signature, "scale") <- "mean raw UMI counts per cell"
  signature
}
