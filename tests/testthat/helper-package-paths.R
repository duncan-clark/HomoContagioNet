hcn_package_root <- function() {
  source_root <- normalizePath(
    file.path(testthat::test_path(), "..", ".."), mustWork = TRUE
  )
  if (file.exists(file.path(source_root, "DESCRIPTION")) &&
      file.exists(file.path(source_root, "R", "inference.R"))) {
    return(source_root)
  }
  installed <- system.file(package = "HomoContagioNet")
  if (nzchar(installed)) {
    return(installed)
  }
  source_root
}
