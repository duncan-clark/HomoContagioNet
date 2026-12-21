test_that("package metadata identifies the maintainer", {
  root <- hcn_package_root()
  desc <- as.list(read.dcf(file.path(root, "DESCRIPTION"))[1L, ])
  fields <- paste(unlist(desc, use.names = FALSE), collapse = " ")
  expect_match(desc[["Maintainer"]], "Duncan A. Clark", fixed = TRUE)
  expect_true(grepl("Clark", desc[["Authors@R"]], fixed = TRUE))
  expect_true(grepl("dac6@williams.edu", fields, fixed = TRUE))
})
