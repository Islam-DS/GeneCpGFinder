test_that("the shiny app ships and parses", {
  dir <- system.file("shiny", package = "GeneCpGFinder")
  expect_true(nzchar(dir))
  expect_silent(parse(file.path(dir, "app.R")))
})
