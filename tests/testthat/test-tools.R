
test_that("is.Class works", {
  tester <- "Test"
  expect_equal(is.Class(tester,"character"), TRUE)
  tester <- tibble::tibble()
  expect_equal(is.Class(tester,"tbl_df"), TRUE)
  expect_equal(is.Class(tester,"tbl"), TRUE)
  expect_equal(is.Class(tester,"data.frame"), TRUE)
})

test_that("strReplaceAll works",{
  expect_equal(strReplaceAll(string = c("Hello", "Word"),
                             pattern = "r",
                             replacement = "rl"),
               c("Hello", "World"))
  expect_equal(strReplaceAll(string = c("Hello", "Word"),
                             pattern = c("e","o"),
                             replacement = c("a", "-")),
               c("Hall-","W-rd"))
})

