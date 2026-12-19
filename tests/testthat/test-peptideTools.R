
test_that("peptideFragments works",{
  expect_equal(nrow(peptideFragments()), 13)
  expect_equal(colnames(peptideFragments()), c("name","series"))
  expect_equal(peptideFragments()$name[2], "aionsH2O")
  expect_equal(peptideFragments()$series[12], "y-NH3")
})

test_that("digest works",{
  expect_equal(digest('FVNQHLCGSHLVEALYLVCGERGFFYTPKT')$peptide[2], 'GFFYTPK')
  expect_equal(digest('FVNQHLCGSHLVEALYLVCGERGFFYTPKT', missed = 2)$peptide[4],
               'FVNQHLCGSHLVEALYLVCGERGFFYTPK')
  expect_equal(nrow(digest('FVNQHLCGSHLVEALYLVCGERGFFYTPKT', missed = 2)), 6)
  expect_equal(digest('FVNQHLCGSHLVEALYLVCGERGFFYTPKT', missed = 2)$mc,
               c(0,0,0,1,1,2))
  expect_equal(nrow(digest('FVNQHLCGSHLVEALYLVCGERGFFYTPKT', enzyme = 'pepsin',
                           missed = 2)), 39)
  expect_equal(nrow(digest('FVNQHLCGSHLVEALYLVCGERGFFYTPKT',
                           enzyme = 'chymotrypsin', missed = 2)), 36)
  expect_equal(nrow(digest('FVNQHLCGSHLVEALYLVCGERGFFYTPKT',
                           enzyme = 'chymotrypsin.strict', missed = 2)), 15)
  expect_equal(nrow(digest('FVNQHLCGSHLVEALYLVCGERGFFYTPKT',
                           enzyme = 'trypsin.strict', missed = 1)), 5)
})

test_that("peptideFormula works",{
  expect_equal(peptideFormula("SAMPLER"), c(C=33, H=58, N=10, O=11, S=1))
  expect_equal(peptideFormula("SAMPLEr"), c(C=33, H=58, N=10, O=11, S=1))
  expect_equal(peptideFormula("SAMPLE"), c(C=27, H=46, N=6, O=10, S=1))
})

test_that("peptideMzH works",{
  expect_equal(format(peptideMzH("SAMPLER", charge = 1),
                      digits = 8, nsmall = 4),"803.4080")
  expect_equal(format(peptideMzH("SAMPLER", charge = 2),
                      digits = 8, nsmall = 4),"402.20764")
  expect_equal(format(peptideMzH("SAMPLER", charge = 3),
                      digits = 8, nsmall = 4),"268.47418")
  expect_equal(format(peptideMzH("SAMPLER",
                                 charge = 1,
                                 elementsInfo = elementsAverage()),
                      digits = 8, nsmall = 4), "803.9439")
})

test_that("peptideCount works",{
  expect_equal(peptideCount("SAMPLER", "P"), 1)
  expect_equal(peptideCount("SAMPPLER", "PLER"), 1)
  expect_equal(peptideCount("SAMPPLER", "PLER", doNotSplice = FALSE), c(2,1,1,1))
})
