
test_that("modificationCode works", {
  expect_equal(modificationCode(data.frame(short = c("Hex","CAM"),
                                           number = c(2,1))),
               "Hex2CAM1")
  expect_equal(modificationCode(data.frame(short = c("Hex","CAM"),
                                           number = c(2,0))),
               "Hex2")
})

test_that("gainLoss works",{
    test <- gainLoss$new(name = "Carbamidomethyl",
                         short = "CAM",
                         gainFormula = "C2H4O1N1",
                         lossFormula = "H1")
    expect_equal(class(test), c("gainLoss", "R6"))
    expect_equal(test$formula.gain, "C2H4O1N1")
    expect_equal(test$formula.loss, "H1")
    expect_equal(format(test$mass.gain.accurate, digits = 8, nsmall = 5),
                 "58.029289")
    expect_equal(format(test$mass.gain.average, digits = 8, nsmall = 5),
                 "58.059343")
    expect_equal(format(test$mass.loss.accurate, digits = 8, nsmall = 5),
                 "1.007825")
    expect_equal(format(test$mass.loss.average, digits = 8, nsmall = 5),
                 "1.0079408")
    expect_equal(format(test$mass.change.accurate, digits = 8, nsmall = 5),
                 "57.021464")
    expect_equal(format(test$mass.change.average, digits = 8, nsmall = 5),
                 "57.051402")
    expect_equal(test$formula.gain,
                 "C2H4O1N1")
    expect_equal(test$formula.loss,
                 "H1")
    expect_equal(test$name, "Carbamidomethyl")
    expect_equal(test$short, "CAM")
    expect_equal(test$useFormulas, TRUE)
    expect_equal(test$range, c(0,0))
    expect_equal(test$table,
                 data.frame(name = c('Carbamidomethyl'),
                            short = c('CAM'),
                            gainFormula = c('C2H4O1N1'),
                            gainAverage = test$mass.gain.average,
                            gainAccurate = test$mass.gain.accurate,
                            lossFormula = c('H1'),
                            lossAverage = test$mass.loss.average,
                            lossAccurate = test$mass.loss.accurate,
                            min = c(0),
                            max = c(0)))
    expect_equal(format(test$table$gainAccurate, digits = 8, nsmall = 5),
                 "58.029289")
    expect_equal(format(test$table$gainAverage, digits = 8, nsmall = 5),
                 "58.059343")
    expect_equal(format(test$table$lossAccurate, digits = 8, nsmall = 5),
                 "1.007825")
    expect_equal(format(test$table$lossAverage, digits = 8, nsmall = 5),
                 "1.0079408")
    expect_equal(test$table.internal,
                 data.frame(name = c('Carbamidomethyl'),
                            short = c('CAM'),
                            gainFormula = c('C2H4O1N1'),
                            gainAverage = c(NA),
                            gainAccurate = c(NA),
                            lossFormula = c('H1'),
                            lossAverage = c(NA),
                            lossAccurate = c(NA),
                            min = c(0),
                            max = c(0)))
})

test_that("proteinModifications works",{
  test <- proteinModifications$new(gainsLosses = list(
    gainLoss$new(name = "Hexose",
                 short = "H",
                 gainFormula = "C6H10O5",
                 lossFormula = NA),
    gainLoss$new(name = "HexNac",
                 short = "N",
                 gainFormula = "C8H13N1O5",
                 lossFormula = NA),
    gainLoss$new(name = "Phosphate",
                 short = "P",
                 gainFormula = "HPO3",
                 lossFormula = NA),
    gainLoss$new(name = "N-Terminal Acetylation",
                 short = "NAc",
                 gainFormula = "C2H2O1",
                 lossFormula = NA),
    gainLoss$new(name = "Oxidation",
                 short = "Ox",
                 gainFormula = "O1",
                 lossFormula = NA),
    gainLoss$new(name = "Carbamidomethyl",
                 short = "CAM",
                 gainFormula = "C2H4O1N1",
                 lossFormula = "H1")
  )
  )
  expect_equal(test$modification(name = "Hexose")[[1]]$table.internal,
               gainLoss$new(name = "Hexose",
                            short = "H",
                            gainFormula = "C6H10O5",
                            lossFormula = NA)$table.internal)
  expect_equal(test$modification(short = "NAc")[[1]]$table.internal,
               gainLoss$new(name = "N-Terminal Acetylation",
                            short = "NAc",
                            gainFormula = "C2H2O1",
                            lossFormula = NA)$table.internal)
  expect_equal(test$modification(short = "test"),
               list())
  expect_equal(test$modification(short = c("NAc", "H", "test"),
                                 returnTable = TRUE,
                                 internal.table = TRUE),
               data.frame(name = c('NTerminal Acetylation','Hexose'),
                          short = c('NAc','H'),
                          gainFormula = c('C2H2O1','C6H10O5'),
                          gainAverage = as.logical(c(NA,NA)),
                          gainAccurate = as.logical(c(NA,NA)),
                          lossFormula = as.logical(c(NA,NA)),
                          lossAverage = as.logical(c(NA,NA)),
                          lossAccurate = as.logical(c(NA,NA)),
                          min = c(0,0),
                          max = c(0,0)))
  tempName <- tempfile()
  test$save(tempName)
  test2 <- proteinModifications$new()
  test2$load(tempName)
  expect_equal(test$table.internal, test2$table.internal)
  expect_equal(test$table.internal,
               data.frame(name = c('Hexose','HexNac','Phosphate',
                                   'NTerminal Acetylation','Oxidation',
                                   'Carbamidomethyl'),
                          short = c('H','N','P','NAc','Ox','CAM'),
                          gainFormula = c('C6H10O5','C8H13N1O5','HPO3','C2H2O1',
                                          'O1','C2H4O1N1'),
                          gainAverage = as.logical(c(NA,NA,NA,NA,NA,NA)),
                          gainAccurate = as.logical(c(NA,NA,NA,NA,NA,NA)),
                          lossFormula = c(NA,NA,NA,NA,NA,'H1'),
                          lossAverage = as.logical(c(NA,NA,NA,NA,NA,NA)),
                          lossAccurate = as.logical(c(NA,NA,NA,NA,NA,NA)),
                          min = c(0,0,0,0,0,0),
                          max = c(0,0,0,0,0,0)))
  expect_equal(test$modification.Nr, 6)
  expect_equal(test$modification.names,
               c('Hexose','HexNac','Phosphate','NTerminal Acetylation',
                 'Oxidation','Carbamidomethyl'))
  expect_equal(test$modification.shorts,
               c('H','N','P','NAc','Ox','CAM'))
  expect_equal(test$modification.ranges,
               list(c(0,0),c(0,0),c(0,0),c(0,0),c(0,0),c(0,0)))
})

test_that("aminoAcidModifications works",{
  expect_equal(aminoAcidModifications()$modification.Nr, 7)
  expect_equal(aminoAcidModifications()$table.internal,
               data.frame(name = c('Hexose','HexNac','Phosphate',
                                   'NTerminal Acetylation','Oxidation',
                                   'Carbamidomethyl', "Disulfide Bridge"),
                          short = c('H','N','P','NAc','Ox','CAM',"SS"),
                          gainFormula = c('C6H10O5','C8H13N1O5','HPO3','C2H2O1',
                                          'O1','C2H4O1N1', NA),
                          gainAverage = as.logical(c(NA,NA,NA,NA,NA,NA,NA)),
                          gainAccurate = as.logical(c(NA,NA,NA,NA,NA,NA,NA)),
                          lossFormula = c(NA,NA,NA,NA,NA,'H1',"H1"),
                          lossAverage = as.logical(c(NA,NA,NA,NA,NA,NA,NA)),
                          lossAccurate = as.logical(c(NA,NA,NA,NA,NA,NA,NA)),
                          min = c(0,0,0,0,0,0,0),
                          max = c(0,0,0,0,0,0,0)))
})
