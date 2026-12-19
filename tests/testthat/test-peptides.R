
test_that("peptide class works",{
  pept <- peptide$new(sequence = "LYAEERYPILPEYLQCVKELYR",
                      modificationsDefinitions = aminoAcidModifications(),
                      modificationsTable = data.frame(
                        short = "CAM",
                        position = 16
                      ))
  # Sequence
  expect_equal(pept$sequence.which(position = 16), "C")
  expect_equal(pept$sequence.where.aa(AA = "E"), c(4, 5, 12, 19))
  expect_equal(pept$sequence.where.mod(short = "CAM"), 16)
  expect_equal(pept$sequence.where.mod(short = "Ox"), integer(0))
  expect_equal(pept$sequence.where.mod(short = "DoesNotExist"), NA)
  expect_equal(pept$sequence.part(1,6), "LYAEER")
  expect_equal(pept$sequence.part(7,22), "YPILPEYLQCVKELYR")

  expect_equal(pept$length, 22)
  expect_equal(pept$sequence, "LYAEERYPILPEYLQCVKELYR")
  expect_equal(pept$sequence.aminoacids,
               data.frame(AA = c("A","C","E","I","K","L","P","Q","R","V","Y"),
                          Freq = c(1,1,4,1,1,4,2,1,2,1,4)))
  # Modifications
  expect_equal(pept$modifications,
               data.frame(short = c('CAM'),
                          position = c(16),
                          AA = c('C')))
  expect_equal(pept$modifications.part(1, 16),
               data.frame(short = c('CAM'),
                          position = c(16),
                          AA = c('C')))
  expect_equal(pept$modifications.part(1,10),
               data.frame(short = as.character(),
                          position = as.integer(),
                          AA = as.character()))
  expect_equal(pept$modifications.table,
               data.frame(
                 short = "CAM",
                 frequency = 1
               ))
  expect_equal(pept$modifications.AA.Table,
               data.frame(short = c('CAM'),
                          AA = c('C'),
                          frequency = 1))
  expect_equal(pept$modifications.Nr,
               1)
  expect_equal(pept$modifications.Nr.Unique,
               1)
  pept2 <- peptide$new(sequence = "LYAEERYPILPEYLQCVKELYR",
                       modificationsDefinitions = aminoAcidModifications(),
                       modificationsTable = data.frame(
                         short = "CAM",
                         position = c(16, 18)
                       ))
  expect_equal(pept2$modifications.Nr,
               2)
  expect_equal(pept2$modifications.Nr.Unique,
               1)
  expect_equal(pept2$modifications.table,
               data.frame(
                 short = "CAM",
                 frequency = 2
               ))
  expect_equal(pept$modifications.Definitions$table.internal,
               aminoAcidModifications()$table.internal)
  # parts
  expect_equal(pept$peptide.part(1,15)$sequence, "LYAEERYPILPEYLQ")
  expect_equal(pept$peptide.part(1, 15)$modifications.Definitions.Table,
               pept$modifications.Definitions.Table)
  expect_equal(pept$peptide.part(1,15)$modifications.table,
               data.frame(short = as.character(),
                          frequency = integer()))
  expect_equal(pept$peptide.part(1,16)$sequence, "LYAEERYPILPEYLQC")
  expect_equal(pept$peptide.part(1,16)$modifications.Definitions.Table,
               pept$modifications.Definitions.Table)
  expect_equal(pept$peptide.part(1,16)$modifications.table,
               data.frame(short = "CAM",
                          frequency = 1))
  expect_equal(pept$peptide.part(16, 22)$sequence, "CVKELYR")
  expect_equal(pept$peptide.part(16,22)$modifications.Definitions.Table,
               pept$modifications.Definitions.Table)
  expect_equal(pept$peptide.part(16, 22)$modifications.table,
               data.frame(short = "CAM",
                          frequency = 1))
  expect_equal(pept$formula(), c(C=132,H=201,N=31,O=37,S=1))
  expect_equal(pept$formula(ignoreModifications = T),
               c(C=130,H=198,N=30,O=36,S=1))
  expect_equal(pept$formula(ignoreModifications = T,
                            ignoreSequence = T),
               c(C=0,H=0,N=0,O=0,S=0))
  expect_equal(pept$peptide.part()$formula(),
               pept$formula.part())
  expect_equal(pept$peptide.part(16,22)$formula(),
               pept$formula.part(16,22))
  expect_equal(pept$formula(ignoreModifications = T),
               pept$formula.part(ignoreModifications = T))
  # mass and m/z
  expect_equal(format(pept$mass(enviPat = TRUE,
                                exact = TRUE),
                      digits = 8, nsmall = 5),
               "2844.45204")
  expect_equal(format(pept$mass(enviPat = TRUE,
                                exact = FALSE),
                      digits = 8, nsmall = 5),
               "2846.26380")
  expect_equal(format(pept$mz(enviPat = TRUE,
                              exact = TRUE),
                      digits = 8, nsmall = 5),
               "2845.45931")
  expect_equal(format(pept$mz(enviPat = TRUE,
                              exact = FALSE),
                      digits = 8, nsmall = 5),
               "2847.27119")
  expect_equal(format(pept$mz(enviPat = TRUE,
                              exact = TRUE),
                      digits = 8, nsmall = 5),
               "2845.45931")
  expect_equal(format(pept$mz(enviPat = TRUE,
                              exact = FALSE),
                      digits = 8, nsmall = 5),
               "2847.27119")
  expect_equal(format(pept$mzH(enviPat = TRUE,
                              exact = TRUE,
                              charge = 3),
                      digits = 8, nsmall = 5),
               "949.15796")
  expect_equal(format(pept$mzH(enviPat = TRUE,
                              exact = FALSE,
                              charge = 3),
                      digits = 8, nsmall = 5),
               "949.76199")
  # fragments
  expect_equal(pept$fragments() |> dim(),
               c(21, 13))
  expect_equal(pept$fragments() |> colnames(),
               peptideFragments()$name)
  expect_equal(format(pept$fragments(enviPat = TRUE,
                                     exact = TRUE,
                                     charge = 2) |> sum(),
                      digits = 8, nsmall = 5),
               "191607.52195")
  expect_equal(format(pept$fragments(enviPat = TRUE,
                                     exact = FALSE,
                                     charge = 2) |> sum(),
                      digits = 8, nsmall = 5),
               "191729.62738")
  expect_equal(format(pept$fragments.immoniumIons() |> sum(),
                      digits = 8, nsmall = 5),
               "1435.15990")
  expect_equal(pept$fragments.immoniumIons() |> length(),
               15)
  # digest
  expect_equal(pept$digest() |> length(),
               3)
  expect_equal(pept$digest(missed = 2) |> length(),
               6)
  expect_equal(pept$digest(enzyme = "chymotrypsin") |> length(),
               11)
  expect_equal(pept$digest(enzyme = "chymotrypsin", missed = 3) |> length(),
               38)
  expect_equal(format(sum(map_dbl(pept$digest(), ~.x$mass())),
                      digits = 8, nsmall = 5),
               "2880.47317")
  expect_equal(format(sum(map_dbl(pept$digest(enzyme = "chymotrypsin"),
                                  ~.x$mass())),
                      digits = 8, nsmall = 5),
               "3024.55768")
  # modifications add/remove
  pept$modifications.add(short = "NAc", position = 1)
  expect_equal(pept$modifications,
               data.frame(short = c('NAc','CAM'),
                          position = c(1,16),
                          AA = c('L','C')))
  pept$modifications.remove(short = "NAc")
  expect_equal(pept$modifications,
               data.frame(short = c('CAM'),
                          position = c(16),
                          AA = c('C')))
  pept$modifications.add(short = "Ox", position = "E")
  expect_equal(pept$modifications,
               data.frame(short = c('Ox','Ox','Ox','CAM','Ox'),
                          position = c(4,5,12,16,19),
                          AA = c('E','E','E','C','E')))
  pept$modifications.remove(position = c(4,5))
  expect_equal(pept$modifications,
               data.frame(short = c('Ox','CAM','Ox'),
                          position = c(12,16,19),
                          AA = c('E','C','E')))
  pept$modifications.remove(short = "Ox")
  pept$modifications.add(short = "Ox", position = "EY", offset = 1)
  pept$modifications.add(short = "Ox", position = "EY", offset = -1)
  expect_equal(pept$modifications,
               data.frame(short = c('Ox','Ox','CAM'),
                          position = c(11,13,16),
                          AA = c('P','Y','C')))
  pept$modifications.remove(short = "Ox")
  expect_equal(pept$modifications,
               data.frame(short = c('CAM'),
                          position = c(16),
                          AA = c('C')))
})

