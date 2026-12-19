
test_that("protein class works",{
  ova <- protein$new(sequence = "GSIGAASMEFCFDVFKELKVHHANENIFYCPIAIMSALAMVYLGAKDSTRTQINKVVRFDKLPGFGDSIEAQCGTSVNVHSSLRDILNQITKPNDVYSFSLASRLYAEERYPILPEYLQCVKELYRGGLEPINFQTAADQARELINSWVESQTNGIIRNVLQPSSVDSQTAMVLVNAIVFKGLWEKAFKDEDTQAMPFRVTEQESKPVQMMYQIGLFRVASMASEKMKILELPFASGTMSMLVLLPDEVSGLEQLESIINFEKLTEWTSSNVMEERKIKVYLPRMKMEEKYNLTSVLMAMGITDVFSSSANLSGISSAESLKISQAVHAAHAEINEAGREVVGSAEAGVDAASVSEEFRADHPFLFCIKHIATNAVLFFGRCVSP",
                     disulfideBridges = 1,
                     modificationsDefinitions = aminoAcidModifications(),
                     modificationsTable = data.frame(
                       short = c("H", "N","P", "NAc"),
                       number = c(5,2,2,1)
                     )
         )
  expect_equal(ova$sequences.Nr, 1)
  # Check mass.accurate
  expect_equal(format(ova$mass.accurate(), digits = 8, nsmall = 5),
               "44138.81310")
  expect_equal(format(ova$mass.accurate(ignoreModifications = TRUE),
                      digits = 8, nsmall = 5),
               "42720.44701")
  expect_equal(format(ova$mass.accurate(ignoreSequence = TRUE),
                      digits = 8, nsmall = 5),
               "1418.36609")
  expect_equal(format(ova$mass.accurate(ignoreDisulfideBridges = TRUE),
                      digits = 8, nsmall = 5),
               "44140.82875")
  expect_equal(format(ova$mass.accurate(ignoreSequence = TRUE,
                                        ignoreModifications = TRUE,
                                        ignoreDisulfideBridges = TRUE),
                      digits = 8, nsmall = 5),
               "0.00000")
  # Check mass.average
  expect_equal(format(ova$mass.average(), digits = 8, nsmall = 5),
               "44166.72195")
  expect_equal(format(ova$mass.average(ignoreModifications = TRUE),
                      digits = 8, nsmall = 5),
               "42747.63543")
  expect_equal(format(ova$mass.average(ignoreSequence = TRUE),
                      digits = 8, nsmall = 5),
               "1419.08652")
  expect_equal(format(ova$mass.average(ignoreDisulfideBridges = TRUE),
                      digits = 8, nsmall = 5),
               "44168.73783")
  expect_equal(format(ova$mass.average(ignoreSequence = TRUE,
                                        ignoreModifications = TRUE,
                                        ignoreDisulfideBridges = TRUE),
                      digits = 8, nsmall = 5),
               "0.00000")
  # check mz & mzH
  expect_equal(format(ova$mz(), digits = 8, nsmall = 5),
               "44139.82038")
  expect_equal(format(ova$mzH(), digits = 8, nsmall = 5),
               "44139.82038")
  expect_equal(format(ova$mzH(charge = 2), digits = 8, nsmall = 5),
               "22070.41383")
  expect_equal(format(ova$mz(exact = FALSE), digits = 8, nsmall = 5),
               "44167.72934")
  expect_equal(format(ova$mzH(exact = FALSE), digits = 8, nsmall = 5),
               "44167.72934")
  expect_equal(format(ova$mzH(charge = 2, exact = FALSE), digits = 8, nsmall = 5),
               "22084.36837")
  # Check formula
  expect_equal(ova$formula(),
               c(C=1949, H=3077, N=501, O=617, P=2, S=22))
  expect_equal(ova$formula(ignoreModifications = TRUE),
               c(C=1901, H=2997, N=499, O=575, S=22))
  expect_equal(ova$formula(ignoreSequence = TRUE),
               c(C=48, H=80, N=2, O=42, P=2, S=0))
  expect_equal(ova$formula(ignoreDisulfideBridges = TRUE),
               c(C=1949, H=3079, N=501, O=617, P=2, S=22))
  expect_equal(ova$formula(ignoreSequence = TRUE,
                           ignoreModifications = TRUE,
                           ignoreDisulfideBridges = TRUE),
               c(C=0, H=0, N=0, O=0, S=0))
  # Check modifications
  expect_equal(ova$modifications, data.frame(
    short = c("H", "N","P", "NAc"),
    number = c(5,2,2,1)
  ))
  expect_equal(ova$modifications.Definitions.Table,
               aminoAcidModifications()$table)
  expect_equal(ova$modifications.code, "H5N2P2NAc1")
  expect_equal(ova$modifications.text,
               "5 x Hexose;2 x HexNac;2 x Phosphate;1 x NTerminal Acetylation")
  expect_equal(ova$modifications.Nr, 10)
  expect_equal(ova$modifications.Nr.Unique, 4)
  ovaMods <- data.frame(H=5, N = 2, P = 2, NAc=1)
  expect_equal(ova$modifications.t, ovaMods)
  expect_equal(ova$disulfideBridges, 1)
  # no sequence
  ova <- protein$new(averageMass = 42749.60,
                     accurateMass = 42722.4627,
                     disulfideBridges = 1,
                     modificationsDefinitions = aminoAcidModifications(),
                     modificationsTable = data.frame(
                       short = c("H", "N","P", "NAc"),
                       number = c(5,2,2,1)
                     ))
  expect_equal(ova$sequences.Nr, 1)
  expect_equal(ova$sequences, "")
  # Check mass.accurate
  expect_equal(format(ova$mass.accurate(), digits = 8, nsmall = 5),
               "44138.81314")
  expect_equal(format(ova$mass.accurate(ignoreModifications = TRUE),
                      digits = 8, nsmall = 5),
               "42720.44705")
  expect_equal(format(ova$mass.accurate(ignoreSequence = TRUE),
                      digits = 8, nsmall = 5),
               "1418.36609")
  expect_equal(format(ova$mass.accurate(ignoreDisulfideBridges = TRUE),
                      digits = 8, nsmall = 5),
               "44140.82879")
  expect_equal(format(ova$mass.accurate(ignoreSequence = TRUE,
                                        ignoreModifications = TRUE,
                                        ignoreDisulfideBridges = TRUE),
                      digits = 8, nsmall = 5),
               "0.00000")
  # Check mass.average
  expect_equal(format(ova$mass.average(), digits = 8, nsmall = 5),
               "44166.67064")
  expect_equal(format(ova$mass.average(ignoreModifications = TRUE),
                      digits = 8, nsmall = 5),
               "42747.58412")
  expect_equal(format(ova$mass.average(ignoreSequence = TRUE),
                      digits = 8, nsmall = 5),
               "1419.08652")
  expect_equal(format(ova$mass.average(ignoreDisulfideBridges = TRUE),
                      digits = 8, nsmall = 5),
               "44168.68652")
  expect_equal(format(ova$mass.average(ignoreSequence = TRUE,
                                       ignoreModifications = TRUE,
                                       ignoreDisulfideBridges = TRUE),
                      digits = 8, nsmall = 5),
               "0.00000")
  # check mz & mzH
  expect_equal(format(ova$mz(), digits = 8, nsmall = 5),
               "44139.82041")
  expect_equal(format(ova$mzH(), digits = 8, nsmall = 5),
               "44139.82041")
  expect_equal(format(ova$mzH(charge = 2), digits = 8, nsmall = 5),
               "22070.41385")
  expect_equal(format(ova$mz(exact = FALSE), digits = 8, nsmall = 5),
               "44167.67803")
  expect_equal(format(ova$mzH(exact = FALSE), digits = 8, nsmall = 5),
               "44167.67803")
  expect_equal(format(ova$mzH(charge = 2, exact = FALSE),
                      digits = 8, nsmall = 5),
               "22084.34271")
  # Two protein chains
  insMature <- protein$new(sequence = c("GIVEQCCTSICSLYQLENYCN","FVNQHLCGSHLVEALYLVCGERGFFYTPKT"),
                           disulfideBridges = 3,
                           modificationsDefinitions = aminoAcidModifications())
  expect_equal(insMature$sequences.Nr, 2)
  # Check Formula
  expect_equal(insMature$formula(),
               c(C=257, H=383, N=65, O=77, S=6))
  # check mz & mzH
  expect_equal(format(insMature$mz(), digits = 8, nsmall = 5),
               "5804.64492")
  expect_equal(format(insMature$mzH(), digits = 8, nsmall = 5),
               "5804.64492")
  expect_equal(format(insMature$mzH(charge = 6), digits = 8, nsmall = 5),
               "968.28022")
  expect_equal(format(insMature$mz(exact = FALSE), digits = 8, nsmall = 5),
               "5808.58644")
  expect_equal(format(insMature$mzH(exact = FALSE), digits = 8, nsmall = 5),
               "5808.58644")
  expect_equal(format(insMature$mzH(charge = 6, exact = FALSE),
                      digits = 8, nsmall = 5),
               "968.93723")
  # Check modifications
  expect_equal(insMature$modifications, data.frame(
    short = as.character(),
    number = as.integer()
  ))
  expect_equal(insMature$modifications.Definitions.Table,
               aminoAcidModifications()$table)
  expect_equal(insMature$modifications.code, "")
  expect_equal(insMature$modifications.text, "")
  expect_equal(insMature$modifications.Nr, 0)
  expect_equal(insMature$modifications.Nr.Unique, 0)
  ovaMods <- data.frame(H=5, N = 2, P = 2, NAc=1)
  expect_equal(insMature$modifications.t |> dim(), c(1,0)) # 1 rows, 0 cols
  expect_equal(insMature$disulfideBridges, 3)
})
