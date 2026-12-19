
#' R6 Class representing a protein
#'
#' Note: in many ways similar to the 'peptide' object class. The main difference
#'  is that the positions of modifications are not defined. So you can define a
#'  protein sequence with a modification (e.g. Oxidation) somewhere along the
#'  amino acid chain. Another important difference that with this class you can
#'  define more than one amino acid chain (sequence) for a protein.
#'
#' @examples
#' ovalbumin <- protein$new(sequence = paste0("GSIGAASMEFCFDVFKELKVHHANENIFYCPIA",
#'                                            "IMSALAMVYLGAKDSTRTQINKVVRFDKLPGFG",
#'                                            "DSIEAQCGTSVNVHSSLRDILNQITKPNDVYSF",
#'                                            "SLASRLYAEERYPILPEYLQCVKELYRGGLEPI",
#'                                            "NFQTAADQARELINSWVESQTNGIIRNVLQPSS",
#'                                            "VDSQTAMVLVNAIVFKGLWEKAFKDEDTQAMPF",
#'                                            "RVTEQESKPVQMMYQIGLFRVASMASEKMKILE",
#'                                            "LPFASGTMSMLVLLPDEVSGLEQLESIINFEKL",
#'                                            "TEWTSSNVMEERKIKVYLPRMKMEEKYNLTSVL",
#'                                            "MAMGITDVFSSSANLSGISSAESLKISQAVHAA",
#'                                            "HAEINEAGREVVGSAEAGVDAASVSEEFRADHP",
#'                                            "FLFCIKHIATNAVLFFGRCVSP"),
#'                          disulfideBridges = 1,
#'                          modificationsDefinitions = aminoAcidModifications(),
#'                          modificationsTable = data.frame(
#'                            short = c("H", "N","P", "NAc"),
#'                            number = c(5,2,2,1)
#'                          ))
#' ovalbumin
#' ovalbumin$mass.average()
#' @export
protein <- R6Class(
  "protein",
  private = list(
    proteinData_ = list(
      # character vector: name of protein
      name = NA,
      # metadata for protein, optional
      uniprot = list(
        # uniprot name
        name = NA,
        # uniprot accession code
        accession = NA
      )
    ),
    # character vector. Contains the amino acid sequences of the peptide chains
    peptides_ = NA,
    # Numeric vector. Contains average mass of the peptide(s). This can be used in
    #  stead of the sequence(s). Length should be the same as the length of the
    #  peptides_ private property/field. Ignored if the Sequence is present (not
    #  NA or '')
    peptidesAverage_ = NA,
    # Numeric vector. Contains accurate mass of the peptide(s). This can be used
    #  in stead of the sequence(s). Length should be the same as the length of
    #  the peptides_ private property/field. Ignore if the Sequence is present
    #  (not NA or '')
    peptidesAccurate_ = NA,
    # Integer vector. Defines the number of disulfide bridges present in the
    #  protein. Special care needs to be taken when the sequence is unknown.
    #  If disulfidebridges are defined (>0) the number will be used in
    #  calculations irrespective of whether the sequence is known
    disulfideBridges_ = 0,
    # Empty vector (NA) if no modifications are defined. If modifications are
    #  defined this private property/field will be an object of the
    #  proteinModifications class
    modifications_ = NA,
    # Data.frame that defines which modifications are present (via their short)
    #  and how many are on the peptide chains
    modificationsTable_ = data.frame(
      short = as.character(),
      number = as.integer()
    )
  ),
  public = list(
    #' @description creates a new 'protein' object
    #'
    #' @param sequences character vector. Each element defines an amino acid
    #'  sequence
    #' @param averageMass numeric vector. Each number defines the average mass
    #'  of one of the peptides. Not required/ignored when amino acid sequences
    #'  are known
    #' @param accurateMass  numeric vector. Each number defines the average mass
    #'  of one of the peptides. Not required/ignored when amino acid sequences
    #'  are known
    #' @param modificationsTable data.frame (or NA) that defines which
    #'  modifications are present (via their short) and how many are on the
    #'  peptide chains
    #' @param modificationsDefinitions proteinModifications object (or NA). Note
    #'  that the object is cloned internally
    #' @param disulfideBridges integer vector. Defines how many disulfide
    #'  bridges are present in the protein. Special care needs to be taken when
    #'  the sequence is unknown. If disulfidebridges are defined (>0) the number
    #'  will be used in calculations irrespective of whether the sequence is
    #'  known
    #'
    #' @returns a new 'protein' object
    #' @export
    initialize = function(sequences = "",
                          averageMass = NA,
                          accurateMass = NA,
                          modificationsTable = NA,
                          modificationsDefinitions = NA,
                          disulfideBridges = 0){
      private$peptides_ <- sequences
      private$peptidesAverage_ <- as.numeric()
      private$peptidesAccurate_ <- as.numeric()
      for (counter in 1:self$sequences.Nr){
        if (is.na(private$peptides_[counter]) |
            (nchar(private$peptides_[counter]) == 0)){
          private$peptidesAverage_ <- append(private$peptidesAverage_, averageMass[counter])
          private$peptidesAccurate_ <- append(private$peptidesAccurate_, accurateMass[counter])
        } else {
          private$peptidesAverage_ <- append(private$peptidesAverage_, NA)
          private$peptidesAccurate_ <- append(private$peptidesAccurate_, NA)
        }
      }
      if (!identical(modificationsDefinitions, NA)){
        private$modifications_ <- modificationsDefinitions$clone()
      } else {
        private$modifications_ <- proteinModifications$new()
      }
      self$disulfideBridges <- disulfideBridges
      if (!identical(modificationsTable, NA)){
        self$modifications <- modificationsTable
      }
      invisible(self)
    },
    #' @description For printing purposes: prints a summrary of the protein data
    #' @param ... no arguments, the function takes care of printing
    print = function(...){
      if (!identical(private$proteinData_$name, NA)){
        cat(paste(c("Protein         : ", private$proteinData_$name,"\n"), collapse = ""))
      }
      cat(paste(c("Sequences #     : ", self$sequences.Nr,"\n"), collapse = ""))
      cat(paste(c("S-S Bridges     : ", private$disulfideBridges_,"\n"), collapse = ""))
      cat(paste(c("Modifications   : ", self$modifications.Nr,"\n"), collapse = ""))
      if (self$modifications.Nr > 0){
        cat(paste(c("Mod. Code       : ", self$modifications.code,"\n"), collapse = ""))
      }
    },
    #' @description determines the formula CxHy... for the protein
    #'
    #' @param ignoreSequence logical, if TRUE then the sequence(s) is not
    #'  included in the calculation. Default is FALSE
    #' @param ignoreDisulfideBridges logical, if TRUE then the disulfide bridges
    #'  are not taken into account for the calculation. Default is FALSE
    #' @param ignoreModifications logical, if TRUE then the modifications
    #'  are not taken into account for the calculation. Default is FALSE
    #'
    #' @returns a named integer vector, the formula, e.g. c(C=6, H=12, O=6)
    #' @export
    formula = function(ignoreSequence = FALSE,
                       ignoreDisulfideBridges = FALSE,
                       ignoreModifications = FALSE){
      result <- emptyFormula()
      if (!ignoreSequence){
        for (counter in 1:length(private$peptides_)){
          if (!(is.na(private$peptides_[counter]) |
                (nchar(private$peptides_[counter]) == 0))){
            result <- result %f+% peptide$new(sequence = private$peptides_[counter])$formula()
          }
        }
        if (!ignoreDisulfideBridges){
          result <- result %f-% (private$disulfideBridges_*c(H=2))
        }
      }
      if (!ignoreModifications){
        if (self$modifications.Nr > 0){
          for (counter in 1:nrow(private$modificationsTable_)){
            if (private$modificationsTable_$number[counter] > 0){
              for (modCounter in 1:private$modificationsTable_$number[counter]){
                result <- result %f+% (self$modifications.Definitions$modification(short = private$modificationsTable_$short[counter])[[1]]$formula.gain |> stringToFormulaWErrorHandling())
                result <- result %f-% (self$modifications.Definitions$modification(short = private$modificationsTable_$short[counter])[[1]]$formula.loss |> stringToFormulaWErrorHandling())
              }
            }
          }
        }
      }
      return(result)
    },
    #' @description determines the average mass for the protein
    #'
    #' @param ignoreSequence logical, if TRUE then the sequence(s) is not
    #'  included in the calculation. Default is FALSE
    #' @param ignoreDisulfideBridges logical, if TRUE then the disulfide bridges
    #'  are not taken into account for the calculation. Default is FALSE
    #' @param ignoreModifications logical, if TRUE then the modifications
    #'  are not taken into account for the calculation. Default is FALSE
    #'
    #' @returns a numeric vector
    #' @export
    mass.average = function(ignoreSequence = FALSE,
                            ignoreDisulfideBridges = FALSE,
                            ignoreModifications = FALSE){
      result <- 0
      if (!ignoreSequence){
        for (counter in 1:length(private$peptides_)){
          if (is.na(private$peptides_[counter]) |
              (nchar(private$peptides_[counter]) == 0)){
            result <- result + ifelse(is.na(private$peptidesAverage_[counter]),
                                      0,
                                      private$peptidesAverage_[counter])
          } else {
            result <- result + peptide$new(sequence = private$peptides_[counter])$formula() |>
              formulaToMass(enviPat = TRUE, exact = FALSE)
          }
        }
        if (!ignoreDisulfideBridges){
          result <- result - ((private$disulfideBridges_*c(H=2)) |>
                                formulaToMass(enviPat = TRUE, exact = FALSE))
        }
      }
      if (!ignoreModifications){
        if (self$modifications.Nr > 0){
          for (counter in 1:nrow(private$modificationsTable_)){
            if (private$modificationsTable_$number[counter] > 0){
              for (modCounter in 1:private$modificationsTable_$number[counter]){
                result <- result + (self$modifications.Definitions$modification(short = private$modificationsTable_$short[counter])[[1]]$mass.gain.average)
                result <- result - (self$modifications.Definitions$modification(short = private$modificationsTable_$short[counter])[[1]]$mass.loss.average)
              }
            }
          }
        }
      }
      return(result)
    },
    #' @description determines the accurate mass for the protein
    #'
    #' @param ignoreSequence logical, if TRUE then the sequence(s) is not
    #'  included in the calculation. Default is FALSE
    #' @param ignoreDisulfideBridges logical, if TRUE then the disulfide bridges
    #'  are not taken into account for the calculation. Default is FALSE
    #' @param ignoreModifications logical, if TRUE then the modifications
    #'  are not taken into account for the calculation. Default is FALSE
    #'
    #' @returns a numeric vector
    #' @export
    mass.accurate = function(ignoreSequence = FALSE,
                             ignoreDisulfideBridges = FALSE,
                             ignoreModifications = FALSE){
      result <- 0
      if (!ignoreSequence){
        for (counter in 1:length(private$peptides_)){
          if (is.na(private$peptides_[counter]) |
              (nchar(private$peptides_[counter]) == 0)){
            result <- result + ifelse(is.na(private$peptidesAccurate_[counter]),
                                      0,
                                      private$peptidesAccurate_[counter])
          } else {
            result <- result + peptide$new(sequence = private$peptides_[counter])$formula() |>
              formulaToMass(enviPat = TRUE, exact = TRUE)
          }
        }
        if (!ignoreDisulfideBridges){
          result <- result - ((private$disulfideBridges_*c(H=2)) |>
                                formulaToMass(enviPat = TRUE, exact = TRUE))
        }
      }
      if (!ignoreModifications){
        if (self$modifications.Nr > 0){
          for (counter in 1:nrow(private$modificationsTable_)){
            if (private$modificationsTable_$number[counter] > 0){
              for (modCounter in 1:private$modificationsTable_$number[counter]){
                result <- result + (self$modifications.Definitions$modification(short = private$modificationsTable_$short[counter])[[1]]$mass.gain.accurate)
                result <- result - (self$modifications.Definitions$modification(short = private$modificationsTable_$short[counter])[[1]]$mass.loss.accurate)
              }
            }
          }
        }
      }
      return(result)
    },
    #' @description
    #'  Calculates the m/z (mass/charge) of the peptide
    #'
    #' @param ignoreSequence if TRUE, then the amino acid
    #'  sequence is not taken into account when calculating the
    #'  mass. Default is FALSE
    #' @param ignoreDisulfideBridges logical, if TRUE then the disulfide bridges
    #'  are not taken into account for the calculation. Default is FALSE
    #' @param ignoreModifications if TRUE, then the
    #'  modifications present are not taken into account
    #'  when calculating the mass. Default is FALSE
    #' @param exact determines if the exact (TRUE, default) or the average (FALSE)
    #'  mass is calculated
    #' @param adducts numeric vector, number of adducts 'attached to' or 'removed
    #'  from' the (originally neutral) molecule
    #' @param adductFormula formula (named numeric vector) of the adduct
    #' @param adductCharge numeric vector indicating the actual charge per adduct
    #'
    #' @returns a numeric value
    #' @export
    mz = function(ignoreSequence = FALSE,
                  ignoreDisulfideBridges = FALSE,
                  ignoreModifications = FALSE,
                  exact = TRUE,
                  adducts = 1,
                  adductFormula = protonFormula(),
                  adductCharge = 1){
      if (exact){
        return(self$mass.accurate(ignoreSequence = ignoreSequence,
                                  ignoreModifications = ignoreModifications,
                                  ignoreDisulfideBridges = ignoreDisulfideBridges) |>
                 massToMz(
                   adducts = adducts,
                   adductFormula = adductFormula,
                   adductCharge = adductCharge,
                   enviPat = TRUE,
                   exact = TRUE
                 )
        )
      } else {
        return(self$mass.average(ignoreSequence = ignoreSequence,
                                  ignoreModifications = ignoreModifications,
                                  ignoreDisulfideBridges = ignoreDisulfideBridges) |>
                 massToMz(
                   adducts = adducts,
                   adductFormula = adductFormula,
                   adductCharge = adductCharge,
                   enviPat = TRUE,
                   exact = FALSE
                 )
        )
      }
    },
    #' @description
    #'  Calculates the m/z (mass/charge) of the protonated
    #'  peptide
    #'
    #' @param ignoreSequence if TRUE, then the amino acid
    #'  sequence is not taken into account when calculating the
    #'  mass. Default is FALSE
    #' @param ignoreDisulfideBridges logical, if TRUE then the disulfide bridges
    #'  are not taken into account for the calculation. Default is FALSE
    #' @param ignoreModifications if TRUE, then the
    #'  modifications present are not taken into account
    #'  when calculating the mass. Default is FALSE
    #' @param exact determines if the exact (TRUE, default) or the average (FALSE)
    #'  mass is calculated
    #' @param charge charge state. Ddefault is 1, giving the m/z of the [M+H]+
    #'  ion
    #'
    #' @returns a numeric value
    #' @export
    mzH = function(ignoreSequence = FALSE,
                   ignoreDisulfideBridges = FALSE,
                   ignoreModifications = FALSE,
                   exact = TRUE,
                   charge = 1){
      if (exact){
        return(self$mass.accurate(
          ignoreSequence = ignoreSequence,
          ignoreDisulfideBridges = ignoreDisulfideBridges,
          ignoreModifications = ignoreModifications
          ) |>
            massToMzH(
              charge = charge,
              enviPat = TRUE,
              exact = TRUE
            )
        )
      } else {
        return(self$mass.average(
          ignoreSequence = ignoreSequence,
          ignoreDisulfideBridges = ignoreDisulfideBridges,
          ignoreModifications = ignoreModifications
        ) |>
          massToMzH(
            charge = charge,
            enviPat = TRUE,
            exact = FALSE
          )
        )
      }
    }
  ),
  active = list(
    #' @field sequences gets and sets the amino acid chains of the protein
    sequences = function(value){
      if (missing(value)){
        return(private$peptides_)
      } else {
        private$peptides_ <- value
      }
    },
    #' @field sequences.Nr gets the number of peptide chains in the protein
    sequences.Nr  = function(value){
      if (missing(value)){
        return(length(private$peptides_))
      } else {
        # read-only
      }
    },
    #' @field disulfideBridges gets and sets the number of disulfide bridges
    #'  present in the protein
    disulfideBridges = function(value){
      if (missing(value)){
        return(private$disulfideBridges_)
      } else {
        if (value >= 0){
          private$disulfideBridges_ <- as.integer(value)
        } else {
          warning("# of disulfide bridges should be 0 or positive integer ")
        }
      }
    },
    #' @field modifications gets and sets the modifications table; data.frame
    #'  with columns 'short' and 'number'
    modifications = function(value){
      if (missing(value)){
        return(private$modificationsTable_)
      } else {
        if (identical(value, NA)){
          private$modificationsTable_ <- data.frame(
            short = as.character(),
            number = as.integer()
          )
        } else {
          private$modificationsTable_ <- value
        }
      }
    },
    #' @field modifications.t gets a transposed modifications table: one row
    #'  where the columns have the name of the short and the data is the number
    modifications.t = function(value){ # transposed data.frame
      if (missing(value)){
        if (!identical(self$modifications, NA)){
          result <- as.data.frame(t(self$modifications[,-1]))
          colnames(result) <- self$modifications[,1]
          return(result)
        } else {
          return(NA)
        }
      } else {
        # read-only
      }
    },
    #' @field modifications.Definitions gets and sets the proteinModifications
    #'  object inside the protein object
    modifications.Definitions = function(value){
      if (missing(value)){
        return(private$modifications_)
      } else {
        private$modifications_ <- value
      }
    },
    #' @field modifications.Definitions.Table returns the proteinModifications
    #'  in table format. REad-only
    modifications.Definitions.Table = function(value){
      if (missing(value)){
        if (!identical(private$modifications_, NA)){
          return(private$modifications_$table)
        } else {
          return(NA)
        }
      } else {
        # read-only
      }
    },
    #' @field modifications.code gets a character vector which represents the
    #'  modifications present in a 'Formula' format. Example: 'Hex1Ox2'
    modifications.code = function(value){
      if (missing(value)){
        if (self$modifications.Nr > 0){
          result <- ""
          for (counter in 1:nrow(self$modifications)){
            if (self$modifications$number[counter] > 0){
              result <- paste0(result,
                               ifelse(self$modifications$number[counter] == 1,
                                      self$modifications$short[counter],
                                      paste0(self$modifications$short[counter], self$modifications$number[counter])))
            }
          }
          return(modificationCode(modificationTable = self$modifications))
        } else {
          return("")
        }
      } else {
        # read-only
      }
    },
    #' @field modifications.text constructs a character vector which describes
    #'  the number of each modification. Example: '1 x Hexose;1 x Phosphate'
    modifications.text = function(value){
      if (missing(value)){
        if (self$modifications.Nr > 0){
          tempResult <- self$modifications |>
            dplyr::filter(number > 0)
          tempResult$short <- purrr::map_chr(
            tempResult$short, ~self$modifications.Definitions$modification(short = .x, returnTable = TRUE)$name
          )
          return(paste(paste(tempResult$number, tempResult$short, sep = " x "), collapse = ";"))
        } else {
          return("")
        }
      } else {
        # read-only
      }
    },
    #' @field modifications.Nr returns the number of modifications present on
    #'  the protein as defined by 'modifications.table'
    modifications.Nr = function(value){
      if (missing(value)){
        if (self$modifications.Nr.Unique > 0){
          return(sum(private$modificationsTable_$number))
        } else {
          return(0)
        }
      } else {
        # read-only
      }
    },
    #' @field modifications.Nr.Unique returns the number of unique modifications
    #'  present on the protein as defined by 'modifications.table'
    modifications.Nr.Unique = function(value){
      if (missing(value)){
        if (!identical(private$modificationsTable_, NA)){
          return(nrow(private$modificationsTable_))
        } else {
          return(0)
        }
      } else {
        # read-only
      }
    },
    #' @field metadata gets and sets the metadata
    metadata = function(value){
      if (missing(value)){
        return(private$proteinData_)
      } else {
        private$proteinData_ <- value
      }
    },
    #' @field name gets and sets the name
    name = function(value){
      if (missing(value)){
        return(private$proteinData_$name)
      } else {
        private$proteinData_$name <- value
      }
    },
    #' @field uniprot gets and sets the uniprot accession code
    uniprot = function(value){
      if (missing(value)){
        return(private$proteinData_$uniprot)
      } else {
        private$proteinData_$uniprot <- value
      }
    }
  )
)
