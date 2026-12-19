
#' @title translates a modification table into a formula-style character vector
#'
#' @param modificationTable a data.frame with at least a character column named
#'  short which defines the modification, and an integer column which defines
#'  the times a modification is present
#'
#' @returns character vector
#' @export
#'
#' @examples
#' modificationCode(data.frame(short = c("Hex","CAM"), number = c(2,1)))
#' modificationCode(data.frame(short = c("Hex","CAM"), number = c(2,3)))
#' modificationCode(data.frame(short = c("Hex","CAM"), number = c(2,0)))
#' modificationCode(data.frame(short = c("Hex","CAM"), number = c(0,0)))
modificationCode <- function(modificationTable = data.frame(short = as.character(),
                                                            number = as.integer())){
  result <- ""
  if (nrow(modificationTable)>0){
    for (counter in 1:nrow(modificationTable)){
      if (modificationTable$number[counter] > 0){
        result <- paste0(result,
                         paste0(modificationTable$short[counter],
                                modificationTable$number[counter]))
      }
    }
  }
  return(result)
}

# ---- gainLoss ----

#' R6 Class representing a (chemical) modification
#'
#' @description defines what happens to e.g. an amino acid which gets modified.
#'
#' Note: if the formula of a modification is not known, it can be defined by
#'  mass, however this will cause the formula functions to produce incomplete
#'  formulas
#'
#' @examples
#'   gainLoss$new(name = "Hexose",
#'                short = "H",
#'                gainFormula = "C6H10O5",
#'                lossFormula = "")
#'
#' @export
gainLoss <- R6Class(
  "gainLoss",
  private = list(
    # formula which gets added. E.g. c(H=1) for the of a proton
    gainFormula = NA,
    # average mass gain of the modification. If a gainFormula is defined, this
    # value is calculated 'automatically'
    gainAverage = NA,
    # accurate (monoisotopic) mass gain of the modification. If a gainFormula is
    # defined, this value is calculated 'automatically'
    gainAccurate = NA,
    # formula which gets subtracted. E.g. c(H=1) for the loss of a proton
    lossFormula = NA,
    # average mass loss due to the modification. If a lossFormula is defined,
    # this value is calculated 'automatically'
    lossAverage = NA,
    # accurate (monoisotopic) mass loss due to the modification. If a
    # lossFormula is defined, this value is calculated 'automatically'
    lossAccurate = NA,
    # name of the modification
    name_ = NA,
    # short(ened name) of the modification
    short_ = NA,
    # If defined, it specifies how many times this modification can happen
    range_ = NA
  ),
  public = list(
    #' @description
    #'  Creates a new gainLoss object
    #'
    #' @param name character vector. Name of the modification
    #' @param short character vector. Short(ened) name of the modification
    #' @param gainFormula formula which gets added. E.g. c(H=1) for a proton
    #' @param gainAverage average mass gain of the modification. If a gainFormula
    #'  is defined, this value is calculated 'automatically'
    #' @param gainAccurate accurate (monoisotopic) mass gain of the modification.
    #'  If a gainFormula is defined, this value is calculated 'automatically'
    #' @param lossFormula formula which gets subtracted. E.g. c(H=1) for the loss
    #'  of a proton
    #' @param lossAverage average mass loss due to the modification. If a
    #'  lossFormula is defined, this value is calculated 'automatically'
    #' @param lossAccurate accurate (monoisotopic) mass loss due to the modification.
    #'  If a lossFormula is defined, this value is calculated 'automatically'
    #' @param range If defined, it specifies how many times this modification can
    #'  happen
    #'
    #' @returns new 'gainLoss' object
    initialize = function(name = NA,
                          short = NA,
                          gainFormula = NA,
                          gainAverage = NA,
                          gainAccurate = NA,
                          lossFormula = NA,
                          lossAverage = NA,
                          lossAccurate = NA,
                          range = NA){
      self$name <- name
      self$short <- short
      self$formula.gain <- gainFormula
      private$gainAverage <- gainAverage
      private$gainAccurate <- gainAccurate
      self$formula.loss <- lossFormula
      private$lossAverage <- lossAverage
      private$lossAccurate <- lossAccurate
      self$range = range
      invisible()
    },
    #' For printing purposes: prints a table of the gainLoss data
    #' @param ... no arguments, the function takes care of printing
    print = function(...){
      print(self$table)
    }
  ),
  active = list(
    #' @field table retrieves all info on the modification in data.frame format.
    #'  Column names are same as used in the 'initialize' function, except for
    #'  range which gets split into a min and max column. Read only. Mass
    #'  changes are calculated from formulas if available
    table = function(value){
      if (missing(value)){
        return(
          data.frame(
            name = self$name,
            short = self$short,
            gainFormula = self$formula.gain,
            gainAverage = self$mass.gain.average,
            gainAccurate = self$mass.gain.accurate,
            lossFormula = self$formula.loss,
            lossAverage = self$mass.loss.average,
            lossAccurate = self$mass.loss.accurate,
            min = self$range[1],
            max = self$range[2]
          )
        )
      } else {
        # read-only
      }
    },
    #' @field table.internal retrieves all info on the modification in
    #'  data.frame format. Column names are same as used in the 'initialize'
    #'  function, except for range which gets split into a min and max column.
    #'  Read only. This table does not contain calculated values. It shows the
    #'  data as it is inside the object
    table.internal = function(value){
      if (missing(value)){
        return(
          data.frame(
            name = self$name,
            short = self$short,
            gainFormula = private$gainFormula,
            gainAverage = private$gainAverage,
            gainAccurate = private$gainAccurate,
            lossFormula = private$lossFormula,
            lossAverage = private$lossAverage,
            lossAccurate = private$lossAccurate,
            min = self$range[1],
            max = self$range[2]
          )
        )
      } else {
        # read-only
      }
    },
    #' @field name returns or sets the name of the modification. When setting
    #'  the name most interpunction is removed (semi-colons, commas, hyphens,
    #'  etc)
    name = function(value){
      if (missing(value)){
        return(private$name_)
      } else {
        # no ; in name allowed
        private$name_ <-
          strReplaceAll(string = value,
                        pattern = c(";",",","-","_","/","~"),
                        replacement = "")
      }
    },
    #' @field short returns or sets the short(ened name) of the modification.
    #'  When setting the short most interpunction is removed (semi-colons,
    #'  commas, hyphens, etc)
    short = function(value){
      if (missing(value)){
        return(private$short_)
      } else {
        # no ; in short allowed
        private$short_ <-
          strReplaceAll(string = value,
                        pattern = c(";",",","-","_","/","~"),
                        replacement = "")
      }
    },
    #' @field formula.gain gets or sets the formula gain of the modifications.
    #'  Character vector, e.g. c(H=3, C=1). When setting the value, if the
    #'  formula string does not give a valid formula it will use an empty string
    #'  as the formula.gain
    formula.gain = function(value){
      if (missing(value)){
        if (is.na(private$gainFormula)){
          return(NA)
        } else {
          private$gainFormula
        }
      } else {
        if (identical(value, "") | is.na(value)){
          private$gainFormula <- NA
        } else {
          if (validFormula(value, string = TRUE)){
            private$gainFormula <- value
          } else {
            private$gainFormula <- ""
          }
        }
      }
    },
    #' @field mass.gain.accurate gets or sets the accurate mass gain of the
    #'  modification. If the gain formula is a valid formula, then the accurate
    #'  mass gain will be calculated from that. The (internal) mass.gain.accurate
    #'  value will be ignored and can only be seen via the table.internal field
    mass.gain.accurate = function(value){
      if (missing(value)){
        if (is.na(private$gainFormula)){
          if (is.na(private$gainAccurate)){
            return(0)
          } else {
            return(private$gainAccurate)
          }
        } else {
          if (validFormula(private$gainFormula,
                           string = TRUE)){
            return(private$gainFormula |>
                     stringToFormulaWErrorHandling(showError = FALSE,
                                                   returnEmptyNA = TRUE) |>
                     formulaToMass(enviPat = TRUE,
                                   exact = TRUE,
                                   removeNA = TRUE))
          } else {
            return(0)
          }
        }
      } else {
        private$gainAccurate <- value
      }
    },
    #' @field mass.gain.average gets or sets the average mass gain of the
    #'  modification. If the gain formula is a valid formula, then the average
    #'  mass gain will be calculated from that. The (internal) mass.gain.average
    #'  value will be ignored and can only be seen via the table.internal field
    mass.gain.average = function(value){
      if (missing(value)){
        if (is.na(private$gainFormula)){
          if (is.na(private$gainAverage)){
            return(0)
          } else {
            return(private$gainAverage)
          }
        } else {
          if (validFormula(private$gainFormula,
                           string = TRUE)){
            return(private$gainFormula |>
                     stringToFormulaWErrorHandling(showError = FALSE,
                                                   returnEmptyNA = TRUE) |>
                     formulaToMass(enviPat = TRUE,
                                   exact = FALSE,
                                   removeNA = TRUE))
          } else {
            return(0)
          }
        }
      } else {
        private$gainAverage <- value
      }
    },
    #' @field formula.loss gets or sets the formula loss of the modifications.
    #'  Character vector, e.g. c(H=3, C=1). When setting the value, if the
    #'  formula string does not give a valid formula it will use an empty string
    #'  as the formula.loss
    formula.loss = function(value){
      if (missing(value)){
        if (is.na(private$lossFormula)){
          return(NA)
        } else {
          private$lossFormula
        }
      } else {
        if (identical(value, "") | is.na(value)){
          private$lossFormula <- NA
        } else {
          if (validFormula(value, string = TRUE)){
            private$lossFormula <- value
          } else {
            private$lossFormula <- ""
          }
        }
      }
    },
    #' @field mass.loss.accurate gets or sets the accurate mass loss of the
    #'  modification. If the loss formula is a valid formula, then the accurate
    #'  mass loss will be calculated from that. The (internal) mass.loss.accurate
    #'  value will be ignored and can only be seen via the table.internal field
    mass.loss.accurate = function(value){
      if (missing(value)){
        if (is.na(private$lossFormula)){
          if (is.na(private$lossAccurate)){
            return(0)
          } else {
            return(private$lossAccurate)
          }
        } else {
          if (validFormula(private$lossFormula,
                           string = TRUE)){
            return(private$lossFormula |>
                     stringToFormulaWErrorHandling(showError = FALSE,
                                                   returnEmptyNA = TRUE) |>
                     formulaToMass(enviPat = TRUE,
                                   exact = TRUE,
                                   removeNA = TRUE))
          } else {
            return(0)
          }
        }
      } else {
        private$lossAccurate <- value
      }
    },
    #' @field mass.loss.average gets or sets the average mass loss of the
    #'  modification. If the loss formula is a valid formula, then the average
    #'  mass loss will be calculated from that. The (internal) mass.loss.average
    #'  value will be ignored and can only be seen via the table.internal field
    mass.loss.average = function(value){
      if (missing(value)){
        if (is.na(private$lossFormula)){
          if (is.na(private$lossAverage)){
            return(0)
          } else {
            return(private$lossAverage)
          }
        } else {
          if (validFormula(private$lossFormula,
                           string = TRUE)){
            return(private$lossFormula |>
                     stringToFormulaWErrorHandling(showError = FALSE,
                                                   returnEmptyNA = TRUE) |>
                     formulaToMass(enviPat = TRUE,
                                   exact = FALSE,
                                   removeNA = TRUE))
          } else {
            return(0)
          }
        }
      } else {
        private$lossAverage <- value
      }
    },
    #' @field mass.change.accurate gets the change in accurate mass due to the
    #'  modification (+gain+loss), read-only
    mass.change.accurate = function(value){
      if (missing(value)){
        return(self$mass.gain.accurate-self$mass.loss.accurate)
      } else {
        # cannot set this
      }
    },
    #' @field mass.change.average gets the change in average mass due to the
    #'  modification (+gain+loss), read-only
    mass.change.average = function(value){
      if (missing(value)){
        return(self$mass.gain.average-self$mass.loss.average)
      } else {
        # cannot set this
      }
    },
    #' @field useFormulas determinesif both
    useFormulas = function(value){
      if (missing(value)){
        return(!is.na(self$formula.gain) & !is.na(self$formula.loss) )
      } else {
        # cannot set this
      }
    },
    #' @field range gets and sets the range of the number of modifications
    #'  allowed. Returns a two-element integer, the first being the minimum, the
    #'  second being the maximum number of modifications. If only 1 integer
    #'  value is provided to set, then it will be both the minimum and the
    #'  maximum, e.g. 2 will become c(2,2) --> minimum and maximum = 2
    range = function(value){
      if (missing(value)){
        if (identical(private$range_, NA)){
          return(c(0,0))
        } else {
          return(private$range_)
        }
      } else {
        if (identical(value, NA)){
          private$range_ <- c(0,0)
        } else {
          if (length(value) == 1){
            private$range_ <- c(value, value)
          } else {
            private$range_ <- value[1:2]
          }
        }
      }
    }
  )
)

# ---- proteinModifications ----

#' R6 Class representing a set of modifications
#'
#' Warning: all elements inside this object should be unique
#'
#' @description
#' Every element inside the object is of R6 Class gainLoss type
#'
#' @examples
#' test <- proteinModifications$new(gainsLosses = list(
#'   gainLoss$new(name = "Hexose",
#'                short = "H",
#'                gainFormula = "C6H10O5",
#'                lossFormula = NA),
#'   gainLoss$new(name = "HexNac",
#'                short = "N",
#'                gainFormula = "C8H13N1O5",
#'                lossFormula = NA),
#'   gainLoss$new(name = "Phosphate",
#'                short = "P",
#'                gainFormula = "HPO3",
#'                lossFormula = NA),
#'   gainLoss$new(name = "N-Terminal Acetylation",
#'                short = "NAc",
#'                gainFormula = "C2H2O1",
#'                lossFormula = NA),
#'   gainLoss$new(name = "Oxidation",
#'                short = "Ox",
#'                gainFormula = "O1",
#'                lossFormula = NA),
#'   gainLoss$new(name = "Carbamidomethyl",
#'                short = "CAM",
#'                gainFormula = "C2H4O1N1",
#'                lossFormula = "H1")
#' )
#' )
#' test
#' @export
proteinModifications <- R6Class(
  "modifications",
  private = list(
  ),
  public = list(
    #' @field gainsLosses a list of modification definitions of type 'gainLoss'
    gainsLosses = list(),
    #' @description creates a new modifications list
    #'
    #' @param gainsLosses a list of defined, initialized gainLoss objects
    #'
    #' @returns a new proteinModifications object
    initialize = function(gainsLosses = list()){
      self$gainsLosses <- gainsLosses
      invisible(self)
    },
    #' @description For printing purposes: prints a table of the modifications
    #'  present in the object
    #' @param ... no arguments, the function takes care of printing
    print = function(...){
      print(self$table)
    },
    #' @description gets the modification that has a certain name or short
    #'
    #' @param name character vector. Name of the modification to be returned
    #' @param short character vector. Short of the modification to be returned.
    #'  Only used if 'name' is NA
    #' @param returnTable logical vector. If TRUE then single data.frame of the
    #'  modification is returned, not a list. Default is FALSE
    #'  of a data.frame is returned
    #' @param internal.table logical vector. If TRUE then an internal table is
    #'  returned. Ignored if 'returnTable' is FALSE. Default is FALSE
    #'
    #' @returns a list of one or more gainLoss objects or a single row modification
    #'  table (data.frame)
    #' @export
    modification = function(name = NA,
                            short = NA,
                            returnTable = FALSE,
                            internal.table = FALSE){
      if (is.na(name)){
        result <- as.integer(purrr::map(short,
                                        ~which(.x == self$modification.shorts)))
        # result <- which(short %in% self$modification.shorts)
      } else {
        result <- as.integer(purrr::map(name,
                                        ~which(.x == self$modification.names)))
        #result <- which(name %in% self$modification.names)
      }
      result <- result[!is.na(result)]
      if (length(result)>0){
        result <- purrr::map(result, ~self$gainsLosses[[.x]]$clone())
      } else {
        result <- list()
      }
      if (returnTable){
        if (length(result)>0){
          if (!internal.table) {
            return(purrr::map_df(result, ~.x$table))
          } else {
            return(purrr::map_df(result, ~.x$table.internal))
          }
        } else {
          return(data.frame(
            name = as.character(),
            short = as.character(),
            gainFormula = as.character(),
            gainAverage = as.numeric(),
            gainAccurate = as.numeric(),
            lossFormula = as.character(),
            lossAverage = as.numeric(),
            lossAccurate = as.numeric(),
            min = as.integer(),
            max = as.integer()
            )
          )
        }
      }
      return(result)
    },
    #' @description save the modifications in table format (csv-type file)
    #'
    #' @param filename filename (including path) of the file to save to
    #' @param sep separator to use in the file. Default is ';'
    #'
    #' @returns nothing
    #' @export
    save = function(filename = NA, sep = ";"){
      if (!is.na(filename)){
        utils::write.table(self$table.internal, file = filename, sep = sep,
                           row.names = FALSE, col.names = TRUE, na = "")
      }
      invisible(self)
    },
    #' @description load modifications from a file in table format (csv-type
    #'  file)
    #'
    #' @param filename filename (including path) of the file to load from
    #' @param readFunction function to be used. Default is utils::read.table
    #' @param sep separator used in the file. Default is ';'
    #'
    #' @note currently present modifications are overwritten
    #' @note this method depends very much on correct formats of all fields/
    #'  columns and has a lot of potential for errors
    #'
    #' @returns nothing
    #' @export
    load = function(filename = NA, readFunction = utils::read.table, sep = ";"){
      if (!is.na(filename)){
        tempdf <- readFunction(file = filename, sep = sep,
                               header = TRUE, na.strings = NA)
      }
      if (nrow(tempdf) > 0){
        if (sum(purrr::map_lgl(colnames(tempdf),
                               ~.x %in% c("name", "short", "gainFormula",
                                          "gainAverage", "gainAccurate",
                                          "lossFormula", "lossAverage",
                                          "lossAccurate","min","max"))) == 10){
          self$gainsLosses <- list()
          for (counter in 1:nrow(tempdf)){
            self$gainsLosses[[counter]] <- gainLoss$new(
              name = tempdf$name[counter],
              short = tempdf$short[counter],
              gainFormula = tempdf$gainFormula[counter],
              gainAverage = tempdf$gainAverage[counter],
              gainAccurate = tempdf$gainAccurate[counter],
              lossFormula = tempdf$lossFormula[counter],
              lossAverage = tempdf$lossAverage[counter],
              lossAccurate = tempdf$lossAccurate[counter],
              range = c(tempdf$min[counter], tempdf$max[counter])
            )
          }
        }
      }
      invisible(self)
    }
  ),
  active = list(
    #' @field table retrieves all info on the modifications in data.frame format.
    #'  Column names are same as used in the 'initialize' function, except for
    #'  range which gets split into a min and max column. Read only. Mass
    #'  changes are calculated from formulas if available
    table = function(value){
      if (missing(value)){
        if (length(self$gainsLosses) == 0){
          return(data.frame(name = as.character(),
                            short = as.character(),
                            gainFormula = as.character(),
                            gainAverage = as.numeric(),
                            gainAccurate = as.numeric(),
                            lossFormula = as.character(),
                            lossAverage = as.numeric(),
                            lossAccurate = as.numeric(),
                            min = as.integer(),
                            max = as.integer()))
        } else {
          purrr::map_df(self$gainsLosses,
                        ~.x$table)
        }
      } else {
        # read-only
      }
    },
    #' @field table.internal retrieves all info on the modification in
    #'  data.frame format. Column names are same as used in the 'initialize'
    #'  function, except for range which gets split into a min and max column.
    #'  Read only. This table does not contain calculated values. It shows the
    #'  data as it is inside the objects
    table.internal = function(value){
      if (missing(value)){
        if (length(self$gainsLosses) == 0){
          return(gainLoss$new()$table.internal[-1,])
        } else {
          purrr::map_df(self$gainsLosses,
                        ~.x$table.internal)
        }
      } else {
        # read-only
      }
    },
    #' @field modification.Nr returns the number of modifications defined. Read
    #'  only
    modification.Nr = function(value){
      if (missing(value)){
        return(length(self$gainsLosses))
      } else {
        # read-only
      }
    },
    #' @field modification.names reutrns the names of modifications defined.
    #'  Read only
    modification.names = function(value){
      if (missing(value)){
        if (self$modification.Nr > 0){
          purrr::map_chr(self$gainsLosses,
                         ~.x$name)
        } else {
          return(as.character())
        }
      } else {
        # read-only
      }
    },
    #' @field modification.shorts reutrns the shorts of modifications defined.
    #'  Read only
    modification.shorts = function(value){
      if (missing(value)){
        if (self$modification.Nr > 0){
          purrr::map_chr(self$gainsLosses,
                         ~.x$short)
        } else {
          return(as.character())
        }
      } else {
        # read-only
      }
    },
    #' @field modification.ranges reutrns the ranges of modifications defined.
    #'  Read only. Note: the returned ranges are in list format
    modification.ranges = function(value){ # note: returns list !!
      if (missing(value)){
        if (self$modification.Nr > 0){
          purrr::map(self$gainsLosses,
                     ~.x$range)
        } else {
          return(as.list())
        }
      } else {
        # read-only
      }
    }
  )
)

# ---- aminoAcidModifications ----

#' @title Returns a pre-defined object which contains some common amino acid
#'  modifications
#'
#' @return An object of class proteinModifications containing some common amino
#'  acid modifications
#' @examples
#' print(aminoAcidModifications())
#'
#' @export
aminoAcidModifications <- function(){
  return(
    proteinModifications$new(gainsLosses = list(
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
                   lossFormula = "H1"),
      gainLoss$new(name = "Disulfide Bridge",
                   short = "SS",
                   gainFormula = "",
                   lossFormula = "H1")
      )
    )
  )
}
