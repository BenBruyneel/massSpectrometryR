# ---- peptide ----

#' R6 Class representing a peptide
#'
#' Note: in many ways similar to the 'protein' object class. The main difference
#'  is that the positions of modifications are defined. So you can define a
#'  protein sequence with a modification (e.g. Oxidation) at a specific place
#'  along the amino acid chain. Another important difference that with this
#'  class you can  only one amino acid chain (sequence) for a protein.
#'
#' @examples
#' pept <- peptide$new(sequence = "LYAEERYPILPEYLQCVKELYR")
#' pept
#' @export
peptide <- R6Class("peptide",
                   private = list(
                     # character vector. Contains the amino acid sequence of the
                     #  peptide chain
                     peptide_ = NA,
                     # Empty vector (NA) if no modifications are defined. If
                     #  modifications are #  defined this private property/field
                     #  will be an object of the proteinModifications class
                     modifications.Definitions_ = NA,
                     # Data.frame that defines which modifications are present
                     #  (via their short) and what their position is on the
                     #  peptide chain
                     modifications_ = data.frame(
                       short = as.character(),
                       position = as.integer()
                     ),
                     # metadata for peptide, optional
                     metadata_ = NA
                   ),
                   public = list(
                     #' @description creates a new 'peptide' object
                     #'
                     #' @param sequence character vector. Defines an amino acid
                     #'  sequence
                     #' @param modificationsTable data.frame (or NA) that
                     #'  defines which modifications are present (via their
                     #'  short) and their position along the peptide chain
                     #' @param modificationsDefinitions proteinModifications
                     #'  object (or NA). Note that the object is cloned
                     #'  internally
                     #'
                     #' @note Disulfide bridges need to be defined via
                     #'  modifications for objects of this class
                     #'
                     #' @returns a new 'peptide' object
                     #' @export
                     initialize = function(sequence = "",
                                           modificationsTable = NA,
                                           modificationsDefinitions = NA){
                       self$sequence <- sequence
                       if (!identical(modificationsDefinitions, NA)){
                         self$modifications.Definitions <- modificationsDefinitions$clone()
                       } else {
                         self$modifications.Definitions <- proteinModifications$new()
                       }
                       self$modifications <- modificationsTable
                       invisible(self)
                     },
                     #' @description For printing purposes: prints a summrary of the protein data
                     #' @param ... no arguments, the function takes care of printing
                     print = function(...){
                       cat(paste(c("Sequence        : ",self$sequence,"\n"), collapse = ""))
                       cat(paste(c("Modifications # : ", self$modifications.Nr,"\n"), collapse = ""))
                       if (self$modifications.Nr > 0){
                         cat("Modifications   : \n")
                         print(self$modifications.AA.Table)
                       }
                     },
                     #' @description for finding which amino acid can be found
                     #'  at a certain position alonf the peptide chain
                     #'
                     #' @param position integer vector. Must be > 0 and <= the
                     #'  peptide length
                     #'
                     #' @returns character vector
                     #' @export
                     sequence.which = function(position){
                       if ((position >0) & (position<self$length)){
                         return(substr(self$sequence,
                                       start = position,
                                       stop = position))
                       } else {
                         return(NA)
                       }
                     },
                     #' @description find the position of an amino acid or a
                     #'  sequence of amino acids
                     #'
                     #' @param AA character vector. Amino acid pattern to be
                     #'  searched for. Note: this can be a reguular expression
                     #'  like e.g. 'R|K'
                     #'
                     #' @returns integer vector. The position(s) along the amino
                     #'  acid chain where the pattern begins
                     #' @export
                     sequence.where.aa = function(AA){
                       return(unname(stringr:::str_locate_all(self$sequence,
                                                              pattern = AA)[[1]][,1]))
                     },
                     #' @description find the position of one or more
                     #'  modifications
                     #'
                     #' @param short character vector. Short(ened) names of the
                     #'  modification(s) to be seached for
                     #'
                     #' @returns integer vector. The position(s) along the amino
                     #'  acid chain where the modification(s) exist
                     #' @export
                     sequence.where.mod = function(short){
                       if (short %in% self$modifications.Definitions$modification.shorts){
                         return(
                           (self$modifications |>
                              dplyr::rename(short2 = short) |>
                              dplyr::filter(short2 %in% short))$position
                         )
                       } else {
                         return(NA)
                       }
                     },
                     #' @description Retrieve part of the amino acid sequence.
                     #'  Note: intended for internal use.
                     #'
                     #' @param startSeq integer vector, specifies the start of
                     #'  the part of the amino acid sequence to retrieve
                     #' @param endSeq integer vector, specifies the end of the
                     #'  part of the amino acid sequence to retrieve
                     #'
                     #' @return character vector
                     #' @export
                     sequence.part = function(startSeq = 1L, endSeq = self$length){
                       if (!identical(private$peptide_, NA)){
                         temporary <- self$length
                         if ((startSeq %in% 1:temporary) &
                             (endSeq %in% 1:temporary) &
                             (endSeq >= startSeq)){
                           temporary <- substr(self$sequence,
                                               startSeq, endSeq)
                           return(temporary)
                         }
                       }
                       return(NA)
                     },
                     #' @description
                     #' Retrieve part of the variable modification string.
                     #'  Note: intended for internal use.
                     #'
                     #' @param startSeq integer vector, specifies the start of
                     #'  the part of the variable modification string to
                     #'  retrieve
                     #' @param endSeq integer vector, specifies the end of the
                     #'  part of the variable modification string to retrieve
                     #'
                     #' @returns data.frame
                     #' @export
                     modifications.part = function(startSeq = 1L, endSeq = self$length){
                       if (!identical(self$sequence, NA)){
                         if (self$modifications.Nr>0)
                           return(self$modifications[(self$modifications$position >= startSeq) &
                                                       self$modifications$position <= endSeq,])
                       }
                       return(data.frame(short = as.character(),
                                         position = as.integer()))
                     },
                     #' @description
                     #' Generates a new peptide which is a part of the peptide.
                     #'  Modifications present are included.
                     #'
                     #' @param startSeq start of the sequence
                     #' @param endSeq end of the sequence
                     #'
                     #' @note if the stretch startSeq:endSeq is not completely
                     #'  covering the peptide sequence NA will be returned
                     #'
                     #' @returns a peptide object
                     #' @export
                     peptide.part = function(startSeq = 1L, endSeq = self$length){
                       return(peptide$new(sequence = self$sequence.part(startSeq = startSeq,
                                                                        endSeq = endSeq),
                                          modificationsDefinitions = self$modifications.Definitions,
                                          modificationsTable = self$modifications.part(startSeq = startSeq,
                                                                                       endSeq = endSeq) |>
                                            dplyr::mutate(position = position - startSeq + 1) |>
                                            dplyr::select(short, position))
                       )
                     },
                     #' @description
                     #' Generates the chemical formula for part of the peptide
                     #'
                     #' @param startSeq start of the sequence
                     #' @param endSeq end of the sequence
                     #' @param ignoreSequence if TRUE, then the amino acid
                     #'  sequence is not taken into account when calculating the
                     #'  chemical formula. Default is FALSE
                     #' @param ignoreModifications if TRUE, then the
                     #'  modifications present are not taken into account
                     #'  when calculating the chemical formula. Default is FALSE
                     #'
                     #' @note: this function can be slowing down code if it gets
                     #'  called repeatedly as it internally calls the peptide.part
                     #'  function.
                     #'
                     #' @returns a chemical formula (named integer vector), e.g.
                     #'  c(C=1, H=4)
                     #' @export
                     formula.part = function(startSeq = 1L, endSeq = self$length,
                                             ignoreSequence = FALSE,
                                             ignoreModifications = FALSE){
                       return(self$peptide.part(startSeq = startSeq,
                                                endSeq = endSeq)$formula(ignoreSequence = ignoreSequence,
                                                                         ignoreModifications = ignoreModifications)
                       )
                     },
                     #' @description
                     #' Generates the chemical formula for the peptide
                     #'
                     #' @param ignoreSequence if TRUE, then the amino acid
                     #'  sequence is not taken into account when calculating the
                     #'  chemical formula. Default is FALSE
                     #' @param ignoreModifications if TRUE, then the
                     #'  modifications present are not taken into account
                     #'  when calculating the chemical formula. Default is FALSE
                     #'
                     #' @returns a chemical formula (named integer vector), e.g.
                     #'  c(C=1, H=4)
                     #' @export
                     formula = function(ignoreSequence = FALSE,
                                        ignoreModifications = FALSE){
                       result <- emptyFormula()
                       if (!ignoreSequence){
                         if (self$length > 0){
                           result <- result %f+% peptideFormula(peptide = self$sequence)
                         }
                       }
                       if (!ignoreModifications){
                         if (self$modifications.Nr > 0){
                           theMods = self$modifications |>
                             dplyr::group_by(short) |>
                             dplyr::summarize(number = n()) |>
                             dplyr::ungroup() |>
                             as.data.frame()
                           for (counter in 1:nrow(theMods)){
                             if (theMods$number[counter] > 0){
                               for (modCounter in 1:theMods$number[counter]){
                                 result <- result %f+% (self$modifications.Definitions$modification(short = theMods$short[counter])[[1]]$formula.gain |> stringToFormulaWErrorHandling())
                                 result <- result %f-% (self$modifications.Definitions$modification(short = theMods$short[counter])[[1]]$formula.loss |> stringToFormulaWErrorHandling())
                               }
                             }
                           }
                         }
                       }
                       return(result)
                     },
                     #' @description
                     #'  Calculates the mass of the peptide
                     #'
                     #' @param ignoreSequence if TRUE, then the amino acid
                     #'  sequence is not taken into account when calculating the
                     #'  mass. Default is FALSE
                     #' @param ignoreModifications if TRUE, then the
                     #'  modifications present are not taken into account
                     #'  when calculating the mass. Default is FALSE
                     #' @param elementsInfo elements masses to be used, needs to be of class
                     #'  elements, default is elementsMonoisotopic(). The elementsAverage() function
                     #'  does not produce 100% correct answer for a lot of molecules due to the
                     #'  complex isotope patterns that emerge. In case average masses are needed it's
                     #'  better to use the enviPat option
                     #' @param enviPat logical argument that determines if the enviPat based
                     #'  calculations should be used. Default is FALSE. For monoisotopoc masses
                     #'  there is no difference, but for average masses of larger molecules (with
                     #'  complicated isotope patterns) it's highly recommended to use enviPat = TRUE
                     #'  with exact = FALSE
                     #' @param exact determines if the exact (TRUE, default) or the average (FALSE)
                     #'  mass is calculated (ignored if enviPat is FALSE)
                     #'
                     #' @returns a numeric value
                     #' @export
                     mass = function(ignoreSequence = FALSE,
                                     ignoreModifications = FALSE,
                                     elementsInfo = elementsMonoisotopic(),
                                     enviPat = FALSE,
                                     exact = TRUE){
                       return(self$formula(
                         ignoreSequence = ignoreSequence,
                         ignoreModifications = ignoreModifications
                       ) |>
                         formulaToMass(
                           elementsInfo = elementsInfo,
                           enviPat = enviPat,
                           exact = exact
                         )
                       )
                     },
                     #' @description
                     #'  Calculates the m/z (mass/charge) of the peptide
                     #'
                     #' @param ignoreSequence if TRUE, then the amino acid
                     #'  sequence is not taken into account when calculating the
                     #'  mass. Default is FALSE
                     #' @param ignoreModifications if TRUE, then the
                     #'  modifications present are not taken into account
                     #'  when calculating the mass. Default is FALSE
                     #' @param elementsInfo elements masses to be used, needs to be of class
                     #'  elements, default is elementsMonoisotopic()
                     #' @param enviPat logical argument that determines if the enviPat based
                     #'  calculations should be used. Default is FALSE. For monoisotopoc masses
                     #'  there is no difference, but for average masses of larger molecules (with
                     #'  complicated isotope patterns) it's highly recommended to use enviPat = TRUE
                     #'  with exact = FALSE
                     #' @param exact determines if the exact (TRUE, default) or the average (FALSE)
                     #'  mass is calculated (ignored if enviPat is FALSE)
                     #' @param adducts numeric vector, number of adducts 'attached to' or 'removed
                     #'  from' the (originally neutral) molecule
                     #' @param adductFormula formula (named numeric vector) of the adduct
                     #' @param adductCharge numeric vector indicating the actual charge per adduct
                     #'
                     #' @returns a numeric value
                     #' @export
                     mz = function(ignoreSequence = FALSE,
                                   ignoreModifications = FALSE,
                                   elementsInfo = elementsMonoisotopic(),
                                   enviPat = FALSE,
                                   exact = TRUE,
                                   adducts = 1,
                                   adductFormula = protonFormula(),
                                   adductCharge = 1){
                       return(self$formula(
                         ignoreSequence = ignoreSequence,
                         ignoreModifications = ignoreModifications
                       ) |>
                         formulaToMass(
                           elementsInfo = elementsInfo,
                           enviPat = enviPat,
                           exact = exact
                         ) |>
                         massToMz(
                           adducts = adducts,
                           adductFormula = adductFormula,
                           adductCharge = adductCharge,
                           elementsInfo = elementsInfo,
                           enviPat = enviPat,
                           exact = exact
                         )
                       )
                     },
                     #' @description
                     #'  Calculates the m/z (mass/charge) of the protonated
                     #'  peptide
                     #'
                     #' @param ignoreSequence if TRUE, then the amino acid
                     #'  sequence is not taken into account when calculating the
                     #'  mass. Default is FALSE
                     #' @param ignoreModifications if TRUE, then the
                     #'  modifications present are not taken into account
                     #'  when calculating the mass. Default is FALSE
                     #' @param elementsInfo elements masses to be used, needs to be of class
                     #'  elements, default is elementsMonoisotopic()
                     #' @param enviPat logical argument that determines if the enviPat based
                     #'  calculations should be used. Default is FALSE. For monoisotopoc masses
                     #'  there is no difference, but for average masses of larger molecules (with
                     #'  complicated isotope patterns) it's highly recommended to use enviPat = TRUE
                     #'  with exact = FALSE
                     #' @param exact determines if the exact (TRUE, default) or the average (FALSE)
                     #'  mass is calculated (ignored if enviPat is FALSE)
                     #' @param charge charge state. Ddefault is 1, giving the
                     #' m/z of the [M+H]+ ion
                     #'
                     #' @returns a numeric value
                     #' @export
                     mzH = function(ignoreSequence = FALSE,
                                    ignoreModifications = FALSE,
                                    elementsInfo = elementsMonoisotopic(),
                                    enviPat = FALSE,
                                    exact = TRUE,
                                    charge = 1){
                       return(self$formula(
                         ignoreSequence = ignoreSequence,
                         ignoreModifications = ignoreModifications
                       ) |>
                         formulaToMass(
                           elementsInfo = elementsInfo,
                           enviPat = enviPat,
                           exact = exact
                         ) |>
                         massToMzH(
                           charge = charge,
                           elementsInfo = elementsInfo,
                           enviPat = enviPat,
                           exact = exact
                         )
                       )
                     },
                     #' @description generates a table of fragments which could
                     #'  arise from fragmenting part of the peptide. The
                     #'  ionseries generated are: a, a-H2O, a-NH3, b, b-H2O,
                     #'  b-NH3, b+H2O, c, x, y, y-H2O, y-NH3, z. Please note
                     #'  that the calculation is relatively 'dumb': it does NOT
                     #'  check whether a fragment is possible at all. Prime
                     #'  example is the B+H2O ion series: these fragment ions
                     #'  can only exist if certain conditions are met.
                     #'  Currently there is no check in this function that
                     #'  checks the conditions/assumptions.
                     #'
                     #' @param startSeq integer vector, specifies the start of
                     #'  the part of the peptide sequence
                     #' @param endSeq integer vector, specifies the end of the
                     #'  part of the peptide sequence
                     #' @param ignoreSequence if TRUE, then the amino acid
                     #'  sequence is not taken into account when calculating the
                     #'  mass. Default is FALSE
                     #' @param ignoreModifications if TRUE, then the
                     #'  modifications present are not taken into account
                     #'  when calculating the mass. Default is FALSE
                     #' @param elementsInfo elements masses to be used, needs to be of class
                     #'  elements, default is elementsMonoisotopic()
                     #' @param enviPat logical argument that determines if the enviPat based
                     #'  calculations should be used. Default is FALSE. For monoisotopoc masses
                     #'  there is no difference, but for average masses of larger molecules (with
                     #'  complicated isotope patterns) it's highly recommended to use enviPat = TRUE
                     #'  with exact = FALSE
                     #' @param exact determines if the exact (TRUE, default) or the average (FALSE)
                     #'  mass is calculated (ignored if enviPat is FALSE)
                     #' @param onlyIons default = TRUE, only information on the
                     #'  13 (earlier mentioned) ion series is generated. If
                     #'  FALSE then an additional 10 columns are generated with
                     #'  info on the ionseries
                     #' @param chargeState charge state of the ions in the
                     #'  generated table
                     #' @param returnFormulas default = FALSE, if TRUE then in
                     #'  stead of numerical values the table will be populated
                     #'  by the chemical formulas of the neutral fragments or
                     #'  charged fragment ions
                     #' @param formulaIncludeChargeProtons default = FALSE, if
                     #'  TRUE then protons will be included in the formulas
                     #'  (ignored when ' returnFormulas = FALSE)
                     #'
                     #' @return a data.frame with fragment information
                     fragments = function(startSeq = 1, endSeq = self$length,
                                          ignoreModifications = FALSE,
                                          ignoreSequence = FALSE,
                                          elementsInfo = elementsMonoisotopic(),
                                          enviPat = FALSE,
                                          exact = TRUE,
                                          onlyIons = TRUE,
                                          chargeState = 1,
                                          returnFormulas = FALSE,
                                          formulaIncludeChargeProtons = FALSE){
                       pepSeries <- list()
                       thePeptide <- self$sequence
                       pepSeries$nTerminal <- rev(lapply((startSeq):(endSeq-1),
                                                         function(x){self$peptide.part(
                                                           startSeq = startSeq,
                                                           endSeq = endSeq-x)}))
                       pepSeries$cTerminal <- rev(lapply((startSeq+1):endSeq,
                                                         function(x){self$peptide.part(
                                                           startSeq = x,
                                                           endSeq = endSeq)}))
                       result <- dplyr::tibble(
                         nTerminal = purrr::map_chr(pepSeries$nTerminal,
                                                    ~.x$sequence),
                         cTerminal = purrr::map_chr(pepSeries$cTerminal,
                                                    ~.x$sequence),
                         nTerminalFormula = purrr::map(pepSeries$nTerminal,
                                                       ~.x$formula(ignoreSequence = ignoreSequence,
                                                                   ignoreModifications = ignoreModifications)),
                         cTerminalFormula = purrr::map(pepSeries$cTerminal,
                                                       ~.x$formula(ignoreSequence = ignoreSequence,
                                                                   ignoreModifications = ignoreModifications))
                       )
                       # formulas a-ions
                       result$aions <- purrr::map(result$nTerminalFormula,
                                                  ~subtractFormulas(.x, c(C=1, H=2, O=2)))
                       # formulas a - H2O
                       result$aionsH2O  <- purrr::map(result$nTerminalFormula,
                                                      ~subtractFormulas(.x, c(C=1, H=4, O=3)))
                       # formulas a - NH3
                       result$aionsNH3  <- purrr::map(result$nTerminalFormula,
                                                      ~subtractFormulas(.x, c(C=1, H=5, O=2, N=1)))
                       # formulas b-ions
                       result$bions <- purrr::map(result$nTerminalFormula,
                                                  ~subtractFormulas(.x, c(H=2, O=1)))
                       # formulas b - H2O
                       result$bionsH2O  <- purrr::map(result$nTerminalFormula,
                                                      ~subtractFormulas(.x, c(H=4, O=2)))
                       # formulas b - NH3
                       result$bionsNH3  <- purrr::map(result$nTerminalFormula,
                                                      ~subtractFormulas(.x, c(H=5, O=1, N=1)))
                       # formulas b + H2O
                       result$bionsH2Oadd  <- purrr::map(result$nTerminalFormula,
                                                         ~.x)
                       # formulas c-ions
                       result$cions  <- purrr::map(result$nTerminalFormula,
                                                   ~subtractFormulas(.x, c(O=1)) |>
                                                     addFormulas(formula2 = c(N=1, H=1)))
                       # formulas x-ions
                       result$xions  <- purrr::map(result$cTerminalFormula,
                                                   ~subtractFormulas(.x, c(H=2)) |>
                                                     addFormulas(formula2 = c(C=1, O=1)))
                       # formulas y-ions
                       result$yions <- purrr::map(result$cTerminalFormula,
                                                  ~.x)
                       # formulas y - H2O
                       result$yionsH2O  <- purrr::map(result$cTerminalFormula,
                                                      ~subtractFormulas(.x, c(H=2, O=1)))
                       # formulas y - NH3
                       result$yionsNH3  <- purrr::map(result$cTerminalFormula,
                                                      ~subtractFormulas(.x, c(N=1, H=3)))
                       # formulas zions
                       result$zions  <- purrr::map(result$cTerminalFormula,
                                                   ~subtractFormulas(.x, c(N=1, H=2)))

                       if (!returnFormulas){
                         for (counter in 1:ncol(result)){
                           if (grepl(colnames(result)[counter],pattern = "ions")){
                             for (rowCounter in 1:nrow(result)){
                               result[[rowCounter, counter]][[1]] <- result[[rowCounter, counter]][[1]] |>
                                 formulaToMass(elementsInfo = elementsInfo,
                                               enviPat = enviPat,
                                               exact = exact) |>
                                 massToMzH(charge = chargeState,
                                           elementsInfo = elementsInfo,
                                           enviPat = enviPat,
                                           exact = exact)
                             }
                             result[, counter] <- unlist(result[, counter])
                           }
                         }
                       } else {
                         if (formulaIncludeChargeProtons){
                           for (counter in 1:ncol(result)){
                             if (grepl(colnames(result)[counter],pattern = "ions")){
                               for (rowCounter in 1:nrow(result)){
                                 result[[rowCounter, counter]][[1]] <- addFormulas(result[[rowCounter, counter]][[1]], protonFormula() * chargeState)
                               }
                             }
                           }
                         }
                       }
                       if (onlyIons) {
                         return(result[,-c(1:4)])
                       } else {
                         return(result)
                       }
                       return(result)
                     },
                     #' @description generates a numeric vector containing
                     #'  'expected' immonium ions based on the amino acid
                     #'  content of part of the peptide. Please note that this
                     #'  function does NOT take into account possible
                     #'  (fixed or variable) modifications
                     #'
                     #' @param startSeq integer vector, specifies the start of
                     #'  the part of the peptide sequence
                     #' @param endSeq integer vector, specifies the end of the
                     #'  part of the peptide sequence
                     #'
                     #' @return numeric vector
                     fragments.immoniumIons = function(){
                       theSequence <- self$sequence
                       if (!is.na(theSequence)){
                         toReturn <- as.numeric()
                         theSequence <- unlist(strsplit(theSequence,split = ""))
                         for (counter in 1:length(theSequence)){
                           theIon <- switch(theSequence[counter],
                                            # in most cases:
                                            # subtractformulas(aminoAcidResidues()$getFormula("X"),c(C=1,H=0, N=0, O=1,S = 0)) %>% formulaToMass() %>% massToMzH()
                                            "D" =  88.0393,    # C3 H6 N1 O2
                                            "E" = 102.0550,    # C4 H8 N1 O2
                                            "F" = 120.0808,    # C8 H10 N1
                                            "H" =  88.0393,    # C5 H8 N3
                                            "I" =  86.0964,    # C5 H12 N1
                                            "K" =  c(84.0808, 101.1073),    # C5 H10 N1, C5 H13 N2
                                            "L" =  86.0964,    # C5 H12 N1
                                            "M" = 104.0528,    # C4 H10 N1 S1
                                            "N" =  87.0553,    # C3 H7 N2 O1
                                            "P" = c(70.0651, 126.0550),     # C4 H8 N1, C6 H8 N1 O2
                                            "Q" = c(84.0444, 101.0709),     # C4 H6 N1 O1, C4 H9 N2 O1
                                            "R" = c(70.0651, 87.0917, 100.0869, 112.0869, 129.1135),    # C4 H8 N1, C4 H11 N2, C4 H10 N3, C5 H10 N3, ?
                                            "S" =  60.0444,    # C2 H6 N1 O1
                                            "T" =  74.0600,    # C3 H8 N1 O1
                                            "V" =  72.0808,    # C4 H10 N1
                                            "W" = 159.0917,    # C10 H11 N2
                                            "Y" = 136.0757,    # C8 H10 N1 O1
                                            "A" = 44.0495,     # ?
                                            NA # default
                           )
                           if (!identical(theIon,NA)){
                             toReturn <- append(toReturn,theIon)
                           }
                         }
                         if (length(toReturn) != 0){
                           return(sort(unique(toReturn)))
                         } else {
                           return(NA)
                         }
                       } else {
                         return(NA)
                       }
                     },
                     #' @description generates a list of peptides that enzymatic
                     #'  digestion produces
                     #'
                     #' @note use \link[massSpectrometryR]{digest}
                     #'
                     #' @param enzyme character string specifying the enzyme to be used for the
                     #'  digestion. Default is 'trypsin'. Other options are 'trypsin.strict', 'pepsin',
                     #'  'chymotrypsin','chymotrypsin.strict' and 'Glu-C'
                     #' @param missed integer vector: the maximum number of allowed missed cleavages
                     #' @param correct logical vector. Default is FALSE. If TRUE, then if the
                     #'  argument 'missed' is larger then the number of cleavage sites, the 'missed'
                     #'  argument is reduced to the number of cleavage sites. If TRUE than also
                     #'  a number of cleavage sites of zero is ignored
                     #'
                     #' @note the metadata of the peptides in the generated list contains
                     #'  the info: enzyme (used) and peptide (specifies position in 'parent'
                     #'  peptide and the number of missed cleavages)
                     #'
                     #' @returns a list of peptide objects
                     #' @export
                     digest = function(enzyme = "trypsin",
                                       missed = 0,
                                       correct = FALSE){
                       resultPeptides <- digest(self$sequence,
                                                enzyme = enzyme,
                                                missed = missed,
                                                correct = correct)
                       if (!identical(resultPeptides, NA)){
                         result <- list()
                         for (counter in 1:nrow(resultPeptides)){
                           result[[length(result)+1]] <- self$peptide.part(startSeq = resultPeptides$start[counter],
                                                                           endSeq = resultPeptides$stop[counter])
                           result[[length(result)]]$metadata <- list(
                             enzyme = enzyme,
                             peptide = resultPeptides[counter,]
                           )
                         }
                         return(result)
                       }
                       return(NA)
                     },
                     #' @description adds a modification from the modifications.Definitions
                     #'  to the peptide
                     #'
                     #' @param short short(ened) name of the modification to be
                     #'  added
                     #' @param position can be integer or character vector. If
                     #'  an integer then it specifies the position(s) where along
                     #'  the peptide sequence to add the modification. If a character
                     #'  vector, then it can is the amino acid (pattern) where the
                     #'  modification is to be added. The pattern can be a regular
                     #'  expression, e.g. 'K|R'
                     #' @param offset integer vector. If the pattern is a character
                     #'  vector, this number specifies the offset from the start
                     #'  of the pattern to add the modification. Can be negative.
                     #'  Ignored if position is an integer
                     #'
                     #' @note if the position (in combination with the offset)
                     #'  is gives a number lower than 1 or higher than the
                     #'  length of the peptide, it is ignored
                     #'
                     #' @note modifications already present in a position are
                     #'  overwritten!
                     #'
                     #' @returns nothing
                     #' @export
                     modifications.add = function(short, position, offset = 0){
                       if (short %in% self$modifications.Definitions$modification.shorts){
                         if (is.Class(position, "character")){
                           findWhere <- self$sequence.where.aa(AA = position)
                         } else {
                           findWhere <- position
                         }
                         if (length(findWhere)>0){
                           findWhere <- findWhere[((findWhere+offset)>0) &
                                                    ((findWhere+offset)<= self$length)]
                           if (length(findWhere)>0){
                             self$modifications <- bind_rows(self$modifications,
                                                             data.frame(
                                                               short = rep(short, length(findWhere)),
                                                               position = findWhere + offset
                                                             ))
                           }
                         }
                         self$modifications <- self$modifications |>
                           dplyr::distinct()
                       } else {
                         warning("Modification cannot be added, it is not present in the modifications definition")
                       }
                       invisible(self)
                     },
                     #' @description removes a modification from the modifications.Definitions
                     #'  from the peptide
                     #'
                     #' @param short short(ened) name of the modification to be
                     #'  removed
                     #' @param position can be integer or character vector. If
                     #'  an integer then it specifies the position(s) where along
                     #'  the peptide sequence to remove the modification. If a
                     #'  character then it can is the amino acid(s) (not a pattern)
                     #'  from where the modification is to be removed.
                     #' @param and logical vector. Default is FALSE. If TRUE then
                     #'  both the short and the position define from where the
                     #'  modification is to be removed. If FALSE then the short
                     #'  position is ignored
                     #'
                     #' @note if the position is a number lower than 1 or higher
                     #'  than the length of the peptide, it is ignored
                     #'
                     #' @returns nothing
                     #' @export
                     modifications.remove = function(short = NA, position = NA, and = FALSE){
                       toRemove <- list(as.integer(), as.integer())
                       if (!identical(short, NA)){
                         toRemove[[1]] <- which(self$modifications$short %in% short)
                       }
                       if (!identical(position, NA)){
                         if (is.Class(position, "character")){
                           toRemove[[2]] <- which(self$modifications$AA %in% position)
                         } else {
                           toRemove[[2]] <- which(self$modifications$position %in% position)
                         }
                       }
                       if (and){
                         toRemove <- generics::intersect(toRemove[[1]], toRemove[[2]])
                       } else {
                         toRemove <- generics::union(toRemove[[1]], toRemove[[2]])
                       }
                       if (length(toRemove)>0){
                         self$modifications <- self$modifications[-toRemove,]
                       }
                       invisible(self)
                     }
                   ),
                   active = list(
                     #' @field length returns the length of the peptide, read-only
                     length = function(value){
                       if (missing(value)){
                         if (!identical(private$peptide_, NA)){
                           return(nchar(private$peptide_))
                         } else {
                           return(0)
                         }
                       } else {
                         # nothing, read-only
                       }
                     },
                     #' @field sequence gets and sets the amino acid sequence of
                     #'  the peptide
                     #' @note if the sequence is set, then the modifications table
                     #'  is removed
                     sequence = function(value){
                       if (missing(value)){
                         return(private$peptide_)
                       } else {
                         if (!identical(value, NA) |
                             (is.Class(value, "character"))){
                           if (nchar(value)>0){
                             value <- toupper(value)
                             checkChar <- purrr::map_lgl(strsplit(value, split = "")[[1]],
                                                         ~.x %in% aminoAcidResidues()$letters)
                             checkChar <- which(!checkChar)
                             if (length(checkChar)>0){
                               stop(paste0("Error: non-AA character at position(s) ",
                                           paste(checkChar,
                                                 collapse = ",")))
                             } else {
                               # if (strLength(value) < strLength(private$peptide_)){
                               # warning("Peptide sequence modified, modification table removed")
                               # }
                               private$peptide_<- value
                               if (self$modifications.Nr>0){
                                 self$modifications <- NA
                                 warning("Peptide sequence modified, modification table removed")
                               }
                               # if (self$modifications.Nr > 0){
                               #  private$modificationsTable_[private$modificationsTable_$position <-
                               #                              strLength(private$peptide_),]
                               # }
                               return()
                             }
                           }
                         }
                         private$peptide_ <- NA
                         private$modifications_ <- data.frame(
                           short = as.character(),
                           position = as.integer()
                         )
                       }
                     },
                     #' @field sequence.aminoacids returns a table of the amino
                     #'  acids present in the peptide sequence and their frequency
                     sequence.aminoacids = function(value){
                       if (missing(value)){
                         return(
                           if (!is.na(self$sequence)){
                             return(
                               as.data.frame((table(strsplit(self$sequence, split = "")[[1]]))) |>
                                 dplyr::mutate(Var1 = as.character(Var1)) |>
                                 dplyr::rename(AA = Var1)
                             )
                           } else {
                             data.frame(AA = as.character(),
                                        Freq = as.integer())
                           }
                         )
                       } else {
                         # do nothing, read-only
                       }
                     },
                     #' @field modifications gets and sets the modification table.
                     #'  The table is in the format of a data.frame with columns
                     #'  short, position and AA. When setting the table only
                     #'  short & position need to be present. Modifications must
                     #'  be present in the modifications.Definition and position
                     #'  must be >0 & <= length of the peptide sequence
                     modifications = function(value){
                       if (missing(value)){
                         if (nrow(private$modifications_)>0){
                           return(private$modifications_ |>
                                    dplyr::mutate(AA = map_chr(private$modifications_$position,
                                                               ~substr(self$sequence,
                                                                       start = .x,
                                                                       stop = .x))) |>
                                    dplyr::arrange(position)
                           )
                         } else {
                           return(private$modifications_)
                         }
                       } else {
                         if (!identical(value, NA)){
                           value <- value |>
                             dplyr::mutate(position = as.integer(position)) |>
                             dplyr::filter(position >= 0,
                                           position <= self$length,
                                           short %in% self$modifications.Definitions$modification.shorts) |>
                             dplyr::select(short, position)
                           private$modifications_ <- value
                         } else {
                           private$modifications_ <- data.frame(
                             short = as.character(),
                             position = as.integer()
                           )
                         }
                       }
                     },
                     #' @field modifications.Nr the number of modifications present, read-only
                     modifications.Nr = function(value){
                       if (missing(value)){
                         return(nrow(self$modifications))
                       } else {
                         # nothing, read-only
                       }
                     },
                     #' @field modifications.Nr.Unique the number of unique modifications, read-only
                     modifications.Nr.Unique = function(value){
                       if (missing(value)){
                         return(length(unique(self$modifications$short)))
                       } else {
                         # nothing, read-only
                       }
                     },
                     #' @field modifications.table gets a data.frame with each
                     #'  short (modification) present and how often they appear
                     #'  along the amino acid sequence. Read-only
                     modifications.table = function(value){
                       if (missing(value)){
                         return(self$modifications |>
                                  dplyr:::group_by(short) |>
                                  dplyr::summarize(frequency = n()) |>
                                  as.data.frame())
                       } else {
                         # nothing, read-only
                       }
                     },
                     #' @field modifications.AA.Table gets a data.frame with each
                     #'  short  (modification) present and how often they appear
                     #'  per amino acid along the amino acid sequence. Read-only
                     modifications.AA.Table = function(value){
                       if (missing(value)){
                         if (self$modifications.Nr>0){
                           return(self$modifications |>
                                    dplyr::summarize(.by = c(short, AA), frequency = n()) |>
                                    as.data.frame())
                         } else {
                           return(data.frame(
                             short = as.character(),
                             AA = as.character(),
                             frequency = as.integer()
                           ))
                         }
                       } else {
                         # nothing, read-only
                       }
                     },
                     #' @field modifications.Definitions gets and sets the proteinModifications
                     #'  object inside the peptide object
                     modifications.Definitions = function(value){
                       if (missing(value)){
                         return(private$modifications.Definitions_)
                       } else {
                         private$modifications.Definitions_ <- value$clone()
                       }
                     },
                     #' @field modifications.Definitions.Table returns the proteinModifications
                     #'  in table format. Read-only
                     modifications.Definitions.Table = function(value){
                       if (missing(value)){
                         if (!identical(private$modifications.Definitions_, NA)){
                           return(private$modifications.Definitions_$table)
                         } else {
                           return(NA)
                         }
                       } else {
                         # nothing, read-only
                       }
                     },
                     #' @field metadata gets and sets the metadata
                     metadata = function(value){
                       if (missing(value)){
                         return(private$metadata_)
                       } else {
                         private$metadata_ <- value
                       }
                     }
                   )
)
