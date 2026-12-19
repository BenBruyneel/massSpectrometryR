
#' @title Generates a pre-defined (incomplete) table of names of fragments for
#'  the ions resulting when fragmenting a peptide in MS
#' @note will possibly be removed in the future
#'
#' @return a data.frame of two columns: 'name' and 'series name' of fragments
#' @export
peptideFragments <- function(){
  return(
    data.frame(name = c('aions', 'aionsH2O', 'aionsNH3',
                        'bions', 'bionsH2O', 'bionsNH3',
                        'bionsH2Oadd', 'cions', 'xions',
                        'yions', 'yionsH2O', 'yionsNH3',
                        'zions'),
               series = c('a', 'a-H2O', 'a-NH3',
                          'b', 'b-H2O', 'b-NH3',
                          'b+H2O', 'c', 'x',
                          'y', 'y-H2O', 'y-NH3',
                          'z'))
  )
}

#' @title Digests a sequence and returns
#'
#' @param sequence character vector representing the amino acid sequence to be
#'  digested. Note: the letters in sequence will be changed to upper case.
#' @param enzyme character string specifying the enzyme to be used for the
#'  digestion. Default is 'trypsin'. Other options are 'trypsin.strict', 'pepsin',
#'  'chymotrypsin','chymotrypsin.strict' and 'Glu-C'
#' @param missed integer vector: the maximum number of allowed missed cleavages
#' @param correct logical vector. Default is FALSE. If TRUE, then if the
#'  argument 'missed' is larger then the number of cleavage sites, the 'missed'
#'  argument is reduced to the number of cleavage sites. If TRUE than also
#'  a number of cleavage sites of zero is ignored
#'
#' @return data.frame with the columns 'peptide', 'start', 'stop' and 'mc'
#'  (missed cleavages)
#' @export
#'
#' @note This function is an modified version of the Digest function found in
#'  the package 'OrgMassSpecR'
digest <- function(sequence, enzyme = "trypsin",
                   missed = 0, correct = FALSE){

  # need to re-do function to streamline it

  ## determine cleavage sites according to enzyme specific rules

  seq_vector <- strsplit(sequence, split = "")[[1]]
  end_position <- length(seq_vector)

  if(enzyme == "trypsin") {
    if(seq_vector[end_position] == "K" | seq_vector[end_position] == "R") {
      seq_vector[end_position] <- "!"
      seq_string <- paste(seq_vector, collapse = "")
    } else seq_string <- sequence
    # prevent cleavage at K and R if followed by P
    seq_string <- gsub("KP", "!P", seq_string)
    seq_string <- gsub("RP", "!P", seq_string)
    seq_vector <- strsplit(seq_string, split = "")[[1]]
    stop <- grep("K|R", seq_vector)
    start <- stop + 1
  } else {
    if(enzyme == "trypsin.strict") {
      if(seq_vector[end_position] == "K" | seq_vector[end_position] == "R") {
        seq_vector[end_position] <- "!"
        seq_string <- paste(seq_vector, collapse = "")
      } else seq_string <- sequence
      seq_vector <- strsplit(seq_string, split = "")[[1]]
      stop <- grep("K|R", seq_vector)
      start <- stop + 1
    } else {
      if(enzyme == "pepsin") {
        if(seq_vector[end_position] == "F" | seq_vector[end_position] == "L" |
           seq_vector[end_position] == "W" | seq_vector[end_position] == "Y" |
           seq_vector[end_position] == "A" | seq_vector[end_position] == "E" |
           seq_vector[end_position] == "Q") {
          seq_vector[end_position] <- "!"
        }
        stop <- grep("F|L|W|Y|A|E|Q", seq_vector)
        start <- stop + 1
      } else {
        if (enzyme == "chymotrypsin"){
          if (seq_vector[end_position] %in% c("F","Y","W","M","E","D","L","N")){
            seq_vector[end_position] <- "!"
            seq_string <- paste(seq_vector, collapse = "")
          } else {
            seq_string <- sequence
          }
          # prevent cleavage at residues if followed by P
          seq_string <- gsub("FP", "!P", seq_string)
          seq_string <- gsub("YP", "!P", seq_string)
          seq_string <- gsub("WP", "!P", seq_string)
          seq_string <- gsub("MP", "!P", seq_string)
          seq_string <- gsub("EP", "!P", seq_string)
          seq_string <- gsub("DP", "!P", seq_string)
          seq_string <- gsub("LP", "!P", seq_string)
          seq_string <- gsub("NP", "!P", seq_string)
          seq_vector <- strsplit(seq_string, split = "")[[1]]
          stop <- grep("F|Y|W|M|E|D|L|N", seq_vector)
          start <- stop + 1
        } else {
          if (enzyme == "chymotrypsin.strict"){
            if (seq_vector[end_position] %in% c("F","Y","W")){
              seq_vector[end_position] <- "!"
              seq_string <- paste(seq_vector, collapse = "")
            } else {
              seq_string <- sequence
            }
            # prevent cleavage at residues if followed by P
            seq_string <- gsub("FP", "!P", seq_string)
            seq_string <- gsub("YP", "!P", seq_string)
            seq_string <- gsub("WP", "!P", seq_string)
            seq_vector <- strsplit(seq_string, split = "")[[1]]
            stop <- grep("F|Y|W", seq_vector)
            start <- stop + 1
          } else {
            if (enzyme == "Glu-C"){
              if (seq_vector[end_position] %in% c("D","E")){
                seq_vector[end_position] <- "!"
                seq_string <- paste(seq_vector, collapse = "")
              } else {
                seq_string <- sequence
              }
              seq_vector <- strsplit(seq_string, split = "")[[1]]
              stop <- grep("D|E", seq_vector)
              start <- stop + 1
            } else {
              warning(paste(c("Enzyme ",enzyme," not defined"), collapse = ""))
              return(NA)
            }
          }
        }
      }
    }
  }

  if (length(stop) == 0){
    warning("sequence does not contain cleavage sites")
    if (!correct){
      return(NA)
    } else {
      missed <- 0
    }
  } else {
    if(missed > length(stop)){
      warning("number of specified missed cleavages is greater than the maximum possible")
      if (!correct){
        return(NA)
      } else {
        missed <- length(stop)
      }
    }
  }

  ## cleave sequence
  cleave <- function(sequence, start, stop, misses) {
    peptide <- substring(sequence, start, stop)
    mc <- rep(misses, times = length(peptide))
    result <- data.frame(peptide, start, stop, mc, stringsAsFactors = FALSE)
    return(result)
  }

  # peptides if 0 missed cleavages
  start <- c(1, start)
  stop <- c(stop, end_position)
  results <- cleave(sequence, start, stop, 0)

  # peptides if missed cleavages > 0
  if(missed > 0) {
    for(i in 1:missed) {
      start_tmp <- start[1:(length(start) - i)]
      stop_tmp <- stop[(1 + i):length(stop)]
      peptide <- cleave(sequence, start_tmp, stop_tmp, i)
      results <- rbind(results, peptide)
    }
  }
  return(results)
}

#' @title peptideFormula
#' @description gives formula of a peptide string
#'
#' @note does not check for non-amino acid letters, modifications cannot be
#'  specified
#'
#' @param peptide character vector specifying the sequence of amino acids in a
#'  peptide
#' @param aminoAcids R6 object of type 'chemicals' with the amino acid info,
#'  default = aminoAcidResidues()
#'
#' @return a numeric vector
#' @export
#'
#' @examples
#' peptideFormula("SAMPLER")
peptideFormula <- function(peptide, aminoAcids = aminoAcidResidues()){
  peptide <- unlist(stringr::str_split(toupper(peptide),pattern = ""))
  temporary <- lapply(peptide, aminoAcids$getFormula)
  # need to add 1 x water
  summ <- waterFormula()
  for (cntr in 1:length(temporary)){
    summ <- addFormulas(summ,temporary[[cntr]])
  }
  return(summ)
}


#' @title peptideMzH
#' @description gives ion m/z of the protonated peptide
#'
#' @note does not check for non-amino acid letters, modifications cannot be
#'  specified
#'
#' @param peptide character vector specifying the sequence of amino acids in a
#'  peptide
#' @param charge numeric vector specifying the charge of the peptide ion
#' @param aminoAcids R6 object of type 'chemicals' with the amino acid info,
#'  default = aminoAcidResidues()
#' @param elementsInfo R6 object of type 'elements' with the elements masses
#'  info, default = elementsMonoisotopic()
#' @param enviPat logical argument that determines if the enviPat based
#'  calculations should be used. Default is FALSE. For monoisotopoc masses
#'  there is no difference, but for average masses of larger molecules (with
#'  complicated isotope patterns) it's highly recommended to use enviPat = TRUE
#'  with exact = FALSE
#' @param exact determines if the exact (TRUE, default) or the average (FALSE)
#'  mass is calculated (ignored if enviPat is FALSE)
#'
#' @return a numeric vector
#' @export
#'
#' @examples
#' peptideMzH("SAMPLER")
#' peptideMzH("SAMPLER", charge = 2)
#' peptideMzH("SAMPLER", elementsInfo = elementsAverage())
peptideMzH <- function(peptide, charge = 1,
                       aminoAcids = aminoAcidResidues(),
                       elementsInfo = elementsMonoisotopic(),
                       enviPat = FALSE, exact = TRUE){
  peptideFormula(peptide, aminoAcids = aminoAcids) |>
    formulaToMass(elementsInfo = elementsInfo,
                  enviPat = enviPat,
                  exact = exact) |>
    massToMzH(charge = charge, elementsInfo = elementsInfo,
              enviPat = enviPat,
              exact = exact)
}

#' @title counts the occurence of a amino acid (sequence) in another amino acid
#'  sequence
#'
#' @param thePeptide character vector, the peptide to be searched
#' @param searchPeptide character vector, the amino acid sequence to search for
#' @param doNotSplice if FALSE the all characters in the searchPeptide are
#'  searched individually.If TRUE then the searchPeptide is searched as a whole.
#'  Default = TRUE
#' @param upper convert both thePeptide & searchPeptides to uppercase before
#'  searching
#'
#' @return numeric vector
#' @export
#'
#' @examples
#' peptideCount("SAMPLER", "P")
#' peptideCount("SAMPLER", "PLER", doNotSplice = TRUE)
#' peptideCount("SAMPLER", "PLER", doNotSplice = FALSE)
peptideCount <- function(thePeptide = NA, searchPeptide = NA, doNotSplice = TRUE, upper = TRUE){
  if (!(is.na(thePeptide) | (identical(searchPeptide,NA)))){
    if (upper){
      thePeptide <- toupper(thePeptide)
      searchPeptide <- toupper(searchPeptide)
    }
    if (length(searchPeptide) == 1){
      if (doNotSplice){
        return(stringr::str_count(thePeptide, searchPeptide))
      } else {
        return(unlist(lapply(unlist(stringr::str_split(searchPeptide,"")),function(x){peptideCount(thePeptide,x)})))
      }
    } else {
      return(unlist(lapply(searchPeptide, function(x){peptideCount(thePeptide,x)})))
    }
  } else {
    return(NA)
  }
}

