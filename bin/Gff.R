#!/usr/bin/env Rscript

#########################################################################
##                                                                     ##
##     Gff.R                                                           ##
##                                                                     ##
##     Gael A. Millot                                                  ##
##     Chloe Taurel                                                    ##
##     Bioinformatics and Biostatistics Hub                            ##
##     Computational Biology Department                                ##
##     Institut Pasteur Paris                                          ##
##                                                                     ##
#########################################################################




################################ Aim


# The original aime of this program was to create all the fasta files from a .xlsx file.
# It has been slightly modified to create fasta files from a .tsv file, instead of a .xlsx file.
# It also now creates a gff file from the tsv one containing region coordinates. Goalign tool takes feature information, but only from a gff format.
# Note that for the creation of the .gff the tsv file must contain following columns => sequence_id, fr1_start, fr1_end, cdr1_start, cdr1_end, fr2_start, fr2_end, cdr2_start, cdr2_end, fr3_start, fr3_end, cdr3_start, cdr3_end

################################ End Aim


################################ Introduction


################################ End Introduction


################################ Acknowlegments


################################ End Acknowlegments


################################ Initialization


# R version checking
if(version$version.string != "R version 4.3.1 (2023-06-16 ucrt)"){
    cat(paste0("\n\nWARNING: THE ", version$version.string, " IS NOT THE 4.3.1 (2023-06-16 ucrt) RECOMMANDED\n\n"))
}
# other initializations
erase.objects = TRUE # write TRUE to erase all the existing objects in R before starting the algorithm and FALSE otherwise. Beginners should use TRUE
if(erase.objects == TRUE){
    rm(list = ls(all.names = TRUE))
    erase.objects = TRUE
}
erase.graphs = TRUE # write TRUE to erase all the graphic windows in R before starting the algorithm and FALSE otherwise
script <- "Gff"
#cute <- "https://gitlab.pasteur.fr/gmillot/cute_little_R_functions/-/raw/v11.4.0/cute_little_R_functions.R" # single character string indicating the path of the cute_little_R_functions.R file required for this script. Example: cute <- "https://gitlab.pasteur.fr/gmillot/cute_little_R_functions/-/raw/v11.4.0/cute_little_R_functions.R"
#log <- "xlsx2fasta.log" # single character string indicating the name of the log file. Example: log <- "xlsx2fasta.log"


################################ End Initialization



################################ EXAMPLES FOR TEST AND EXPLANATION OF ARGUMENTS

# script <- "Tsv2fastaGff"

### Arguments : 

# fasta_path <- "C:/Users/gmillot/Documents/Git_projects/repertoire_profiler/results/repertoire_profiler_1765310139/alignments/nuc/sequence_alignment_aligned_nuc.fasta"
# tsv_path <- "C:/Users/gmillot/Documents/Git_projects/repertoire_profiler/results/repertoire_profiler_1765310139/tsv/wanted_seq.tsv"
# Name <- "sequence_id"                # name of the column containing the sequence ids
# align_seq <- "sequence_alignment"        # name of the columns containing the sequences to put in the fasta file (can be a single string or several strings seperated by "," if several columns are needed. the fastas will then be created in different folders)
# align_clone_nb <- 3                    # Minimum number of rows in the tsv file. The program expects this to be respected, otherwise raises an error.
# cute <- "C:/Users/gmillot/Documents/Git_projects/repertoire_profiler/bin/cute_little_R_functions_v12.8.R"
# tag <- "CLONE"
# log <- "Tsv2fastaGff.log"

# fasta_path <- "C:/Users/gmillot/Documents/Git_projects/repertoire_profiler/work/eb/fa06768b7175a4ea8d60b0143ae927/trimmed_sequence_aa_clone_id_10_IGHV4-34_IGHJ6_aligned_aa.fasta"
# tsv_path <- "C:/Users/gmillot/Documents/Git_projects/repertoire_profiler/work/eb/fa06768b7175a4ea8d60b0143ae927/with_germ_coords_germ-seq-trans_germ-pass_shm-pass.tsv"
# Name <- "sequence_id"                # name of the column containing the sequence ids
# align_seq <- "sequence_alignment"        # name of the columns containing the sequences to put in the fasta file (can be a single string or several strings seperated by "," if several columns are needed. the fastas will then be created in different folders)
# align_clone_nb <- 3                    # Minimum number of rows in the tsv file. The program expects this to be respected, otherwise raises an error.
# cute <- "C:/Users/gmillot/Documents/Git_projects/repertoire_profiler/bin/cute_little_R_functions_v12.8.R"
# tag <- "CLONE"
# log <- "Tsv2fastaGff.log"


################################# End test




################################ Config import


tempo.cat <- "KIND OF RUN (SCRIPT, COPY-PASTE OR SOURCE): "
if(interactive() == FALSE){ # if(grepl(x = commandArgs(trailingOnly = FALSE), pattern = "R\\.exe$|\\/R$|Rcmd\\.exe$|Rcmd$|Rgui\\.exe$|Rgui$|Rscript\\.exe$|Rscript$|Rterm\\.exe$|Rterm$")){ # detection of script usage
    run.way <- "SCRIPT"
    cat(paste0("\n\n", tempo.cat, run.way, "\n\n"))
    command <- paste0(commandArgs(trailingOnly = FALSE), collapse = ",") # recover the full command
    args <- commandArgs(trailingOnly = TRUE) # recover arguments written after the call of the R script
    if(any(is.na(args))){
        stop(paste0("\n\n================\n\nERROR IN ", script, ".R\nTHE args OBJECT HAS NA\n\n================\n\n"), call. = FALSE)
    }
    tempo.arg.names <- c(
        "fasta_path", 
        "tsv_path", 
        "Name", # sequence_id column
        "align_seq",
        "align_clone_nb",
        "cute", 
        "tag", # ALL or CLONE
        "log"
    ) # objects names exactly in the same order as in the bash code and recovered in args. Here only one, because only the fasta_path of the config file to indicate after the xlsx2fasta.R script execution
    if(length(args) != length(tempo.arg.names)){
        stop(paste0("\n\n================\n\nERROR IN ", script, ".R\nTHE NUMBER OF ELEMENTS IN args (", length(args),") IS DIFFERENT FROM THE NUMBER OF ELEMENTS IN tempo.arg.names (", length(tempo.arg.names),")\nargs:", paste0(args, collapse = ","), "\ntempo.arg.names:", paste0(tempo.arg.names, collapse = ","), "\n\n================\n\n"), call. = FALSE)
    }
    for(i1 in 1:length(tempo.arg.names)){
        assign(tempo.arg.names[i1], args[i1])
    }
    rm(tempo.arg.names, args, i1)
}else if(sys.nframe() == 0L){ # detection of copy-paste/direct execution (for debugging). With script it is also 0, with source, it is 4
    run.way <- "COPY-PASTE"
    cat(paste0("\n\n", tempo.cat, run.way, "\n\n"))
}else{
    run.way <- "SOURCE" # using source(), sys.nframe() is 4
    cat(paste0("\n\n", tempo.cat, run.way, "\n\n"))
}
rm(tempo.cat)


################################ End Config import

################################ Test

# No need because the parameter settings are not in another file but above

################################ end Test

################################ Recording of the initial parameters


param.list <- c(
    "erase.objects", 
    "erase.graphs", 
    "script", 
    "run.way",
    if(run.way == "SCRIPT"){"command"}, 
    "fasta_path", 
    "tsv_path", 
    "Name", 
    "align_seq", 
    "align_clone_nb", 
    "cute", 
    "tag", 
    "log"
)
if(any(duplicated(param.list))){
    stop(paste0("\n\n================\n\nINTERNAL CODE ERROR 1 IN ", script, ".R\nTHE param.list OBJECT CONTAINS DUPLICATED ELEMENTS:\n", paste(param.list[duplicated(param.list)], collapse = " "), "\n\n================\n\n"), call. = FALSE) # message for developers
}
if(erase.objects == TRUE){
    created.object.control <- ls()[ ! ls() %in% "param.list"]
    if( ! (all(created.object.control %in% param.list) & all(param.list %in% created.object.control))){
        stop(paste0("\n\n================\n\nINTERNAL CODE ERROR 2 IN ", script, ".R\nINCONSISTENCIES BETWEEN THE ARGUMENTS USED AND THE PARAMETERS REQUIRED IN THE EXECUTABLE CODE FILE\nTHE ARGUMENTS NOT PRESENT IN THE EXECUTABLE FILE (", script, ".R) ARE:\n", paste(created.object.control[ ! created.object.control %in% param.list], collapse = " "), "\nTHE PARAMETERS OF THE EXECUTABLE FILE (", script, ".R) NOT PRESENT IN THE ARGUMENTS ARE:\n", paste(param.list[ ! param.list %in% created.object.control], collapse = " "), "\n\n================\n\n"), call. = FALSE) # message for developers
    }
}
char.length <- nchar(param.list)
space.add <- max(char.length) - char.length + 5
param.ini.settings <- character(length = length(param.list))
for(i in 1:length(param.list)){
    param.ini.settings[i] <- paste0("\n", param.list[i], paste0(rep(" ", space.add[i]), collapse = ""), paste0(get(param.list[i]), collapse = ",")) # no env = sys.nframe(), inherit = FALSE in get() because look for function in the classical scope
}
align_clone_nb <- as.numeric(align_clone_nb) # numeric string already checked by nextflow


################################ End Recording of the initial parameters


################################ Functions


# Functions are built such that they should have no direct use of Global objects (going through the R scope), and only use function arguments
# 1) Cute little function is sourced for the moment into the .GlobalEnv environment, but may be interesting to put it into a new environement just above .GlobalEnv environment. See https://stackoverflow.com/questions/9002544/how-to-add-functions-in-an-existing-environment
# 2) Argument names of each function must not be a name of Global objects (error message otherwise)
# 3) Argument name of each function ends with "_fun" in the first function, "_2fun" in the second, etc. This prevent conflicts with the argument partial names when using these functions, notably when they are imbricated

fun_source_test <- function(path, script){ # do not write script = script: can produce recursive error if script argument is not specified thenafter
# AIM
# Test if one fasta_path exists (url or local)
# ARGUMENTS
# fasta_path: single character string of the fasta_path to test
# script: single character string of the current script file
# RETURN
# An error message if the fasta_path does not exists, nothing otherwise
# EXAMPLES
# fun_source_test(path = "caca", script = "test")
# DEBUGGING
# fasta_path = "https://zenodo.org/records/10814482/files/ig_sequences.xlsx" ; script = "test"
    name <- deparse(substitute(fasta_path))
    if(length(fasta_path) != 1){
        stop(paste0("\n\n============\n\nERROR IN ", script, ".R\n", name, " PARAMETER MUST BE LENGTH 1: ", paste(fasta_path, collapse = " "), "\n\n============\n\n"), call. = FALSE)
    }else if(grepl(x = fasta_path, pattern = "^http")){
        tempo.name <- paste0("tmp_xlsx2fasta.R_", as.integer(Sys.time()))
        if(file.exists(tempo.name)){
            stop(paste0("\n\n============\n\nERROR IN ", script, ".R\nTHE TEMPORARY FILE USED BY THE ", script, " SCRIPT ALREADY EXISTS:\n", file.path(tempo.name), "\n\n. PLEASE, RERUN.\n\n============\n\n"), call. = FALSE)
        }else{
            tempo.try <- try(suppressWarnings(suppressMessages(download.file(fasta_path, tempo.name, method="auto", quiet=TRUE))), silent = TRUE)
            if(file.exists(tempo.name)){
                file.remove(tempo.name)
            }
            if(any(grepl(x = tempo.try, pattern = "^[Ee]rror"))){
                stop(paste0("\n\n============\n\nERROR IN ", script, ".R\nHTTP INDICATED IN THE ", name, " PARAMETER DOES NOT EXISTS: ", fasta_path, "\n\n============\n\n"), call. = FALSE)
            }
        }
    }else if( ! grepl(x = fasta_path, pattern = "^http")){
        if( ! file.exists(fasta_path)){
            stop(paste0("\n\n============\n\nERROR IN ", script, ".R\nFILE INDICATED IN THE ", name, " PARAMETER DOES NOT EXISTS: ", fasta_path, "\n\n============\n\n"), call. = FALSE)
        }
    }else{
        tempo.cat <- paste0("\n\n================\n\nINTERNAL CODE ERROR 3 IN ", script, ".R: CODE HAS TO BE MODIFIED\n\n============\n\n")
        stop(tempo.cat, call. = FALSE)
    }
}

map_ungapped_to_gapped <- function(seq_aligned, ungapped_pos) {
# AIM
# shift vdjc or fwr/cdr position, according to the hyphens (--) inserted in the aligned sequences, to have the correct positions of the features in the aligned sequences in the html file.
# ARGUMENTS
# seq_aligned: aligned sequence (with hyphens or dots)
# ungapped_pos: single integer, position in the unaligned sequence (without hyphens or dots), between 1 and the number of residues of seq_aligned
# RETURN
# shifted position
# EXAMPLES
# map_ungapped_to_gapped("atg--t---g", 4) # initial sequence is atgtg, input coord is fourth t -> 6
# DEBUGGING
# seq_aligned = "atg--t---g" ; ungapped_pos = 4
    aligned_chars <- strsplit(seq_aligned, "")[[1]]
    non_gap_indices <- which( ! aligned_chars %in% c("-", "."))
    return(non_gap_indices[ungapped_pos])
}

query_to_germline <- function(seq_al, germ_al, q_first, q, side){
# AIM
# convert a query position into a position in the germline sequence without gaps, using the IgBLAST alignment of the query and germline sequences
# ARGUMENTS
# seq_al: single character string of the aligned query sequence (hyphens for deletions)
# germ_al: single character string of the aligned germline sequence (hyphens for insertions), same length as seq_al
# q_first: single integer, position in the query of the first nucleotide of seq_al
# q: single integer, query position to convert
# side: either "start" (start of a feature: first germline nucleotide at or after q) or "end" (end of a feature: last germline nucleotide at or before q)
# RETURN
# single integer. 0 if side is "end" and q is before the alignment, number of germline nucleotides + 1 if side is "start" and q is after the alignment. NA if seq_al and germ_al have not the same length
# EXAMPLES
# query_to_germline(seq_al = "ACGTT-A", germ_al = "AC-TTGA", q_first = 10, q = 12, side = "start") # 3 (q 12 is an insertion -> next germline nucleotide)
# query_to_germline(seq_al = "ACGTT-A", germ_al = "AC-TTGA", q_first = 10, q = 12, side = "end") # 2
# DEBUGGING
# seq_al = "ACGTT-A" ; germ_al = "AC-TTGA" ; q_first = 10 ; q = 12 ; side = "start"
    if(is.na(seq_al) | is.na(germ_al) | is.na(q_first) | is.na(q)){
        return(NA_integer_)
    }
    s <- strsplit(seq_al, "")[[1]]
    g <- strsplit(germ_al, "")[[1]]
    if(length(s) != length(g) | length(s) == 0){
        return(NA_integer_)
    }
    is_q <- s != "-"
    is_g <- g != "-"
    qpos <- q_first - 1 + cumsum(is_q) # query position of each column (meaningful when is_q is TRUE)
    gpos <- cumsum(is_g) # germline position of each column (meaningful when is_g is TRUE)
    if(side == "start"){
        col <- which(is_q & qpos >= q)[1]
        if( ! is.na(col)){
            col <- which(is_g & seq_along(g) >= col)[1]
        }
        if(is.na(col)){
            return(as.integer(sum(is_g) + 1))
        }
    }else{
        col <- utils::tail(which(is_q & qpos <= q), 1)
        if(length(col) == 1){
            col <- utils::tail(which(is_g & seq_along(g) <= col), 1)
        }
        if(length(col) == 0){
            return(0L)
        }
    }
    return(as.integer(gpos[col]))
}

find_first_codon <- function(nuc_seq, aa_seq, first_nuc, codon_table){
# AIM
# find the position, in a nucleotide sequence, of the first nucleotide of the first codon translated into an amino acid sequence (i.e., the reading frame)
# ARGUMENTS
# nuc_seq: single character string of the nucleotide sequence (without gaps)
# aa_seq: single character string of the amino acid sequence (without gaps, stops written X)
# first_nuc: single integer, expected position. The 3 positions first_nuc, first_nuc + 1 and first_nuc + 2 are tested
# codon_table: named character vector of the amino acids of the 64 codons (stops written X)
# RETURN
# a list made of:
# $first: position of the first nucleotide of the first codon (first_nuc if no position can be tested)
# $match: proportion of identical amino acids between aa_seq and the translation of nuc_seq from $first (NA if no position can be tested)
# EXAMPLES
# find_first_codon(nuc_seq = "GATGGCC", aa_seq = "MA", first_nuc = 1, codon_table = c(ATG = "M", GCC = "A")) # $first 2, $match 1
# DEBUGGING
# nuc_seq = "GATGGCC" ; aa_seq = "MA" ; first_nuc = 1 ; codon_table = c(ATG = "M", GCC = "A")
    best <- list(first = first_nuc, match = NA)
    nuc_seq <- toupper(nuc_seq)
    aa_chars <- strsplit(toupper(aa_seq), "")[[1]]
    for(i0 in first_nuc + 0:2){
        if(i0 < 1 | i0 + 2 > nchar(nuc_seq)){
            next
        }
        codon_starts <- seq(from = i0, to = nchar(nuc_seq) - 2, by = 3)
        tr <- codon_table[substring(nuc_seq, codon_starts, codon_starts + 2)]
        tr[is.na(tr)] <- "X" # codons with N or other characters
        n <- min(length(tr), length(aa_chars))
        if(n == 0){
            next
        }
        tempo_match <- mean(tr[1:n] == aa_chars[1:n] | tr[1:n] == "X" | aa_chars[1:n] == "X")
        if(is.na(best$match) | tempo_match > best$match){
            best <- list(first = i0, match = tempo_match)
        }
    }
    return(best)
}

################ import functions from cute little functions toolbox

fun_source_test(path = cute, script = script)
source(cute, local = .GlobalEnv)

# required cute function checking
req.function <- c(
    "fun_check", 
    "fun_pack", 
    "fun_report"
)
tempo <- NULL
for(i1 in req.function){
    if(length(find(i1, mode = "function")) == 0L){
        tempo <- c(tempo, i1)
    }
}
if( ! is.null(tempo)){
    tempo.cat <- paste0("ERROR IN ", script, ".R\nREQUIRED cute FUNCTION", ifelse(length(tempo) > 1, "S ARE", " IS"), " MISSING IN THE R ENVIRONMENT:\n", paste0(tempo, collapse = "()\n"))
    stop(paste0("\n\n================\n\n", tempo.cat, "\n\n================\n\n"), call. = FALSE) # == in stop() to be able to add several messages between ==
}
# end required function checking

################ end import functions from cute little functions toolbox

################ local function: package import

################ end local function: package import

################ other functions

################ end other functions

################################ End Functions

################################ Ignition

ini.date <- Sys.time()
ini.time <- as.numeric(ini.date) # time of process begin, converted into seconds

################################ End ignition

################################ Checking

# end reserved words
# argument primary checking
arg.check <- NULL #
text.check <- NULL #
checked.arg.names <- NULL # for function debbuging: used by r_debugging_tools
ee <- expression(arg.check <- c(arg.check, tempo$problem) , text.check <- c(text.check, tempo$text) , checked.arg.names <- c(checked.arg.names, tempo$object.name))
tempo <- fun_check(data = fasta_path, class = "vector", typeof = "character", length = 1) ; eval(ee)
tempo <- fun_check(data = tsv_path, class = "vector", typeof = "character", length = 1) ; eval(ee)
tempo <- fun_check(data = Name, class = "vector", typeof = "character", length = 1) ; eval(ee)
tempo <- fun_check(data = align_seq, options = c("query", "igblast_full", "trimmed", "fwr1", "fwr2", "fwr3", "fwr4", "cdr1", "cdr2", "cdr3", "junction", "sequence_alignment", "v_sequence_alignment", "d_sequence_alignment", "j_sequence_alignment", "c_sequence_alignment", "germline_alignment", "v_germline_alignment", "d_germline_alignment", "j_germline_alignment", "c_germline_alignment")) ; eval(ee)
tempo <- fun_check(data = align_clone_nb, class = "vector", typeof = "integer", length = 1, double.as.integer.allowed = TRUE) ; eval(ee)
tempo <- fun_check(data = tag, options = c("ALL", "CLONE")) ; eval(ee)
# cute already tested above
tempo <- fun_check(data = log, class = "vector", typeof = "character", length = 1) ; eval(ee)
if(any(arg.check) == TRUE){ # normally no NA
    stop(paste0("\n\n================\n\n", paste(text.check[arg.check], collapse = "\n"), "\n\n================\n\n"), call. = FALSE) # == in stop() to be able to add several messages between == #
}

# end argument primary checking
# second round of checking and data preparation
# management of NA arguments
# end management of NA arguments
# management of NULL arguments
tempo.arg <-c(
    "fasta_path", 
    "tsv_path", 
    "Name", 
    "align_seq", 
    "align_clone_nb",
    "cute", 
    "tag", 
    "log"
)
tempo_log <- sapply(lapply(tempo.arg, FUN = get, env = sys.nframe(), inherit = FALSE), FUN = is.null)
if(any(tempo_log) == TRUE){# normally no NA with is.null()
    tempo.cat <- paste0("ERROR IN ", script, ".R:\n", ifelse(sum(tempo_log, na.rm = TRUE) > 1, "THESE ARGUMENTS\n", "THIS ARGUMENT\n"), paste0(tempo.arg[tempo_log], collapse = "\n"),"\nCANNOT BE NULL")
    stop(paste0("\n\n================\n\n", tempo.cat, "\n\n================\n\n"), call. = FALSE) # == in stop() to be able to add several messages between ==
}
# end management of NULL arguments
# management of ""
tempo.arg <-c(
    "fasta_path", 
    "tsv_path", 
    "Name", 
    "align_seq", 
    "cute", 
    "tag", 
    "log"
)
tempo_log <- sapply(lapply(tempo.arg, FUN = get, env = sys.nframe(), inherit = FALSE), FUN = function(x){any(x == "")})
if(any(tempo_log) == TRUE){# normally no NA with is.null()
    tempo.cat <- paste0("ERROR IN ", script, ".R:\n", ifelse(sum(tempo_log, na.rm = TRUE) > 1, "THESE ARGUMENTS\n", "THIS ARGUMENT\n"), paste0(tempo.arg[tempo_log], collapse = "\n"),"\nCANNOT BE \"\"")
    stop(paste0("\n\n================\n\n", tempo.cat, "\n\n================\n\n"), call. = FALSE) # == in stop() to be able to add several messages between ==
}
# end management of ""
# code that protects set.seed() in the global environment
# end code that protects set.seed() in the global environment
# warning initiation
ini.warning.length <- options()$warning.length
options(warning.length = 8170)
warn <- NULL
# warn.count <- 0 # not required
# end warning initiation
# other checkings
fun_source_test(path = fasta_path, script = script)
fun_source_test(path = tsv_path, script = script)
if(grepl(x = tsv_path, pattern = ".*wanted_seq.tsv$") & tag == "CLONE"){
    stop(paste0("\n\n============\n\nERROR IN ", script, ".R\n\nTag CANNOT BE \"CLONE\" IF tsv_path POINTS TO wanted_seq.tsv FILE\n\n============\n\n"), call. = FALSE)
}
if(grepl(x = tsv_path, pattern = ".*clone_assigned_seq.tsv$") & tag == "ALL"){
    stop(paste0("\n\n============\n\nERROR IN ", script, ".R\n\nTag CANNOT BE \"CLONE\" IF tsv_path POINTS TO clone_assigned_seq.tsv FILE\n\n============\n\n"), call. = FALSE)
}

# end other checkings
# reserved word checking
# end reserved word checking
# end second round of checking and data preparation
# package checking
# end package checking


################################ End Checking


################################ Main code


################ Ignition


fun_report(data = paste0("\n\n################################################################ ", script, ".R SCRIPT\n\n"), output = log, path = "./", overwrite = FALSE)
fun_report(data = paste0("\n\n################################ RUNNING DATE AND STARTING TIME"), output = log, path = "./", overwrite = FALSE)
fun_report(data = paste0(ini.date, "\n\n"), output = log, path = "./", overwrite = FALSE)
fun_report(data = paste0("\n\n################################ RUNNING"), output = log, path = "./", overwrite = FALSE)
fun_report(data = paste0("\n\n#########\n\n", fasta_path, "\n\n#########\n\n"), output = log, path = "./", overwrite = FALSE)

################ End ignition


################ Graphical parameter initialization


################ End graphical parameter initialization


################ Data import

df <- read.table(tsv_path, header = TRUE, sep = "\t")
fasta <- readLines(fasta_path)

################ end Data import


############ check


if( ! Name %in% names(df)){
    stop(paste0("\n\n============\n\nERROR IN ", script, ".R\n\nTHE Name PARAMETER MUST BE A COLUMN NAME OF THE IMPORTED FILE:\n", tsv_path, "\n\nHERE IT IS Name:\n", Name, "\n\nCOLUMN NAMES:\n", paste(names(df), collapse = "\n"), "\n\n============\n\n"), call. = FALSE)
}

if(any(duplicated(df[, Name]))){
    stop(paste0("\n\n============\n\nERROR IN ", script, ".R\n\nDUPLICATED VALUE NOT AUTHORIZED IN THE COLUMN OF THE Name PARAMETER\n\nDUPLICATED VALUES ARE:\n", df[duplicated(df[, Name]), Name], "\n\nIN POSITIONS:\n", paste(which(df[ , Name] %in% df[duplicated(df[, Name]), Name]), collapse = "\n"), "\n\n============\n\n"), call. = FALSE)
}


tempo_log <- is.na(df[ , Name]) | df[ , Name] == ""
if(any(tempo_log)){
    stop(paste0("\n\n============\n\nERROR IN ", script, ".R\nIMPORTED FILE:\n", tsv_path, "\nHAS AN EMPTY CELL IN THE ", Name, " COLUMN IN LINES:\n", paste(which(tempo_log), collapse = "\n"), "\n\n============\n\n"), call. = FALSE)
}

for(i0 in names(df)){ # NA in xlsx file become "NA". Thus, has to be replaced by NA
    tempo_log <- df[ , i0] == "NA" & ! is.na(df[ , i0])
    if(any(tempo_log, na.rm = TRUE)){
        df[tempo_log, i0] <- NA
    }
}

# test that all non trimmed sequences start at 1 for fwr1_start, or NA
tempo_log <- df$fwr1_start != 1 & df$is_sequence_trimmed == FALSE
if(any(tempo_log, na.rm = TRUE)){ # NA not considered
    stop(paste0("\n\n============\n\nERROR IN ", script, ".R\nIMPORTED FILE:\n", tsv_path, "\nHAS fwr1_start COLUMN OF VALUE NOT 1, WHILE is_sequence_trimmed COLUMN IS TRUE, IN LINES:\n", paste(which(tempo_log), collapse = "\n"), "\n\n============\n\n"), call. = FALSE)
}
tempo_log <- df$fwr1_start == 1 & df$removed_sequence != ""
if(any(tempo_log, na.rm = TRUE)){ # NA not considered
    stop(paste0("\n\n============\n\nERROR IN ", script, ".R\nIMPORTED FILE:\n", tsv_path, "\nHAS fwr1_start COLUMN OF VALUE 1, WHILE removed_sequence COLUMN IS NOT EMPTY, IN LINES:\n", paste(which(tempo_log), collapse = "\n"), "\n\n============\n\n"), call. = FALSE)
}
tempo_log <- df$fwr1_start != 1 & df$removed_sequence == ""
if(any(tempo_log, na.rm = TRUE)){ # NA not considered
    stop(paste0("\n\n============\n\nERROR IN ", script, ".R\nIMPORTED FILE:\n", tsv_path, "\nHAS fwr1_start COLUMN OF VALUE DIFFERENT FROM 1, WHILE removed_sequence COLUMN EMPTY, IN LINES:\n", paste(which(tempo_log), collapse = "\n"), "\n\n============\n\n"), call. = FALSE)
}
# end test that all non trimmed sequences start at 1 for fwr1_start, or NA


############ end check


############ main


if(align_seq == "query"){align_seq2 <- c("sequence", "query_sequence_aa")}
if(align_seq == "igblast_full"){align_seq2 <- c("sequence", "sequence_aa")}
if(align_seq == "trimmed"){align_seq2 <- c("trimmed_sequence", "trimmed_sequence_aa")}
if(align_seq == "fwr1"){align_seq2 <- c("fwr1", "fwr1_aa")}
if(align_seq == "fwr2"){align_seq2 <- c("fwr2", "fwr2_aa")}
if(align_seq == "fwr3"){align_seq2 <- c("fwr3", "fwr3_aa")}
if(align_seq == "fwr4"){align_seq2 <- c("fwr4", "fwr4_aa")}
if(align_seq == "cdr1"){align_seq2 <- c("cdr1", "cdr1_aa")}
if(align_seq == "cdr2"){align_seq2 <- c("cdr2", "cdr2_aa")}
if(align_seq == "cdr3"){align_seq2 <- c("cdr3", "cdr3_aa")}
if(align_seq == "junction"){align_seq2 <- c("junction", "junction_aa")}
if(align_seq == "sequence_alignment"){align_seq2 <- c("sequence_alignment", "sequence_alignment_aa")}
if(align_seq == "v_sequence_alignment"){align_seq2 <- c("v_sequence_alignment", "v_sequence_alignment_aa")}
if(align_seq == "d_sequence_alignment"){align_seq2 <- c("d_sequence_alignment", "d_sequence_alignment_aa")}
if(align_seq == "j_sequence_alignment"){align_seq2 <- c("j_sequence_alignment", "j_sequence_alignment_aa")}
if(align_seq == "c_sequence_alignment"){align_seq2 <- c("c_sequence_alignment", "c_sequence_alignment_aa")}
if(align_seq == "germline_alignment"){align_seq2 <- c("germline_alignment", "germline_alignment_aa")}
if(align_seq == "v_germline_alignment"){align_seq2 <- c("v_germline_alignment", "v_germline_alignment_aa")}
if(align_seq == "d_germline_alignment"){align_seq2 <- c("d_germline_alignment", "d_germline_alignment_aa")}
if(align_seq == "j_germline_alignment"){align_seq2 <- c("j_germline_alignment", "j_germline_alignment_aa")}
if(align_seq == "c_germline_alignment"){align_seq2 <- c("c_germline_alignment", "c_germline_alignment_aa")}

Germline <- NULL
if(tag == "CLONE" ){
    Germline <- c("clonal_germline_sequence_no_gaps", "clonal_germline_sequence_aa")
    if( ! all(Germline %in% names(df))){
        stop(paste0("\n\n============\n\nERROR IN ", script, ".R\n\nTHE align_seq2 PARAMETER MUST BE COLUMN NAMES OF THE IMPORTED FILE:\n", tsv_path, "\n\nHERE IT IS align_seq2:\n", paste(Germline, collapse = "\n"), "\n\nCOLUMN NAMES:\n", paste(names(df), collapse = "\n"), "\n\n============\n\n"), call. = FALSE)
    }
}


if( ! all(align_seq2 %in% names(df))){
    stop(paste0("\n\n============\n\nERROR IN ", script, ".R\n\nTHE align_seq2 PARAMETER MUST BE COLUMN NAMES OF THE IMPORTED FILE:\n", tsv_path, "\n\nHERE IT IS align_seq2:\n", paste(align_seq2, collapse = "\n"), "\n\nCOLUMN NAMES:\n", paste(names(df), collapse = "\n"), "\n\n============\n\n"), call. = FALSE)
}


if(base::grepl(x = fasta_path, pattern = "*aa.fasta$")){
    nuc_or_aa <- "aa"
    if(is.null(Germline)){
        align_seq3 <- align_seq2[2]
    }else{
        align_seq3 <- Germline[2]
        align_seq4 <- Germline[1] # to get the name of the germline seq in the fasta file, even if aa
    }
}else if(base::grepl(x = fasta_path, pattern = "*nuc.fasta$")){
    nuc_or_aa <- "nuc"
    if(is.null(Germline)){
        align_seq3 <- align_seq2[1]
    }else{
        align_seq3 <- Germline[1]
        align_seq4 <- Germline[1] # to get the name of the germline seq in the fasta file, even if aa
    }
}else{
    stop(paste0("\n\n============\n\nERROR IN ", script, ".R\n\nTHE FASTA FILE:\n", fasta_path, "\nMUST END BY aa.fasta OR nuc.fasta.\n\n============\n\n"), call. = FALSE)
}

tempo_log <- is.na(df[ , align_seq3]) | df[ , align_seq3] == ""
if(sum(!tempo_log, na.rm = TRUE) >= align_clone_nb){
    # Create the gff file
    # https://shazam.readthedocs.io/en/stable/topics/setRegionBoundaries/
    # define the column names of the coordinates in the tsv file
    vdjc_features <- c("v", "d", "j", "c")
    fwr_cdr_features <- c("fwr1", "cdr1", "fwr2", "cdr2", "fwr3", "cdr3", "fwr4") 
    vdjc_features_colors <- c("#ffb6C1", "#90ee90", "#ffc878", "#0395c5")
    fwr_cdr_features_colors <- c("#ffb6C1", "#90ee90", "#ffc878", "#0395c5", "#f17cf1", "#02e6e6", "#d1d104")
    # sequences written in the fasta file before alignment (nuc_col) and their translation (aa_col)
    if(tag == "CLONE"){
        nuc_col <- "clonal_germline_sequence_no_gaps"
        aa_col <- "clonal_germline_sequence_aa"
    }else{
        nuc_col <- align_seq2[1]
        aa_col <- align_seq2[2]
    }
    # end sequences written in the fasta file before alignment (nuc_col) and their translation (aa_col)
    # columns used to convert the coordinates of the tsv file into coordinates of the nuc_col sequences
    offset_col <- NULL # if not NULL, the value of this column minus 1 is subtracted from the coordinates (i.e., query position of the first nucleotide of nuc_col)
    pair_cols <- NULL # if not NULL: aligned query sequence, aligned germline sequence and query position of the first nucleotide of the alignment, used to convert query coordinates into germline coordinates
    if(tag == "CLONE"){ # means that the column taken are coordinates of the germline sequence only. All the columns in the clone_assign_seq.tsv start by "clonal_germline_"
        vdjc_column_start <- paste0("clonal_germline_", vdjc_features, "_start")
        vdjc_column_end <- paste0("clonal_germline_", vdjc_features, "_end")
        fwr_cdr_column_start <- paste0("clonal_germline_", fwr_cdr_features, "_start")
        fwr_cdr_column_end <- paste0("clonal_germline_", fwr_cdr_features, "_end")
    }else if(align_seq %in% c("fwr1", "fwr2", "fwr3", "fwr4", "cdr1", "cdr2", "cdr3", "junction")){
        vdjc_column_start <- NULL
        vdjc_column_end <- NULL
        fwr_cdr_column_start <- NULL
        fwr_cdr_column_end <- NULL
    }else{ # tag == "ALL": query coordinates of IgBLAST, converted below into coordinates of the nuc_col sequences. The *_alignment_start/end columns are not used: v, d, j and c ones count the hyphens of the deletions in the IgBLAST alignment
        vdjc_column_start <- paste0(vdjc_features, "_sequence_start")
        vdjc_column_end <- paste0(vdjc_features, "_sequence_end")
        fwr_cdr_column_start <- paste0(fwr_cdr_features, "_start")
        fwr_cdr_column_end <- paste0(fwr_cdr_features, "_end")
        if(align_seq == "trimmed"){
            offset_col <- "removed_sequence_length" # number of nucleotides removed at the beginning of the query, not a position: dealt below
        }else if(align_seq %in% c("sequence_alignment", "v_sequence_alignment", "d_sequence_alignment", "j_sequence_alignment", "c_sequence_alignment")){
            offset_col <- ifelse(test = align_seq == "sequence_alignment", yes = "v_sequence_start", no = paste0(substr(align_seq, 1, 1), "_sequence_start"))
        }else if(align_seq %in% c("germline_alignment", "v_germline_alignment", "d_germline_alignment", "j_germline_alignment", "c_germline_alignment")){
            if(align_seq == "germline_alignment"){
                pair_cols <- c("sequence_alignment", "germline_alignment", "v_sequence_start")
            }else{
                tempo_letter <- substr(align_seq, 1, 1)
                pair_cols <- c(paste0(tempo_letter, "_sequence_alignment"), paste0(tempo_letter, "_germline_alignment"), paste0(tempo_letter, "_sequence_start"))
            }
        } # nothing for query and igblast_full: query coordinates
    }
    # end columns used to convert the coordinates of the tsv file into coordinates of the nuc_col sequences
    # end define the column names of the coordinates in the tsv file
    # Check that all expected columns exist
    not_exist <- NULL
    tempo_col <- c(nuc_col, aa_col, offset_col, pair_cols, if(tag == "ALL" & align_seq == "igblast_full"){"v_sequence_start"})
    if(any( ! tempo_col %in% names(df))){
        not_exist <- c(not_exist, tempo_col[ ! tempo_col %in% names(df)])
    }
    for(i2 in c("vdjc_column_start", "vdjc_column_end", "fwr_cdr_column_start", "fwr_cdr_column_end")){
        if( ! is.null(get(i2))){
            tempo_log <- ! get(i2) %in% names(df)
            if(any(tempo_log, na.rm = TRUE)){
                not_exist <- c(not_exist, get(i2)[tempo_log])
            }
        }
    }
    if (length(not_exist) > 0) {
        stop(paste0("\n\n================\n\nERROR IN ", script, ".R\nONE OR MORE COORDINATE COLUMNS MISSING FROM THE IMPORTED FILE:\n", tsv_path, "\nHERE IS THE MISSING COLUMN : ", paste0(not_exist, collapse = "\n"), "\n\n================\n\n"), call. = FALSE)
    }
    for(i2 in c("vdjc_column", "fwr_cdr_column")){
        if((is.null(paste0(i2, "_start")) & ! is.null(paste0(i2, "_end"))) | ( ! is.null(paste0(i2, "_start")) & is.null(paste0(i2, "_end")))){
            stop(paste0("\n\n================\n\nERROR IN ", script, ".R\nNEITHER OR BOTH ", i2, " _start AND _end OBJECTS MUST BE NULL", paste0(not_exist, collapse = "\n"), "\n\n================\n\n"), call. = FALSE)
        }
    }
    # end Check that all expected columns exist
    # get the names of sequences
    seq_names <- fasta[grepl(x = fasta, pattern = "^>")]
    seq_aligned <- fasta[ ! grepl(x = fasta, pattern = "^>")]
    seq_names_for_tsv <- sub(x = seq_names, pattern = "^>", replacement = "")
    selected_index <- match(seq_names_for_tsv, df$sequence_id) # line number in df. Warning: only use this in df
    if(tag == "CLONE"){ # coordinates only for germline seq
        tempo_log <- grepl(x = seq_names_for_tsv, pattern = paste0("^", align_seq4))
        seq_names <- seq_names[tempo_log]
        seq_aligned <- seq_aligned[tempo_log]
        seq_names_for_tsv <- seq_names_for_tsv[tempo_log]
        clone_id <- as.integer(sub(pattern = ".*clone_id_([0-9]+)_.*", replacement = "\\1", x = seq_names_for_tsv))
        selected_index <- vapply(X = clone_id, FUN = function(x){which(df$clone_id == x)[1]}, FUN.VALUE = integer(1)) # first line of the clonal group taken for the coordinates of the germline sequence (the tsv file can contain several clonal groups). Warning: only use this in df
    }
    # end get the names of sequences
    # make table of approximate coordinates
    tempo_col_name <- c("sequence_id", "tag")
    for(i2 in c("vdjc", "fwr_cdr")){
            for(i4 in 1:length(get(paste0(i2, "_features")))){
                        for(i7 in c("start", "end")){
                            tempo_col_name <- c(tempo_col_name, get(paste0(i2, "_column_", i7))[i4])
                        }
            }
    }
    approx <- data.frame(matrix(nrow = length(selected_index), ncol = length(tempo_col_name)))
    names(approx) <- tempo_col_name
    approx[] <- FALSE
    if(tag == "ALL"){
        approx$sequence_id <-  df[selected_index, Name]
    }else if(tag == "CLONE"){
        approx$sequence_id <-  seq_names_for_tsv
    }
    approx$tag <- tag
    # end make table of approximate coordinates
    # get coordinates
    codon_table <- c(
        TTT = "F", TTC = "F", TTA = "L", TTG = "L", CTT = "L", CTC = "L", CTA = "L", CTG = "L",
        ATT = "I", ATC = "I", ATA = "I", ATG = "M", GTT = "V", GTC = "V", GTA = "V", GTG = "V",
        TCT = "S", TCC = "S", TCA = "S", TCG = "S", CCT = "P", CCC = "P", CCA = "P", CCG = "P",
        ACT = "T", ACC = "T", ACA = "T", ACG = "T", GCT = "A", GCC = "A", GCA = "A", GCG = "A",
        TAT = "Y", TAC = "Y", TAA = "X", TAG = "X", CAT = "H", CAC = "H", CAA = "Q", CAG = "Q",
        AAT = "N", AAC = "N", AAA = "K", AAG = "K", GAT = "D", GAC = "D", GAA = "E", GAG = "E",
        TGT = "C", TGC = "C", TGA = "X", TGG = "W", CGT = "R", CGC = "R", CGA = "R", CGG = "R",
        AGT = "S", AGC = "S", AGA = "R", AGG = "R", GGT = "G", GGC = "G", GGA = "G", GGG = "G"
    ) # stops written X, as in the aa fasta files
    seq_not_in_tsv <- NULL # names of the fasta file sequences absent from the tsv file
    seq_not_found <- NULL # names of the sequences whose aligned sequence is not part of the sequence of the tsv file
    seq_frame_pb <- NULL # names of the sequences whose aa sequence is not the translation of the nuc sequence
    for(i2 in c("vdjc", "fwr_cdr")){
        gff_rows <- list()
        gff_rows_jalv <- list()
        if( ! is.null(get(paste0(i2, "_column_start")))){
            for(i3 in seq_along(selected_index)){
                i5 <- selected_index[i3] # line of df
                if(is.na(i5)){
                    seq_not_in_tsv <- unique(c(seq_not_in_tsv, seq_names_for_tsv[i3]))
                    next
                }
                # sequences of the line
                nuc_seq <- toupper(gsub(x = df[i5, nuc_col], pattern = "[-.]", replacement = "")) # sequence written in the fasta file before alignment
                aa_seq <- gsub(x = toupper(gsub(x = df[i5, aa_col], pattern = "[-.]", replacement = "")), pattern = "\\*", replacement = "X") # translation written in the aa fasta file before alignment
                aligned_seq <- seq_aligned[i3]
                aligned_ungapped <- toupper(gsub(x = aligned_seq, pattern = "[-.]", replacement = ""))
                if(is.na(nuc_seq) | nchar(aligned_ungapped) == 0){
                    seq_not_in_tsv <- unique(c(seq_not_in_tsv, seq_names_for_tsv[i3]))
                    next
                }
                # end sequences of the line
                # position, in the sequence written in the fasta file, of the first residue of the aligned sequence (the aligner can remove residues at the beginning)
                tempo_seq <- if(nuc_or_aa == "nuc"){nuc_seq}else{aa_seq}
                aligned_shift <- regexpr(text = tempo_seq, pattern = aligned_ungapped, fixed = TRUE)
                if(is.na(aligned_shift) || aligned_shift == -1){
                    seq_not_found <- unique(c(seq_not_found, seq_names_for_tsv[i3]))
                    aligned_shift <- 0
                }else{
                    aligned_shift <- aligned_shift - 1
                }
                # end position, in the sequence written in the fasta file, of the first residue of the aligned sequence
                # reading frame of the aa sequence
                if(nuc_or_aa == "aa"){
                    first_nuc <- 1
                    if(tag == "ALL" & align_seq == "igblast_full"){ # sequence_aa: translation of the query from the V region
                        first_nuc <- df[i5, "v_sequence_start"]
                        if(is.na(first_nuc)){first_nuc <- 1}
                    }
                    tempo_frame <- find_first_codon(nuc_seq = nuc_seq, aa_seq = aa_seq, first_nuc = first_nuc, codon_table = codon_table)
                    first_codon <- tempo_frame$first # position in nuc_seq of the first nucleotide of the first codon
                    if(( ! is.na(tempo_frame$match)) & tempo_frame$match < 0.9){
                        seq_frame_pb <- unique(c(seq_frame_pb, seq_names_for_tsv[i3]))
                    }
                }
                # end reading frame of the aa sequence
                # offset of the coordinates
                coord_offset <- 0
                if( ! is.null(offset_col)){
                    if(offset_col == "removed_sequence_length"){
                        coord_offset <- df[i5, offset_col]
                        if(is.na(coord_offset)){coord_offset <- 0}
                    }else{
                        coord_offset <- df[i5, offset_col] - 1
                    }
                }
                # end offset of the coordinates
                for(i4 in 1:length(get(paste0(i2, "_features")))){
                    tempo_col_start <- get(paste0(i2, "_column_start"))[i4]
                    tempo_col_end <- get(paste0(i2, "_column_end"))[i4]
                    start_coord <- df[i5, tempo_col_start]
                    end_coord <- df[i5, tempo_col_end]
                    if(is.na(start_coord) | is.na(end_coord) | is.na(coord_offset)){ # feature absent: no line
                        next
                    }
                    # nuc coordinates in nuc_seq
                    if(is.null(pair_cols)){
                        start_coord <- start_coord - coord_offset
                        end_coord <- end_coord - coord_offset
                    }else{
                        start_coord <- query_to_germline(seq_al = df[i5, pair_cols[1]], germ_al = df[i5, pair_cols[2]], q_first = df[i5, pair_cols[3]], q = start_coord, side = "start")
                        end_coord <- query_to_germline(seq_al = df[i5, pair_cols[1]], germ_al = df[i5, pair_cols[2]], q_first = df[i5, pair_cols[3]], q = end_coord, side = "end")
                        if(is.na(start_coord) | is.na(end_coord)){
                            next
                        }
                    }
                    start_coord <- max(start_coord, 1)
                    end_coord <- min(end_coord, nchar(nuc_seq))
                    if(start_coord > end_coord){ # feature outside of the sequence
                        next
                    }
                    # end nuc coordinates in nuc_seq
                    # aa coordinates in aa_seq
                    if(nuc_or_aa == "aa"){
                        if((start_coord - first_codon) %% 3 != 0){ # start not at the first nucleotide of a codon
                            approx[i3, tempo_col_start] <- TRUE
                        }
                        if((end_coord - first_codon + 1) %% 3 != 0){ # end not at the last nucleotide of a codon
                            approx[i3, tempo_col_end] <- TRUE
                        }
                        start_coord <- max((start_coord - first_codon) %/% 3 + 1, 1) # codon containing the first nucleotide
                        end_coord <- min((end_coord - first_codon + 1) %/% 3, nchar(aa_seq)) # last codon ending in the feature. Thus, a codon made of the nucleotides of two features belongs to the second one
                        if(start_coord > end_coord){
                            next
                        }
                    }
                    # end aa coordinates in aa_seq
                    # coordinates in the aligned sequence without gaps (jalview) and with gaps (biojs)
                    start_coord_jalv <- max(start_coord - aligned_shift, 1)
                    end_coord_jalv <- min(end_coord - aligned_shift, nchar(aligned_ungapped))
                    if(start_coord_jalv > end_coord_jalv){
                        next
                    }
                    start_coord <- map_ungapped_to_gapped(seq_aligned = aligned_seq, ungapped_pos = start_coord_jalv)
                    end_coord <- map_ungapped_to_gapped(seq_aligned = aligned_seq, ungapped_pos = end_coord_jalv)
                    # end coordinates in the aligned sequence without gaps (jalview) and with gaps (biojs)
                    gff_rows[[length(gff_rows) + 1]] <- c(
                        seq_names_for_tsv[i3],
                        ".",
                        "gene",
                        start_coord,
                        end_coord,
                        ".",
                        ".",
                        ".",
                        paste0("Name=", get(paste0(i2, "_features"))[i4], ";Color=", get(paste0(i2, "_features_colors"))[i4])
                    )
                    gff_rows_jalv[[length(gff_rows_jalv) + 1]] <- c(
                        seq_names_for_tsv[i3],
                        ".",
                        get(paste0(i2, "_features"))[i4],
                        start_coord_jalv,
                        end_coord_jalv,
                        ".",
                        ".",
                        ".",
                        "."
                    )
                }
            }
        }
        gff_table <- do.call(rbind, gff_rows)
        if(length(gff_table) > 0){
            gff_lines <- apply(gff_table, 1, function(x) paste(x, collapse="\t"))
        }else{
            gff_lines <- character()
        }
        gff_lines <- c("##gff-version 3", gff_lines)
        output_gff <- paste0(i2, "_", sub(x = basename(fasta_path), pattern = ".fasta$", replacement = ""), "_biojs.gff")
        writeLines(gff_lines, con = output_gff)

        gff_table_jalv <- do.call(rbind, gff_rows_jalv)
        if(length(gff_rows_jalv) > 0){
            gff_lines_jalv <- apply(gff_table_jalv, 1, function(x) paste(x, collapse="\t"))
        }else{
            gff_lines_jalv <- character()
        }
        tempo_text <- paste0(get(paste0(i2, "_features")), "\t", sub(x = get(paste0(i2, "_features_colors")), pattern = "#", replacement = ""))
        gff_lines_jalv <- c(tempo_text, "\n", "GFF", gff_lines_jalv)
        output_gff_jalv <- paste0(i2, "_", sub(x = basename(fasta_path), pattern = ".fasta$", replacement = ""), "_jalview.gff")
        writeLines(gff_lines_jalv, con = output_gff_jalv)
        if(tag == "ALL"){
            if(grepl(x = basename(fasta_path), pattern = "aa.fasta$")){
                imgt_gff_jalv <- paste0(i2, "_sequence_alignment_with_gaps_imgt_aa_jalview.tempo")
            }
            if(grepl(x = basename(fasta_path), pattern = "nuc.fasta$")){
                imgt_gff_jalv <- paste0(i2, "_sequence_alignment_with_gaps_imgt_nuc_jalview.tempo")
            }
            writeLines(gff_lines_jalv, con = imgt_gff_jalv)
        }
    }
    tempo_process <- ifelse(test = nuc_or_aa == "aa", yes = "GffAa", no = "GffNuc")
    if( ! is.null(seq_not_in_tsv)){
        tempo.warn <- paste0("\nWARNING:\nIN THE \"", tag, "\" tag OF THE ", tempo_process, " PROCESS, NO FEATURE IN THE .gff FILES OF ", basename(fasta_path), " FOR THESE SEQUENCES, ABSENT FROM THE ", basename(tsv_path), " FILE OR WITHOUT SEQUENCE IN THE ", nuc_col, " COLUMN:\n", paste0(seq_not_in_tsv, collapse = "\n"))
        cat(paste0("\n", tempo.warn, "\n\n"))
        fun_report(data = paste0("\n", tempo.warn), output = log, path = "./", overwrite = FALSE)
        warn <- paste0(ifelse(is.null(warn), tempo.warn, paste0(warn, "\n\n", tempo.warn)))
    }
    if( ! is.null(seq_not_found)){
        tempo.warn <- paste0("\nWARNING:\nIN THE \"", tag, "\" tag OF THE ", tempo_process, " PROCESS, THE ALIGNED SEQUENCE OF THESE SEQUENCES IS NOT PART OF THEIR ", ifelse(test = nuc_or_aa == "aa", yes = aa_col, no = nuc_col), " SEQUENCE IN THE ", basename(tsv_path), " FILE. CHECK THE COORDINATES OF THEIR FEATURES IN THE .gff FILES OF ", basename(fasta_path), ":\n", paste0(seq_not_found, collapse = "\n"))
        cat(paste0("\n", tempo.warn, "\n\n"))
        fun_report(data = paste0("\n", tempo.warn), output = log, path = "./", overwrite = FALSE)
        warn <- paste0(ifelse(is.null(warn), tempo.warn, paste0(warn, "\n\n", tempo.warn)))
    }
    if( ! is.null(seq_frame_pb)){
        tempo.warn <- paste0("\nWARNING:\nIN THE \"", tag, "\" tag OF THE ", tempo_process, " PROCESS, THE ", aa_col, " SEQUENCE OF THESE SEQUENCES IS NOT THE TRANSLATION OF THEIR ", nuc_col, " SEQUENCE IN THE ", basename(tsv_path), " FILE. CHECK THE COORDINATES OF THEIR FEATURES IN THE .gff FILES OF ", basename(fasta_path), ":\n", paste0(seq_frame_pb, collapse = "\n"))
        cat(paste0("\n", tempo.warn, "\n\n"))
        fun_report(data = paste0("\n", tempo.warn), output = log, path = "./", overwrite = FALSE)
        warn <- paste0(ifelse(is.null(warn), tempo.warn, paste0(warn, "\n\n", tempo.warn)))
    }
    if(nuc_or_aa == "aa"){
        if(any(approx[,-(1:2)] == TRUE)){
            tempo.warn <- paste0("\nWARNING:\nIN THE \"", tag, "\" tag OF THE GffAa PROCESS, APPROXIMATE AA COORDINATES DETECTED SINCE NUC COORDINATES ARE NOT MULTIPLE OF 3. SEE THE .tsv FILE IN THE [/alignments/aa/", ifelse(test = tag == "CLONE", yes = "clonal", no = "all"), "](./alignments/aa/", ifelse(test = tag == "CLONE", yes = "clonal", no = "all"), ") FOLDER.")
            cat(paste0("\n", tempo.warn, "\n\n"))
            fun_report(data = paste0("\n", tempo.warn), output = log, path = "./", overwrite = FALSE)
            warn <- paste0(ifelse(is.null(warn), tempo.warn, paste0(warn, "\n\n", tempo.warn)))
            write.table(approx, file = paste0("./gff_aa_approx_coord_", tolower(tag), ".tsv"), row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
        }else if(nrow(approx) > 0){
            write.table(approx[-(1:nrow(approx)),], file = paste0("./gff_aa_approx_coord_", tolower(tag), ".tsv"), row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
        }else{
            write.table(approx, file = paste0("./gff_aa_approx_coord_", tolower(tag), ".tsv"), row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
        }
    }else{
        write.table(approx, file = paste0("./gff_aa_approx_coord_", tolower(tag), ".tsv"), row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
    }
    # end Create the gff file
} else {
    stop(paste0("\n\n================\n\nERROR IN ", script, ".R\nNO FASTA AND GFF FILES CREATED BECAUSE THE IMPORTED FILE:\n", tsv_path, "\nHAS LESS THAN ", align_clone_nb, " SEQUENCES (TOO MUCH NA OR \"\") IN THE ", align_seq3, " COLUMN\n\n================\n\n"))
}




fun_report(data = paste0("\n\n################################ RUNNING END"), output = log, path = "./", overwrite = FALSE)

############ end main


################ Seeding inactivation


################ end Seeding inactivation


################ Environment saving


################ end Environment saving


################ Warning messages


fun_report(data = paste0("\n\n################################ RECAPITULATION OF WARNING MESSAGES"), output = log, path = "./", overwrite = FALSE)
if( ! is.null(warn)){
    tempo.cat <- warn
    fun_report(data = tempo.cat, output = log, path = "./", overwrite = FALSE)
    cat(tempo.cat)
    writeLines(warn, con = "warnings.txt")
}else{
    fun_report(data = paste0("\n\nNO WARNING MESSAGE TO REPORT"), output = log, path = "./", overwrite = FALSE)
    writeLines("", con = "warnings.txt")
}
on.exit(exp = options(warning.length = ini.warning.length), add = TRUE)


################ end Warning messages


################ Parameter printing


fun_report(data = paste0("\n\n################################ INITIAL SETTINGS OF PARAMETERS"), output = log, path = "./", overwrite = FALSE, sep = 1)
fun_report(data = param.ini.settings, output = log, path = "./", overwrite = FALSE, , vector.cat = TRUE)
fun_report(data = paste0("\n\n################################ R SYSTEM AND PACKAGES"), output = log, path = "./", overwrite = FALSE)
tempo <- sessionInfo()
# tempo$otherPkgs <- tempo$otherPkgs[order(names(tempo$otherPkgs))] # sort the packages
tempo$loadedOnly <- tempo$loadedOnly[order(names(tempo$loadedOnly))] # sort the packages
fun_report(data = tempo, output = log, path = "./", overwrite = FALSE, , vector.cat = TRUE)
end.date <- Sys.time()
end.time <- as.numeric(end.date)
total.lapse <- round(lubridate::seconds_to_period(end.time - ini.time))
fun_report(data = paste0("\n\n################################ JOB END\n\n\nTIME: ", end.date, "\n\nTOTAL TIME LAPSE: ", total.lapse, "\n"), output = log, path = "./", overwrite = FALSE)


################ end Parameter printing


################################ End Main code




