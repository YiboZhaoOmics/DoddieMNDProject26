# =============================================================================
# go_hierarchy.R
#
# Extract GO parent-child relations within a user-supplied GO list.
#
# Usage:
#   source("go_hierarchy.R")
#   res <- go_hierarchy("go_list.txt", output = "go_hierarchy.txt")
#
# Input : file (or data.frame) whose first two columns are GO ID and Name
# Output: 4 columns -> parentID, parentname, childID, childname
# =============================================================================

.go_hier_check_pkgs <- function() {
        if (!requireNamespace("BiocManager", quietly = TRUE))
                install.packages("BiocManager")
        for (p in c("GO.db", "AnnotationDbi")) {
                if (!requireNamespace(p, quietly = TRUE))
                        BiocManager::install(p, update = FALSE, ask = FALSE)
        }
        suppressPackageStartupMessages({
                library(AnnotationDbi)
                library(GO.db)
        })
}

# Read the input list (file path or data.frame) -> data.frame(ID, Name)
.go_hier_read_input <- function(input, sep = NULL) {
        if (is.data.frame(input)) {
                df <- input
        } else {
                if (!file.exists(input)) stop("Input file not found: ", input)
                ext <- tolower(tools::file_ext(input))
                if (ext %in% c("xlsx", "xls")) {
                        if (!requireNamespace("readxl", quietly = TRUE))
                                install.packages("readxl")
                        df <- as.data.frame(readxl::read_excel(input))
                } else if (!is.null(sep)) {
                        df <- read.delim(input, sep = sep, header = TRUE,
                                         stringsAsFactors = FALSE, quote = "\"", comment.char = "")
                } else if (ext == "csv") {
                        df <- read.csv(input, header = TRUE, stringsAsFactors = FALSE)
                } else {
                        df <- read.delim(input, header = TRUE,
                                         stringsAsFactors = FALSE, quote = "\"", comment.char = "")
                }
        }
        if (ncol(df) < 2) stop("Input needs at least two columns: ID and Name.")
        df <- df[, 1:2]
        colnames(df) <- c("ID", "Name")
        df$ID   <- trimws(as.character(df$ID))
        df$Name <- trimws(as.character(df$Name))
        df <- df[!is.na(df$ID) & df$ID != "", ]
        df[!duplicated(df$ID), ]
}

# Turn a GO.db mapping into a long data.frame (parentID, childID, relation)
.go_hier_mapping_to_df <- function(mapping, keep_ids) {
        lst <- AnnotationDbi::as.list(mapping)
        lst <- lst[names(lst) %in% keep_ids]          # children must be in the list
        out <- lapply(names(lst), function(child) {
                p <- lst[[child]]
                if (length(p) == 0 || all(is.na(p))) return(NULL)
                rel <- names(p)
                if (is.null(rel)) rel <- rep("ancestor", length(p))
                keep <- p %in% keep_ids & p != "all"        # parents must be in the list
                if (!any(keep)) return(NULL)
                data.frame(parentID = as.character(p[keep]),
                           childID  = child,
                           relation = rel[keep],
                           stringsAsFactors = FALSE)
        })
        out <- out[!vapply(out, is.null, logical(1))]
        if (length(out) == 0)
                return(data.frame(parentID = character(), childID = character(),
                                  relation = character(), stringsAsFactors = FALSE))
        do.call(rbind, out)
}

#' Extract GO hierarchy relations within a GO list
#'
#' @param input         File path (txt/tsv/csv/xlsx) or data.frame; first two
#'                      columns = GO ID, Name.
#' @param output        Optional output file path (tab-delimited). NULL = no file.
#' @param mode          "direct" = immediate parent-child links only;
#'                      "all"    = every ancestor-descendant pair in the list
#'                                 (skips intermediate terms missing from list).
#' @param relations     Only for mode = "direct". Character vector of relation
#'                      types to keep, e.g. "isa", "part_of", "regulates",
#'                      "positively_regulates", "negatively_regulates".
#'                      NULL (default) keeps all.
#' @param use_go_names  TRUE = take names from GO.db instead of the input file.
#' @param keep_relation TRUE = add a 'relation' column (direct mode only).
#' @param sep           Optional field separator for the input file.
#' @param verbose       Print progress messages.
#'
#' @return data.frame with columns parentID, parentname, childID, childname
#'         (invisibly). Also writes `output` if given.
go_hierarchy <- function(input,
                         output        = NULL,
                         mode          = c("direct", "all"),
                         relations     = NULL,
                         use_go_names  = FALSE,
                         keep_relation = FALSE,
                         sep           = NULL,
                         verbose       = TRUE) {
        
        mode <- match.arg(mode)
        .go_hier_check_pkgs()
        
        go_list <- .go_hier_read_input(input, sep = sep)
        if (verbose) message("Read ", nrow(go_list), " unique GO terms.")
        
        # Report IDs not found in GO.db (obsolete / secondary / malformed)
        missing_ids <- go_list$ID[!go_list$ID %in% AnnotationDbi::keys(GO.db)]
        if (length(missing_ids) > 0 && verbose)
                message(length(missing_ids), " ID(s) not found in GO.db (obsolete or ",
                        "secondary?), e.g.: ",
                        paste(head(missing_ids, 5), collapse = ", "))
        
        ids <- go_list$ID
        
        # Pick mappings
        maps <- if (mode == "direct") {
                list(GO.db::GOBPPARENTS, GO.db::GOMFPARENTS, GO.db::GOCCPARENTS)
        } else {
                list(GO.db::GOBPANCESTOR, GO.db::GOMFANCESTOR, GO.db::GOCCANCESTOR)
        }
        
        rel <- do.call(rbind, lapply(maps, .go_hier_mapping_to_df, keep_ids = ids))
        
        if (mode == "direct" && !is.null(relations) && nrow(rel) > 0)
                rel <- rel[rel$relation %in% relations, ]
        
        # Names
        if (use_go_names) {
                nm <- function(x) {
                        v <- AnnotationDbi::Term(GO.db::GOTERM[x])
                        unname(v[x])
                }
                rel$parentname <- if (nrow(rel)) nm(rel$parentID) else character()
                rel$childname  <- if (nrow(rel)) nm(rel$childID)  else character()
        } else {
                rel$parentname <- go_list$Name[match(rel$parentID, go_list$ID)]
                rel$childname  <- go_list$Name[match(rel$childID,  go_list$ID)]
        }
        
        cols <- c("parentID", "parentname", "childID", "childname")
        if (keep_relation && mode == "direct") cols <- c(cols, "relation")
        result <- unique(rel[, cols, drop = FALSE])
        rownames(result) <- NULL
        
        if (verbose) message("Found ", nrow(result), " relation(s) [mode = ", mode, "].")
        
        if (!is.null(output)) {
                write.table(result, output, sep = "\t", quote = FALSE, row.names = FALSE)
                if (verbose) message("Written to: ", normalizePath(output, mustWork = FALSE))
        }
        
        invisible(result)
}