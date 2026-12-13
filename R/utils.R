# =============================================================================
# R/utils.R
# Internal helper functions (not exported)
# =============================================================================

# Suppress R CMD check "no visible binding for global variable" notes that
# arise from subset() and similar NSE-based functions using bare column names.
# These are all data-frame column names, not actual global variables.
utils::globalVariables(c(
  # all_sig_mods / param_df column names used with subset()
  "facet", "significant_corrected", "type", "item",
  "name", "matrix", "moderator",
  # param enrichment columns
  "Estimate", "Std.Error", "z", "p", "p_corrected",
  "significant", "param_name", "domain", "source",
  "row", "col", "model"
))

#' Extract moderator names from a run_mxsem result object
#'
#' Checks first on `param_df`, then falls back to `extracted` for backward
#' compatibility with result objects created before the attribute was added to
#' `param_df`.
#'
#' @param mxsem_result A list returned by [run_mxsem()].
#' @return A character vector of moderator names, or `NULL`.
#' @keywords internal
.get_moderators <- function(mxsem_result) {
  mods <- attr(mxsem_result$param_df,    "moderators")
  if (is.null(mods)) mods <- attr(mxsem_result$extracted, "moderators")
  mods
}

#' Normalise a model string to a character vector of lines
#'
#' Several functions receive `model_string` either as a single `\n`-delimited
#' string or already as a character vector of individual lines. This helper
#' ensures a consistent line-vector representation in both cases. Each line is
#' trimmed and empty lines are dropped. It also sets exactly one whitespace
#' before and after the operators `~~`, `=~`, `~`, and `+`, as downstream
#' builder functions search for exact patterns like `F =~ i1`. 
#'
#' @param model_string Character vector (length 1 or > 1) representing a
#'   lavaan-style model syntax.
#' @return A character vector with one element per non-empty line.
#' @keywords internal
.normalise_model_string <- function(model_string) {
        # 1. Always work on a vector of lines (string with "\n" or already a vector)
        lines <- unlist(strsplit(paste(model_string, collapse = "\n"), "\n"))
        
        # 2. Trim each line and drop empty ones
        lines <- trimws(lines)
        lines <- lines[nchar(lines) > 0]
        
        # 3. Single spaces around the operators.
        #    Order matters: '~~' and '=~' first, then a lone '~' that is not part of them.
        lines <- gsub("\\s*=~\\s*", " =~ ", lines)
        lines <- gsub("\\s*~~\\s*", " ~~ ", lines)
        lines <- gsub("\\s*(?<![~=])~(?![~])\\s*", " ~ ", lines, perl = TRUE)
        
        # 4. Single spaces around '+', and collapse repeated spaces
        lines <- gsub("\\s*\\+\\s*", " + ", lines)
        lines <- gsub("\\s{2,}", " ", lines)
        
        lines
}

#' Map parameter indices to moderator names
#'
#' Translates the numeric moderator indices contained in parameter names
#' (e.g. the `02` in `v_LV_02`) into moderator names, using the `moderators`
#' vector stored by [run_mxsem()] (see [.get_moderators()]).
#'
#' If no moderator names are stored, i.e. `moderators` was not passed to
#' [run_mxsem()], or if the stored vector is shorter than the largest index,
#' a warning is raised and `NA_character_` is returned for every element.
#'
#' @param mxsem_result A list returned by [run_mxsem()]. The moderator names
#'   are read from the `"moderators"` attribute of its `param_df` (or, as a
#'   fallback, of `extracted`).
#' @param mod_index Integer vector of moderator indices parsed from parameter
#'   names, one element per parameter row. Values can repeat, and `NA` is
#'   allowed.
#'
#' @return A character vector of the same length as `mod_index` with the
#'   moderator names, or all `NA_character_` (with a warning) if the names
#'   cannot be retrieved.
#' @keywords internal
.map_moderators <- function(mxsem_result, mod_index) {
        moderators <- .get_moderators(mxsem_result)
        
        if (is.null(moderators)) {
                warning(
                        "Moderator labels not found. Please pass the moderator names as a ",
                        "vector via the `moderators` argument of run_mxsem(), in the same ",
                        "order as the moderator columns in your data.",
                        call. = FALSE
                )
                return(rep(NA_character_, length(mod_index)))
        }
        
        if (all(is.na(mod_index)) || max(mod_index, na.rm = TRUE) > length(moderators)) {
                warning(
                        "`moderators` has fewer entries than the parameter indices require. ",
                        "Check the length and order of the vector passed to run_mxsem().",
                        call. = FALSE
                )
                return(rep(NA_character_, length(mod_index)))
        }
        
        moderators[mod_index]
}

#' Select anchor items for one facet (internal)
#'
#' Ranks items first by DIF tier (none < intercept < loading <
#' loading + intercept) and then by the chosen delta (highest first), so an
#' item with DIF is only chosen if there are too few items without DIF.
#'
#' @param d Data frame of one facet from [summarise_anchor_candidates()].
#' @param crit_col Name of the delta column, e.g. "delta_SABIC".
#' @param n_anchors Number of anchors to select.
#' @return Character vector of selected item names.
#' @keywords internal
.select_anchors <- function(d, crit_col, n_anchors) {
        # Tier 1 = best (no DIF); unknown dif_type values become NA and sort last
        tier_levels <- c("none", "intercept", "loading", "loading + intercept")
        tier <- match(d$dif_type, tier_levels)
        
        # Order by tier first, then by delta (highest first within a tier)
        ord <- order(tier, -d[[crit_col]])
        selected <- d[ord, ][seq_len(min(n_anchors, nrow(d))), ]
        
        # Check: warn if the selection had to include items with DIF
        with_dif <- selected$item[selected$dif_type != "none" | is.na(selected$dif_type)]
        if (length(with_dif) > 0) {
                warning("Facet ", unique(d$facet), ": fewer than ", n_anchors,
                        " items without DIF; proposed anchors with DIF: ",
                        paste(with_dif, collapse = ", "), call. = FALSE)
        }
        selected$item
}