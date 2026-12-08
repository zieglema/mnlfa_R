# =============================================================================
# R/pre_checks.R
# Functions to check data before engaging in the actual pipeline.
# Used to avoid downstream bugs.
# =============================================================================

#' Check the moderator variables
#'
#' Checks if the moderators can be used as is in the data, namely if the 
#' specified moderators are present, numeric, non-constant, and do not
#' include missing values. Warns if different moderator variables have 
#' extremely different variances, or show high correlations, as these 
#' issues can lead to estimation problems. Also warns if categorical 
#' moderators aren't coded 0/1, and if moderators aren't centered, as 
#' these issues reduce interpretability.
#' 
#' @param data A `data.frame` (or coercible object) containing the observed
#'   variables and moderators.
#' @param moderators Character vector of moderator variable names.
#' @param center_tol A single numerical value. Maximal acceptable 
#'   difference from zero of the relative mean (|mean|/sd). A value
#'   of 0.01 (default) means the absolute mean can only differ by 
#'   1% of its standard deviation from zero. Using `Inf` switches 
#'   the check off.
#' @param var_ratio_max A single numerical value. Maximal acceptable
#'   factor by which the highest moderator variance can be larger 
#'   than the smallest moderator variance. Using `Inf` switches 
#'   the check off.
#' @param cor_max A single numerical value between -1 and 1. Maximal
#'   acceptable correlation coefficient between the moderators. Its
#'   sign is ignored. Using 1 switches the check off.
#'
#' @return Invisibly, a data frame with one row per detected issue and the
#'   columns `moderator` (name of the moderator, of the moderator pair for
#'   variance ratio and correlation issues, or `"(all moderators)"` for
#'   general notes that concern all moderators together), `severity`
#'   (`"warning"` or `"error"`) and `message` (description of the issue). If
#'   no issue was found, the data frame has zero rows and a message is
#'   printed. Warnings are raised for all issues of severity `"warning"`. If
#'   any issue has severity `"error"`, the function stops with an error
#'   message listing them.
#'
#' @examples
#' d <- data.frame(age = as.numeric(scale(c(23, 47, 59, 72))), sex = c(0, 1, 1, 0))
#' check_moderators(d, c("age", "sex"))
#'
#' @export
check_moderators <- function(data, moderators,
                             center_tol    = 0.01,   # max |mean| / sd for "centered"
                             var_ratio_max = 10,    # max largest/smallest variance
                             cor_max       = 0.5) { # max |r| between moderators
        
        # Collect all problems first, so the user sees everything at once
        issues <- list()
        add_issue <- function(mod, severity, msg) {
                issues[[length(issues) + 1]] <<- data.frame(
                        moderator = mod, severity = severity, message = msg,
                        stringsAsFactors = FALSE)
        }
        
        # 1. All moderators must exist as columns; stop early, since the
        #    later checks need the columns
        missing_cols <- setdiff(moderators, names(data))
        if (length(missing_cols) > 0) {
                stop("Moderator(s) not found in data: ",
                     paste(missing_cols, collapse = ", "), call. = FALSE)
        }
        
        # 2. Per-moderator checks
        for (mod in moderators) {
                x <- data[[mod]]
                
                # 2a. Must be numeric (factors/characters need dummy coding first)
                if (!is.numeric(x)) {
                        add_issue(mod, "error", "is not numeric; recode it (e.g. 0/1).")
                        next  # the other checks make no sense for non-numeric columns
                }
                
                # 2b. Missing values break the model
                n_na <- sum(is.na(x))
                if (n_na > 0) {
                        add_issue(mod, "error", paste0("has ", n_na, " missing value(s)."))
                }
                
                # 2c. A constant moderator has no variance and cannot have effects
                if (isTRUE(sd(x, na.rm = TRUE) == 0)) {
                        add_issue(mod, "error", "is constant (variance 0).")
                        next
                }
                
                # 2d. Binary moderators: should be coded 0/1; no centering needed
                vals <- unique(x[!is.na(x)])
                if (length(vals) == 2) {
                        if (!all(sort(vals) == c(0, 1))) {
                                add_issue(mod, "warning",
                                          "is binary but not coded 0/1; recode so that 0 is the reference group.")
                        }
                } else {
                        # 2e. Continuous moderators: mean should be close to 0 relative to the SD
                        rel_mean <- abs(mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
                        if (rel_mean > center_tol) {
                                add_issue(mod, "warning",
                                          "does not look centered; baselines refer to moderator = 0.")
                        }
                }
        }
        
        # 3. Variance ratio across numeric moderators (descriptive, no test)
        num_mods <- moderators[vapply(moderators, function(m) is.numeric(data[[m]]), logical(1))]
        if (length(num_mods) >= 2) {
                vars <- vapply(num_mods, function(m) var(data[[m]], na.rm = TRUE), numeric(1))
                vars <- vars[vars > 0]  # constants were already reported
                if (length(vars) >= 2 && max(vars) / min(vars) > var_ratio_max) {
                        add_issue(paste(names(which.max(vars)), names(which.min(vars)), sep = " vs. "),
                                  "warning",
                                  paste0("variances differ by a factor of ", round(max(vars) / min(vars), 1),
                                         "; consider rescaling to avoid estimation problems."))
                }
        }
        
        # Drop constant moderators (variance 0): correlations are undefined for them,
        # and they were already reported as errors above
        num_mods_var <- num_mods[vapply(num_mods,
                                        function(m) isTRUE(var(data[[m]], na.rm = TRUE) > 0),
                                        logical(1))]
        
        # 4. Strongly correlated moderators (unstable, hard-to-separate slopes)
        if (length(num_mods_var) >= 2) {
                r <- cor(data[num_mods_var], use = "pairwise.complete.obs")
                r[lower.tri(r, diag = TRUE)] <- NA   # keep each pair only once
                hits <- which(abs(r) > abs(cor_max), arr.ind = TRUE)
                
                # One message per flagged pair (which moderators, how strong)
                for (i in seq_len(nrow(hits))) {
                        pair <- num_mods_var[hits[i, ]]
                        add_issue(paste(pair, collapse = " & "), "warning",
                                  paste0("correlate at r = ",
                                         round(r[hits[i, 1], hits[i, 2]], 2), "."))
                }
                
                # Advice once, after the loop, only if at least one pair was flagged
                if (nrow(hits) > 0) {
                        add_issue("(all moderators)", "warning",
                                  paste0(nrow(hits), " moderator pair(s) correlate above |r| = ",
                                         abs(cor_max), ". Consider further multicollinearity ",
                                         "checks (e.g. variance inflation factors)."))
                }
        }
        
        # 5. Report: warnings first, then stop if there is any error
        out <- if (length(issues) > 0) do.call(rbind, issues) else
                data.frame(moderator = character(), severity = character(),
                           message = character(), stringsAsFactors = FALSE)
        msgs <- paste0(out$moderator, ": ", out$message)
        
        if (any(out$severity == "warning")) {
                warning("Moderator check:\n", 
                        paste(msgs[out$severity == "warning"], collapse = "\n"),
                        call. = FALSE)
        }
        if (any(out$severity == "error")) {
                stop("Moderator check failed:\n", 
                     paste(msgs[out$severity == "error"], collapse = "\n"),
                     call. = FALSE)
        }
        
        # No issues at all: tell the user that the check ran and passed
        if (nrow(out) == 0) {
                message("Moderators adhere to the checks implemented in this function.")
        }
        
        invisible(out)  # the issue table can be inspected programmatically
}