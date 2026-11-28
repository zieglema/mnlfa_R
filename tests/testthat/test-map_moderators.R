make_fake_result <- function(moderators = NULL) {
        param_df <- data.frame(
                name   = c("v_LV_01", "v_LV_02"),
                matrix = "new_parameters",
                Estimate = c(-0.005, -0.004),
                Std.Error = c(0.21, 0.075),
                z = c(-0.02, -0.06),
                p = c(0.98, 0.95),
                stringsAsFactors = FALSE
        )
        if (!is.null(moderators)) attr(param_df, "moderators") <- moderators
        list(param_df = param_df)
}

test_that(".map_moderators() maps indices to names", {
        res <- make_fake_result(c("moderator_1", "moderator_2"))
        expect_no_warning(out <- .map_moderators(res, c(1L, 2L, 1L)))
        expect_equal(out, c("moderator_1", "moderator_2", "moderator_1"))
})

test_that(".map_moderators() warns if names are missing", {
        res <- make_fake_result(NULL)
        expect_warning(out <- .map_moderators(res, 1:2), "Moderator labels not found")
        expect_equal(out, c(NA_character_, NA_character_))
})

test_that(".map_moderators() warns if the vector is too short", {
        res <- make_fake_result("moderator_1")
        expect_warning(out <- .map_moderators(res, 1:2), "fewer entries")
        expect_true(all(is.na(out)))
})

