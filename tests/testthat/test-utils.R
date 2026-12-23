test_that(".normalise_model_string() normalises whitespace", {
        expected <- "D_1 =~ d1_i1 + d1_i2"
        expect_equal(.normalise_model_string("D_1=~d1_i1+d1_i2"), expected)
        expect_equal(.normalise_model_string("D_1 =~ d1_i1 + d1_i2"), expected)
        expect_equal(.normalise_model_string("D_1  =~  d1_i1  +  d1_i2"), expected)
})

test_that(".normalise_model_string() handles several lines and operators", {
        input <- "D_1=~d1_i1+d1_i2\n\nD_1~~1*D_1\nD_1~0*1"
        expect_equal(.normalise_model_string(input),
                     c("D_1 =~ d1_i1 + d1_i2", "D_1 ~~ 1*D_1", "D_1 ~ 0*1"))
})

test_that(".normalise_model_string() accepts a vector of lines", {
        expect_equal(.normalise_model_string(c(" D_1=~d1_i1+d1_i2 ", "", "D_1~0*1")),
                     c("D_1 =~ d1_i1 + d1_i2", "D_1 ~ 0*1"))
})

test_that(".select_anchors() prefers loading DIF when focus is 'means'", {
        d <- data.frame(facet = "S_1", item = c("a", "b", "c"),
                        delta_SABIC = c(10, 8, 6),
                        dif_type = c("intercept", "loading", "loading + intercept"))
        suppressWarnings({
                expect_equal(.select_anchors(d, "delta_SABIC", 1, focus = "variances"), "a")
                expect_equal(.select_anchors(d, "delta_SABIC", 1, focus = "means"), "b")
        })
})

test_that(".select_anchors() explains the consequence of intercept DIF", {
        d <- data.frame(facet = "S_1", item = c("a", "b"),
                        delta_SABIC = c(10, 8),
                        dif_type = c("intercept", "loading"))
        expect_warning(.select_anchors(d, "delta_SABIC", 1), "latent means")
})