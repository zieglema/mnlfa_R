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