test_that("check_moderators() accepts clean moderators", {
        set.seed(1)
        d <- data.frame(age_z = as.numeric(scale(rnorm(100))),
                        male  = rbinom(100, 1, 0.5))
        expect_no_warning(res <- check_moderators(d, c("age_z", "male")))
        expect_equal(nrow(res), 0)   # no issues found
        expect_message(res <- check_moderators(d, c("age_z", "male")),
                       "adhere to the checks")
})

test_that("check_moderators() stops on missing moderators", {
        d <- data.frame(age = c(1, 0, -1, 0), male = c(0, 1, 0, 1))
        expect_error(check_moderators(d, c("age", "male", "SES")), 
                     "not found in data")
})

test_that("check_moderators() stops on non-numeric moderators", {
        d <- data.frame(age = c(1, 0, -1, 0), 
                        male = c("female", "male", "female", "male"))
        expect_error(check_moderators(d, c("age", "male")), "not numeric")
})

test_that("check_moderators() stops on constant moderators", {
        d <- data.frame(age = c(1, 1, 1, 1), male = c(0, 1, 0, 1))
        expect_error(check_moderators(d, c("age", "male")), "is constant")
})

test_that("check_moderators() stops on missing values", {
        d <- data.frame(age = c(1, NA, -1, 0), male = c(0, 1, 0, 1))
        expect_error(check_moderators(d, c("age", "male")), "missing value")
})

test_that("check_moderators() warns if a moderator is not centered", {
        d <- data.frame(age = c(20, 30, 40, 50), male = c(0, 1, 0, 1))
        expect_warning(check_moderators(d, c("age", "male")), "centered")
})

test_that("check_moderators() warns if a moderator is not dummy-coded", {
        d <- data.frame(age_z = c(0.5, -1.5, 0.5, 0.5),
                        male  = c(1, 2, 1, 2))
        expect_warning(check_moderators(d, c("age_z", "male")), "not coded 0/1")
})

test_that("check_moderators() warns if moderators differ greatly in their variances", {
        d <- data.frame(age_z = c(0.1, -0.3, 0.1, 0.1),
                        SES_c = c(-20, -15, 5, 30))
        expect_warning(check_moderators(d, c("age_z", "SES_c")), "variances differ")
})

test_that("check_moderators() warns if moderators are highly correlated", {
        d <- data.frame(age_z = c(-0.2,-0.15,0.04,0.31),
                        SES_z = c(-0.2,-0.15,0.05,0.30))
        expect_warning(check_moderators(d, c("age_z", "SES_z")), "correlate")
        expect_warning(check_moderators(d, c("age_z", "SES_z")), "correlate at r")
        expect_warning(check_moderators(d, c("age_z", "SES_z")), "multicollinearity")
})