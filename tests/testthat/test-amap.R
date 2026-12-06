cases <- jsonlite::fromJSON(test_path("cuhk_calculator_2026-12-04.json"), simplifyVector = FALSE)
grp <- c(Low = "low", Intermediate = "medium", High = "high")

run_case <- function(r) {
  amap_score(age = r$age, sex = r$sex, bilirubin = r$bilirubin, albumin = r$albumin,
             platelets = r$platelets, bilirubin_unit = r$bilirubin_unit,
             albumin_unit = r$albumin_unit, platelets_unit = r$platelets_unit)
}

test_that("all 17 CUHK calculator results are reproduced", {
  for (r in cases) {
    o <- run_case(r)
    expect_identical(o$score_rounded, as.numeric(r$calc_score), info = r$id)
    expect_identical(o$risk_group, grp[[r$calc_group]], info = r$id)
  }
})

test_that("score matches the published equation by hand", {
  # A01: 40-year-old woman, bilirubin 10, albumin 45, platelets 220
  albi <- 0.66 * log10(10) - 0.085 * 45
  ref <- (0.06 * 40 + 0.48 * albi - 0.01 * 220 + 7.4) / 14.77 * 100
  o <- amap_score(40, "female", 10, 45, 220)
  expect_equal(o$albi, -3.165)
  expect_equal(o$score, ref, tolerance = 1e-12)
  expect_equal(o$score, 41.1699390657, tolerance = 1e-10)
  expect_equal(o$weighted_sum, sum(unlist(o$terms)))
})

test_that("groups are assigned on the rounded score", {
  expect_identical(amap_score(50, "male", 15, 40, 269)$risk_group, "medium")   # 49.70 -> 50
  expect_identical(amap_score(45, "male", 1, 42, 200)$risk_group, "low")       # 49.27 -> 49
  expect_identical(amap_score(55, "male", 15, 40, 151)$risk_group, "high")     # 59.72 -> 60
  expect_identical(amap_score(55, "female", 15, 40, 150)$risk_group, "medium") # 53.76 -> 54
  expect_identical(.am_round(c(-10.5, -10.4, 59.5, 49.49)), c(-11, -10, 60, 49))
})

test_that("the platelet coefficient is -0.01, not Table 2's -0.012", {
  o <- amap_score(48, "male", 15, 40, 230)          # A17: 52 here, 48 with -0.012
  expect_identical(o$score_rounded, 52)
  expect_identical(o$risk_group, "medium")
})

test_that("unit conversions", {
  base <- amap_score(55, "male", 17.1, 40, 150)$score
  expect_equal(amap_score(55, "male", 1, 40, 150, bilirubin_unit = "mg/dL")$score, base)
  expect_equal(amap_score(55, "male", 17.1, 4, 150, albumin_unit = "g/dL")$score, base)
  expect_equal(amap_score(55, "male", 17.1, 40, 150, platelets_unit = "x10^3/µL")$score, base)
  expect_equal(amap_score(55, "male", 17.1, 40, 150, platelets_unit = "10^3/mm^3")$score, base)
  expect_equal(amap_score(55, "male", 17.1, 40, 150, bilirubin_unit = "µmol/L")$score, base)
  expect_error(amap_score(55, "male", 1, 40, 150, bilirubin_unit = "mmol/L"), "bilirubin_unit")
})

test_that("invalid inputs are rejected", {
  expect_error(amap_score(17, "male", 15, 40, 150), "age")
  expect_error(amap_score(121, "male", 15, 40, 150), "age")
  expect_error(amap_score(50, "other", 15, 40, 150), "sex")
  expect_error(amap_score(50, "male", 0, 40, 150), "bilirubin")
  expect_error(amap_score(50, "male", 15, -1, 150), "albumin")
  expect_error(amap_score(50, "male", 15, 40, 0), "platelets")
  expect_error(amap_score(50, "male", "abc", 40, 150), "number")
})

test_that("scores outside 0-100 are returned with a note, not clipped", {
  lo <- amap_score(18, "female", 3, 55, 800)
  hi <- amap_score(120, "male", 800, 10, 5)
  expect_identical(lo$score_rounded, -11); expect_length(lo$notes, 1)
  expect_identical(hi$score_rounded, 108); expect_length(hi$notes, 1)
  expect_length(amap_score(40, "female", 10, 45, 220)$notes, 0)
})

test_that("group incidences are the training-cohort group values", {
  expect_identical(amap_score(40, "female", 10, 45, 220)$group_incidence_5y$percent, 0.8)
  expect_identical(amap_score(55, "female", 15, 40, 150)$group_incidence_5y$percent, 4.2)
  expect_identical(amap_score(65, "male", 25, 32, 80)$group_incidence_5y$ci95_percent, c(12.8, 26.5))
  expect_match(amap_score(65, "male", 25, 32, 80)$group_incidence_5y$description, "not this patient")
})

test_that("model_run and the gateway", {
  o <- model_run(model_input = get_default_input())
  expect_identical(o$score_rounded, 54)
  expect_identical(model_run(age = 55, gender = "M", total_bilirubin = 15, albumin = 40,
                             platelets = 150)$score_rounded, 60)
  expect_identical(model_run(list(age = 55, male = 1, bilirubin = 15, albumin = 40,
                                  platelets = 150))$risk_group, "high")
  expect_identical(model_run(age = 55, sex = TRUE, bilirubin = 15, albumin = 40,
                             platelets = 150)$score_rounded, 60)
  expect_error(model_run(model_input = list(age = 70)), "Missing input")
  js <- gateway(model_input = get_default_input())
  expect_match(js, "53.76")
  expect_length(get_sample_input(), 3)
  expect_identical(vapply(get_sample_input(), function(s) model_run(model_input = s)$risk_group, ""),
                   c("low", "medium", "high"))
})
