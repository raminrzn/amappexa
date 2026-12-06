# aMAP score (Fan et al., J Hepatol 2020;73:1368-1378, p.1372):
#   score = ({0.06*age + 0.89*male + 0.48*ALBI - 0.01*platelets} + 7.4) / 14.77 * 100
#   ALBI  = 0.66*log10(bilirubin, umol/L) - 0.085*albumin (g/L)       (p.1371)
# Platelets in 10^3/mm^3 (= 10^9/L = 10^3/uL).

.am_coef <- c(age = 0.06, male = 0.89, albi = 0.48, platelets = -0.01)
.am_shift <- 7.4
.am_scale <- 14.77

# Training cohort (Search-B; n = 3,662), 5-year cumulative HCC incidence by
# risk group, Kaplan-Meier (paper p.1372). Group averages only.
.am_group_incidence <- list(
  low    = list(percent = 0.8,  ci95 = c(0.3, 1.3)),
  medium = list(percent = 4.2,  ci95 = c(2.6, 5.7)),
  high   = list(percent = 19.9, ci95 = c(12.8, 26.5)))
# Nine validation cohorts, 3- or 5-year cumulative incidence (paper p.1374).
.am_validation_range <- list(low = c(0, 0.8), medium = c(1.5, 4.8), high = c(8.1, 17.8))

# Round half away from zero (the calculator's integer display).
.am_round <- function(x) sign(x) * floor(abs(x) + 0.5)

.am_num <- function(x, name) {
  if (is.list(x)) x <- unlist(x)
  if (length(x) != 1L) stop(name, " must be a single value.", call. = FALSE)
  v <- suppressWarnings(as.numeric(x))
  if (is.na(v) || !is.finite(v)) stop(name, " must be a number.", call. = FALSE)
  v
}

.am_sex <- function(sex) {
  if (is.list(sex)) sex <- unlist(sex)
  if (length(sex) != 1L || is.na(sex)) stop("sex must be 'male' or 'female'.", call. = FALSE)
  if (is.logical(sex)) return(as.integer(sex))
  k <- tolower(trimws(as.character(sex)))
  if (k %in% c("male", "m", "man", "1")) return(1L)
  if (k %in% c("female", "f", "woman", "0")) return(0L)
  stop("sex must be 'male' or 'female' (got '", sex, "').", call. = FALSE)
}

.am_unit_key <- function(u) {
  # Code-point based so it behaves the same in any locale: micro signs -> "u",
  # upper -> lower case, then keep ASCII letters and digits only.
  x <- as.character(u)[1]
  if (identical(Encoding(x), "latin1")) x <- enc2utf8(x)
  cp <- utf8ToInt(x)
  if (anyNA(cp)) cp <- as.integer(charToRaw(x))
  cp[cp %in% c(0xB5, 0x3BC)] <- 117L
  up <- cp >= 65L & cp <= 90L
  cp[up] <- cp[up] + 32L
  cp <- cp[(cp >= 97L & cp <= 122L) | (cp >= 48L & cp <= 57L)]
  if (length(cp)) intToUtf8(cp) else ""
}

.am_bilirubin_factor <- function(unit) {
  k <- .am_unit_key(unit)
  if (k %in% c("umoll", "umol", "micromoll")) return(1)
  if (k %in% c("mgdl")) return(17.1)
  stop("bilirubin_unit must be 'umol/L' or 'mg/dL'.", call. = FALSE)
}

.am_albumin_factor <- function(unit) {
  k <- .am_unit_key(unit)
  if (k %in% c("gl")) return(1)
  if (k %in% c("gdl")) return(10)
  stop("albumin_unit must be 'g/L' or 'g/dL'.", call. = FALSE)
}

.am_platelet_unit <- function(unit) {
  k <- .am_unit_key(unit)
  if (k %in% c("109l", "x109l", "10e9l", "103ul", "x103ul", "10e3ul", "103mm3", "x103mm3", "10e3mm3", "gl", "kul"))
    return(1)
  stop("platelets_unit must be '10^9/L', '10^3/uL' or '10^3/mm^3' (all numerically equal).", call. = FALSE)
}

#' aMAP score and risk group
#'
#' Computes the aMAP hepatocellular carcinoma (HCC) risk score of Fan et al.
#' (J Hepatol 2020) from the published equation, and the risk group.
#'
#' The score is rounded to an integer (half away from zero) and the group is
#' assigned on the rounded score: low < 50, medium 50-59, high >= 60. The paper
#' gives cutoffs 50 and 60 without saying where a score of exactly 50 or 60
#' falls; this follows the authors' calculator (CUHK), checked on 4 December 2026.
#' The score is not clipped to 0-100.
#'
#' The 5-year HCC incidences returned are the training cohort's Kaplan-Meier
#' estimates for the whole risk group. They are group averages, not this
#' patient's probability. No individual probability is computed: the paper gives
#' baseline survival 0.984 at 5 years but not the linear-predictor value it
#' refers to.
#'
#' @param age Age in years (18-120).
#' @param sex `"male"` or `"female"`.
#' @param bilirubin Total bilirubin (> 0).
#' @param albumin Albumin (> 0).
#' @param platelets Platelet count (> 0).
#' @param bilirubin_unit `"umol/L"` (default) or `"mg/dL"` (x 17.1).
#' @param albumin_unit `"g/L"` (default) or `"g/dL"` (x 10).
#' @param platelets_unit `"10^9/L"` (default), `"10^3/uL"` or `"10^3/mm^3"`; all equal.
#' @return A list: `score`, `score_rounded`, `risk_group`, `albi`,
#'   `weighted_sum`, `terms`, `values_used`, `group_incidence_5y`, and `notes`.
#' @export
amap_score <- function(age, sex, bilirubin, albumin, platelets,
                       bilirubin_unit = "umol/L", albumin_unit = "g/L", platelets_unit = "10^9/L") {
  age <- .am_num(age, "age")
  if (age < 18 || age > 120) stop("age must be between 18 and 120 years.", call. = FALSE)
  male <- .am_sex(sex)
  bili <- .am_num(bilirubin, "bilirubin") * .am_bilirubin_factor(bilirubin_unit)
  alb <- .am_num(albumin, "albumin") * .am_albumin_factor(albumin_unit)
  plt <- .am_num(platelets, "platelets") * .am_platelet_unit(platelets_unit)
  if (bili <= 0) stop("bilirubin must be greater than 0.", call. = FALSE)
  if (alb <= 0) stop("albumin must be greater than 0.", call. = FALSE)
  if (plt <= 0) stop("platelets must be greater than 0.", call. = FALSE)

  albi <- 0.66 * log10(bili) - 0.085 * alb
  terms <- list(age = .am_coef[["age"]] * age, male = .am_coef[["male"]] * male,
                albi = .am_coef[["albi"]] * albi, platelets = .am_coef[["platelets"]] * plt)
  ws <- sum(unlist(terms))
  score <- (ws + .am_shift) / .am_scale * 100
  sr <- .am_round(score)
  group <- if (sr < 50) "low" else if (sr < 60) "medium" else "high"
  inc <- .am_group_incidence[[group]]
  val <- .am_validation_range[[group]]

  notes <- character(0)
  if (score < 0 || score > 100)
    notes <- c(notes, "Score is outside 0-100; the paper states no clipping rule, and the inputs are outside the usual range.")

  list(
    score = score,
    score_rounded = sr,
    risk_group = group,
    albi = albi,
    weighted_sum = ws,
    terms = terms,
    values_used = list(age = age, male = male, bilirubin_umol_L = bili, albumin_g_L = alb,
                       platelets_10e9_L = plt),
    group_incidence_5y = list(
      description = paste0("5-year cumulative HCC incidence of the whole ", group,
                           "-risk group in the training cohort (Kaplan-Meier). A group average, not this patient's probability."),
      percent = inc$percent, ci95_percent = inc$ci95,
      validation_cohorts_range_percent = val,
      validation_note = "Range of 3- or 5-year cumulative incidences for this group across nine validation cohorts."),
    notes = notes)
}
