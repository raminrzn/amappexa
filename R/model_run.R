.am_vars <- c("age", "sex", "bilirubin", "albumin", "platelets",
              "bilirubin_unit", "albumin_unit", "platelets_unit")
.am_required <- c("age", "sex", "bilirubin", "albumin", "platelets")
.am_alias <- c(age_years = "age", gender = "sex", male = "sex",
               total_bilirubin = "bilirubin", bilirubin_umol_l = "bilirubin", tbil = "bilirubin",
               albumin_g_l = "albumin", alb = "albumin",
               platelet = "platelets", platelet_count = "platelets", plt = "platelets",
               platelets_10e9_l = "platelets")

#' aMAP score (ModelsCloud entry point)
#' @param ... The input fields as named arguments, or one unnamed list.
#' @param model_input Named list of inputs; see [amap_score()].
#' @return See [amap_score()]; inputs echoed under `input`.
#' @export
model_run <- function(..., model_input = NULL) {
  dots <- list(...)
  if (is.null(model_input) && length(dots) == 1L && is.null(names(dots)) && is.list(dots[[1]])) {
    model_input <- dots[[1]]
    dots <- list()
  }
  args <- .am_normalize(model_input, dots, .am_vars, .am_alias)
  if (is.null(args)) stop("No input supplied.", call. = FALSE)
  missing <- setdiff(.am_required, names(args))
  if (length(missing))
    stop("Missing input(s): ", paste(missing, collapse = ", "),
         ". Required: age (years), sex (male/female), bilirubin (umol/L), albumin (g/L), ",
         "platelets (10^9/L). Optional: bilirubin_unit (umol/L or mg/dL), albumin_unit (g/L or g/dL), ",
         "platelets_unit (10^9/L, 10^3/uL or 10^3/mm^3).", call. = FALSE)
  if (is.logical(args$sex)) args$sex <- as.integer(args$sex)
  res <- do.call(amap_score, args)
  c(list(model = "aMAP risk score (Fan et al., J Hepatol 2020)",
         outcome = "Hepatocellular carcinoma risk group (adults with chronic hepatitis)"),
    res, list(input = args))
}

#' Example inputs
#' @param n Optional number of rows.
#' @param ... Ignored.
#' @export
get_sample_input <- function(n = NULL, ...) {
  rows <- list(
    list(age = 40, sex = "female", bilirubin = 10, albumin = 45, platelets = 220),
    get_default_input(),
    list(age = 65, sex = "male", bilirubin = 25, albumin = 32, platelets = 80))
  if (!is.null(n)) rows <- utils::head(rows, n)
  rows
}

#' Default input
#' @param ... Ignored.
#' @export
get_default_input <- function(...) {
  list(age = 55, sex = "female", bilirubin = 15, albumin = 40, platelets = 150)
}
