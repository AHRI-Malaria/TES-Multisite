# =============================================================================
# 00_packages_and_helpers.R
# Nature Medicine multisite TES 
# =============================================================================

options(stringsAsFactors = FALSE, scipen = 999)
set.seed(20260818)

required_packages <- c(
  "readr","dplyr","tidyr","stringr","purrr","survival","broom",
  "sandwich","lmtest","logistf"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))
]

if (length(missing_packages) > 0) {
  stop(
    "Install missing packages first: install.packages(c(",
    paste(sprintf('"%s"', missing_packages), collapse = ", "),
    "))",
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(purrr)
  library(survival)
  library(broom)
})

dir.create("outputs", showWarnings = FALSE, recursive = TRUE)

assert_columns <- function(data, required, name = "data") {
  missing <- setdiff(required, names(data))
  if (length(missing) > 0) {
    stop(name, " is missing: ", paste(missing, collapse = ", "), call. = FALSE)
  }
}

fmt_p <- function(p) {
  ifelse(is.na(p), NA_character_,
         ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
}

exact_prop <- function(x, n) {
  if (is.na(n) || n == 0) return(tibble(numerator=x, denominator=n, proportion=NA_real_, lower=NA_real_, upper=NA_real_))
  z <- binom.test(x, n)
  tibble(numerator=x, denominator=n, proportion=x/n,
         lower=unname(z$conf.int[1]), upper=unname(z$conf.int[2]))
}

geom_mean_ci <- function(x, conf = 0.95) {
  x <- x[is.finite(x) & !is.na(x) & x > 0]
  if (length(x) < 2) return(tibble(n=length(x), geometric_mean=ifelse(length(x)==1,x,NA_real_), lower=NA_real_, upper=NA_real_))
  lx <- log(x)
  alpha <- 1-conf
  q <- qt(1-alpha/2, df=length(x)-1)
  m <- mean(lx); se <- sd(lx)/sqrt(length(lx))
  tibble(n=length(x), geometric_mean=exp(m), lower=exp(m-q*se), upper=exp(m+q*se))
}

robust_or <- function(model, model_name) {
 
  n_model <- stats::nobs(model)

  vc <- sandwich::vcovHC(model, type="HC0")
  ct <- lmtest::coeftest(model, vcov.=vc)
  out <- data.frame(
    term=rownames(ct),
    estimate=ct[,1],
    std_error=ct[,2],
    statistic=ct[,3],
    p_value=ct[,4],
    row.names=NULL
  )
  out |>
    mutate(
      model=model_name,
      OR=exp(estimate),
      CI_low=exp(estimate-1.96*std_error),
      CI_high=exp(estimate+1.96*std_error),
      N=n_model
    ) |>
    select(model, term, N, OR, CI_low, CI_high, p_value)
}

firth_or <- function(formula, data, model_name) {
  mf <- stats::model.frame(formula, data=data, na.action=stats::na.omit)
  fit <- logistf::logistf(formula, data=data)
  tibble(
    model=model_name,
    term=names(fit$coefficients),
    N=nrow(mf),
    OR=exp(fit$coefficients),
    CI_low=exp(fit$ci.lower),
    CI_high=exp(fit$ci.upper),
    p_value=fit$prob
  )
}

write_out <- function(x, filename) {
  readr::write_csv(as.data.frame(x), file.path("outputs", filename), na="")
}

add_overall <- function(data) {
  bind_rows(data, data |> mutate(site="Overall"))
}

read_required <- function(path, cols, label) {
  if (!file.exists(path)) {
    stop(
      "Missing ", path, ". Copy the deidentified analysis data into data/analysis/ ",
      "using the template supplied in data/templates/.", call.=FALSE
    )
  }
  x <- readr::read_csv(path, show_col_types=FALSE, na=c("", "NA", "."))
  assert_columns(x, cols, label)
  x
}
