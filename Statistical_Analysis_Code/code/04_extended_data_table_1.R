# Extended Data Table 1: microscopy and qPCR positivity by site and visit
source("code/00_packages_and_helpers.R")

v <- read_required(
  "data/analysis/followup_data.csv",
  c("participant_id","site","day","microscopy_positive","qpcr_positive"),
  "followup_data.csv"
)

days <- c(0,1,2,3,7,14,21,28)
v <- v |> filter(day %in% days)

summarise_test <- function(var) {
  v |>
    filter(!is.na(.data[[var]])) |>
    group_by(day, site) |>
    summarise(
      positive=sum(.data[[var]]==1),
      N=n(),
      percent=100*positive/N,
      .groups="drop"
    ) |>
    mutate(test=var)
}

out <- bind_rows(
  summarise_test("microscopy_positive"),
  summarise_test("qpcr_positive")
)
write_out(out, "Extended_Data_Table_1_positivity.csv")

# Site heterogeneity at each visit: Fisher's exact test.
tests <- bind_rows(lapply(c("microscopy_positive","qpcr_positive"), function(var) {
  bind_rows(lapply(days, function(dd) {
    z <- v |> filter(day==dd, !is.na(.data[[var]]))
    if (nrow(z)==0 || length(unique(z[[var]]))<2) {
      return(tibble(test=var, day=dd, p_value=NA_real_))
    }
    tab <- table(z$site, z[[var]])
    p <- if (all(dim(tab)>1)) fisher.test(tab, simulate.p.value=TRUE, B=100000)$p.value else NA_real_
    tibble(test=var, day=dd, p_value=p)
  }))
}))
write_out(tests, "Extended_Data_Table_1_site_tests.csv")
