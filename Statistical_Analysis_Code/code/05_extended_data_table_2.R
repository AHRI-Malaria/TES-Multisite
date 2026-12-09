# Extended Data Table 2: microscopy and qPCR parasite density during follow-up
source("code/00_packages_and_helpers.R")

v <- read_required(
  "data/analysis/followup_data.csv",
  c("participant_id","site","day","microscopy_density","qpcr_density"),
  "followup_data.csv"
)

density_summary <- function(var) {
  v |>
    filter(!is.na(.data[[var]]), .data[[var]]>0) |>
    group_by(day) |>
    summarise(
      n=n(),
      median=median(.data[[var]]),
      q1=quantile(.data[[var]],0.25),
      q3=quantile(.data[[var]],0.75),
      .groups="drop"
    ) |>
    mutate(measure=var)
}

out <- bind_rows(
  density_summary("microscopy_density"),
  density_summary("qpcr_density")
)
write_out(out, "Extended_Data_Table_2_density_summary.csv")

# Overall repeated-measures test across scheduled days using complete within-person observations.
run_friedman <- function(var) {
  z <- v |>
    filter(day %in% c(0,1,2,3,7,14,21,28), !is.na(.data[[var]])) |>
    select(participant_id, day, value=.data[[var]]) |>
    pivot_wider(names_from=day, values_from=value)
  day_cols <- setdiff(names(z),"participant_id")
  zc <- z[complete.cases(z[,day_cols,drop=FALSE]),,drop=FALSE]
  if (nrow(zc)<2 || length(day_cols)<3) return(tibble(measure=var,N_complete=nrow(zc),p_value=NA_real_))
  y <- as.matrix(zc[,day_cols,drop=FALSE])
  ft <- friedman.test(y)
  tibble(measure=var,N_complete=nrow(zc),chi_square=unname(ft$statistic),
         df=unname(ft$parameter),p_value=ft$p.value)
}
write_out(bind_rows(run_friedman("microscopy_density"),run_friedman("qpcr_density")),
          "Extended_Data_Table_2_friedman.csv")

# Paired consecutive-day Wilcoxon tests.
pairs <- list(c(0,1),c(1,2),c(2,3),c(3,7),c(7,14),c(14,21),c(21,28))
run_pair <- function(var,p) {
  a <- v |> filter(day==p[1]) |> select(participant_id,x=.data[[var]])
  b <- v |> filter(day==p[2]) |> select(participant_id,y=.data[[var]])
  z <- inner_join(a,b,by="participant_id") |> filter(!is.na(x),!is.na(y))
  if (nrow(z)==0) return(tibble(measure=var,day1=p[1],day2=p[2],N=0,p_value=NA_real_))
  wt <- wilcox.test(z$y,z$x,paired=TRUE,exact=FALSE)
  tibble(measure=var,day1=p[1],day2=p[2],N=nrow(z),p_value=wt$p.value)
}
pair_results <- bind_rows(
  lapply(c("microscopy_density","qpcr_density"), function(var)
    bind_rows(lapply(pairs,function(p) run_pair(var,p))))
)
write_out(pair_results,"Extended_Data_Table_2_paired_wilcoxon.csv")
