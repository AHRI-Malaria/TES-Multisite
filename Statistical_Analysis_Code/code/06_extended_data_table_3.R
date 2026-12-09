# Extended Data Table 3: unadjusted site-specific day-3 positivity and outcome by pfk13 variant
source("code/00_packages_and_helpers.R")

d <- read_required(
  "data/analysis/baseline_data.csv",
  c("participant_id","site","day3_mic_positive","length_corrected_failure",
    "k13_a578s","k13_r622i","k13_a675v"),
  "baseline_data.csv"
)

variants <- c("k13_a578s","k13_r622i","k13_a675v")
outcomes <- c("day3_mic_positive","length_corrected_failure")

results <- bind_rows(lapply(variants,function(vr) {
  bind_rows(lapply(outcomes,function(oc) {
    bind_rows(lapply(unique(na.omit(d$site)),function(st) {
      z <- d |> filter(site==st, !is.na(.data[[vr]]), !is.na(.data[[oc]]))
      if (nrow(z)==0) return(tibble(site=st,variant=vr,outcome=oc,N=0,p_value=NA_real_))
      tab <- table(z[[vr]],z[[oc]])
      p <- if (all(dim(tab)==c(2,2))) fisher.test(tab)$p.value else NA_real_
      counts <- z |> count(genotype=.data[[vr]], outcome_value=.data[[oc]], name="n")
      counts |> mutate(site=st,variant=vr,outcome=oc,N=nrow(z),p_value=p)
    }))
  }))
}))
write_out(results,"Extended_Data_Table_3_site_specific.csv")
