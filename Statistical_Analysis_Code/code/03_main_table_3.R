# Main Table 3: day-3 microscopy positivity and treatment-failure factors
source("code/00_packages_and_helpers.R")

d <- read_required(
  "data/analysis/baseline_data.csv",
  c("participant_id","site","sex","age_years","baseline_gametocyte_positive",
    "day3_mic_positive","length_corrected_failure","qpcr_positive_through_day14",
    "k13_r622i","k13_a675v","pfcrt","baseline_mic_density"),
  "baseline_data.csv"
) |>
  mutate(
    log10_baseline_parasitaemia=if_else(baseline_mic_density>0, log10(baseline_mic_density), NA_real_),
    age_group=cut(age_years, breaks=c(-Inf,5,15,Inf), labels=c("<5","5 to 15",">15"), right=FALSE),
    pfcrt_cviet=case_when(pfcrt=="CVIET"~1L, pfcrt=="CVMNK"~0L, TRUE~NA_integer_)
  )

# Descriptive counts
descriptive_binary <- function(data, predictor, outcome) {
  data |>
    filter(!is.na(.data[[predictor]]), !is.na(.data[[outcome]])) |>
    transmute(
      level = as.character(.data[[predictor]]),
      outcome = as.integer(.data[[outcome]])
    ) |>
    count(level, outcome, name="n") |>
    group_by(level) |>
    mutate(N=sum(n), percent=100*n/N) |>
    ungroup() |>
    mutate(predictor=predictor, outcome_name=outcome)
}

desc <- bind_rows(
  descriptive_binary(d,"sex","day3_mic_positive"),
  descriptive_binary(d,"age_group","day3_mic_positive"),
  descriptive_binary(d,"baseline_gametocyte_positive","day3_mic_positive"),
  descriptive_binary(d,"k13_r622i","day3_mic_positive"),
  descriptive_binary(d,"k13_a675v","day3_mic_positive"),
  descriptive_binary(d,"pfcrt","day3_mic_positive"),
  descriptive_binary(d,"sex","length_corrected_failure"),
  descriptive_binary(d,"age_group","length_corrected_failure"),
  descriptive_binary(d,"baseline_gametocyte_positive","length_corrected_failure"),
  descriptive_binary(d,"day3_mic_positive","length_corrected_failure"),
  descriptive_binary(d,"qpcr_positive_through_day14","length_corrected_failure"),
  descriptive_binary(d,"k13_r622i","length_corrected_failure"),
  descriptive_binary(d,"k13_a675v","length_corrected_failure"),
  descriptive_binary(d,"pfcrt","length_corrected_failure")
)
write_out(desc, "Main_Table_3_descriptive.csv")

# Final primary day-3 models, each adjusted for log10 baseline parasitaemia and age.
m_r622 <- glm(day3_mic_positive ~ k13_r622i + log10_baseline_parasitaemia + age_years,
              family=binomial(), data=d)
m_a675 <- glm(day3_mic_positive ~ k13_a675v + log10_baseline_parasitaemia + age_years,
              family=binomial(), data=d)

# Length-polymorphism-corrected treatment failure multivariable model.
m_fail <- glm(
  length_corrected_failure ~ log10_baseline_parasitaemia + factor(site) +
    day3_mic_positive + qpcr_positive_through_day14 + pfcrt_cviet,
  family=binomial(), data=d
)

# Baseline gametocytaemia is a separate model adjusted for baseline parasitaemia and site.
m_gam <- glm(
  length_corrected_failure ~ log10_baseline_parasitaemia + factor(site) +
    baseline_gametocyte_positive,
  family=binomial(), data=d
)

out <- bind_rows(
  robust_or(m_r622,"Day-3 microscopy: R622I primary"),
  robust_or(m_a675,"Day-3 microscopy: A675V primary"),
  robust_or(m_fail,"Treatment failure: primary multivariable"),
  robust_or(m_gam,"Treatment failure: baseline gametocytaemia")
)
write_out(out, "Main_Table_3_models.csv")
