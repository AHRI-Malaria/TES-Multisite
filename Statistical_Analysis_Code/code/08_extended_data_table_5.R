# Extended Data Table 5: primary and Firth sensitivity analyses of treatment failure
source("code/00_packages_and_helpers.R")

d <- read_required(
  "data/analysis/participant_level.csv",
  c("participant_id","site","age_years","sex","baseline_mic_density",
    "baseline_gametocyte_positive","day3_mic_positive","qpcr_positive_through_day14",
    "pfcrt","k13_r622i","k13_a675v","length_corrected_failure"),
  "participant_level.csv"
) |>
  mutate(
    log10_baseline_parasitaemia=if_else(baseline_mic_density>0,log10(baseline_mic_density),NA_real_),
    pfcrt_cviet=case_when(pfcrt=="CVIET"~1L,pfcrt=="CVMNK"~0L,TRUE~NA_integer_)
  )

m_day3 <- glm(
  length_corrected_failure ~ log10_baseline_parasitaemia + factor(site) + day3_mic_positive,
  family=binomial(),data=d
)

m_primary <- glm(
  length_corrected_failure ~ log10_baseline_parasitaemia + factor(site) +
    day3_mic_positive + qpcr_positive_through_day14 + pfcrt_cviet,
  family=binomial(),data=d
)

m_gam <- glm(
  length_corrected_failure ~ log10_baseline_parasitaemia + factor(site) +
    baseline_gametocyte_positive,
  family=binomial(),data=d
)

m_r622 <- glm(
  length_corrected_failure ~ log10_baseline_parasitaemia + factor(site) + k13_r622i,
  family=binomial(),data=d
)
m_a675 <- glm(
  length_corrected_failure ~ log10_baseline_parasitaemia + factor(site) + k13_a675v,
  family=binomial(),data=d
)

primary <- bind_rows(
  robust_or(m_day3,"Baseline-parasitaemia/site adjusted day-3"),
  robust_or(m_primary,"Primary multivariable"),
  robust_or(m_gam,"Baseline gametocytaemia"),
  robust_or(m_r622,"R622I and treatment failure"),
  robust_or(m_a675,"A675V and treatment failure")
)
write_out(primary,"Extended_Data_Table_5_primary.csv")

# Firth sensitivity for sparse outcomes.
f_primary <- firth_or(
  length_corrected_failure ~ log10_baseline_parasitaemia + factor(site) +
    day3_mic_positive + qpcr_positive_through_day14 + pfcrt_cviet,
  d,"Firth multivariable"
)
write_out(f_primary,"Extended_Data_Table_5_firth.csv")

# Excluding Mizan.
d_nomizan <- d |> filter(site!="Mizan")
m_nomizan <- glm(
  length_corrected_failure ~ log10_baseline_parasitaemia + factor(site) +
    day3_mic_positive + qpcr_positive_through_day14 + pfcrt_cviet,
  family=binomial(),data=d_nomizan
)
write_out(robust_or(m_nomizan,"Excluding Mizan"),"Extended_Data_Table_5_exclude_Mizan.csv")
