# Extended Data Table 4: time to first microscopy negativity and day-3 positivity
source("code/00_packages_and_helpers.R")

p <- read_required(
  "data/analysis/baseline_data.csv",
  c("participant_id","site","age_years","baseline_mic_density","pfk13_any_validated",
    "k13_r622i","k13_a675v","sex","baseline_gametocyte_positive",
    "post_effective_coi_mean","day3_mic_positive","day3_qpcr_positive"),
  "baseline_data.csv"
)
v <- read_required(
  "data/analysis/followup_data.csv",
  c("participant_id","day","microscopy_positive"),
  "followup_data.csv"
)

# First observed microscopy-negative visit among days 1-3.
clearance <- v |>
  filter(day %in% c(1,2,3), !is.na(microscopy_positive)) |>
  arrange(participant_id,day) |>
  group_by(participant_id) |>
  summarise(
    clear_day=ifelse(any(microscopy_positive==0), min(day[microscopy_positive==0]), 3),
    clear_event=as.integer(any(microscopy_positive==0)),
    .groups="drop"
  )

d <- p |>
  left_join(clearance,by="participant_id") |>
  mutate(
    log10_baseline_parasitaemia=if_else(baseline_mic_density>0,log10(baseline_mic_density),NA_real_),
    coi=post_effective_coi_mean
  )

# Primary Cox model.
cox_primary <- coxph(
  Surv(clear_day,clear_event) ~ log10_baseline_parasitaemia + age_years +
    pfk13_any_validated + factor(site),
  data=d, ties="breslow", x=TRUE
)

# Separate variant Cox models.
cox_r622 <- coxph(
  Surv(clear_day,clear_event) ~ log10_baseline_parasitaemia + age_years +
    k13_r622i + factor(site),
  data=d, ties="breslow", x=TRUE
)
cox_a675 <- coxph(
  Surv(clear_day,clear_event) ~ log10_baseline_parasitaemia + age_years +
    k13_a675v + factor(site),
  data=d, ties="breslow", x=TRUE
)

# Interaction.
cox_int <- coxph(
  Surv(clear_day,clear_event) ~ log10_baseline_parasitaemia*pfk13_any_validated +
    age_years + factor(site),
  data=d, ties="breslow", x=TRUE
)

tidy_cox <- function(fit,label) {
  broom::tidy(fit,exponentiate=TRUE,conf.int=TRUE) |>
    mutate(model=label,N=fit$n,events=fit$nevent) |>
    select(model,term,N,events,HR=estimate,CI_low=conf.low,CI_high=conf.high,p_value=p.value)
}

cox_out <- bind_rows(
  tidy_cox(cox_primary,"Primary Cox"),
  tidy_cox(cox_r622,"Separate R622I Cox"),
  tidy_cox(cox_a675,"Separate A675V Cox"),
  tidy_cox(cox_int,"Cox interaction")
)
write_out(cox_out,"Extended_Data_Table_4_cox.csv")

# Proportional-hazards diagnostics.
ph <- bind_rows(
  as.data.frame(cox.zph(cox_primary)$table) |> tibble::rownames_to_column("term") |> mutate(model="Primary Cox"),
  as.data.frame(cox.zph(cox_r622)$table) |> tibble::rownames_to_column("term") |> mutate(model="R622I Cox"),
  as.data.frame(cox.zph(cox_a675)$table) |> tibble::rownames_to_column("term") |> mutate(model="A675V Cox")
)
write_out(ph,"Extended_Data_Table_4_PH_tests.csv")

# Discrete-time complementary log-log sensitivity.
pp <- d |>
  filter(!is.na(clear_day), !is.na(clear_event)) |>
  tidyr::uncount(weights=3, .id="interval") |>
  mutate(
    event_interval=as.integer(clear_event==1 & interval==clear_day),
    at_risk=interval<=clear_day
  ) |>
  filter(at_risk)

cloglog_fit <- glm(
  event_interval ~ factor(interval) + log10_baseline_parasitaemia + age_years +
    pfk13_any_validated + factor(site),
  family=binomial(link="cloglog"), data=pp
)
write_out(robust_or(cloglog_fit,"Discrete-time cloglog"),"Extended_Data_Table_4_cloglog.csv")

# Primary day-3 models.
m_r622 <- glm(day3_mic_positive ~ k13_r622i + log10_baseline_parasitaemia + age_years,
              family=binomial(),data=d)
m_a675 <- glm(day3_mic_positive ~ k13_a675v + log10_baseline_parasitaemia + age_years,
              family=binomial(),data=d)

# Site-adjusted sensitivity.
m_r622_site <- glm(day3_mic_positive ~ k13_r622i + log10_baseline_parasitaemia +
                     age_years + factor(site), family=binomial(),data=d)
m_a675_site <- glm(day3_mic_positive ~ k13_a675v + log10_baseline_parasitaemia +
                     age_years + factor(site), family=binomial(),data=d)

# Expanded Firth models.
f_r622 <- firth_or(
  day3_mic_positive ~ k13_r622i + log10_baseline_parasitaemia + age_years +
    sex + baseline_gametocyte_positive + coi + factor(site),
  d, "Expanded Firth R622I"
)
f_a675 <- firth_or(
  day3_mic_positive ~ k13_a675v + log10_baseline_parasitaemia + age_years +
    sex + baseline_gametocyte_positive + coi + factor(site),
  d, "Expanded Firth A675V"
)

day3_out <- bind_rows(
  robust_or(m_r622,"Primary day-3 R622I"),
  robust_or(m_a675,"Primary day-3 A675V"),
  robust_or(m_r622_site,"Site-adjusted R622I"),
  robust_or(m_a675_site,"Site-adjusted A675V"),
  f_r622,f_a675
)
write_out(day3_out,"Extended_Data_Table_4_day3_models.csv")

# qPCR day-3 sensitivity.
q_r622 <- glm(day3_qpcr_positive ~ k13_r622i + log10_baseline_parasitaemia + age_years,
              family=binomial(),data=d)
q_a675 <- glm(day3_qpcr_positive ~ k13_a675v + log10_baseline_parasitaemia + age_years,
              family=binomial(),data=d)
write_out(bind_rows(
  robust_or(q_r622,"qPCR day-3 R622I"),
  robust_or(q_a675,"qPCR day-3 A675V")
),"Extended_Data_Table_4_qPCR_sensitivity.csv")

# Baseline-parasitaemia tertile Firth models.
d <- d |>
  mutate(parasitaemia_tertile=ntile(log10_baseline_parasitaemia,3))
tert <- bind_rows(lapply(1:3,function(tt) {
  z <- d |> filter(parasitaemia_tertile==tt)
  firth_or(day3_mic_positive ~ pfk13_any_validated + age_years + factor(site),
           z,paste0("Parasitaemia tertile ",tt))
}))
write_out(tert,"Extended_Data_Table_4_tertiles.csv")
