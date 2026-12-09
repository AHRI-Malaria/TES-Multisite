# Main Table 1: baseline characteristics and parasite genomic background
source("code/00_packages_and_helpers.R")

d <- read_required(
  "data/analysis/baseline_data.csv",
  c("participant_id","site","sex","age_years","fever_baseline","hemoglobin_baseline",
    "mild_anemia","baseline_mic_density","baseline_gametocyte_positive",
    "baseline_gametocyte_density","rdt_positive","post_effective_coi_mean",
    "k13_a578s","k13_r622i_carrier","k13_a675v_carrier","pfcrt","pfmdr1"),
  "baseline_data.csv"
)

sites <- c("Abobo","Asayita","Asosa","Maksegnit","Mizan")
d <- d |> mutate(site=factor(site, levels=sites))

binary_row <- function(data, var, level=1, label=var) {
  add_overall(data) |>
    group_by(site) |>
    summarise(
      numerator=sum(.data[[var]] == level, na.rm=TRUE),
      denominator=sum(!is.na(.data[[var]])),
      percent=100*numerator/denominator,
      .groups="drop"
    ) |>
    mutate(characteristic=label)
}

cat_row <- function(data, var, level, label) {
  add_overall(data) |>
    group_by(site) |>
    summarise(
      numerator=sum(.data[[var]] == level, na.rm=TRUE),
      denominator=sum(!is.na(.data[[var]])),
      percent=100*numerator/denominator,
      .groups="drop"
    ) |>
    mutate(characteristic=label)
}

median_row <- function(data, var, label) {
  add_overall(data) |>
    group_by(site) |>
    summarise(
      median=median(.data[[var]], na.rm=TRUE),
      q1=quantile(.data[[var]], .25, na.rm=TRUE),
      q3=quantile(.data[[var]], .75, na.rm=TRUE),
      n=sum(!is.na(.data[[var]])),
      .groups="drop"
    ) |>
    mutate(characteristic=label)
}

geom_row <- function(data, var, label, positive_only=FALSE) {
  x <- add_overall(data)
  if (positive_only) x <- x |> filter(.data[[var]] > 0)
  x |>
    group_by(site) |>
    group_modify(~geom_mean_ci(.x[[var]])) |>
    ungroup() |>
    mutate(characteristic=label)
}

# Operational polyclonal definition in the final manuscript:
# eCOI > 1.1 = polyclonal; eCOI <= 1.1 = monoclonal.
d <- d |>
  mutate(
    polyclonal = case_when(
      is.na(post_effective_coi_mean) ~ NA_integer_,
      post_effective_coi_mean > 1.1 ~ 1L,
      TRUE ~ 0L
    )
  )

out_binary <- bind_rows(
  cat_row(d, "sex", "Male", "Male"),
  cat_row(d, "sex", "Female", "Female"),
  binary_row(d, "fever_baseline", 1, "Fever >=37.5 C"),
  binary_row(d, "mild_anemia", 1, "Mild anaemia"),
  binary_row(d, "baseline_gametocyte_positive", 1, "Gametocyte prevalence"),
  binary_row(d, "rdt_positive", 1, "RDT positive"),
  binary_row(d, "polyclonal", 1, "Polyclonal infection"),
  binary_row(d, "k13_a578s", 1, "pfk13 A578S"),
  binary_row(d, "k13_r622i_carrier", 1, "pfk13 R622I carrier (mutant or mixed)"),
  binary_row(d, "k13_a675v_carrier", 1, "pfk13 A675V carrier (mutant or mixed)"),
  binary_row(d |> mutate(pfcrt_cvmnk = case_when(pfcrt == "CVMNK" ~ 1L, !is.na(pfcrt) ~ 0L, TRUE ~ NA_integer_)), "pfcrt_cvmnk", 1, "pfcrt CVMNK"),
  binary_row(d |> mutate(pfcrt_cviet_display = case_when(is.na(pfcrt) ~ NA_integer_, pfcrt == "CVMNK" ~ 0L, TRUE ~ 1L)), "pfcrt_cviet_display", 1, "pfcrt CVIET (including mixed calls)"),
  binary_row(d |> mutate(pfmdr_nysnd = case_when(is.na(pfmdr1) ~ NA_integer_, pfmdr1 == "NYSND" ~ 1L, TRUE ~ 0L)), "pfmdr_nysnd", 1, "pfmdr1 NYSND"),
  binary_row(d |> mutate(pfmdr_yfsnd = case_when(is.na(pfmdr1) ~ NA_integer_, pfmdr1 == "YFSND" ~ 1L, TRUE ~ 0L)), "pfmdr_yfsnd", 1, "pfmdr1 YFSND"),
  binary_row(d |> mutate(pfmdr_nfsnd = case_when(is.na(pfmdr1) ~ NA_integer_, pfmdr1 %in% c("NYSND","YFSND") ~ 0L, TRUE ~ 1L)), "pfmdr_nfsnd", 1, "pfmdr1 NFSND display category")
)

out_continuous <- bind_rows(
  median_row(d, "age_years", "Age, median (IQR)"),
  median_row(d, "hemoglobin_baseline", "Haemoglobin, median (IQR)"),
  geom_row(d, "baseline_mic_density", "Asexual parasite density, geometric mean (95% CI)"),
  geom_row(d |> filter(baseline_gametocyte_positive==1),
           "baseline_gametocyte_density", "Gametocyte density among carriers, geometric mean (95% CI)")
)

write_out(out_binary, "Main_Table_1_binary.csv")
write_out(out_continuous, "Main_Table_1_continuous.csv")
