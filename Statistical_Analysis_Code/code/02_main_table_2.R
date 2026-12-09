# Main Table 2: site-specific day-28 ACPR by correction method
source("code/00_packages_and_helpers.R")

d <- read_required(
  "data/analysis/efficacy_outcomes.csv",
  c("participant_id","site","uncorrected_status","uncorrected_time",
    "length_status","length_time","microhap_status","microhap_time"),
  "efficacy_outcomes.csv"
)

sites <- c("Abobo","Asayita","Asosa","Maksegnit","Mizan")
d <- d |> mutate(site=factor(site, levels=sites))

pp_one <- function(data, status_var, method_label) {
  data |>
    filter(.data[[status_var]] %in% c("ACPR","Failure")) |>
    group_by(site) |>
    summarise(
      ACPR=sum(.data[[status_var]]=="ACPR"),
      N=n(),
      .groups="drop"
    ) |>
    rowwise() |>
    mutate(ci=list(exact_prop(ACPR,N))) |>
    tidyr::unnest_wider(ci, names_sep="_") |>
    ungroup() |>
    mutate(method=method_label)
}

km_one <- function(data, status_var, time_var, method_label) {
  z <- data |>
    mutate(
      event=case_when(
        .data[[status_var]]=="Failure" ~ 1L,
        .data[[status_var]] %in% c("ACPR","New infection","Censored","Indeterminate") ~ 0L,
        TRUE ~ NA_integer_
      ),
      time=.data[[time_var]]
    ) |>
    filter(!is.na(event), !is.na(time))

  by_site <- bind_rows(
    lapply(c(as.character(unique(na.omit(z$site))), "Overall"), function(s) {
      zz <- if (s=="Overall") z else z |> filter(site==s)
      fit <- survival::survfit(Surv(time,event)~1, data=zz, conf.type="log-log")
      sm <- summary(fit, times=28, extend=TRUE)
      tibble(
        site=s,
        method=method_label,
        KM_ACPR=unname(sm$surv[1]),
        CI_low=unname(sm$lower[1]),
        CI_high=unname(sm$upper[1]),
        N=nrow(zz),
        failures=sum(zz$event)
      )
    })
  )
  by_site
}

pp <- bind_rows(
  pp_one(d,"uncorrected_status","Uncorrected"),
  pp_one(d,"length_status","Length polymorphism corrected")
)
if (any(!is.na(d$microhap_status) & d$microhap_status != "")) {
  pp <- bind_rows(pp, pp_one(d,"microhap_status","Microhaplotype corrected"))
}

# Overall exact PP rows
overall_pp <- bind_rows(
  pp_one(d |> mutate(site="Overall"),"uncorrected_status","Uncorrected"),
  pp_one(d |> mutate(site="Overall"),"length_status","Length polymorphism corrected")
)
if (any(!is.na(d$microhap_status) & d$microhap_status != "")) {
  overall_pp <- bind_rows(overall_pp, pp_one(d |> mutate(site="Overall"),"microhap_status","Microhaplotype corrected"))
}
pp <- bind_rows(pp, overall_pp)

km <- bind_rows(
  km_one(d,"uncorrected_status","uncorrected_time","Uncorrected"),
  km_one(d,"length_status","length_time","Length polymorphism corrected")
)
if (any(!is.na(d$microhap_status) & d$microhap_status != "")) {
  km <- bind_rows(km, km_one(d,"microhap_status","microhap_time","Microhaplotype corrected"))
}

# Agreement between length-polymorphism and microhaplotype classifications
if (any(!is.na(d$microhap_status) & d$microhap_status != "")) {
  agree <- d |>
    filter(length_status %in% c("ACPR","Failure","New infection"),
           microhap_status %in% c("ACPR","Failure","New infection")) |>
    transmute(length_status, microhap_status)
  tab <- table(agree$length_status, agree$microhap_status)
  p0 <- sum(diag(tab))/sum(tab)
  pe <- sum(rowSums(tab)*colSums(tab))/(sum(tab)^2)
  kappa <- (p0-pe)/(1-pe)
  agreement_out <- tibble(N=nrow(agree), kappa=kappa)
} else {
  agreement_out <- tibble(N=NA_integer_, kappa=NA_real_, note="Microhaplotype/ASTER outcome classification not present in supplied final source files")
}

write_out(pp, "Main_Table_2_per_protocol.csv")
write_out(km, "Main_Table_2_KM.csv")
write_out(agreement_out, "Main_Table_2_agreement.csv")
