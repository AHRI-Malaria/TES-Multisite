# Extended Data Table 6: R622I co-occurrence among monoclonal infections

source("code/00_packages_and_helpers.R")

if (!requireNamespace("survival", quietly=TRUE)) stop("Package 'survival' is required.")

d <- read_required(
  "data/analysis/drug_resistance_hrp2_3_deletion.csv",
  c("participant_id","site","post_effective_coi_mean","R622_k13_type","HRP_stat","RDT","Pfcrt"),
  "drug_resistance_hrp2_3_deletion.csv"
) |>
  mutate(
    strict_monoclonal = !is.na(post_effective_coi_mean) & post_effective_coi_mean <= 1.1,
    r622_mutant = case_when(
      R622_k13_type=="wildtype" ~ 0L,
      R622_k13_type=="mutant" ~ 1L,
      TRUE ~ NA_integer_
    ),
    hrp_genotype4 = case_when(
      HRP_stat=="no_deletion" ~ "No deletion",
      HRP_stat=="HRP2_only_deleted" ~ "pfhrp2 only deleted",
      HRP_stat=="HRP3_only_deleted" ~ "pfhrp3 only deleted",
      HRP_stat=="HRP2/3_deleted" ~ "pfhrp2/3 dual deleted",
      TRUE ~ NA_character_
    ),
    pfhrp2_deleted = case_when(
      is.na(hrp_genotype4) ~ NA_integer_,
      HRP_stat %in% c("HRP2_only_deleted","HRP2/3_deleted") ~ 1L,
      TRUE ~ 0L
    ),
    pfhrp3_deleted = case_when(
      is.na(hrp_genotype4) ~ NA_integer_,
      HRP_stat %in% c("HRP3_only_deleted","HRP2/3_deleted") ~ 1L,
      TRUE ~ 0L
    ),
    dual_deleted = case_when(
      is.na(hrp_genotype4) ~ NA_integer_,
      HRP_stat=="HRP2/3_deleted" ~ 1L,
      TRUE ~ 0L
    ),
    rdt_positive = case_when(RDT==1 ~ 1L,RDT==0 ~ 0L,TRUE~NA_integer_),
    pfcrt_cviet = case_when(Pfcrt=="CVIET"~1L,Pfcrt=="CVMNK"~0L,TRUE~NA_integer_)
  ) |>
  filter(strict_monoclonal) |>
  group_by(site) |>
  mutate(site_has_r622i_mutant=any(r622_mutant==1L,na.rm=TRUE)) |>
  ungroup()

primary <- d |> filter(!is.na(r622_mutant))
sensitivity <- primary |> filter(site_has_r622i_mutant)

# Four-category global generalized Cochran-Mantel-Haenszel test stratified by site.
run_global_hrp <- function(z,label) {
  zz <- z |>
    filter(!is.na(r622_mutant),!is.na(hrp_genotype4)) |>
    mutate(
      r622=factor(if_else(r622_mutant==1L,"Mutant","Wild type"),
                  levels=c("Wild type","Mutant")),
      hrp_genotype4=factor(
        hrp_genotype4,
        levels=c("No deletion","pfhrp2 only deleted","pfhrp3 only deleted","pfhrp2/3 dual deleted")
      ),
      site=factor(site)
    )
  tab <- xtabs(~r622+hrp_genotype4+site,data=zz)
  test <- mantelhaen.test(tab)
  tibble(analysis=label,N=nrow(zz),statistic=unname(test$statistic),
         df=unname(test$parameter),p_value=test$p.value)
}

# Exact conditional logistic regression stratified by site.
run_binary <- function(z,x,label) {
  zz <- z |> filter(!is.na(r622_mutant),!is.na(.data[[x]])) |>
    mutate(exposure=.data[[x]],site=factor(site))
  fit <- survival::clogit(
    r622_mutant ~ exposure + strata(site),
    data=zz, method="exact"
  )
  b <- unname(coef(fit)["exposure"])
  se <- sqrt(unname(vcov(fit)["exposure","exposure"]))
  tibble(
    marker=label,N=nrow(zz),OR=exp(b),
    CI_low=exp(b-qnorm(.975)*se),
    CI_high=exp(b+qnorm(.975)*se),
    p_value=2*pnorm(abs(b/se),lower.tail=FALSE)
  )
}

vars <- c(
  pfhrp2_deleted="pfhrp2 deletion",
  pfhrp3_deleted="pfhrp3 deletion",
  dual_deleted="pfhrp2/3 dual deletion",
  rdt_positive="RDT positive",
  pfcrt_cviet="pfcrt CVIET"
)

primary_est <- bind_rows(Map(function(v,l) run_binary(primary,v,l),names(vars),unname(vars))) |>
  mutate(BH_q=p.adjust(p_value,method="BH"))
sensitivity_est <- bind_rows(Map(function(v,l) run_binary(sensitivity,v,l),names(vars),unname(vars))) |>
  mutate(BH_q=p.adjust(p_value,method="BH"))

global <- bind_rows(
  run_global_hrp(primary,"Primary: all five sites"),
  run_global_hrp(sensitivity,"Sensitivity: R622I-positive sites")
)

# Counts supporting the table.
count_one <- function(z,x,label) {
  z |> filter(!is.na(r622_mutant),!is.na(.data[[x]])) |>
    count(status=.data[[x]],r622_mutant,name="n") |>
    group_by(status) |>
    mutate(N=sum(n),percent=100*n/N) |>
    ungroup() |>
    mutate(marker=label)
}
counts <- bind_rows(
  count_one(primary,"hrp_genotype4","pfhrp2/3 genotype"),
  count_one(primary,"pfhrp2_deleted","pfhrp2 deletion"),
  count_one(primary,"pfhrp3_deleted","pfhrp3 deletion"),
  count_one(primary,"dual_deleted","pfhrp2/3 dual deletion"),
  count_one(primary,"rdt_positive","RDT result"),
  count_one(primary,"pfcrt_cviet","pfcrt haplotype")
)

write_out(global,"Extended_Data_Table_6_global_HRP.csv")
write_out(primary_est,"Extended_Data_Table_6_primary_models.csv")
write_out(sensitivity_est,"Extended_Data_Table_6_sensitivity_models.csv")
write_out(counts,"Extended_Data_Table_6_counts.csv")
