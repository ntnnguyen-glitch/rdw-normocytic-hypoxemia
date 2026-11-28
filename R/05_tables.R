# Formatted tables (CSV) from aggregate results. Usage: Rscript R/04_tables.R RESULTS_DIR TABLE_DIR
args <- commandArgs(trailingOnly = TRUE)
res <- args[1]; tdir <- args[2]
dir.create(tdir, recursive = TRUE, showWarnings = FALSE)
eff <- read.csv(file.path(res, "effects.csv")); bl <- read.csv(file.path(res, "baseline.csv"))
risk <- read.csv(file.path(res, "risk.csv")); disc <- read.csv(file.path(res, "discrimination.csv"))
ev <- read.csv(file.path(res, "evalue.csv")); miss <- read.csv(file.path(res, "missing.csv"))
sr <- read.csv(file.path(res, "standardized_risk.csv")); defs <- read.csv(file.path(res, "definitions.csv"))
cv <- read.csv(file.path(res, "cross_validation.csv"))
f2 <- function(x, d = 2) formatC(x, format = "f", digits = d)
big <- function(x) formatC(x, format = "d", big.mark = ",")
pfmt <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "< 0.001", f2(p, 3)))
ci <- function(r) sprintf("%s (%s - %s)", f2(r$est), f2(r$lo), f2(r$hi))
get <- function(src, label, outcome = "dead", target = "ex") {
  r <- eff[eff$src == src & eff$label == label & eff$outcome == outcome & eff$target == target, ]
  stopifnot(nrow(r) == 1); r
}

# ---- Table 1 --------------------------------------------------------------------------------
vars <- list(
  list("age", "Age, years", "med", 1, 0), list("male", "Male sex", "n", 1, 0),
  list("rdw", "RDW-CV, %", "med", 1, 1), list("mcv", "MCV, fL", "med", 1, 0),
  list("hb", "Hemoglobin, g/L", "med", 10, 0), list("anemia", "Anemia", "n", 1, 0),
  list("po", "PaO2, mmHg", "med", 1, 0), list("co", "PaCO2, mmHg", "med", 1, 0),
  list("ph", "pH", "med", 1, 2), list("lac", "Lactate, mmol/L", "med", 1, 1),
  list("fio_wide", "FiO2 near the gas", "med", 1, 2), list("cr", "Creatinine, umol/L", "med", 88.4, 0),
  list("wbc", "White blood cells, x10^9/L", "med", 1, 1), list("plt", "Platelets, x10^9/L", "med", 1, 0),
  list("imv", "Invasive ventilation, ICU day 1", "n", 1, 0), list("vaso", "Vasopressor, ICU day 1", "n", 1, 0),
  list("sofa", "SOFA score, ICU day 1", "med", 1, 0), list("charlson", "Charlson comorbidity index", "med", 1, 0),
  list("apache", "APACHE IVa score", "med", 1, 0),
  list("copd", "Chronic obstructive pulmonary disease", "n", 1, 0), list("chronic_lung", "Any chronic lung disease", "n", 1, 0),
  list("pneumonia", "Pneumonia", "n", 1, 0), list("arf", "ARDS or acute respiratory failure", "n", 1, 0),
  list("hf", "Heart failure", "n", 1, 0), list("sepsis", "Sepsis", "n", 1, 0))
cell <- function(src, g, v) {
  r <- bl[bl$src == src & bl$group == g & bl$z == v[[1]], ]
  if (!nrow(r)) return("-")
  if (v[[3]] == "n") sprintf("%s (%s)", big(r$count), f2(100 * r$count / r$available, 1))
  else {
    s <- sprintf("%s (%s - %s)", f2(r$median * v[[4]], v[[5]]), f2(r$q1 * v[[4]], v[[5]]), f2(r$q3 * v[[4]], v[[5]]))
    if (r$available < r$n) paste0(s, " [", big(r$available), "]") else s
  }
}
t1 <- do.call(rbind, lapply(vars, function(v) {
  lab <- v[[2]]
  row <- c(Characteristic = lab)
  for (src in c("mimic", "eicu")) {
    vals <- sapply(c("low", "mid", "high"), function(g) cell(src, g, v))
    p <- bl$median[bl$src == src & bl$group == "p" & bl$z == v[[1]]]
    row <- c(row, setNames(c(vals, if (length(p)) pfmt(p) else "-"), paste(src, c("low", "mid", "high", "p"))))
  }
  row
}))
nrow1 <- c(Characteristic = "Patients, n", sapply(c("mimic", "eicu"), function(src)
  c(big(risk$n[risk$src == src & risk$outcome == "dead" & risk$group == "low"]),
    big(risk$n[risk$src == src & risk$outcome == "dead" & risk$group == "mid"]),
    big(risk$n[risk$src == src & risk$outcome == "dead" & risk$group == "high"]), "")))
outc <- lapply(c("dead", "icudead"), function(y) {
  row <- c(Characteristic = if (y == "dead") "In-hospital death" else "ICU death")
  for (src in c("mimic", "eicu")) {
    vals <- sapply(c("low", "mid", "high"), function(g) {
      r <- risk[risk$src == src & risk$group == g & risk$outcome == y, ]
      sprintf("%s (%s)", big(r$events), f2(100 * r$risk, 1))
    })
    row <- c(row, vals, pfmt(bl$median[bl$src == src & bl$group == "p" & bl$z == y]))
  }
  row
})
t1 <- rbind(as.character(nrow1), t1, do.call(rbind, outc))
colnames(t1) <- c("Characteristic", paste0("MIMIC ", c("<14", "14-<16", ">=16", "p")), paste0("eICU ", c("<14", "14-<16", ">=16", "p")))
write.csv(t1, file.path(tdir, "table1.csv"), row.names = FALSE)

# ---- Table 2: associations, both outcomes ----------------------------------------------------
cols <- list(c("mimic", "dead"), c("mimic", "icudead"), c("eicu", "dead"), c("eicu", "icudead"))
lab_main <- function(y) "adjusted"
rows2 <- list()
addr <- function(name, f) rows2[[length(rows2) + 1]] <<- c(name, sapply(cols, function(cc) f(cc[1], cc[2])))
addr("Deaths/patients, RDW < 14%", function(s, y) { r <- risk[risk$src == s & risk$outcome == y & risk$group == "low", ]; sprintf("%s/%s (%s%%)", big(r$events), big(r$n), f2(100 * r$risk, 1)) })
addr("Deaths/patients, RDW 14 to < 16%", function(s, y) { r <- risk[risk$src == s & risk$outcome == y & risk$group == "mid", ]; sprintf("%s/%s (%s%%)", big(r$events), big(r$n), f2(100 * r$risk, 1)) })
addr("Deaths/patients, RDW >= 16%", function(s, y) { r <- risk[risk$src == s & risk$outcome == y & risk$group == "high", ]; sprintf("%s/%s (%s%%)", big(r$events), big(r$n), f2(100 * r$risk, 1)) })
addr("Per 2-percentage-point higher RDW", function(s, y) "")
addr("  Unadjusted", function(s, y) ci(get(s, "crude", y)))
addr("  Age and sex", function(s, y) ci(get(s, "age_sex", y)))
addr("  Primary adjusted model", function(s, y) ci(get(s, lab_main(y), y)))
addr("  Extended model", function(s, y) ci(get(s, "extended", y)))
addr("RDW 14 to < 16% vs. < 14%", function(s, y) "")
addr("  Unadjusted", function(s, y) ci(get(s, "crude_bands", y, "bandmid")))
addr("  Primary adjusted model", function(s, y) ci(get(s, "bands", y, "bandmid")))
addr("  Extended model", function(s, y) ci(get(s, "bands_extended", y, "bandmid")))
addr("RDW >= 16% vs. < 14%", function(s, y) "")
addr("  Unadjusted", function(s, y) ci(get(s, "crude_bands", y, "bandhigh")))
addr("  Primary adjusted model", function(s, y) ci(get(s, "bands", y, "bandhigh")))
addr("  Extended model", function(s, y) ci(get(s, "bands_extended", y, "bandhigh")))
addr("Standardized risk at RDW 14%, %", function(s, y) f2(100 * sr$rdw14[sr$src == s & sr$outcome == y], 1))
addr("Standardized risk at RDW 16%, %", function(s, y) f2(100 * sr$rdw16[sr$src == s & sr$outcome == y], 1))
addr("Risk difference, 16% vs. 14%, percentage points", function(s, y) "")
addr("  Primary adjusted model", function(s, y) ci(get(s, "adjusted", y, "16_vs_14")))
addr("  Extended model", function(s, y) ci(get(s, "extended", y, "16_vs_14")))
t2 <- do.call(rbind, rows2)
colnames(t2) <- c("Measure", "MIMIC in-hospital", "MIMIC ICU", "eICU in-hospital", "eICU ICU")
write.csv(t2, file.path(tdir, "table2.csv"), row.names = FALSE)

# ---- Table 3: discrimination and E-values --------------------------------------------------
t3 <- do.call(rbind, lapply(c("mimic", "eicu"), function(s) do.call(rbind, lapply(c("adjusted", "extended"), function(m) {
  r <- disc[disc$src == s & disc$model == m, ]; e <- ev[ev$src == s & ev$label == m, ]
  n <- get(s, if (m == "adjusted") "adjusted" else "extended")
  data.frame(Database = ifelse(s == "mimic", "MIMIC-IV", "eICU-CRD"),
             Model = ifelse(m == "adjusted", "Primary covariates", "Extended covariates"),
             Patients = sprintf("%s/%s", big(n$events), big(n$n)),
             AUC_without = sprintf("%s (%s - %s)", f2(r$auc_without, 3), f2(r$auc_without_lo, 3), f2(r$auc_without_hi, 3)),
             AUC_with = sprintf("%s (%s - %s)", f2(r$auc_with, 3), f2(r$auc_with_lo, 3), f2(r$auc_with_hi, 3)),
             Delta = sprintf("%s (%s - %s)", f2(r$diff, 3), f2(r$diff_lo, 3), f2(r$diff_hi, 3)), p = pfmt(r$p),
             Evalue = sprintf("%s (%s)", f2(e$evalue_point), f2(e$evalue_ci)))
}))))
write.csv(t3, file.path(tdir, "table3.csv"), row.names = FALSE)

# ---- Supplementary: sensitivity, subgroups, missing data --------------------------------------
sens <- c(crude = "Unadjusted", age_sex = "Age and sex", adjusted = "Primary adjusted model",
          extended = "Extended model (WBC, platelets, IMV, vasopressor; Charlson and SOFA or APACHE IVa)",
          extended_old_definitions = "Extended model with original IMV/vasopressor definitions and without SOFA",
          extended_without_sofa = "Extended model without SOFA (MIMIC-IV)",
          mi_adjusted = "Primary model after multiple imputation", mi_extended = "Extended model after multiple imputation",
          severity_base = "Primary model in patients with pH, PaCO2 and lactate", severity_full = "Plus pH, PaCO2 and lactate",
          plus_diagnoses = "Plus diagnosis groups (chronic lung disease, pneumonia, ARDS/ARF, heart failure, sepsis)",
          extended_plus_diagnoses = "Extended model plus diagnosis groups",
          plus_diagnoses_coded = "Plus diagnosis groups, patients with any coded diagnosis (eICU-CRD)",
          tight = "Laboratory pairing within 60 min", prior_cbc = "RDW, MCV and hemoglobin from one CBC drawn at or before gas",
          no_discordant = "Gases with PaO2/SpO2 discordance excluded",
          po60 = "PaO2 < 60 mmHg", flexible = "Natural splines for age, creatinine, hemoglobin and PaO2",
          plus_mcv = "Additional adjustment for MCV", oxygen = "FiO2 recorded (-240 to +60 min) and PaO2/FiO2 <= 300, adjusted for FiO2",
          trimmed = "RDW 11.5 - 25% only", rbc = "No recorded ICU red cell transfusion before RDW (MIMIC-IV)",
          unit_check = "RDW unit verified at the source interface (eICU-CRD)", site_FE = "Hospital fixed effects (eICU-CRD)",
          extended_infusion_sites = "Extended model, hospitals with infusion records (eICU-CRD)",
          rdwsd_subset_cv = "RDW-CV in patients with RDW-SD available (MIMIC-IV)")
s2 <- do.call(rbind, lapply(names(sens), function(l) {
  row <- c(Analysis = sens[[l]])
  for (s in c("mimic", "eicu")) {
    r <- eff[eff$src == s & eff$label == l & eff$outcome == "dead" & eff$target == "ex", ]
    row <- c(row, if (nrow(r)) c(sprintf("%s/%s", big(r$events), big(r$n)), ci(r), pfmt(r$p)) else c("-", "-", "-"))
  }
  row
}))
colnames(s2) <- c("Analysis", "MIMIC deaths/n", "MIMIC OR (95% CI)", "MIMIC p", "eICU deaths/n", "eICU OR (95% CI)", "eICU p")
write.csv(s2, file.path(tdir, "tableS2_sensitivity.csv"), row.names = FALSE)

sgl <- list(c("anemia", "No anemia", "Anemia"), c("male", "Female", "Male"), c("age65", "Age < 65 years", "Age >= 65 years"),
            c("imv", "No invasive ventilation, ICU day 1", "Invasive ventilation, ICU day 1"), c("po60", "PaO2 60 - 79 mmHg", "PaO2 < 60 mmHg"),
            c("chronic_lung", "No chronic lung disease", "Chronic lung disease"))
s3 <- do.call(rbind, lapply(sgl, function(g) do.call(rbind, lapply(0:1, function(lev) {
  row <- c(Subgroup = g[lev + 2])
  for (s in c("mimic", "eicu")) {
    r <- eff[eff$src == s & eff$label == paste0("subgroup_", g[1], "_", lev) & eff$target == "ex", ]
    pi <- eff[eff$src == s & eff$label == "interaction" & eff$target == paste0("ex:", g[1]), ]
    row <- c(row, sprintf("%s/%s", big(r$events), big(r$n)), ci(r), if (lev == 0) pfmt(pi$p) else "")
  }
  row
}))))
colnames(s3) <- c("Subgroup", "MIMIC deaths/n", "MIMIC OR (95% CI)", "MIMIC p-interaction", "eICU deaths/n", "eICU OR (95% CI)", "eICU p-interaction")
write.csv(s3, file.path(tdir, "tableS3_subgroups.csv"), row.names = FALSE)

labs <- c(age = "Age", male = "Sex", cr = "Creatinine", hb = "Hemoglobin", wbc = "White blood cells", plt = "Platelets",
          imv = "Invasive ventilation, ICU day 1", vaso = "Vasopressor, ICU day 1", charlson = "Charlson comorbidity index",
          sofa = "SOFA score, ICU day 1", apache = "APACHE IVa score", ph = "pH", co = "PaCO2", lac = "Lactate",
          fio_wide = "FiO2 (-240 to +60 min)", spo2 = "SpO2 (within 15 min)", rdwsd = "RDW-SD")
s4 <- do.call(rbind, lapply(names(labs), function(v) {
  c(Variable = labs[[v]], sapply(c("mimic", "eicu"), function(s) {
    r <- miss[miss$src == s & miss$variable == v, ]; if (!nrow(r)) return("-")
    sprintf("%s/%s (%s%%)", big(r$missing), big(r$n), f2(100 * r$missing / r$n, 1))
  }))
}))
colnames(s4) <- c("Variable", "MIMIC-IV missing", "eICU-CRD missing")
write.csv(s4, file.path(tdir, "tableS4_missing.csv"), row.names = FALSE)

# ---- Supplementary: definitions, RDW-SD and 30-day mortality ------------------------------------
dv <- function(s, it) { r <- defs[defs$src == s & defs$item == it, ]; sprintf("%s/%s (%s%%)", big(r$n), big(r$total), f2(100 * r$n / r$total, 1)) }
s5 <- rbind(
  c("Invasive ventilation, ICU day 1 (original definition)", dv("mimic", "imv_old"), dv("eicu", "imv_old")),
  c("Invasive ventilation, ICU day 1 (revised definition)", dv("mimic", "imv_new"), dv("eicu", "imv_new")),
  c("Vasopressor, ICU day 1 (original definition)", dv("mimic", "vaso_old"), dv("eicu", "vaso_old")),
  c("Vasopressor, ICU day 1 (revised definition)", dv("mimic", "vaso_new"), dv("eicu", "vaso_new")),
  c("Patients at hospitals contributing infusion records", "-", dv("eicu", "site_inf_patients")),
  c("Patients with any coded diagnosis", "-", dv("eicu", "dx_any")))
colnames(s5) <- c("Item", "MIMIC-IV", "eICU-CRD")
write.csv(s5, file.path(tdir, "tableS5_definitions.csv"), row.names = FALSE)
g1 <- function(lab, out = "dead30", tg = "ex") { r <- get("mimic", lab, out, tg); c(sprintf("%s/%s", big(r$events), big(r$n)), ci(r), pfmt(r$p)) }
s6 <- rbind(
  c("RDW-CV per 2 percentage points, in-hospital death (RDW-SD subset)", g1("rdwsd_subset_cv", "dead")),
  c("RDW-SD per 5 fL, in-hospital death", g1("rdwsd", "dead", "ex_sd")),
  c("RDW-SD per 5 fL, in-hospital death, plus MCV", g1("rdwsd_plus_mcv", "dead", "ex_sd")),
  c("30-day death, OR per 2 percentage points, unadjusted", g1("crude")),
  c("30-day death, OR, primary adjusted model", g1("adjusted")),
  c("30-day death, OR, extended model", g1("extended")),
  c("30-day death, OR, RDW >= 16% vs. < 14%, primary model", g1("bands", "dead30", "bandhigh")),
  c("30-day death, risk difference 16% vs. 14%, percentage points", g1("adjusted", "dead30", "16_vs_14")),
  c("30-day death, HR per 2 percentage points, primary model (Cox)", g1("cox30")),
  c("30-day death, HR per 2 percentage points, extended model (Cox)", g1("cox30_extended")))
colnames(s6) <- c("Analysis", "Deaths/n", "Estimate (95% CI)", "p")
write.csv(s6, file.path(tdir, "tableS6_rdwsd_30day.csv"), row.names = FALSE)
nm <- c(mimic = "MIMIC-IV", eicu = "eICU-CRD")
s7 <- do.call(rbind, lapply(seq_len(nrow(cv)), function(i) { r <- cv[i, ]
  c(paste(nm[r$development], "to", nm[r$validation]), sprintf("%s/%s", big(r$events), big(r$n)),
    sprintf("%s (%s - %s)", f2(r$auc_without, 3), f2(r$auc_without_lo, 3), f2(r$auc_without_hi, 3)),
    sprintf("%s (%s - %s)", f2(r$auc_with, 3), f2(r$auc_with_lo, 3), f2(r$auc_with_hi, 3)),
    sprintf("%s (%s - %s)", f2(r$diff, 3), f2(r$diff_lo, 3), f2(r$diff_hi, 3)), pfmt(r$p),
    sprintf("%s / %s", f2(r$int_without), f2(r$int_with)), sprintf("%s / %s", f2(r$slope_without), f2(r$slope_with)),
    sprintf("%s / %s", f2(r$brier_without, 3), f2(r$brier_with, 3))) }))
colnames(s7) <- c("Development to validation", "Deaths/n", "AUC without RDW", "AUC with RDW", "Difference", "p",
                  "Calibration intercept (without / with)", "Calibration slope (without / with)", "Brier score (without / with)")
write.csv(s7, file.path(tdir, "tableS7_crossvalidation.csv"), row.names = FALSE)
um <- read.csv(file.path(res, "unit_mix.csv"))
s8 <- do.call(rbind, lapply(c("mimic", "eicu"), function(s) {
  u <- um[um$src == s & um$n >= 100, ]
  rbind(cbind(nm[s], u$unit, big(u$n), sprintf("%s (%s)", big(u$low), f2(100 * u$low / u$n, 1))),
        c(nm[s], "All first arterial gases", big(sum(um$n[um$src == s])),
          sprintf("%s (%s)", big(sum(um$low[um$src == s])), f2(100 * sum(um$low[um$src == s]) / sum(um$n[um$src == s]), 1))))
}))
colnames(s8) <- c("Database", "ICU type", "First arterial gases, n", "PaO2 < 80 mmHg, n (%)")
write.csv(s8, file.path(tdir, "tableS8_unit_mix.csv"), row.names = FALSE)
message("Tables written")
