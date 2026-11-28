# Statistical analysis of red cell distribution width (RDW) and in-hospital mortality.
# Usage: Rscript R/03_analysis.R PRIVATE_DIR RESULTS_DIR

suppressPackageStartupMessages({
  library(sandwich)
  library(splines)
  library(mice)
  library(survival)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: Rscript R/03_analysis.R PRIVATE_DIR RESULTS_DIR")
private <- args[1]; out <- args[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here, "00_charlson.R"))
set.seed(20261128)

srcs <- c("mimic", "eicu")
base <- c("age", "male", "cr", "hb", "po")
ext_terms <- function(src) c(base, "wbc", "plt", "imv", "vaso", if (src == "mimic") c("charlson", "sofa") else "apache")
dx_terms <- c("chronic_lung", "pneumonia", "arf", "hf", "sepsis")

read_cohort <- function(src, window) {
  a <- as.data.frame(readRDS(file.path(private, paste0(src, "_", window, ".rds"))))
  stopifnot(!anyDuplicated(a$sid))
  a <- a[order(a$sid), ]
  a$male <- match(a$sex, c("F", "M")) - 1
  a$ex <- a$rdw / 2
  a$band <- cut(a$rdw, c(-Inf, 14, 16, Inf), right = FALSE, labels = c("low", "mid", "high"))
  a$anemia <- as.integer(a$hb < ifelse(a$male == 1, 13, 12))
  add <- readRDS(file.path(private, paste0(src, "_additional.rds")))
  if (src == "mimic") {
    dxr <- readRDS(file.path(private, "mimic_dx.rds"))
    ch <- charlson_index(dxr); dg <- diagnosis_groups(dxr)
    a <- merge(a, ch, by = "sid", all.x = TRUE, sort = TRUE)
    a$charlson[is.na(a$charlson)] <- 0
    a <- merge(a, dg, by = "sid", all.x = TRUE, sort = TRUE)
    for (k in c("copd", dx_terms)) a[[k]][is.na(a[[k]])] <- 0
    a$imv_old <- a$imv; a$vaso_old <- a$vaso
    a <- merge(a, add, by = "sid", all.x = TRUE, sort = TRUE)
    a$imv <- a$imv2; a$vaso <- a$vaso2; a$icudead <- a$icudead6
  } else {
    a$imv_old <- a$imv; a$vaso_old <- a$vaso
    a <- merge(a, add, by = "sid", all.x = TRUE, sort = TRUE)
    a$vaso <- a$vaso2
  }
  a$acuity <- if (src == "mimic") a$sofa else a$apache
  a$discordant <- as.integer(!is.na(a$spo2) & ((a$po < 50 & a$spo2 >= 95) | (a$po < 40 & a$spo2 >= 90)))
  a
}
eligible <- function(a) subset(a, po < 80 & mcv >= 80 & mcv <= 100 & complete.cases(ex, dead, age, male, cr, hb, po))

effects <- list()
add_row <- function(...) effects[[length(effects) + 1]] <<- data.frame(...)

robust_vcov <- function(m, d, src) {
  n <- nrow(d); k <- length(coef(m)); G <- length(unique(d$site))
  if (src == "eicu") list(v = sandwich::vcovCL(m, cluster = d$site, type = "HC1"), df = G - 1, G = G)
  else list(v = sandwich::vcovHC(m, type = "HC0") * n / (n - k), df = Inf, G = G)
}

model <- function(d, src, label, outcome = "dead", terms = c("ex", base), target = "ex", measure = "OR") {
  f <- reformulate(terms, outcome)
  d <- d[complete.cases(d[, all.vars(f), drop = FALSE]), ]
  m <- glm(f, d, family = binomial(), control = glm.control(epsilon = 1e-12, maxit = 60))
  stopifnot(m$converged, length(unique(d[[outcome]])) == 2)
  rv <- robust_vcov(m, d, src)
  ci <- qt(0.975, rv$df)
  for (j in target) {
    b <- coef(m)[j]; se <- sqrt(rv$v[j, j])
    add_row(src = src, label = label, outcome = outcome, target = j, measure = measure, n = nrow(d),
            events = sum(d[[outcome]]), sites = rv$G, est = exp(b), lo = exp(b - ci * se), hi = exp(b + ci * se),
            p = 2 * pt(-abs(b / se), rv$df))
  }
  list(m = m, v = rv$v, df = rv$df, d = d)
}

std_rd <- function(fit, src, label, outcome, lo_val = 14, hi_val = 16) {
  set_ex <- function(value) {
    b <- fit$d; b$ex <- value / 2
    X <- model.matrix(delete.response(terms(fit$m)), b)
    pr <- as.vector(plogis(X %*% coef(fit$m)))
    list(p = mean(pr), g = colMeans(X * (pr * (1 - pr))))
  }
  l <- set_ex(lo_val); h <- set_ex(hi_val); rd <- h$p - l$p
  g <- h$g - l$g; se <- sqrt(drop(t(g) %*% fit$v %*% g)); ci <- qt(0.975, fit$df)
  add_row(src = src, label = label, outcome = outcome, target = "16_vs_14", measure = "RD_pp", n = nrow(fit$d),
          events = sum(fit$d[[outcome]]), sites = length(unique(fit$d$site)), est = 100 * rd,
          lo = 100 * (rd - ci * se), hi = 100 * (rd + ci * se), p = 2 * pt(-abs(rd / se), fit$df))
  c(low = l$p, high = h$p)
}

pool_fit <- function(imp, src, label, terms, outcome = "dead") {
  M <- imp$m; q <- numeric(M); u <- numeric(M)
  for (i in seq_len(M)) {
    d <- complete(imp, i)
    for (k in intersect(c("male", "imv"), names(d))) d[[k]] <- as.integer(as.character(d[[k]]))
    m <- glm(reformulate(terms, outcome), d, family = binomial())
    rv <- robust_vcov(m, d, src)
    q[i] <- coef(m)["ex"]; u[i] <- rv$v["ex", "ex"]; n <- nrow(d); ev <- sum(d[[outcome]]); G <- rv$G; dfc <- rv$df
  }
  qbar <- mean(q); ubar <- mean(u); b <- var(q); tt <- ubar + (1 + 1 / M) * b
  r <- (1 + 1 / M) * b / ubar; df <- min((M - 1) * (1 + 1 / r)^2, dfc)
  se <- sqrt(tt); ci <- qt(0.975, df)
  add_row(src = src, label = label, outcome = outcome, target = "ex", measure = "OR", n = n, events = ev, sites = G,
          est = exp(qbar), lo = exp(qbar - ci * se), hi = exp(qbar + ci * se), p = 2 * pt(-abs(qbar / se), df))
}

auc_parts <- function(y, p) {
  x <- p[y == 1]; z <- p[y == 0]
  psi <- outer(x, z, function(a, b) (a > b) + 0.5 * (a == b))
  list(auc = mean(psi), v10 = rowMeans(psi), v01 = colMeans(psi))
}
delong <- function(y, p1, p2) {
  a <- auc_parts(y, p1); b <- auc_parts(y, p2)
  m <- sum(y == 1); n <- sum(y == 0)
  S <- cov(cbind(a$v10, b$v10)) / m + cov(cbind(a$v01, b$v01)) / n
  se_a <- sqrt(S[1, 1]); se_b <- sqrt(S[2, 2])
  diff <- b$auc - a$auc; se_d <- sqrt(S[1, 1] + S[2, 2] - 2 * S[1, 2])
  data.frame(auc_without = a$auc, auc_without_lo = a$auc - 1.96 * se_a, auc_without_hi = a$auc + 1.96 * se_a,
             auc_with = b$auc, auc_with_lo = b$auc - 1.96 * se_b, auc_with_hi = b$auc + 1.96 * se_b,
             diff = diff, diff_lo = diff - 1.96 * se_d, diff_hi = diff + 1.96 * se_d, p = 2 * pnorm(-abs(diff / se_d)))
}
calib <- function(y, p) {
  lp <- qlogis(pmin(pmax(p, 1e-8), 1 - 1e-8))
  ci <- confint.default(glm(y ~ offset(lp), family = binomial()))
  ic <- coef(glm(y ~ offset(lp), family = binomial()))
  sl <- glm(y ~ lp, family = binomial()); sci <- confint.default(sl)["lp", ]
  c(int = unname(ic), int_lo = ci[1], int_hi = ci[2], slope = unname(coef(sl)["lp"]), slope_lo = sci[1], slope_hi = sci[2],
    brier = mean((y - p)^2), obs = mean(y), pred = mean(p))
}
evalue <- function(or, lo) {
  e <- function(r) if (r <= 1) 1 else r + sqrt(r * (r - 1))
  c(point = e(sqrt(or)), ci = e(sqrt(lo)))
}

main <- list(); full <- list()
for (src in srcs) { full[[src]] <- read_cohort(src, "primary"); main[[src]] <- eligible(full[[src]]) }

counts <- list(); desc <- list(); rates <- list(); curves <- list(); stdrisk <- list()
miss <- list(); disc <- list(); ev <- list(); defs <- list(); km <- list()
desc_vars <- c("age", "male", "rdw", "mcv", "hb", "anemia", "po", "co", "ph", "lac", "fio_wide", "spo2", "cr", "wbc", "plt",
               "imv", "vaso", "charlson", "sofa", "apache", "copd", "chronic_lung", "pneumonia", "arf", "hf", "sepsis")

for (src in srcs) {
  a <- full[[src]]; d <- main[[src]]; s <- subset(a, po < 80)
  cn <- readRDS(file.path(private, paste0(src, "_counts.rds")))
  pre <- subset(s, mcv >= 80 & mcv <= 100 & !is.na(rdw))
  stages <- c(adults = cn$adults, index_gas = nrow(a), low_po = nrow(s), mcv_measured = sum(!is.na(s$mcv)),
              normal_mcv = sum(s$mcv >= 80 & s$mcv <= 100, na.rm = TRUE), rdw_known = nrow(pre),
              complete = nrow(d), icu_known = sum(!is.na(d$icudead)))
  counts[[src]] <- data.frame(src, stage = names(stages), n = as.integer(stages))
  pre_o <- subset(pre, !is.na(dead))
  for (z in c("age", "male", "cr", "hb", "wbc", "plt", "imv", "vaso", if (src == "mimic") c("charlson", "sofa") else "apache",
              "ph", "co", "lac", "fio_wide", "spo2", if (src == "mimic") "rdwsd")) {
    miss[[length(miss) + 1]] <- data.frame(src, variable = z, n = nrow(pre_o), missing = sum(is.na(pre_o[[z]])))
  }
  # Definition change log.
  defs[[src]] <- data.frame(src, item = c("imv_old", "imv_new", "vaso_old", "vaso_new", if (src == "eicu") c("site_inf_patients", "dx_any")),
                            n = c(sum(d$imv_old, na.rm = TRUE), sum(d$imv, na.rm = TRUE), sum(d$vaso_old, na.rm = TRUE), sum(d$vaso, na.rm = TRUE),
                                  if (src == "eicu") c(sum(d$site_inf), sum(d$dx_any))), total = nrow(d))

  for (group in c("all", levels(d$band))) {
    b <- if (group == "all") d else subset(d, band == group)
    for (z in intersect(desc_vars, names(b))) {
      x <- b[[z]]; if (all(is.na(x))) next
      qs <- quantile(x, c(0.25, 0.5, 0.75), na.rm = TRUE, names = FALSE)
      desc[[length(desc) + 1]] <- data.frame(src, group, z, n = nrow(b), available = sum(!is.na(x)),
                                             median = qs[2], q1 = qs[1], q3 = qs[3], mean = mean(x, na.rm = TRUE),
                                             count = if (all(x %in% c(0, 1, NA))) sum(x, na.rm = TRUE) else NA)
    }
    for (y in c("dead", "icudead", if (src == "mimic") "dead30")) {
      x <- na.omit(b[[y]])
      rates[[length(rates) + 1]] <- data.frame(src, group, outcome = y, n = length(x), events = sum(x), risk = mean(x))
    }
  }
  for (z in c(intersect(desc_vars, names(d)), "dead", "icudead", if (src == "mimic") "dead30")) {
    x <- d[[z]]; if (all(is.na(x))) next
    p <- if (all(x %in% c(0, 1, NA))) suppressWarnings(chisq.test(table(x, d$band))$p.value) else kruskal.test(x ~ d$band)$p.value
    desc[[length(desc) + 1]] <- data.frame(src, group = "p", z, n = nrow(d), available = sum(!is.na(x)),
                                           median = p, q1 = NA, q3 = NA, mean = NA, count = NA)
  }

  ext <- ext_terms(src)
  for (y in c("dead", "icudead", if (src == "mimic") "dead30")) {
    yd <- subset(d, !is.na(d[[y]]))
    model(yd, src, "crude", y, terms = "ex")
    model(yd, src, "age_sex", y, terms = c("ex", "age", "male"))
    f <- model(yd, src, "adjusted", y)
    r <- std_rd(f, src, "adjusted", y)
    stdrisk[[length(stdrisk) + 1]] <- data.frame(src, outcome = y, rdw14 = r[["low"]], rdw16 = r[["high"]])
    fe <- model(yd, src, "extended", y, terms = c("ex", ext))
    std_rd(fe, src, "extended", y)
    model(yd, src, "bands", y, c("band", base), c("bandmid", "bandhigh"))
    model(yd, src, "bands_extended", y, c("band", ext), c("bandmid", "bandhigh"))
    model(yd, src, "crude_bands", y, "band", c("bandmid", "bandhigh"))
  }
  # Extended model with the original severity definitions and without the acute severity score.
  old <- c(base, "wbc", "plt", "imv_old", "vaso_old", if (src == "mimic") "charlson" else "apache")
  model(d, src, "extended_old_definitions", terms = c("ex", old))
  if (src == "mimic") model(d, src, "extended_without_sofa", terms = c("ex", setdiff(ext, "sofa")))

  sev <- subset(d, complete.cases(lac, ph, co))
  model(sev, src, "severity_base"); model(sev, src, "severity_full", terms = c("ex", base, "ph", "co", "lac"))
  model(eligible(read_cohort(src, "tight")), src, "tight")
  model(subset(d, rdw_dt <= 0 & rdw_dt == mcv_dt & rdw_dt == hb_dt), src, "prior_cbc")
  model(subset(d, po < 60), src, "po60")
  model(d, src, "flexible", terms = c("ex", "male", "ns(age, df = 3)", "ns(cr, df = 3)", "ns(hb, df = 3)", "ns(po, df = 3)"))
  model(d, src, "plus_mcv", terms = c("ex", base, "mcv"))
  model(subset(d, !is.na(fio_wide) & po / fio_wide <= 300), src, "oxygen", terms = c("ex", base, "fio_wide"))
  model(subset(d, !(rdw < 11.5 | rdw > 25)), src, "trimmed")
  model(subset(d, discordant == 0), src, "no_discordant")
  model(d, src, "plus_diagnoses", terms = c("ex", base, dx_terms))
  model(d, src, "extended_plus_diagnoses", terms = c("ex", ext, dx_terms))
  if (src == "eicu") {
    u <- readRDS(file.path(private, "eicu_unit.rds")); u$sid <- as.character(u$sid)
    vd <- merge(d, u, by = "sid")
    model(subset(vd, verified_unit == 1), src, "unit_check")
    keep <- tapply(d$dead, d$site, function(y) length(unique(y)) == 2)
    model(subset(d, site %in% names(keep)[keep]), src, "site_FE", terms = c("ex", base, "factor(site)"))
    model(subset(d, site_inf == 1), src, "extended_infusion_sites", terms = c("ex", ext))
    model(subset(d, dx_any == 1), src, "plus_diagnoses_coded", terms = c("ex", base, dx_terms))
  } else {
    rb <- readRDS(file.path(private, "mimic_rbc.rds")); rb$sid <- as.character(rb$sid)
    dr <- merge(d, rb, by = "sid"); stopifnot(nrow(dr) == nrow(d))
    model(subset(dr, rbc == 0), src, "rbc")
    # RDW-SD (per 5 fL) in patients with both measures, and RDW-CV in the same patients.
    sd <- subset(d, !is.na(rdwsd)); sd$ex_sd <- sd$rdwsd / 5
    model(sd, src, "rdwsd_subset_cv")
    model(sd, src, "rdwsd", terms = c("ex_sd", base), target = "ex_sd", measure = "OR_per5fL")
    model(sd, src, "rdwsd_plus_mcv", terms = c("ex_sd", base, "mcv"), target = "ex_sd", measure = "OR_per5fL")
    # 30-day mortality: Cox model with robust variance and Kaplan-Meier estimates by RDW group.
    cx <- coxph(Surv(time30, dead30) ~ ex + age + male + cr + hb + po, data = d, robust = TRUE)
    b <- coef(cx)["ex"]; se <- sqrt(vcov(cx)["ex", "ex"])
    add_row(src = src, label = "cox30", outcome = "dead30", target = "ex", measure = "HR", n = nrow(d), events = sum(d$dead30),
            sites = 1, est = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = 2 * pnorm(-abs(b / se)))
    de <- d[complete.cases(d[, ext]), ]
    cx2 <- coxph(reformulate(c("ex", ext), "Surv(time30, dead30)"), data = de, robust = TRUE)
    b <- coef(cx2)["ex"]; se <- sqrt(vcov(cx2)["ex", "ex"])
    add_row(src = src, label = "cox30_extended", outcome = "dead30", target = "ex", measure = "HR", n = nrow(de), events = sum(de$dead30),
            sites = 1, est = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = 2 * pnorm(-abs(b / se)))
    zph <- cox.zph(cx)
    add_row(src = src, label = "cox30_ph_test", outcome = "dead30", target = "ex", measure = "p_PH", n = nrow(d), events = sum(d$dead30),
            sites = 1, est = NA, lo = NA, hi = NA, p = zph$table["ex", "p"])
    sf <- survfit(Surv(time30, dead30) ~ band, data = d)
    km[[1]] <- data.frame(time = sf$time, surv = sf$surv, lower = sf$lower, upper = sf$upper, n.risk = sf$n.risk,
                          band = rep(sub("band=", "", names(sf$strata)), sf$strata))
    lr <- survdiff(Surv(time30, dead30) ~ band, data = d)
    add_row(src = src, label = "logrank30", outcome = "dead30", target = "band", measure = "chisq", n = nrow(d), events = sum(d$dead30),
            sites = 1, est = lr$chisq, lo = NA, hi = NA, p = pchisq(lr$chisq, length(lr$n) - 1, lower.tail = FALSE))
  }

  mi <- pre_o[, c("dead", "ex", "age", "male", "cr", "hb", "po", "wbc", "plt", "imv", "vaso",
                  if (src == "mimic") c("charlson", "sofa") else "apache", "site")]
  mi$male <- factor(mi$male); mi$imv <- factor(mi$imv)
  meth <- make.method(mi); meth[c("site", "dead", "ex")] <- ""
  pred <- make.predictorMatrix(mi); pred[, "site"] <- 0
  imp <- mice(mi, m = 20, maxit = 10, method = meth, predictorMatrix = pred, printFlag = FALSE, seed = 20261128)
  pool_fit(imp, src, "mi_adjusted", c("ex", base))
  pool_fit(imp, src, "mi_extended", c("ex", ext))

  d$age65 <- as.integer(d$age >= 65); d$po60 <- as.integer(d$po < 60)
  for (g in c("anemia", "male", "age65", "imv", "po60", "chronic_lung")) {
    dd <- subset(d, !is.na(d[[g]]))
    model(dd, src, "interaction", terms = c(paste0("ex*", g), setdiff(base, g)), target = paste0("ex:", g), measure = "ratio_OR")
    for (lev in 0:1) {
      sd <- subset(dd, dd[[g]] == lev)
      if (length(unique(sd$dead)) < 2) next
      model(sd, src, paste0("subgroup_", g, "_", lev), terms = setdiff(c("ex", base), g))
    }
  }
  dn <- subset(d, discordant == 0); dn$po60 <- as.integer(dn$po < 60)
  model(dn, src, "interaction_no_discordant", terms = c("ex*po60", base), target = "ex:po60", measure = "ratio_OR")

  d$h14 <- pmax(d$rdw - 14, 0); d$h16 <- pmax(d$rdw - 16, 0)
  f <- model(d, src, "shape", terms = c("rdw", "h14", "h16", base), target = character())
  for (test in c("global", "nonlinear")) {
    keys <- if (test == "global") c("rdw", "h14", "h16") else c("h14", "h16")
    b <- coef(f$m)[keys]; v <- f$v[keys, keys, drop = FALSE]
    z <- drop(t(b) %*% solve(v, b)) / length(b)
    add_row(src = src, label = "shape", outcome = "dead", target = test, measure = "Wald", n = nrow(f$d),
            events = sum(f$d$dead), sites = length(unique(f$d$site)), est = NA, lo = NA, hi = NA,
            p = pf(z, length(b), f$df, lower.tail = FALSE))
  }
  for (x in seq(max(12, quantile(d$rdw, 0.025)), min(22, quantile(d$rdw, 0.975)), by = 0.1)) {
    b <- f$d; b$rdw <- x; b$h14 <- max(x - 14, 0); b$h16 <- max(x - 16, 0)
    X <- model.matrix(delete.response(terms(f$m)), b); pr <- as.vector(plogis(X %*% coef(f$m)))
    g <- colMeans(X * (pr * (1 - pr))); se <- sqrt(drop(t(g) %*% f$v %*% g))
    curves[[length(curves) + 1]] <- data.frame(src, rdw = x, risk = mean(pr),
                                               lo = max(0, mean(pr) - qt(0.975, f$df) * se), hi = min(1, mean(pr) + qt(0.975, f$df) * se))
  }

  m0 <- glm(reformulate(base, "dead"), d, family = binomial())
  m1 <- glm(reformulate(c("ex", base), "dead"), d, family = binomial())
  disc[[length(disc) + 1]] <- data.frame(src, model = "adjusted", delong(d$dead, fitted(m0), fitted(m1)))
  de <- d[complete.cases(d[, ext]), ]
  m0 <- glm(reformulate(ext, "dead"), de, family = binomial())
  m1 <- glm(reformulate(c("ex", ext), "dead"), de, family = binomial())
  disc[[length(disc) + 1]] <- data.frame(src, model = "extended", delong(de$dead, fitted(m0), fitted(m1)))
}

# Cross-database validation of the primary covariate models (same covariates in both databases).
cross <- list()
for (dev in srcs) {
  val <- setdiff(srcs, dev); D <- main[[dev]]; V <- main[[val]]
  m0 <- glm(reformulate(base, "dead"), D, family = binomial()); m1 <- glm(reformulate(c("ex", base), "dead"), D, family = binomial())
  p0 <- predict(m0, V, type = "response"); p1 <- predict(m1, V, type = "response")
  dl <- delong(V$dead, p0, p1); c0 <- calib(V$dead, p0); c1 <- calib(V$dead, p1)
  cross[[length(cross) + 1]] <- data.frame(development = dev, validation = val, n = nrow(V), events = sum(V$dead), dl,
                                           t(setNames(c0, paste0(names(c0), "_without"))), t(setNames(c1, paste0(names(c1), "_with"))))
}

eff <- do.call(rbind, effects)
for (src in srcs) {
  for (lab in c("adjusted", "extended")) {
    r <- eff[eff$src == src & eff$label == lab & eff$outcome == "dead" & eff$target == "ex", ]
    e <- evalue(r$est, r$lo)
    ev[[length(ev) + 1]] <- data.frame(src, label = lab, target = "per2", evalue_point = e[["point"]], evalue_ci = e[["ci"]])
  }
  r <- eff[eff$src == src & eff$label == "bands" & eff$outcome == "dead" & eff$target == "bandhigh", ]
  e <- evalue(r$est, r$lo)
  ev[[length(ev) + 1]] <- data.frame(src, label = "bands", target = "high_vs_low", evalue_point = e[["point"]], evalue_ci = e[["ci"]])
}

save <- function(x, name) write.csv(do.call(rbind, x), file.path(out, paste0(name, ".csv")), row.names = FALSE)
write.csv(eff, file.path(out, "effects.csv"), row.names = FALSE)
save(counts, "flow"); save(desc, "baseline"); save(rates, "risk"); save(curves, "curve"); save(stdrisk, "standardized_risk")
save(miss, "missing"); save(disc, "discrimination"); save(ev, "evalue"); save(defs, "definitions"); save(cross, "cross_validation")
save(km, "km30")
um <- do.call(rbind, lapply(srcs, function(s) cbind(src = s, read.csv(file.path(private, paste0(s, "_unit_mix.csv"))))))
write.csv(um, file.path(out, "unit_mix.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
message("Analysis finished")
