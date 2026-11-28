# Figures from aggregate results. Usage: Rscript R/03_figures.R RESULTS_DIR FIGURE_DIR
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
args <- commandArgs(trailingOnly = TRUE)
res <- args[1]; figdir <- args[2]
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
eff <- read.csv(file.path(res, "effects.csv"))
flow <- read.csv(file.path(res, "flow.csv"))
curve <- read.csv(file.path(res, "curve.csv"))
risk <- read.csv(file.path(res, "risk.csv"))
db_name <- c(mimic = "MIMIC-IV", eicu = "eICU-CRD")
fmt <- function(x) formatC(x, format = "d", big.mark = ",")
font <- "Helvetica"
save_fig <- function(p, name, w, h) {
  ggsave(file.path(figdir, paste0(name, ".jpg")), p, width = w, height = h, units = "in", dpi = 600, device = grDevices::jpeg, type = "cairo", quality = 95, bg = "white")
  ggsave(file.path(figdir, paste0(name, ".tiff")), p, width = w, height = h, units = "in", dpi = 600, device = ragg::agg_tiff, compression = "lzw", bg = "white")
  ggsave(file.path(figdir, paste0(name, ".pdf")), p, width = w, height = h, units = "in", device = cairo_pdf, bg = "white")
}

# ---- Figure 1: participant flow (counts for both databases in each box) -----------------------
nm <- lapply(c(mimic = "mimic", eicu = "eicu"), function(src) setNames(flow$n[flow$src == src], flow$stage[flow$src == src]))
rk <- function(src, g) risk$n[risk$src == src & risk$outcome == "dead" & risk$group == g]
both <- function(a, b) sprintf("MIMIC-IV: %s; eICU-CRD: %s", a, b)
dif <- function(st1, st2) both(fmt(nm$mimic[[st1]] - nm$mimic[[st2]]), fmt(nm$eicu[[st1]] - nm$eicu[[st2]]))
main <- data.frame(
  y = c(11, 8.6, 6.2, 3.8, 1.2),
  h = c(0.5, 0.5, 0.5, 0.5, 0.85),
  label = c(paste0("Adults, first ICU stay per patient\n", both(fmt(nm$mimic[["adults"]]), fmt(nm$eicu[["adults"]]))),
            paste0("First arterial blood gas within 24 h of ICU admission\n", both(fmt(nm$mimic[["index_gas"]]), fmt(nm$eicu[["index_gas"]]))),
            paste0("PaO\u2082 < 80 mmHg\n", both(fmt(nm$mimic[["low_po"]]), fmt(nm$eicu[["low_po"]]))),
            paste0("MCV 80\u2013100 fL with valid RDW-CV\n", both(fmt(nm$mimic[["rdw_known"]]), fmt(nm$eicu[["rdw_known"]]))),
            paste0("Analyzed cohorts\n", both(fmt(nm$mimic[["complete"]]), fmt(nm$eicu[["complete"]])),
                   "\nRDW < 14%: ", fmt(rk("mimic", "low")), "; ", fmt(rk("eicu", "low")),
                   "\nRDW 14 to < 16%: ", fmt(rk("mimic", "mid")), "; ", fmt(rk("eicu", "mid")),
                   "\nRDW \u2265 16%: ", fmt(rk("mimic", "high")), "; ", fmt(rk("eicu", "high")))))
excl <- data.frame(
  y = c(9.8, 7.4, 5.0, 2.5),
  h = c(0.42, 0.42, 0.85, 0.42),
  label = c(paste0("No eligible arterial blood gas\n", dif("adults", "index_gas")),
            paste0("PaO\u2082 \u2265 80 mmHg\n", dif("index_gas", "low_po")),
            paste0("No MCV within 120 min\n", dif("low_po", "mcv_measured"),
                   "\nMCV outside 80\u2013100 fL\n", dif("mcv_measured", "normal_mcv"),
                   "\nNo valid RDW-CV\n", dif("normal_mcv", "rdw_known")),
            paste0("Missing outcome or covariate\n", dif("rdw_known", "complete"))))
bw <- 2.35; ex <- 4.55; ew <- 1.95; gap <- 0.14
f1 <- ggplot() +
  geom_rect(data = main, aes(xmin = -bw, xmax = bw, ymin = y - h, ymax = y + h), fill = "white", colour = "black", linewidth = 0.4) +
  geom_text(data = main, aes(x = 0, y = y, label = label), size = 3.1, family = font, lineheight = 0.95) +
  geom_rect(data = excl, aes(xmin = ex - ew, xmax = ex + ew, ymin = y - h, ymax = y + h), fill = "white", colour = "black", linewidth = 0.4) +
  geom_text(data = excl, aes(x = ex, y = y, label = label), size = 2.8, family = font, lineheight = 0.95) +
  geom_segment(data = data.frame(y0 = main$y[-5] - main$h[-5], y1 = main$y[-1] + main$h[-1] + gap),
               aes(x = 0, xend = 0, y = y0, yend = y1), arrow = arrow(length = unit(0.07, "in"), type = "closed"), linewidth = 0.4) +
  geom_segment(data = excl, aes(x = 0, xend = ex - ew - gap, y = y, yend = y),
               arrow = arrow(length = unit(0.07, "in"), type = "closed"), linewidth = 0.4) +
  coord_cartesian(xlim = c(-2.45, 6.6), ylim = c(0.2, 11.6), expand = FALSE) +
  theme_void(base_family = font)
save_fig(f1, "Figure1", 7.2, 7.6)

# ---- Figure 2: standardized risk across RDW ---------------------------------------------------
curve_panel <- function(src) {
  cu <- curve[curve$src == src, ]
  w <- eff[eff$src == src & eff$label == "shape", ]
  lab <- sprintf("Overall p %s\nNonlinearity p = %.2f",
                 ifelse(w$p[w$target == "global"] < 0.001, "< 0.001", sprintf("= %.3f", w$p[w$target == "global"])),
                 w$p[w$target == "nonlinear"])
  ggplot(cu, aes(rdw, 100 * risk)) +
    geom_ribbon(aes(ymin = 100 * lo, ymax = 100 * hi), fill = "grey80") +
    geom_line(linewidth = 0.6) +
    geom_vline(xintercept = c(14, 16), linetype = "dashed", linewidth = 0.3, colour = "grey40") +
    annotate("text", x = max(cu$rdw), y = 4, label = lab, hjust = 1, vjust = 0, size = 3.0, family = font, lineheight = 0.95) +
    scale_y_continuous(limits = c(0, 65), breaks = seq(0, 60, 10)) +
    scale_x_continuous(breaks = seq(12, 22, 2)) +
    labs(x = "Red cell distribution width, %", y = "Standardized in-hospital mortality, %", title = db_name[[src]]) +
    theme_classic(base_size = 10, base_family = font) +
    theme(plot.title = element_text(size = 10, face = "bold", hjust = 0.5))
}
f2 <- (curve_panel("mimic") | curve_panel("eicu")) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 12))
save_fig(f2, "Figure2", 7.2, 3.6)

# ---- Figure 3: model hierarchy and sensitivity analyses --------------------------------------
rows <- list(
  c("crude", "dead", "Unadjusted"), c("age_sex", "dead", "Age and sex"), c("adjusted", "dead", "Primary adjusted model"),
  c("extended", "dead", "Extended model (organ support, acuity)"), c("mi_extended", "dead", "Extended model, multiple imputation"),
  c("severity_full", "dead", "Plus pH, PaCO\u2082 and lactate"), c("plus_diagnoses", "dead", "Plus diagnosis groups"),
  c("tight", "dead", "Laboratory pairing within 60 min"), c("prior_cbc", "dead", "Same CBC drawn at or before gas"),
  c("no_discordant", "dead", "PaO\u2082/SpO\u2082-discordant gases excluded"), c("po60", "dead", "PaO\u2082 < 60 mmHg only"),
  c("flexible", "dead", "Spline adjustment for continuous covariates"), c("plus_mcv", "dead", "Additional MCV adjustment"),
  c("oxygen", "dead", "FiO\u2082 recorded, PaO\u2082/FiO\u2082 \u2264 300"), c("trimmed", "dead", "RDW 11.5\u201325% only"),
  c("rbc", "dead", "No ICU red cell transfusion before RDW"), c("unit_check", "dead", "RDW unit verified at source"),
  c("site_FE", "dead", "Hospital fixed effects"), c("adjusted", "dead30", "30-day mortality"))
labs3 <- vapply(rows, `[`, "", 3)
s <- do.call(rbind, lapply(rows, function(r) {
  x <- eff[eff$label == r[1] & eff$outcome == r[2] & eff$target == "ex", ]
  if (nrow(x)) cbind(x, row = r[3]) else NULL
}))
s$row <- factor(s$row, levels = rev(labs3))
s$db <- factor(db_name[s$src], levels = db_name)
s$txt <- sprintf("%.2f (%.2f\u2013%.2f)", s$est, s$lo, s$hi)
f3 <- ggplot(s, aes(est, row)) +
  geom_vline(xintercept = 1, linewidth = 0.3) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.25, linewidth = 0.4, orientation = "y") +
  geom_point(shape = 15, size = 1.8) +
  geom_text(aes(x = 3.3, label = txt), hjust = 1, size = 2.7, family = font) +
  scale_x_log10(limits = c(0.9, 3.3), breaks = c(1, 1.25, 1.5, 2)) +
  scale_y_discrete(drop = FALSE) +
  facet_wrap(~db) +
  labs(x = "Odds ratio per 2-percentage-point higher RDW (log scale)", y = NULL) +
  theme_classic(base_size = 10, base_family = font) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 10),
        axis.text.y = element_text(colour = "black"))
save_fig(f3, "Figure3", 7.5, 6.0)

# ---- Figure 4: subgroups -----------------------------------------------------------------------
sg <- list(c("anemia", "Anemia status", "No anemia", "Anemia"), c("male", "Sex", "Female", "Male"),
           c("age65", "Age", "< 65 years", "\u2265 65 years"),
           c("imv", "Invasive ventilation, ICU day 1", "No", "Yes"),
           c("po60", "PaO\u2082 at index gas", "60\u201379 mmHg", "< 60 mmHg"),
           c("chronic_lung", "Chronic lung disease", "Absent", "Present"))
lev_order <- unlist(lapply(sg, function(g) c(g[2], paste0("   ", g[3]), paste0("   ", g[4]))))
sgr <- do.call(rbind, lapply(sg, function(g) do.call(rbind, lapply(0:1, function(lev) {
  r <- eff[eff$label == paste0("subgroup_", g[1], "_", lev) & eff$target == "ex", ]
  cbind(r, row = paste0("   ", g[lev + 3]))
}))))
hdr <- do.call(rbind, lapply(sg, function(g) {
  r <- eff[eff$label == "interaction" & eff$target == paste0("ex:", g[1]), ]
  data.frame(src = r$src, row = g[2], txt = sprintf("p-interaction = %.2f", r$p))
}))
sgr$row <- factor(sgr$row, levels = rev(lev_order)); hdr$row <- factor(hdr$row, levels = rev(lev_order))
sgr$db <- factor(db_name[sgr$src], levels = db_name); hdr$db <- factor(db_name[hdr$src], levels = db_name)
sgr$txt <- sprintf("%s/%s  %.2f (%.2f\u2013%.2f)", fmt(sgr$events), fmt(sgr$n), sgr$est, sgr$lo, sgr$hi)
f4 <- ggplot(sgr, aes(est, row)) +
  geom_vline(xintercept = 1, linewidth = 0.3) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.25, linewidth = 0.4, orientation = "y") +
  geom_point(shape = 15, size = 1.8) +
  geom_text(aes(x = 5.2, label = txt), hjust = 1, size = 2.6, family = font) +
  geom_text(data = hdr, aes(x = 5.2, y = row, label = txt), hjust = 1, size = 2.6, family = font, fontface = "italic") +
  scale_x_log10(limits = c(0.75, 5.2), breaks = c(0.8, 1, 1.5, 2)) +
  scale_y_discrete(drop = FALSE) +
  facet_wrap(~db) +
  labs(x = "Odds ratio per 2-percentage-point higher RDW (log scale)", y = NULL) +
  theme_classic(base_size = 9.5, base_family = font) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 10),
        axis.text.y = element_text(hjust = 0, colour = "black"))
save_fig(f4, "Figure4", 7.5, 5.8)

# ---- Supplementary Figure S1: 30-day survival by RDW group (MIMIC-IV) ---------------------------
km <- read.csv(file.path(res, "km30.csv"))
lr <- eff[eff$label == "logrank30", ]
km$band <- factor(km$band, levels = c("low", "mid", "high"), labels = c("RDW < 14%", "RDW 14 to < 16%", "RDW \u2265 16%"))
start0 <- data.frame(time = 0, surv = 1, lower = 1, upper = 1, n.risk = NA, band = levels(km$band))
km <- rbind(start0, km)
km$band <- factor(km$band, levels = c("RDW < 14%", "RDW 14 to < 16%", "RDW \u2265 16%"))
fs1 <- ggplot(km, aes(time, 100 * surv, linetype = band)) +
  geom_step(linewidth = 0.5) +
  annotate("text", x = 1, y = 52, label = sprintf("Log-rank p %s", ifelse(lr$p < 0.001, "< 0.001", sprintf("= %.3f", lr$p))),
           hjust = 0, size = 3.2, family = font) +
  scale_x_continuous(breaks = seq(0, 30, 5), limits = c(0, 30)) +
  scale_y_continuous(limits = c(50, 100)) +
  scale_linetype_manual(values = c("solid", "dashed", "dotted")) +
  labs(x = "Days since ICU admission", y = "Survival, %", linetype = NULL) +
  theme_classic(base_size = 10, base_family = font) +
  theme(legend.position = c(0.25, 0.25), legend.key.width = unit(1.2, "cm"))
save_fig(fs1, "FigureS1", 6, 4.2)
message("Figures written")
