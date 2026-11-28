# Additional variables for the revised analysis, keyed to the patients extracted by 01_extract.R:
# SOFA score on ICU day 1 (MIMIC-IV), invasive ventilation and vasopressor definitions, FiO2 within
# a wider window, SpO2 at the index gas, RDW-SD, diagnoses, ICU death with a 6-hour grace period and
# 30-day mortality (MIMIC-IV).
# Usage: Rscript R/02_extract_additional.R mimic|eicu DATA_ROOT PRIVATE_DIR

suppressPackageStartupMessages({
  library(DBI)
  library(duckdb)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("Usage: Rscript R/02_extract_additional.R mimic|eicu DATA_ROOT PRIVATE_DIR")
src <- match.arg(args[1], c("mimic", "eicu"))
root <- normalizePath(args[2], mustWork = TRUE)
private <- args[3]
Sys.umask("077")

con <- dbConnect(duckdb::duckdb(shared_home = FALSE))
on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
invisible(dbExecute(con, "set threads=6"))
invisible(dbExecute(con, "set memory_limit='12GB'"))
invisible(dbExecute(con, "set preserve_insertion_order=false"))
raw <- function(name) {
  path <- gsub("'", "''", file.path(root, paste0(name, ".csv.gz")), fixed = TRUE)
  sprintf("read_csv('%s', all_varchar=true, header=true, delim=',', quote='\"', escape='\"', max_line_size=524288)", path)
}
q <- function(sql) dbGetQuery(con, sql)
make <- function(name, sql) {
  invisible(dbExecute(con, paste0("create or replace temp table ", name, " as ", sql)))
  message(src, " ", name, " ", q(paste0("select count(*) n from ", name))$n)
}

a <- readRDS(file.path(private, paste0(src, "_primary.rds")))
# Share of first arterial gases with PaO2 < 80 mmHg by type of ICU (aggregate counts only).
dbWriteTable(con, "allgas", data.frame(sid = a$sid, low = as.integer(a$po < 80)), temporary = TRUE, overwrite = TRUE)
unit_mix <- if (src == "mimic") {
  q(sprintf("select i.first_careunit unit, count(*) n, sum(low) low from allgas g join %s i on i.stay_id = g.sid group by 1 order by n desc", raw("icu/icustays")))
} else {
  q(sprintf("select p.unittype unit, count(*) n, sum(low) low from allgas g join %s p on p.patientunitstayid = g.sid group by 1 order by n desc", raw("patient")))
}
write.csv(unit_mix, file.path(private, paste0(src, "_unit_mix.csv")), row.names = FALSE)
a <- a[a$po < 80 & !is.na(a$mcv) & a$mcv >= 80 & a$mcv <= 100 & !is.na(a$rdw), ]
nearest <- "struct_pack(x := abs(dt), y := dt)"
fio_norm <- "case when v between 21 and 100 then v / 100 when v between 0.21 and 1 then v end"

if (src == "mimic") {
  dbWriteTable(con, "c", data.frame(sid = a$sid, enc = as.character(a$enc), z = a$z, t = a$t), temporary = TRUE, overwrite = TRUE)
  make("c2", "select *, z + to_minutes(cast(t as bigint)) g from c")

  # Deaths: ICU death with a 6-hour grace period after ICU discharge; 30-day death from date of death.
  make("death", sprintf("
    select c2.sid, a.hospital_expire_flag::int dead, a.deathtime::timestamp deathtime, i.outtime::timestamp outtime,
           p.dod::date dod, c2.z
    from c2 join %s i on i.stay_id = c2.sid join %s a on a.hadm_id = i.hadm_id join %s p on p.subject_id = i.subject_id",
    raw("icu/icustays"), raw("hosp/admissions"), raw("hosp/patients")))
  death <- q("
    select sid,
      case when dead = 0 then 0 when deathtime is not null then (deathtime between z and outtime + interval '6 hours')::int end icudead6,
      case when dod is not null and date_diff('day', z::date, dod) <= 30 then 1 else 0 end dead30,
      case when dod is not null and date_diff('day', z::date, dod) <= 30
           then greatest(0.5, coalesce(date_diff('minute', z, deathtime) / 1440.0, date_diff('day', z::date, dod)))
           else 30 end time30
    from death")

  # Invasive ventilation on ICU day 1: procedure record or endotracheal/tracheostomy tube charted.
  make("imv_proc", sprintf("
    select distinct c2.sid from %s p join c2 on p.stay_id = c2.sid
    where p.itemid = '225792' and p.starttime::timestamp < c2.z + interval '24 hours' and p.endtime::timestamp > c2.z",
    raw("icu/procedureevents")))
  make("chart", sprintf("
    select c2.sid, c.itemid, date_diff('minute', c2.g, c.charttime::timestamp) dt,
           date_diff('minute', c2.z, c.charttime::timestamp) tz, try_cast(c.valuenum as double) v, lower(trim(c.value)) val
    from %s c join c2 on c.stay_id = c2.sid
    where c.itemid in ('226732', '223835', '220277', '220052', '220181', '225312', '220739', '223900', '223901')
      and coalesce(c.warning, '0') <> '1'
      and c.charttime::timestamp between c2.z - interval '6 hours' and c2.z + interval '30 hours'", raw("icu/chartevents")))
  make("imv_chart", "select distinct sid from chart where itemid = '226732' and val in ('endotracheal tube', 'tracheostomy tube') and tz between 0 and 1440")
  imv <- q("select c2.sid, (p.sid is not null)::int imv_proc, (h.sid is not null)::int imv_chart
            from c2 left join imv_proc p using(sid) left join imv_chart h using(sid)")

  # FiO2 nearest to the gas within -240 to +60 min (charted value or value reported with the gas).
  make("lab", sprintf("
    select c2.sid, l.itemid, l.specimen_id sp, date_diff('minute', c2.g, l.charttime::timestamp) dt,
           date_diff('minute', c2.z, l.charttime::timestamp) tz, try_cast(l.valuenum as double) v, upper(trim(l.value)) val
    from %s l join c2 on c2.enc = l.hadm_id
    where l.itemid in ('50816', '52172', '51265', '50885', '50912', '50821', '52033')
      and l.charttime::timestamp between c2.z - interval '6 hours' and c2.z + interval '30 hours'", raw("hosp/labevents")))
  fio <- q(sprintf("
    with x as (select sid, dt, %s v2 from (select sid, dt, v from chart where itemid = '223835'
                                           union all select sid, dt, v from lab where itemid = '50816')
               where dt between -240 and 60)
    select sid, arg_min(v2, %s) fio_wide from x where v2 is not null group by sid", fio_norm, nearest))
  spo2 <- q(sprintf("select sid, arg_min(v, %s) spo2 from chart where itemid = '220277' and abs(dt) <= 15 and v between 50 and 100 group by sid", nearest))
  rdwsd <- q(sprintf("select sid, arg_min(v, %s) rdwsd from lab where itemid = '52172' and abs(dt) <= 120 and v between 20 and 150 group by sid", nearest))

  # SOFA components during the first 24 h of the ICU stay.
  labd1 <- q("select sid,
      min(v) filter(where itemid = '51265' and v between 1 and 2000) plt_min,
      max(v) filter(where itemid = '50885' and v between 0.1 and 70) bili_max,
      max(v) filter(where itemid = '50912' and v between 0.1 and 30) cr_max
    from lab where tz between 0 and 1440 group by sid")
  pf <- q(sprintf("
    with po as (select l.sid, l.sp, l.tz, l.v po from lab l where l.itemid = '50821' and l.tz between 0 and 1440 and l.v between 20 and 700
                and exists (select 1 from lab s where s.itemid = '52033' and s.sp = l.sp and s.sid = l.sid and s.val = 'ART.')),
         fl as (select sid, sp, %s fio from lab where itemid = '50816'),
         fc as (select sid, tz, %s fio from chart where itemid = '223835'),
         j as (select po.sid, po.po, coalesce(fl.fio, (select arg_max(fc.fio, fc.tz) from fc where fc.sid = po.sid and fc.tz between po.tz - 240 and po.tz)) fio
               from po left join fl on fl.sid = po.sid and fl.sp = po.sp)
    select sid, min(po / fio) pf_min from j where fio is not null group by sid", sub("v ", "v ", fio_norm), fio_norm))
  map <- q("select sid, min(v) map_min from chart where itemid in ('220052', '220181', '225312') and v between 20 and 200 and tz between 0 and 1440 group by sid")
  gcs <- q("
    with g as (select sid, tz,
                 max(v) filter(where itemid = '220739') e,
                 max(case when itemid = '223900' and val = 'no response-ett' then 0 when itemid = '223900' then v end) vb,
                 max(v) filter(where itemid = '223901') m
               from chart where itemid in ('220739', '223900', '223901') and tz between 0 and 1440 group by sid, tz)
    select sid, min(case when vb = 0 then 15 else e + vb + m end) gcs_min from g where e is not null and vb is not null and m is not null group by sid")
  vp <- q(sprintf("
    select c2.sid, e.itemid,
           max(case when e.rateuom = 'mcg/kg/min' then try_cast(e.rate as double)
                    when e.rateuom = 'mcg/min' and try_cast(e.patientweight as double) > 0 then try_cast(e.rate as double) / try_cast(e.patientweight as double) end) rate
    from %s e join c2 on e.stay_id = c2.sid
    where e.itemid in ('221906', '221289', '221662', '221653')
      and e.starttime::timestamp < c2.z + interval '24 hours' and e.endtime::timestamp > c2.z
    group by 1, 2", raw("icu/inputevents")))
  vaso_any <- q(sprintf("
    select distinct c2.sid, 1 vaso_any from %s e join c2 on e.stay_id = c2.sid
    where e.itemid in ('221906', '221289', '222315', '221749', '221662')
      and e.starttime::timestamp < c2.z + interval '24 hours' and e.endtime::timestamp > c2.z", raw("icu/inputevents")))
  uo <- q(sprintf("
    select c2.sid, sum(case when o.itemid = '227488' then -try_cast(o.value as double) else try_cast(o.value as double) end) uo
    from %s o join c2 on o.stay_id = c2.sid
    where o.itemid in ('226559','226560','226561','226584','226563','226564','226565','226567','226557','226558','227488','227489')
      and o.charttime::timestamp between c2.z and c2.z + interval '24 hours'
    group by 1", raw("icu/outputevents")))
  los <- q(sprintf("select c2.sid, date_diff('minute', c2.z, i.outtime::timestamp) / 60.0 icu_hours from c2 join %s i on i.stay_id = c2.sid", raw("icu/icustays")))
  w <- Reduce(function(x, y) merge(x, y, by = "sid", all.x = TRUE),
              list(data.frame(sid = a$sid), death, imv, fio, spo2, rdwsd, labd1, pf, map, gcs, uo, los, vaso_any))
  v <- reshape(vp, idvar = "sid", timevar = "itemid", direction = "wide")
  names(v) <- sub("rate.221906", "norepi", sub("rate.221289", "epi", sub("rate.221662", "dopa", sub("rate.221653", "dobu", names(v)))))
  w <- merge(w, v, by = "sid", all.x = TRUE)
  for (k in c("norepi", "epi", "dopa", "dobu")) if (!k %in% names(w)) w[[k]] <- NA
  w$imv2 <- as.integer(w$imv_proc == 1 | w$imv_chart == 1)
  sc <- function(x, cuts) ifelse(is.na(x), 0, findInterval(x, cuts))
  resp <- with(w, ifelse(is.na(pf_min), 0, ifelse(pf_min < 100 & imv2 == 1, 4, ifelse(pf_min < 200 & imv2 == 1, 3,
                  ifelse(pf_min < 300, 2, ifelse(pf_min < 400, 1, 0))))))
  coag <- with(w, ifelse(is.na(plt_min), 0, ifelse(plt_min < 20, 4, ifelse(plt_min < 50, 3, ifelse(plt_min < 100, 2, ifelse(plt_min < 150, 1, 0))))))
  liver <- with(w, ifelse(is.na(bili_max), 0, ifelse(bili_max >= 12, 4, ifelse(bili_max >= 6, 3, ifelse(bili_max >= 2, 2, ifelse(bili_max >= 1.2, 1, 0))))))
  z0 <- function(x) ifelse(is.na(x), 0, x)
  cardio <- with(w, ifelse(z0(dopa) > 15 | z0(epi) > 0.1 | z0(norepi) > 0.1, 4,
                    ifelse(z0(dopa) > 5 | z0(epi) > 0 | z0(norepi) > 0, 3,
                    ifelse(z0(dopa) > 0 | z0(dobu) > 0, 2, ifelse(!is.na(map_min) & map_min < 70, 1, 0)))))
  cns <- with(w, ifelse(is.na(gcs_min), 0, ifelse(gcs_min < 6, 4, ifelse(gcs_min < 10, 3, ifelse(gcs_min < 13, 2, ifelse(gcs_min < 15, 1, 0))))))
  ren_cr <- with(w, ifelse(is.na(cr_max), 0, ifelse(cr_max >= 5, 4, ifelse(cr_max >= 3.5, 3, ifelse(cr_max >= 2, 2, ifelse(cr_max >= 1.2, 1, 0))))))
  ren_uo <- with(w, ifelse(is.na(uo) | icu_hours < 24, 0, ifelse(uo < 200, 4, ifelse(uo < 500, 3, 0))))
  w$sofa <- resp + coag + liver + cardio + cns + pmax(ren_cr, ren_uo)
  w$vaso2 <- as.integer(!is.na(w$vaso_any))
  out <- w[, c("sid", "icudead6", "dead30", "time30", "imv_proc", "imv_chart", "imv2", "vaso2", "fio_wide", "spo2", "rdwsd", "sofa")]
} else {
  dbWriteTable(con, "c", data.frame(sid = a$sid, t = a$t, site = a$site), temporary = TRUE, overwrite = TRUE)
  spo2 <- q(sprintf("
    select c.sid, arg_min(try_cast(v.sao2 as double), struct_pack(x := abs(try_cast(v.observationoffset as int) - c.t), y := try_cast(v.observationoffset as int) - c.t)) spo2
    from c join %s v on v.patientunitstayid = c.sid
    where abs(try_cast(v.observationoffset as int) - c.t) <= 15 and try_cast(v.sao2 as double) between 50 and 100 group by 1", raw("vitalPeriodic")))
  fio <- q(sprintf("
    with x as (select c.sid, try_cast(r.respchartoffset as int) - c.t dt, try_cast(r.respchartvalue as double) v
               from c join %s r on r.patientunitstayid = c.sid
               where lower(trim(r.respchartvaluelabel)) in ('fio2', 'fio2 (%%)', 'set fraction of inspired oxygen (fio2)')
               union all
               select c.sid, try_cast(l.labresultoffset as int) - c.t dt, try_cast(l.labresult as double) v
               from c join %s l on l.patientunitstayid = c.sid where lower(trim(l.labname)) = 'fio2'),
         y as (select sid, dt, %s v2 from x where dt between -240 and 60)
    select sid, arg_min(v2, %s) fio_wide from y where v2 is not null group by sid", raw("respiratoryCharting"), raw("lab"), fio_norm, nearest))
  vinf <- q(sprintf("
    select distinct c.sid, 1 vaso_inf from c join %s d on d.patientunitstayid = c.sid
    where regexp_matches(lower(d.drugname), 'norepinephrine|levophed|epinephrine|vasopressin|phenylephrine|neosynephrine|neo-synephrine|dopamine')
      and try_cast(d.infusionoffset as int) between 0 and 1440 and try_cast(d.drugrate as double) > 0", raw("infusionDrug")))
  vtr <- q(sprintf("
    select distinct c.sid, 1 vaso_tr from c join %s t on t.patientunitstayid = c.sid
    where regexp_matches(lower(t.treatmentstring), 'vasopressors|norepinephrine|vasopressin|phenylephrine|dopamine|epinephrine')
      and try_cast(t.treatmentoffset as int) between 0 and 1440", raw("treatment")))
  sites_inf <- q(sprintf("
    select distinct try_cast(p.hospitalid as int) site from %s d join %s p using(patientunitstayid)", raw("infusionDrug"), raw("patient")))
  dxs <- q(sprintf("
    select c.sid,
      bool_or(regexp_matches(lower(diagnosisstring), 'copd|chronic obstructive')) copd_d,
      bool_or(regexp_matches(lower(diagnosisstring), 'interstitial lung|pulmonary fibrosis|bronchiectasis|restrictive lung')) clung_d,
      bool_or(regexp_matches(lower(diagnosisstring), 'pneumonia')) pneumonia,
      bool_or(regexp_matches(lower(diagnosisstring), 'ards|acute respiratory distress|acute respiratory failure')) arf,
      bool_or(regexp_matches(lower(diagnosisstring), 'heart failure')) hf,
      bool_or(regexp_matches(lower(diagnosisstring), 'sepsis|septic shock')) sepsis
    from c join %s d on d.patientunitstayid = c.sid group by 1", raw("diagnosis")))
  ph <- q(sprintf("
    select distinct c.sid, 1 copd_h from c join %s h on h.patientunitstayid = c.sid
    where regexp_matches(lower(h.pasthistorypath), 'copd')", raw("pastHistory")))
  w <- Reduce(function(x, y) merge(x, y, by = "sid", all.x = TRUE), list(data.frame(sid = a$sid, site = a$site), spo2, fio, vinf, vtr, dxs, ph))
  for (k in c("vaso_inf", "vaso_tr", "copd_h")) w[[k]] <- as.integer(!is.na(w[[k]]))
  for (k in c("copd_d", "clung_d", "pneumonia", "arf", "hf", "sepsis")) w[[k]] <- as.integer(!is.na(w[[k]]) & w[[k]])
  w$dx_any <- as.integer(w$sid %in% dxs$sid)
  w$copd <- as.integer(w$copd_d == 1 | w$copd_h == 1)
  w$chronic_lung <- as.integer(w$copd == 1 | w$clung_d == 1)
  w$vaso2 <- as.integer(w$vaso_inf == 1 | w$vaso_tr == 1)
  w$site_inf <- as.integer(w$site %in% sites_inf$site)
  out <- w[, c("sid", "spo2", "fio_wide", "vaso_inf", "vaso_tr", "vaso2", "site_inf", "dx_any", "copd", "chronic_lung", "pneumonia", "arf", "hf", "sepsis")]
}
out$sid <- as.character(out$sid)
saveRDS(out, file.path(private, paste0(src, "_additional.rds")))
message(src, " additional extraction finished: ", nrow(out), " patients")
