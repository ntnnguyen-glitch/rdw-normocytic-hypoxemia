# Build one analysis row per adult patient from a local copy of MIMIC-IV v3.1
# or eICU-CRD v2.0. Patient-level output is written to a private folder only.
# Usage: Rscript R/01_extract.R mimic|eicu DATA_ROOT PRIVATE_DIR

suppressPackageStartupMessages({
  library(DBI)
  library(duckdb)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("Usage: Rscript R/01_extract.R mimic|eicu DATA_ROOT PRIVATE_DIR")
src <- match.arg(args[1], c("mimic", "eicu"))
root <- normalizePath(args[2], mustWork = TRUE)
private <- args[3]
dir.create(private, recursive = TRUE, showWarnings = FALSE)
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
make <- function(name, sql) {
  invisible(dbExecute(con, paste0("create or replace temp table ", name, " as ", sql)))
  n <- dbGetQuery(con, paste0("select count(*) n from ", name))$n
  message(src, " ", name, " ", n)
}

# Laboratory items. MIMIC-IV item identifiers and eICU lab names map to short keys.
mimic_items <- c("50818" = "co", "50820" = "ph", "50821" = "po", "52033" = "spec",
                 "50813" = "lac", "52442" = "lac", "53154" = "lac", "50912" = "cr",
                 "51222" = "hb", "51250" = "mcv", "51277" = "rdw", "51301" = "wbc", "51265" = "plt")
eicu_items <- c("paco2" = "co", "ph" = "ph", "pao2" = "po", "lactate" = "lac", "lactic acid" = "lac",
                "creatinine" = "cr", "hgb" = "hb", "mcv" = "mcv", "rdw" = "rdw",
                "wbc x 1000" = "wbc", "platelets x 1000" = "plt")
limits <- list(co = c(10, 200), ph = c(6.5, 7.8), po = c(20, 700), lac = c(0.1, 35), cr = c(0.1, 30),
               hb = c(2, 25), mcv = c(50, 150), rdw = c(8, 45), wbc = c(0.1, 500), plt = c(1, 2000))
units <- list(lac = "mmol/l", co = c("mm hg", "mmhg"), po = c("mm hg", "mmhg"), ph = c("", "units"),
              cr = "mg/dl", hb = "g/dl", mcv = "fl", rdw = "%", wbc = c("k/ul", "k/mcl"), plt = c("k/ul", "k/mcl"))
quote_list <- function(x) paste0("(", paste0("'", x, "'", collapse = ","), ")")

if (src == "mimic") {
  # First adult ICU stay of each patient.
  make("u", sprintf("
    select i.stay_id sid, i.hadm_id enc, i.intime::timestamp z, i.outtime::timestamp stop,
           p.gender sex, least(91, p.anchor_age::int + year(z) - p.anchor_year::int) age, 1 site,
           a.hospital_expire_flag::int dead,
           case when a.hospital_expire_flag = '0' then 0
                when a.deathtime is not null then (a.deathtime::timestamp between z and stop)::int end icudead
    from %s i join %s p using(subject_id) join %s a using(hadm_id)
    where age >= 18
    qualify row_number() over(partition by p.subject_id order by z, i.stay_id) = 1",
    raw("icu/icustays"), raw("hosp/patients"), raw("hosp/admissions")))
  items <- mimic_items
  inputs <- sprintf("
    select u.sid, date_diff('minute', z, l.charttime::timestamp) t, l.specimen_id sp, l.itemid item,
           try_cast(l.valuenum as double) v,
           case when l.itemid = '52033' then upper(trim(l.value)) end spec,
           lower(trim(coalesce(l.valueuom, ''))) ua
    from %s l join u on u.enc = l.hadm_id
    where l.itemid in %s and l.charttime::timestamp between z and least(stop, z + interval '72 hours')",
    raw("hosp/labevents"), quote_list(names(items)))
} else {
  # One unit stay per patient: earliest discharge year, deterministic hash within year.
  make("u", sprintf("
    select patientunitstayid sid, uniquepid, patienthealthsystemstayid enc, unitdischargeoffset::int tend,
           hospitalid::int site,
           case when trim(age) = '> 89' then 91 else try_cast(age as int) end age_num,
           case lower(gender) when 'female' then 'F' when 'male' then 'M' end sex,
           case lower(unitdischargestatus) when 'expired' then 1 when 'alive' then 0 end icudead,
           case lower(hospitaldischargestatus) when 'expired' then 1 when 'alive' then 0 end dead
    from %s
    where age_num >= 18 and nullif(trim(uniquepid), '') is not null
    qualify row_number() over(partition by uniquepid
                              order by hospitaldischargeyear, md5(enc), -hospitaladmitoffset::int, sid::int) = 1",
    raw("patient")))
  items <- eicu_items
  inputs <- sprintf("
    select u.sid, labresultoffset::int t, null::varchar sp, lower(trim(labname)) item,
           try_cast(labresult as double) v, null::varchar spec,
           lower(trim(coalesce(labmeasurenamesystem, ''))) ua
    from %s l join u on u.sid = l.patientunitstayid
    where lower(trim(labname)) in %s and t between 0 and least(tend, 4320)",
    raw("lab"), quote_list(names(items)))
}

dbWriteTable(con, "mapping", data.frame(item = names(items), k = unname(items)), temporary = TRUE, overwrite = TRUE)
make("rawlab", sprintf("select s.*, k from (%s) s join mapping using(item)", inputs))
unit_rule <- paste(sprintf("(k='%s' and ua in %s)", names(units), vapply(units, quote_list, "")), collapse = " or ")
make("vals", sprintf("select *, v as val from rawlab where k = 'spec' or %s", unit_rule))

# Index arterial blood gas: first complete pH/PaO2/PaCO2 set within 24 h of ICU admission.
strict <- if (src == "mimic") "and count(*) filter(where k = 'spec' and spec = 'ART.') > 0" else ""
make("sets", sprintf("
  select sid, t, sp,
         max(val) filter(where k = 'ph') ph, max(val) filter(where k = 'po') po, max(val) filter(where k = 'co') co
  from vals where t <= 1440 and k in ('spec', 'ph', 'po', 'co')
  group by sid, t, sp
  having count(distinct val) filter(where k = 'ph') = 1 and count(distinct val) filter(where k = 'po') = 1
     and count(distinct val) filter(where k = 'co') = 1 %s", strict))
make("gas", "
  select sid, t, min(ph) ph, min(po) po, min(co) co from sets group by sid, t
  having count(distinct ph) = 1 and count(distinct po) = 1 and count(distinct co) = 1
     and min(ph) between 6.5 and 7.8 and min(po) between 20 and 700 and min(co) between 10 and 200
  qualify row_number() over(partition by sid order by t) = 1")

labs <- c("lac", "cr", "hb", "mcv", "rdw", "wbc", "plt")
valid <- paste(sprintf("(k='%s' and min(val) between %s and %s)", labs,
                       vapply(labs, function(x) limits[[x]][1], 0), vapply(labs, function(x) limits[[x]][2], 0)),
               collapse = " or ")
make("meas", sprintf("
  select v.sid, v.t - g.t dt, k, min(val) val from vals v join gas g using(sid)
  where k in %s and v.t - g.t between -720 and 2880
  group by v.sid, v.t, g.t, k having count(distinct val) = 1 and (%s)", quote_list(labs), valid))

# Fraction of inspired oxygen documented during the hour before the index gas.
if (src == "mimic") {
  make("fio0", sprintf("
    select u.sid, date_diff('minute', z, c.charttime::timestamp) - g.t dt, try_cast(valuenum as double) v
    from %s c join u on c.stay_id = u.sid join gas g on g.sid = u.sid
    where c.itemid = '223835' and c.charttime::timestamp between z and stop
      and coalesce(c.warning, '0') <> '1' and dt between -60 and 0", raw("icu/chartevents")))
} else {
  make("fio0", sprintf("
    select u.sid, respchartoffset::int - g.t dt, try_cast(respchartvalue as double) v
    from %s c join u on c.patientunitstayid = u.sid join gas g on g.sid = u.sid
    where respchartoffset::int between 0 and u.tend and dt between -60 and 0
      and lower(trim(respchartvaluelabel)) in ('fio2', 'fio2 (%%)', 'set fraction of inspired oxygen (fio2)')",
    raw("respiratoryCharting")))
}
make("fio", "
  with x as (select sid, dt, case when v between 21 and 100 then v / 100 when v between 0.21 and 1 then v end v2 from fio0),
       y as (select sid, dt, min(v2) v from x group by sid, dt having count(distinct v2) = 1)
  select sid, arg_max(v, dt) fio from y group by sid")

# Illness-severity and comorbidity information.
if (src == "mimic") {
  make("imv", sprintf("
    select distinct u.sid, 1 imv from %s p join u on p.stay_id = u.sid
    where p.itemid = '225792' and p.starttime::timestamp < u.z + interval '24 hours' and p.endtime::timestamp > u.z",
    raw("icu/procedureevents")))
  make("vaso", sprintf("
    select distinct u.sid, 1 vaso from %s e join u on e.stay_id = u.sid
    where e.itemid in ('221906', '221289', '222315', '221749', '221662')
      and e.starttime::timestamp < u.z + interval '24 hours' and e.endtime::timestamp > u.z",
    raw("icu/inputevents")))
  make("dx", sprintf("
    select distinct u.sid, d.icd_version::int ver, upper(trim(d.icd_code)) code
    from %s d join u on u.enc = d.hadm_id", raw("hosp/diagnoses_icd")))
  make("rbc0", sprintf("
    select stay_id, min(starttime::timestamp) first_rbc from %s
    where itemid in ('220996', '225168', '226368', '227070') and try_cast(amount as double) > 0
      and lower(coalesce(statusdescription, '')) <> 'rewritten' group by stay_id",
    raw("icu/inputevents")))
} else {
  make("apache", sprintf("
    select patientunitstayid sid, max(try_cast(apachescore as int)) apache from %s
    where apacheversion = 'IVa' and try_cast(apachescore as int) >= 0 group by 1", raw("apachePatientResult")))
  make("imv", sprintf("
    select patientunitstayid sid, max(try_cast(ventday1 as int)) imv from %s group by 1", raw("apachePredVar")))
  make("vaso", sprintf("
    select distinct patientunitstayid sid, 1 vaso from %s
    where regexp_matches(lower(drugname), 'norepinephrine|levophed|epinephrine|vasopressin|phenylephrine|neosynephrine|neo-synephrine|dopamine')
      and try_cast(infusionoffset as int) between 0 and 1440 and try_cast(drugrate as double) > 0",
    raw("infusionDrug")))
}

# Nearest measurement within the pairing window (lactate uses half the window).
key <- "struct_pack(x := abs(dt), y := dt)"
for (typ in c("primary", "tight")) {
  win <- if (typ == "primary") 120 else 60
  aggs <- unlist(lapply(labs, function(k) {
    cond <- sprintf("k = '%s' and abs(dt) <= %d", k, if (k == "lac") win %/% 2 else win)
    c(sprintf("arg_min(val, %s) filter(where %s) as %s", key, cond, k),
      sprintf("arg_min(dt, %s) filter(where %s) as %s_dt", key, cond, k))
  }))
  extra <- if (src == "mimic") {
    "coalesce(imv.imv, 0) imv, coalesce(vaso.vaso, 0) vaso, u.enc, u.z"
  } else {
    "imv.imv, coalesce(vaso.vaso, 0) vaso, apache.apache"
  }
  joins <- if (src == "mimic") {
    "left join imv using(sid) left join vaso using(sid)"
  } else {
    "left join imv using(sid) left join vaso using(sid) left join apache using(sid)"
  }
  d <- dbGetQuery(con, sprintf("
    with wide as (select sid, %s from meas group by sid)
    select g.*, u.%s age, u.sex, u.site, u.dead, u.icudead, w.* exclude(sid), f.fio, %s
    from gas g join u using(sid) left join wide w using(sid) left join fio f using(sid) %s",
    paste(aggs, collapse = ", "), if (src == "mimic") "age" else "age_num", extra, joins))
  d$sid <- as.character(d$sid)
  saveRDS(d, file.path(private, paste0(src, "_", typ, ".rds")))
}

if (src == "mimic") {
  dbWriteTable(con, "cohort", readRDS(file.path(private, "mimic_primary.rds"))[, c("sid", "t", "rdw_dt", "po", "mcv", "rdw")],
               temporary = TRUE, overwrite = TRUE)
  rbc <- dbGetQuery(con, "
    select c.sid, coalesce(r.first_rbc <= u.z + to_minutes(cast(c.t + c.rdw_dt as bigint)), false)::int rbc
    from cohort c join u on c.sid = u.sid left join rbc0 r on r.stay_id = c.sid
    where c.po < 80 and c.mcv between 80 and 100 and c.rdw is not null")
  saveRDS(rbc, file.path(private, "mimic_rbc.rds"))
  saveRDS(dbGetQuery(con, "select * from dx"), file.path(private, "mimic_dx.rds"))
} else {
  dbWriteTable(con, "cohort", readRDS(file.path(private, "eicu_primary.rds"))[, c("sid", "t", "rdw_dt", "po", "mcv", "rdw")],
               temporary = TRUE, overwrite = TRUE)
  unit <- dbGetQuery(con, sprintf("
    select c.sid, bool_and(lower(trim(coalesce(l.labmeasurenameinterface, ''))) in ('%%', '%%cv', 'cv'))::int verified_unit
    from cohort c join %s l
      on l.patientunitstayid = c.sid and try_cast(l.labresultoffset as int) = c.t + c.rdw_dt
     and try_cast(l.labresult as double) = c.rdw
    where c.po < 80 and c.mcv between 80 and 100 and c.rdw is not null
      and lower(trim(l.labname)) = 'rdw' and trim(l.labmeasurenamesystem) = '%%'
    group by c.sid", raw("lab")))
  saveRDS(unit, file.path(private, "eicu_unit.rds"))
}
counts <- dbGetQuery(con, "select (select count(*) from u) adults, (select count(*) from gas) index_gas")
saveRDS(counts, file.path(private, paste0(src, "_counts.rds")))
message(src, " extraction finished")
