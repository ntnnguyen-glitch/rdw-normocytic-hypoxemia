# Charlson comorbidity index (Quan 2005 coding algorithm) from ICD-9-CM and ICD-10-CM codes
# recorded without dots, as stored in MIMIC-IV. Age points are not included.

charlson_index <- function(dx) {
  has <- function(code, ver, icd9 = character(), icd10 = character()) {
    (ver == 9 & Reduce(`|`, lapply(icd9, function(p) startsWith(code, p)), FALSE)) |
      (ver == 10 & Reduce(`|`, lapply(icd10, function(p) startsWith(code, p)), FALSE))
  }
  rng <- function(prefix, from, to, width = 1) sprintf(paste0("%s%0", width, "d"), prefix, from:to)
  defs <- list(
    mi = list(c("410", "412"), c("I21", "I22", "I252")),
    chf = list(c("428", "39891", "40201", "40211", "40291", "40401", "40403", "40411", "40413", "40491", "40493",
                 rng("425", 4, 9)),
               c("I43", "I50", "I099", "I110", "I130", "I132", "I255", "I420", rng("I42", 5, 9), "P290")),
    pvd = list(c("440", "441", "0930", "4373", "4471", "5571", "5579", "V434", rng("443", 1, 9)),
               c("I70", "I71", "I731", "I738", "I739", "I771", "I790", "I792", "K551", "K558", "K559", "Z958", "Z959")),
    cvd = list(c(as.character(430:438), "36234"), c("G45", "G46", sprintf("I%d", 60:69), "H340")),
    dementia = list(c("290", "2941", "3312"), c("F00", "F01", "F02", "F03", "G30", "F051", "G311")),
    cpd = list(c(as.character(490:505), "4168", "4169", "5064", "5081", "5088"),
               c(sprintf("J%d", 40:47), sprintf("J%d", 60:67), "I278", "I279", "J684", "J701", "J703")),
    rheum = list(c("725", "4465", rng("710", 0, 4), rng("714", 0, 2), "7148"),
                 c("M05", "M06", "M32", "M33", "M34", "M315", "M351", "M353", "M360")),
    pud = list(c("531", "532", "533", "534"), c("K25", "K26", "K27", "K28")),
    liver_mild = list(c("570", "571", "07022", "07023", "07032", "07033", "07044", "07054", "0706", "0709",
                        "5733", "5734", "5738", "5739", "V427"),
                      c("B18", "K73", "K74", rng("K70", 0, 3), "K709", rng("K71", 3, 5), "K717", "K760",
                        rng("K76", 2, 4), "K768", "K769", "Z944")),
    dm = list(c(rng("250", 0, 3), "2508", "2509"),
              unlist(lapply(c("E10", "E11", "E12", "E13", "E14"), function(e) paste0(e, c("0", "1", "6", "8", "9"))))),
    dm_cc = list(rng("250", 4, 7),
                 unlist(lapply(c("E10", "E11", "E12", "E13", "E14"), function(e) paste0(e, c("2", "3", "4", "5", "7"))))),
    para = list(c("342", "343", "3341", rng("344", 0, 6), "3449"),
                c("G81", "G82", "G041", "G114", "G801", "G802", rng("G83", 0, 4), "G839")),
    renal = list(c("582", "585", "586", "V56", rng("583", 0, 7), "40301", "40311", "40391", "40402", "40403",
                   "40412", "40413", "40492", "40493", "V420", "V451"),
                 c("N18", "N19", "I120", "I131", rng("N03", 2, 7), rng("N05", 2, 7), "N250", rng("Z49", 0, 2),
                   "Z940", "Z992")),
    cancer = list(c(as.character(140:172), rng("174", 0, 9), as.character(175:194), rng("195", 0, 8),
                    as.character(200:208), "2386"),
                  c(sprintf("C%02d", 0:26), sprintf("C%d", 30:34), sprintf("C%d", 37:41), "C43",
                    sprintf("C%d", 45:58), sprintf("C%d", 60:76), sprintf("C%d", 81:85), "C88", sprintf("C%d", 90:97))),
    liver_severe = list(c(rng("456", 0, 2), rng("572", 2, 8)),
                        c("I850", "I859", "I864", "I982", "K704", "K711", "K721", "K729", "K765", "K766", "K767")),
    metastatic = list(c("196", "197", "198", "199"), c("C77", "C78", "C79", "C80")),
    aids = list(c("042", "043", "044"), c("B20", "B21", "B22", "B24"))
  )
  flags <- sapply(defs, function(d) has(dx$code, dx$ver, d[[1]], d[[2]]))
  flags <- as.data.frame(flags)
  flags$sid <- dx$sid
  f <- aggregate(. ~ sid, data = flags, FUN = max)
  score <- with(f, mi + chf + pvd + cvd + dementia + cpd + rheum + pud +
                  pmax(liver_mild, 3 * liver_severe) + pmax(dm, 2 * dm_cc) + 2 * para + 2 * renal +
                  pmax(2 * cancer, 6 * metastatic) + 6 * aids)
  data.frame(sid = f$sid, charlson = score)
}

# Diagnosis groups from ICD-9-CM/ICD-10-CM codes of the index hospitalization (any position).
diagnosis_groups <- function(dx) {
  st <- function(p9, p10) (dx$ver == 9 & Reduce(`|`, lapply(p9, function(p) startsWith(dx$code, p)), FALSE)) |
    (dx$ver == 10 & Reduce(`|`, lapply(p10, function(p) startsWith(dx$code, p)), FALSE))
  f <- data.frame(
    sid = dx$sid,
    copd = st(c("491", "492", "496"), c("J41", "J42", "J43", "J44")),
    clung = st(c("491", "492", "494", "496", "515", "5163", as.character(500:505)),
               c("J41", "J42", "J43", "J44", "J47", "J84", sprintf("J%d", 60:67))),
    pneumonia = st(c(as.character(480:486), "4870"), sprintf("J%d", 12:18)),
    arf = st(c("51881", "51882", "51884", "5185", "7991"), c("J80", "J960", "J962")),
    hf = st(c("428", "40201", "40211", "40291", "40401", "40403", "40411", "40413", "40491", "40493"), c("I50", "I110", "I130", "I132")),
    sepsis = st(c("038", "99591", "99592", "78552"), c("A40", "A41", "R652")))
  out <- aggregate(. ~ sid, data = transform(f, copd = as.integer(copd), clung = as.integer(clung), pneumonia = as.integer(pneumonia),
                                             arf = as.integer(arf), hf = as.integer(hf), sepsis = as.integer(sepsis)), FUN = max)
  names(out)[names(out) == "clung"] <- "chronic_lung"
  out
}
