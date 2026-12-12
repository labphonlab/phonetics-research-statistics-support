# 再現可能な分析と報告
# 『音声研究のための統計解析 ― R で学ぶ統計モデリングと再現可能な研究実践』第2版
# 付属コード。本文（地の文）は含まない。
# 実行は作業ディレクトリを edition2/ にして: Rscript src/ch21.R

# --- チャンク: setup ---
source("R/setup.R"); source("R/sim.R")
suppressPackageStartupMessages({ library(lme4); library(lmerTest) })

# == 本章の問い ==

# == プロジェクトの構成 ==

# == 環境を固定する：renv ==

# --- チャンク: renv ---
tmp <- file.path(tempdir(), "renv-demo"); dir.create(tmp)
writeLines(c("library(jsonlite)", "x <- toJSON(1:3)"),
           file.path(tmp, "analysis.R"))
lock <- file.path(tmp, "renv.lock")
invisible(capture.output(suppressMessages(
  renv::snapshot(project = tmp, lockfile = lock,
                 type = "implicit", prompt = FALSE))))
lk <- jsonlite::read_json(lock)
c(R = lk$R$Version,
  packages = paste(names(lk$Packages), collapse = ", "))
vapply(lk$Packages, \(p) p$Version, "")

# == 工程を固定する：targets ==

# --- チャンク: targets-script ---
tdir <- file.path(tempdir(), "targets-demo"); dir.create(tdir)
script <- file.path(tdir, "_targets.R")
store <- file.path(tdir, "store")
writeLines(c(
  "library(targets)",
  "list(",
  "  tar_target(dat, { set.seed(1)",
  "    data.frame(x = rnorm(50), y = rnorm(50)) }),",
  "  tar_target(fit, lm(y ~ x, data = dat)),",
  "  tar_target(est, coef(fit)[['x']])",
  ")"), script)
man <- targets::tar_manifest(script = script)
as.data.frame(man[, "name"])

# --- チャンク: targets-run ---
targets::tar_make(script = script, store = store, reporter = "silent")
targets::tar_progress(store = store)[, c("name", "progress")]
est1 <- targets::tar_read(est, store = store)
targets::tar_outdated(script = script, store = store)

# --- チャンク: targets-change ---
writeLines(sub("rnorm(50), y = rnorm(50)", "rnorm(60), y = rnorm(60)",
               readLines(script), fixed = TRUE), script)
targets::tar_outdated(script = script, store = store)
targets::tar_make(script = script, store = store, reporter = "silent")
est2 <- targets::tar_read(est, store = store)
keep("ch21.est1", est1, 3)
keep("ch21.est2", est2, 3)

# == 固定した版と、最新の版 ==

# == 何を報告するか ==

# --- チャンク: report-fn ---
report_lmer <- function(m, spk = "speaker", item = "word") {
  mf <- model.frame(m)        # 当てはめに使われた行
  list(formula = deparse1(formula(m)), n_obs = nobs(m),
       n_speaker = n_distinct(mf[[spk]]),
       n_item = n_distinct(mf[[item]]),
       method = if (isREML(m)) "REML" else "ML",
       singular = isSingular(m),
       lme4 = as.character(packageVersion("lme4")),
       lmerTest = as.character(packageVersion("lmerTest")),
       R = paste(R.version$major, R.version$minor, sep = "."))
}
vot <- sim_vot()
m1 <- lmer(VOT ~ condition + (1 + condition | speaker) + (1 | word),
           data = vot)
rep1 <- report_lmer(m1)
str(rep1[names(rep1) != "formula"])
cat(strwrap(rep1$formula, 60), sep = "\n")

# == 実効的な情報量は、話者数ではない ==

# --- チャンク: eff-n ---
m0 <- lmer(VOT ~ 1 + (1 | speaker) + (1 | word), data = vot)
vc0 <- as.data.frame(VarCorr(m0))
v_tot <- sum(vc0$vcov)
se0 <- coef(summary(m0))["(Intercept)", "Std. Error"]
n_eff <- v_tot / se0^2
c(n_obs = nobs(m0), speakers = rep1$n_speaker, items = rep1$n_item,
  n_eff = round(n_eff, 1))
keep("ch21.n_eff", n_eff, 1)
keep("ch21.n_spk", rep1$n_speaker, 0)
keep("ch21.n_obs", nobs(m0), 0)

# == 音声データの匿名化と公開 ==

# --- チャンク: k-anon ---
set.seed(2101)
ages <- c("20代", "30代", "40代", "50代", "60代以上")
dials <- c("北海道", "東北", "関東", "中部",
           "関西", "中国", "四国", "九州")
meta <- tibble(
  speaker = sprintf("S%02d", 1:60),
  age = sample(ages, 60, TRUE),
  sex = sample(c("女", "男", "他"), 60, TRUE, prob = c(.5, .45, .05)),
  dialect = sample(dials, 60, TRUE))
cell <- meta |> count(age, sex, dialect)
n_unique <- sum(cell$n == 1)
meta2 <- meta |> mutate(
  region = case_when(dialect %in% dials[1:2] ~ "北日本",
                     dialect %in% dials[3:4] ~ "東日本",
                     TRUE ~ "西日本"),
  age = if_else(age %in% ages[1:2], "40歳未満", "40歳以上"))
cell2 <- meta2 |> count(age, sex, region)
c(unique_before = n_unique, unique_after = sum(cell2$n == 1),
  min_after = min(cell2$n))
keep("ch21.n_unique", n_unique, 0)
keep("ch21.n_unique2", sum(cell2$n == 1), 0)
keep("ch21.min_after", min(cell2$n), 0)
keep("ch21.k_after", min(cell2$n), 0)

# == 統計に関する査読コメントに答える ==

# --- チャンク: reviewer ---
m_int <- lmer(VOT ~ condition + (1 | speaker) + (1 | word), data = vot)
get1 <- \(m) coef(summary(m))["conditionvoiceless",
                              c("Estimate", "Std. Error")]
sens <- rbind(slope = get1(m1), intercept_only = get1(m_int))
round(sens, 2)
keep("ch21.b_slope", sens[1, 1], 1)
keep("ch21.b_int", sens[2, 1], 1)
keep("ch21.se_slope", sens[1, 2], 2)
keep("ch21.se_int", sens[2, 2], 2)

# == 報告の書き方 ==

# --- チャンク: report-values ---
fe1 <- coef(summary(m1))["conditionvoiceless", ]
ci1 <- fe1[["Estimate"]] +
  c(-1, 1) * qt(0.975, fe1[["df"]]) * fe1[["Std. Error"]]
sd_r <- tapply(resid(m1), model.frame(m1)$condition, sd)
m_disp <- glmmTMB::glmmTMB(formula(m1), dispformula = ~ condition,
                           data = vot, REML = TRUE)
fe_d <- summary(m_disp)$coefficients$cond["conditionvoiceless", ]
keep("ch21.r_nspk", rep1$n_speaker, 0)
keep("ch21.r_nitem", rep1$n_item, 0)
keep("ch21.r_nobs", rep1$n_obs, 0)
rep1$method
rep1$lme4
rep1$lmerTest
rep1$R
rep1$formula
rep1$singular
keep("ch21.r_b", sens[1, 1], 1)
keep("ch21.r_lo", ci1[1], 1)
keep("ch21.r_hi", ci1[2], 1)
keep("ch21.r_se", sens[1, 2], 2)
keep("ch21.r_sdv", sd_r[["voiced"]], 1)
keep("ch21.r_sdl", sd_r[["voiceless"]], 1)
keep("ch21.r_bdisp", fe_d[["Estimate"]], 1)
keep("ch21.r_sedisp", fe_d[["Std. Error"]], 2)
keep("ch21.e_nspk", rep1$n_speaker, 0)
keep("ch21.e_nitem", rep1$n_item, 0)
keep("ch21.e_nobs", rep1$n_obs, 0)
rep1$method
rep1$lme4
rep1$lmerTest
rep1$R
rep1$formula
keep("ch21.e_b", sens[1, 1], 1)
keep("ch21.e_lo", ci1[1], 1)
keep("ch21.e_hi", ci1[2], 1)
keep("ch21.e_se", sens[1, 2], 2)
keep("ch21.e_sdv", sd_r[["voiced"]], 1)
keep("ch21.e_sdl", sd_r[["voiceless"]], 1)
keep("ch21.e_bdisp", fe_d[["Estimate"]], 1)
keep("ch21.e_sedisp", fe_d[["Std. Error"]], 2)

# == 通し例：一つの VOT 分析をたどり直す ==

# == まとめ ==

# == 練習問題 ==

# == 文献案内 ==

# == 参考文献 ==
