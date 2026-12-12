# 大規模コーパスの統計
# 『音声研究のための統計解析 ― R で学ぶ統計モデリングと再現可能な研究実践』第2版
# 付属コード。本文（地の文）は含まない。
# 実行は作業ディレクトリを edition2/ にして: Rscript src/ch19.R

# --- チャンク: setup ---
source("R/setup.R"); source("R/sim.R")
suppressPackageStartupMessages({
  library(lme4); library(lmerTest); library(mgcv); library(glmmTMB)
  library(survival)
})

# == 本章の問い ==

# == コーパス規模で何が変わるか ==

# --- チャンク: sim ---
sim_corpus <- function(seed = 19, n_speaker = 200, beta = 1,
                       sd_int = 10, sd_slope = 3, sd_res = 15,
                       median_n = 100, sd_log_n = 1) {
  set.seed(seed)
  n_tok <- pmax(10, round(rlnorm(n_speaker, log(median_n), sd_log_n)))
  spk <- rep(seq_len(n_speaker), n_tok)
  u0 <- rnorm(n_speaker, 0, sd_int)
  u1 <- rnorm(n_speaker, 0, sd_slope)
  cond <- rbinom(length(spk), 1, 0.5) - 0.5   # 中心化（±0.5）
  tibble(speaker = factor(sprintf("S%03d", spk)), cond = cond,
         VOT = 50 + beta * cond + u0[spk] + u1[spk] * cond +
           rnorm(length(spk), 0, sd_res))
}
corp <- sim_corpus()
n_by_spk <- as.vector(table(corp$speaker))
summary(n_by_spk)
keep("ch19.n_tok", nrow(corp), 0)
keep("ch19.n_spk", nlevels(corp$speaker), 0)
keep("ch19.n_min", min(n_by_spk), 0)
keep("ch19.n_max", max(n_by_spk), 0)
keep("ch19.beta_true", 1, 0)
keep("ch19.sd_slope_true", 3, 0)

# == p 値が答える問いと、答えない問い ==

# --- チャンク: three-se ---
m_lm  <- lm(VOT ~ cond, data = corp)
m_int <- lmer(VOT ~ cond + (1 | speaker), data = corp)
m_slp <- lmer(VOT ~ cond + (1 + cond | speaker), data = corp)
get <- function(m) coef(summary(m))["cond", ]
rbind(lm = get(m_lm)[1:2], intercept = get(m_int)[1:2],
      slope = get(m_slp)[1:2])
p_lm <- get(m_lm)[["Pr(>|t|)"]]; p_slp <- get(m_slp)[["Pr(>|t|)"]]
keep("ch19.se_lm", get(m_lm)[["Std. Error"]], 2)
keep_p("ch19.p_lm", p_lm)
keep("ch19.se_int", get(m_int)[["Std. Error"]], 2)
keep("ch19.se_slp", get(m_slp)[["Std. Error"]], 2)
keep_p("ch19.p_slp", p_slp)

# --- チャンク: se-scaling ---
se_slope <- function(n_speaker, median_n, seed) {
  d <- sim_corpus(seed = seed, n_speaker = n_speaker,
                  median_n = median_n, sd_log_n = 0)
  f <- lmer(VOT ~ cond + (1 + cond | speaker), data = d)
  tibble(tokens = nrow(d), se_mixed = get(f)[["Std. Error"]],
         se_naive = get(lm(VOT ~ cond, data = d))[["Std. Error"]])
}
grid <- bind_rows(
  map_dfr(c(10, 40, 160, 320), \(m) se_slope(50, m, 100 + m) |>
            mutate(series = "話者50名・トークンを増やす")),
  map_dfr(c(25, 50, 100, 200), \(s) se_slope(s, 20, 200 + s) |>
            mutate(series = "1人20件・話者を増やす")))
grid |> select(series, tokens, se_mixed, se_naive) |>
  mutate(across(where(is.numeric), \(x) round(x, 2)))

# --- チャンク: fig-se ---
long <- grid |>
  pivot_longer(c(se_mixed, se_naive), names_to = "model") |>
  mutate(model = factor(model, c("se_mixed", "se_naive"),
                        c("話者を考慮（混合モデル）",
                          "全トークンを独立とみなす（lm）")),
         series = factor(series, c("話者50名・トークンを増やす",
                                   "1人20件・話者を増やす")))
p <- ggplot(long, aes(tokens, value, linetype = model,
                      shape = series)) +
  geom_line(aes(group = interaction(model, series))) +
  geom_point(size = 2) +
  scale_x_log10() + scale_y_log10() +
  scale_shape_manual(values = c(16, 1), name = NULL) +
  scale_linetype_manual(values = c("solid", "dashed"), name = NULL) +
  guides(linetype = guide_legend(nrow = 1),
         shape = guide_legend(nrow = 1)) +
  theme(legend.box = "vertical", legend.spacing.y = unit(0, "pt")) +
  labs(x = "トークン総数（対数軸）",
       y = "条件の差の標準誤差\n（ms、対数軸）")
save_fig(p, "ch19-se-scaling", w = 4.2, h = 2.8)
keep("ch19.m_lo", 10, 0)
keep("ch19.m_hi", 320, 0)
keep("ch19.se_m_lo", grid$se_mixed[1], 2)
keep("ch19.se_m_hi", grid$se_mixed[4], 2)
keep("ch19.sd_slope_true2", 3, 0)

# == 効果量で大きさを判断する ==

# --- チャンク: effect-size ---
fe <- get(m_slp); vc <- as.data.frame(VarCorr(m_slp))
sd_res_hat <- vc$sdcor[vc$grp == "Residual"]
sd_slope_hat <- vc$sdcor[vc$grp == "speaker" & vc$var1 == "cond" &
                           is.na(vc$var2)]
sd_tot <- sd(corp$VOT)
spk_diff <- corp |> group_by(speaker, cond) |>
  summarise(m = mean(VOT)) |> summarise(diff = diff(m))
est <- fe[["Estimate"]]
ci90 <- est + c(-1, 1) * qt(0.95, fe[["df"]]) * fe[["Std. Error"]]
c(d_resid = est / sd_res_hat, d_total = est / sd_tot)
ci90
keep("ch19.est", fe[["Estimate"]], 2)
keep("ch19.sd_res_hat", sd_res_hat, 1)
keep("ch19.d_res", fe[["Estimate"]] / sd_res_hat, 2)
keep("ch19.sd_tot", sd_tot, 1)
keep("ch19.d_tot", fe[["Estimate"]] / sd_tot, 2)
keep("ch19.frac_small", abs(fe[["Estimate"]] / sd_res_hat) / 0.2 * 100, 0)
keep("ch19.sd_slope_hat", sd_slope_hat, 1)
keep("ch19.est2", fe[["Estimate"]], 1)
keep("ch19.pos_pct", mean(spk_diff$diff > 0) * 100, 0)
keep("ch19.ci90_lo", ci90[1], 2)
keep("ch19.ci90_hi", ci90[2], 2)

# == 話者を単位にしたブートストラップ ==

# --- チャンク: boot ---
set.seed(191)
y <- corp$VOT; g <- corp$cond > 0
est_tok <- replicate(500, { i <- sample.int(length(y), replace = TRUE)
                            mean(y[i][g[i]]) - mean(y[i][!g[i]]) })
est_spk <- replicate(5000, mean(sample(spk_diff$diff, replace = TRUE)))
# 1行目と同じ推定量（全トークンの平均の差）を、話者単位で再標本化する
tot <- corp |> group_by(speaker) |>
  summarise(s1 = sum(VOT[cond > 0]), n1 = sum(cond > 0),
            s0 = sum(VOT[cond < 0]), n0 = sum(cond < 0))
est_pool <- replicate(5000, {
  i <- sample(nrow(tot), replace = TRUE)
  sum(tot$s1[i]) / sum(tot$n1[i]) - sum(tot$s0[i]) / sum(tot$n0[i]) })
q <- c(.025, .975)
sm_b <- function(b) c(se = sd(b), quantile(b, q))
rbind(pooled_by_token = sm_b(est_tok),
      pooled_by_speaker = sm_b(est_pool),
      equal_by_speaker = sm_b(est_spk))
keep("ch19.pooled", mean(y[g]) - mean(y[!g]), 2)
keep("ch19.se_boot_tok", sd(est_tok), 2)
keep("ch19.se_boot_pool", sd(est_pool), 2)
keep("ch19.equal", mean(spk_diff$diff), 2)
keep("ch19.se_boot_spk", sd(est_spk), 2)
keep("ch19.est_m", get(m_slp)[["Estimate"]], 2)
keep("ch19.se_slp2", get(m_slp)[["Std. Error"]], 2)

# == 新しい話者に当てはまるか：話者を分けた交差検証 ==

# --- チャンク: cv ---
set.seed(192)
spk_ids <- levels(corp$speaker)
fold_spk <- sample(rep(1:5, length.out = length(spk_ids)))
corp$fold_spk <- fold_spk[match(corp$speaker, spk_ids)]
corp$fold_tok <- sample(rep(1:5, length.out = nrow(corp)))
cv_one <- function(fold_col) map_dfr(1:5, \(k) {
  is_te <- corp[[fold_col]] == k
  tr <- corp[!is_te, ]; te <- corp[is_te, ]
  f <- lmer(VOT ~ cond + (1 | speaker), data = tr)
  pred <- predict(f, newdata = te, allow.new.levels = TRUE)
  tibble(fold = k, rmse = sqrt(mean((te$VOT - pred)^2)),
         base = sqrt(mean((te$VOT - mean(tr$VOT))^2)),
         beta = fixef(f)[["cond"]])
})
cv_tok <- cv_one("fold_tok"); cv_spk <- cv_one("fold_spk")
rbind(token_split = colMeans(cv_tok[-1]),
      speaker_split = colMeans(cv_spk[-1]))
keep("ch19.rmse_tok", mean(cv_tok$rmse), 2)
keep("ch19.rmse_spk", mean(cv_spk$rmse), 2)
keep("ch19.rmse_base", mean(cv_spk$base), 2)
keep("ch19.beta_cv_min", min(cv_spk$beta), 2)
keep("ch19.beta_cv_max", max(cv_spk$beta), 2)
keep("ch19.est3", est, 1)

# == サブサンプリング感度分析 ==

# --- チャンク: subsample ---
set.seed(193)
sub_fit <- function(prop) {
  s <- sample(spk_ids, round(length(spk_ids) * prop))
  d <- filter(corp, speaker %in% s)
  f <- lmer(VOT ~ cond + (1 + cond | speaker), data = d)
  tibble(prop = prop, n_spk = length(s), est = get(f)[["Estimate"]],
         se = get(f)[["Std. Error"]])
}
sub <- map_dfr(rep(c(0.1, 0.25, 0.5, 0.75), each = 15), sub_fit)
sub_sum <- sub |> group_by(prop) |>
  summarise(n_spk = first(n_spk), mean_est = mean(est),
            sd_est = sd(est), mean_se = mean(se),
            pct_sig = mean(abs(est / se) > 1.96) * 100)
sub_sum

# --- チャンク: fig-sub ---
full_est <- get(m_slp)[["Estimate"]]
p <- ggplot(sub, aes(factor(n_spk), est)) +
  geom_hline(yintercept = full_est, linetype = "dashed",
             colour = "grey40") +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_point(shape = 1, size = 1.6,
             position = position_jitter(width = 0.12, height = 0)) +
  stat_summary(fun = mean, geom = "point", shape = 18, size = 3.5) +
  labs(x = "使った話者の数", y = "条件の差の推定値（ms）")
save_fig(p, "ch19-subsample", w = 3.92, h = 2.61)
keep("ch19.sub_min", min(sub$est[sub$prop == 0.1]), 1)
keep("ch19.sub_max", max(sub$est[sub$prop == 0.1]), 1)
keep("ch19.sub_sd10", sub_sum$sd_est[1], 2)
keep("ch19.sub_sd75", sub_sum$sd_est[4], 2)
keep("ch19.sig10", sub_sum$pct_sig[1], 0)
keep("ch19.sig75", sub_sum$pct_sig[4], 0)

# == 計算のスケーリング ==

# --- チャンク: scaling ---
big <- sim_corpus(seed = 1919, median_n = 400)
tm <- function(expr) system.time(expr)[["elapsed"]]
t_lmer <- tm(f1 <- lmer(VOT ~ cond + (1 + cond | speaker), data = big))
t_bam  <- tm(f2 <- bam(VOT ~ cond + s(speaker, bs = "re") +
                         s(speaker, cond, bs = "re"), data = big,
                       discrete = TRUE, nthreads = 1))
t_tmb  <- tm(f3 <- glmmTMB(VOT ~ cond + (1 + cond | speaker),
                           data = big, REML = TRUE))
est <- rbind(lmer = coef(summary(f1))["cond", 1:2],
             bam = summary(f2)$p.table["cond", 1:2],
             glmmTMB = summary(f3)$coefficients$cond["cond", 1:2])
cbind(round(est, 3), seconds = round(c(t_lmer, t_bam, t_tmb), 1))
keep("ch19.n_big", nrow(big), 0)
keep("ch19.big_est_lo", min(est[, 1]), 3)
keep("ch19.big_est_hi", max(est[, 1]), 3)
keep("ch19.big_se_lo", min(est[, 2]), 3)
keep("ch19.big_se_hi", max(est[, 2]), 3)

# --- チャンク: uncentered ---
corp$cond01 <- corp$cond + 0.5
f_u <- glmmTMB(VOT ~ cond01 + (1 + cond01 | speaker), data = corp)
se_u <- summary(f_u)$coefficients$cond["cond01", "Std. Error"]
c(uncentered = se_u, centered = get(m_slp)[["Std. Error"]])
keep("ch19.se_u", se_u, 2)
keep("ch19.se_c", get(m_slp)[["Std. Error"]], 2)

# == メモリに載らないデータ：Arrow と DuckDB ==

# --- チャンク: arrow-write ---
dir_ds <- file.path(tempdir(), "corpus_ds")
corp_pq <- corp |> mutate(group = as.integer(speaker) %% 4)
arrow::write_dataset(corp_pq, dir_ds, format = "parquet",
                     partitioning = "group")
head(list.files(dir_ds, recursive = TRUE), 4)
ds <- arrow::open_dataset(dir_ds)
by_spk <- ds |> group_by(speaker, cond) |>
  summarise(n = n(), mean_vot = mean(VOT)) |> collect()
dim(by_spk)

# --- チャンク: duckdb ---
con <- DBI::dbConnect(duckdb::duckdb())
q <- sprintf("SELECT speaker, cond, COUNT(*) AS n, AVG(VOT) AS mean_vot
              FROM read_parquet('%s/*/*.parquet')
              GROUP BY speaker, cond", dir_ds)
by_spk_sql <- DBI::dbGetQuery(con, q)
DBI::dbDisconnect(con, shutdown = TRUE)
chk <- inner_join(by_spk, by_spk_sql, by = c("speaker", "cond"))
c(rows_arrow = nrow(by_spk), rows_sql = nrow(by_spk_sql),
  max_abs_diff = max(abs(chk$mean_vot.x - chk$mean_vot.y)))
keep("ch19.n_files", length(list.files(dir_ds, recursive = TRUE)), 0)
keep("ch19.n_rows_pq", nrow(by_spk), 0)

# --- チャンク: corpus-procedure（本文では実行しない例） ---
# # 手元の測定値表（1行=1トークン）を話者ごとに分割して Parquet にする
# meas <- readr::read_csv("derived/measures.csv")   # 測定値の表
# arrow::write_dataset(meas, "derived/measures_pq",
#                      partitioning = "corpus")
# arrow::open_dataset("derived/measures_pq") |>
#   group_by(corpus, speaker, voicing) |>
#   summarise(n = n(), mean_vot = mean(vot_ms, na.rm = TRUE)) |> collect()

# == 持続時間が打ち切られるとき：生存時間分析 ==
keep("ch19.hr_true", exp(0.5), 2)

# --- チャンク: surv-sim ---
set.seed(194)
n_s <- 60; m_s <- 40
sp <- rep(seq_len(n_s), each = m_s); u <- rnorm(n_s, 0, 0.5)
wh <- rbinom(n_s * m_s, 1, 0.5)
rate <- exp(0.5 * wh + u[sp])
t_true <- 1100 * (-log(runif(n_s * m_s)) / rate)^(1 / 2)
lat <- tibble(speaker = factor(sp),
              type = factor(wh, labels = c("yn", "wh")),
              time = pmin(t_true, 1000),
              event = as.integer(t_true <= 1000), t_true = t_true)
c(n = nrow(lat), table(lat$type),
  censored_pct = round(100 * (1 - mean(lat$event)), 1))
keep("ch19.n_lat", nrow(lat), 0)
keep("ch19.n_yn", sum(lat$type == "yn"), 0)
keep("ch19.n_wh", sum(lat$type == "wh"), 0)
keep("ch19.cens_pct", 100 * (1 - mean(lat$event)), 0)

# --- チャンク: km ---
km <- survfit(Surv(time, event) ~ type, data = lat)
km

# --- チャンク: fig-km ---
km_df <- tibble(t = c(km$time), s = km$surv,
                type = rep(sub("type=", "", names(km$strata)), km$strata))
p <- ggplot(km_df, aes(t, 1 - s, linetype = type)) +
  geom_step(linewidth = 0.7) +
  scale_linetype_manual(values = c("solid", "dashed"),
                        name = "疑問文の型",
                        breaks = c("yn", "wh"),
                        labels = c("yes/no", "wh")) +
  labs(x = "質問の終わりからの時間（ms）", y = "返答が始まった割合")
save_fig(p, "ch19-km", w = 3.92, h = 2.61)

# --- チャンク: km-med ---
med <- summary(km)$table[, "median"]
sum(lat$type == "yn")
sum(lat$type == "wh")
keep("ch19.med_yn", med[[1]], 0)
keep("ch19.med_wh", med[[2]], 0)

# --- チャンク: cox ---
c0 <- coxph(Surv(time, event) ~ type, data = lat)
c1 <- coxph(Surv(time, event) ~ type + cluster(speaker), data = lat)
c2 <- coxph(Surv(time, event) ~ type + frailty(speaker), data = lat)
tab <- rbind(naive = c(coef(c0), summary(c0)$coef[, "se(coef)"]),
             cluster = c(coef(c1), summary(c1)$coef[, "robust se"]),
             frailty = c(coef(c2), summary(c2)$coef[1, "se(coef)"]))
colnames(tab) <- c("log_HR", "se"); round(tab, 3)

# --- チャンク: coxme ---
# 話者のランダム効果（フレイルティ）を混合モデルの書式で書く
c3 <- coxme::coxme(Surv(time, event) ~ type + (1 | speaker), data = lat)
sd_spk_cox <- sqrt(coxme::VarCorr(c3)$speaker[[1]])
c(log_HR = coxme::fixef(c3)[[1]], sd_speaker = sd_spk_cox)
keep("ch19.hr_naive", exp(tab[1, 1]), 2)
keep("ch19.hr_frail", exp(tab[3, 1]), 2)
keep("ch19.hr_true2", exp(0.5), 2)
keep("ch19.se_cox0", tab[1, 2], 3)
keep("ch19.se_cox1", tab[2, 2], 3)
keep("ch19.se_cox2", tab[3, 2], 3)
keep("ch19.hr_coxme", exp(coxme::fixef(c3)[[1]]), 2)
keep("ch19.sd_cox", sd_spk_cox, 2)
keep("ch19.sd_cox_true", 0.5, 1)

# --- チャンク: zph ---
cox.zph(c0)
keep_p("ch19.p_zph", cox.zph(c0)$table["type", "p"])

# == よくある誤り：話者を無視した信頼区間と、打ち切りの無視 ==
keep("ch19.cov_nspk", 40, 0)

# --- チャンク: coverage ---
set.seed(195)
cov_one <- function() {
  d <- sim_corpus(seed = sample.int(1e6, 1), n_speaker = 40,
                  median_n = 400, sd_log_n = 0.5)
  ci_lm <- confint(lm(VOT ~ cond, data = d))["cond", ]
  sd_ <- d |> group_by(speaker, cond) |> summarise(m = mean(VOT)) |>
    filter(n() == 2) |> summarise(diff = diff(m))
  ci_t <- t.test(sd_$diff)$conf.int
  c(naive = unname(ci_lm[1] <= 1 & 1 <= ci_lm[2]),
    speaker = ci_t[1] <= 1 & 1 <= ci_t[2])
}
cover <- rowMeans(replicate(200, cov_one()))
round(cover * 100, 1)
keep("ch19.cov_naive", cover[["naive"]] * 100, 0)
keep("ch19.cov_spk", cover[["speaker"]] * 100, 0)

# --- チャンク: naive-surv ---
naive_diff <- diff(tapply(lat$time, lat$type, mean))
event_only <- lat |> filter(event == 1)
drop_diff <- diff(tapply(event_only$time, event_only$type, mean))
true_diff <- diff(tapply(lat$t_true, lat$type, mean))
c(as_observed = unname(naive_diff), drop_censored = unname(drop_diff),
  truth = unname(true_diff))
keep("ch19.true_diff", true_diff, 0)
keep("ch19.naive_diff", naive_diff, 0)
keep("ch19.drop_diff", drop_diff, 0)
keep("ch19.naive_diff2", naive_diff, 0)
keep("ch19.drop_diff2", drop_diff, 0)

# == 実測データで確かめる（Lab B） ==

# --- チャンク: h95 ---
set.seed(196)
h95 <- load_h95() |> filter(group %in% c("男性", "女性")) |>
  filter(vowel %in% c("i", "e", "u", "o", "I", "E", "U", "V")) |>
  mutate(tense = vowel %in% c("i", "e", "u", "o"), log_dur = log(dur))
sp_d <- h95 |> group_by(speaker, tense) |>
  summarise(m = mean(log_dur)) |> summarise(diff = diff(m))
b_tok <- replicate(1000, {
  x <- h95[sample.int(nrow(h95), replace = TRUE), ]
  mean(x$log_dur[x$tense]) - mean(x$log_dur[!x$tense])
})
b_spk <- replicate(2000, mean(sample(sp_d$diff, replace = TRUE)))
q <- c(.025, .975)
rbind(token = quantile(b_tok, q), speaker = quantile(b_spk, q))
keep("ch19.h95_nspk", n_distinct(h95$speaker), 0)
keep("ch19.h95_n", nrow(h95), 0)
keep("ch19.h95_est", mean(sp_d$diff), 3)
keep("ch19.h95_w_tok", diff(quantile(b_tok, c(.025, .975))), 3)
keep("ch19.h95_w_spk", diff(quantile(b_spk, c(.025, .975))), 3)

# == 報告の書き方 ==
keep("ch19.r_nspk", nlevels(corp$speaker), 0)
keep("ch19.r_ntok", nrow(corp), 0)
keep("ch19.r_est", fe[["Estimate"]], 2)
keep("ch19.r_se", fe[["Std. Error"]], 2)
keep("ch19.r_lo", ci90[1], 2)
keep("ch19.r_hi", ci90[2], 2)
keep("ch19.r_d", fe[["Estimate"]] / sd_res_hat, 2)
keep("ch19.r_sdslope", sd_slope_hat, 1)
keep("ch19.r_equal", mean(spk_diff$diff), 2)
keep("ch19.r_seboot", sd(est_spk), 2)
keep("ch19.r_cvlo", min(cv_spk$beta), 2)
keep("ch19.r_cvhi", max(cv_spk$beta), 2)
keep("ch19.e_nspk", nlevels(corp$speaker), 0)
keep("ch19.e_ntok", nrow(corp), 0)
keep("ch19.e_est", fe[["Estimate"]], 2)
keep("ch19.e_se", fe[["Std. Error"]], 2)
keep("ch19.e_lo", ci90[1], 2)
keep("ch19.e_hi", ci90[2], 2)
keep("ch19.e_d", fe[["Estimate"]] / sd_res_hat, 2)
keep("ch19.e_sd", sd_slope_hat, 1)
keep("ch19.e_equal", mean(spk_diff$diff), 2)
keep("ch19.e_seboot", sd(est_spk), 2)

# == まとめ ==

# == 練習問題 ==

# == 文献案内 ==

# == 参考文献 ==
