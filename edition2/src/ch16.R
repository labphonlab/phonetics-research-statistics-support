# 測定誤差と欠測
# 『音声研究のための統計解析 ― R で学ぶ統計モデリングと再現可能な研究実践』第2版
# 付属コード。本文（地の文）は含まない。
# 実行は作業ディレクトリを edition2/ にして: Rscript src/ch16.R

# --- チャンク: setup ---
source("R/setup.R"); source("R/sim.R")
suppressPackageStartupMessages({
  library(lme4); library(lmerTest); library(irr); library(mice); library(brms)
})
dir.create("_cache/brms", recursive = TRUE, showWarnings = FALSE)

# == 本章の問い ==

# == 測定値は真値ではない ==

# == 評定者間の一致：kappa と ICC ==

# --- チャンク: ratings ---
sim_ratings <- function(seed = 16, n = 80) {
  set.seed(seed)
  z <- rnorm(n)                          # 発話の「明瞭さ」の真値
  cut4 <- function(s, shift = 0)                 # 4段階に区切る
    as.integer(cut(s + shift, c(-Inf, -1, 0, 1, Inf), labels = 1:4))
  e <- function() rnorm(n, 0, 0.5)                  # 評定のゆらぎ
  tibble(r1 = cut4(z + e()), r2 = cut4(z + e()),
         r3 = cut4(z + e(), shift = 0.8))           # r3 は甘い
}
rt <- sim_ratings()
agree12 <- mean(rt$r1 == rt$r2)
k12 <- kappa2(rt[, c("r1", "r2")])$value
k13 <- kappa2(rt[, c("r1", "r3")])$value
kw13 <- kappa2(rt[, c("r1", "r3")], weight = "squared")$value
c(agree = agree12, kappa = k12, kappa_r1r3 = k13, weighted_r1r3 = kw13)
keep("ch16.agree12", agree12, 2)
keep("ch16.k12", k12, 2)
keep("ch16.k13", k13, 2)
keep("ch16.kw13", kw13, 2)

# --- チャンク: icc ---
icc_s <- icc(rt, model = "twoway", type = "agreement", unit = "single")
icc_a <- icc(rt, model = "twoway", type = "agreement", unit = "average")
icc_c <- icc(rt, model = "twoway", type = "consistency",
             unit = "single")
c(single = icc_s$value, average = icc_a$value,
  consistency = icc_c$value)
keep("ch16.icc_s", icc_s$value, 2)
keep("ch16.icc_s_lo", icc_s$lbound, 2)
keep("ch16.icc_s_hi", icc_s$ubound, 2)
keep("ch16.icc_a", icc_a$value, 2)
keep("ch16.icc_c", icc_c$value, 2)

# == 自動測定と手動測定：Bland–Altman ==

# --- チャンク: ba ---
lmk <- sim_vot_landmarks(seed = 7, n = 400)
lmk <- lmk |>
  mutate(manual = pmax(t_voice, t_burst) * 1000,
         auto = seg_end * 1000, diff = auto - manual,
         avg = (auto + manual) / 2)
ba <- c(bias = mean(lmk$diff), sd = sd(lmk$diff))
loa <- ba[["bias"]] + qnorm(c(0.025, 0.975)) * ba[["sd"]]
n_out <- sum(lmk$diff < loa[1] | lmk$diff > loa[2])
cor_ba <- cor(lmk$auto, lmk$manual)

# --- チャンク: fig-ba ---
p <- ggplot(lmk, aes(avg, diff)) +
  geom_point(shape = 1, colour = "grey35", size = 1.2) +
  geom_hline(yintercept = ba[["bias"]], linewidth = 0.7) +
  geom_hline(yintercept = loa, linetype = "dashed", colour = "grey30") +
  labs(x = "2つの測定の平均（ms）", y = "差：MFA − 手動（ms）")
save_fig(p, "ch16-bland-altman", w = 3.92, h = 2.73)
keep("ch16.ba_bias", ba[["bias"]], 1)
keep("ch16.ba_sd", ba[["sd"]], 1)
keep("ch16.loa_lo", loa[1], 1)
keep("ch16.loa_hi", loa[2], 1)
keep("ch16.cor_ba", cor_ba, 4)
keep("ch16.n_out", n_out, 0)
keep("ch16.n_tot", nrow(lmk), 0)

# == 誤差は統計にどう伝わるか ==
keep("ch16.sd_b", ba[["sd"]], 1)
keep("ch16.sd_dur", sqrt(2) * ba[["sd"]], 1)

# --- チャンク: prop ---
sd_u <- sqrt(2) * ba[["sd"]]
one_rep <- function(n = 200, sd_u, sd_v, beta = 0.3) {
  x <- rnorm(n, 100, 25); y <- 5 + beta * x + rnorm(n, 0, 8)
  xo <- x + rnorm(n, 0, sd_u); yo <- y + rnorm(n, 0, sd_v)
  s <- function(f) coef(summary(f))[2, 1:2]
  c(true = s(lm(y ~ x)), pred = s(lm(y ~ xo)), resp = s(lm(yo ~ x)))
}
set.seed(16)
sims <- t(replicate(2000, one_rep(sd_u = sd_u, sd_v = sd_u)))
est <- sims[, grep("Estimate", colnames(sims))]
se <- sims[, grep("Std", colnames(sims))]
res <- rbind(slope = colMeans(est), se = colMeans(se))
colnames(res) <- c("誤差なし", "説明変数に誤差", "応答に誤差")
round(res, 3)

# --- チャンク: prop-values ---
lambda <- 25^2 / (25^2 + sd_u^2)
keep("ch16.slope_pred", mean(est[, 2]), 3)
keep("ch16.lambda", lambda, 2)
keep("ch16.slope_pred_th", 0.3 * lambda, 3)
keep("ch16.se_true", mean(se[, 1]), 3)
keep("ch16.se_pred", mean(se[, 2]), 3)
keep("ch16.slope_resp", mean(est[, 3]), 3)
keep("ch16.se_resp", mean(se[, 3]), 3)

# --- チャンク: cond ---
one_cond <- function(n = 100, bias = 6, sd_a = 12, sd_b = 20) {
  cond <- rep(0:1, each = n)
  dur <- 150 + 20 * cond + rnorm(2 * n, 0, 25)
  e_same <- rnorm(2 * n, 0, sd_a)
  e_sd <- rnorm(2 * n, 0, ifelse(cond == 1, sd_b, sd_a))
  s <- function(o) coef(summary(lm(o ~ cond)))[2, 1:2]
  c(same = s(dur + e_same), sd = s(dur + e_sd),
    bias = s(dur + e_sd + bias * cond))
}
set.seed(17)
sc <- t(replicate(2000, one_cond()))
eff <- colMeans(sc[, grep("Estimate", colnames(sc))])
round(eff, 2)
keep("ch16.eff_sd", eff[["sd.Estimate"]], 1)
keep("ch16.eff_bias", eff[["bias.Estimate"]], 1)

# == F0 抽出の誤り ==

# --- チャンク: octave ---
set.seed(18)
n <- 300
oct <- tibble(condition = rep(c("A", "B"), each = n),
              mu = if_else(condition == "A", 120, 128),
              f0 = rnorm(2 * n, mu, 12),
              p_err = if_else(condition == "A", 0.02, 0.10),
              err = rbinom(2 * n, 1, p_err),
              f0_obs = if_else(err == 1, f0 / 2, f0))
eff_true <- unname(diff(tapply(oct$f0, oct$condition, mean)))
eff_mean <- unname(diff(tapply(oct$f0_obs, oct$condition, mean)))
eff_med <- unname(diff(tapply(oct$f0_obs, oct$condition, median)))
lim <- median(oct$f0_obs)
ok <- oct$f0_obs > 0.75 * lim
eff_flt <- unname(diff(tapply(oct$f0_obs[ok], oct$condition[ok], mean)))
round(c(true = eff_true, mean = eff_mean, median = eff_med,
        filtered = eff_flt), 1)
keep("ch16.oct_true", eff_true, 1)
keep("ch16.oct_mean", eff_mean, 1)
keep("ch16.oct_med", eff_med, 1)
keep("ch16.oct_flt", eff_flt, 1)

# == 誤差を補正する ==

# --- チャンク: correct-data ---
set.seed(19)
n <- 200; x <- rnorm(n, 100, 25)
y <- 5 + 0.3 * x + rnorm(n, 0, 8)
xo <- x + rnorm(n, 0, sd_u)
xo2 <- (x + rnorm(n, 0, sd_u))[1:40]         # 40件を測り直す
sd_u_hat <- sd(xo[1:40] - xo2) / sqrt(2)
lam_hat <- 1 - sd_u_hat^2 / var(xo)
b_naive <- coef(lm(y ~ xo))[[2]]
b_rc <- b_naive / lam_hat
keep("ch16.sd_u_hat", sd_u_hat, 1)
keep("ch16.sd_u_true", sd_u, 1)
keep("ch16.lam_hat", lam_hat, 2)
keep("ch16.b_naive", b_naive, 3)
keep("ch16.b_rc", b_rc, 3)

# --- チャンク: simex ---
simex_slope <- function(y, xo, sd_u, lambdas = c(0, 0.5, 1, 1.5, 2),
                        B = 100) {
  b <- sapply(lambdas, function(l)
    mean(replicate(B, coef(lm(y ~ I(xo + rnorm(length(xo), 0,
                                     sd_u * sqrt(l)))))[[2]])))
  fit <- lm(b ~ lambdas + I(lambdas^2))
  list(b = b, lambdas = lambdas,
       corrected = predict(fit, data.frame(lambdas = -1))[[1]])
}
set.seed(20)
sx <- simex_slope(y, xo, sd_u_hat)
keep("ch16.b_simex", sx$corrected, 3)

# --- チャンク: brms-me ---
d_me <- data.frame(y = y, xo = xo, sdx = sd_u_hat)
fit_me <- brm(y ~ me(xo, sdx), data = d_me, chains = 4, iter = 2000,
              seed = 16, refresh = 0, silent = 2,
              file = "_cache/brms/ch16-me", file_refit = "on_change")
b_me <- fixef(fit_me)["mexosdx", ]
b_me
keep("ch16.b_me", b_me[["Estimate"]], 3)
keep("ch16.b_me_lo", b_me[["Q2.5"]], 2)
keep("ch16.b_me_hi", b_me[["Q97.5"]], 2)

# == 欠測のメカニズム ==

# == 抽出の失敗は、きしみ声の結果ではない ==

# --- チャンク: sim-fail ---
sim_f0_fail <- function(seed = 16, n_spk = 30, n_item = 30) {
  set.seed(seed)
  pos <- c("medial", "final")
  d <- expand_grid(speaker = factor(sprintf("S%02d", 1:n_spk)),
                   item = 1:n_item, condition = factor(pos, pos))
  spk <- tibble(speaker = levels(d$speaker),
                f0_spk = rnorm(n_spk, 0, 15),
                noisy = rep(c(0, 1), length.out = n_spk),
                floor = rep(c(75, 100), each = n_spk / 2))
  d |> left_join(spk, by = "speaker") |>
    mutate(creak = rbinom(n(), 1, if_else(condition == "final",
                                          0.45, 0.15)),
           f0_true = 120 + f0_spk - 35 * creak + rnorm(n(), 0, 12),
           p_fail = plogis(-3.2 + 2 * creak + 1.3 * noisy +
                             2.5 * (f0_true < floor)),
           failed = rbinom(n(), 1, p_fail),
           creak_aud = rbinom(n(), 1, if_else(creak == 1, 0.9, 0.1)),
           cpp = 20 - 4 * creak - 2 * noisy + rnorm(n(), 0, 2.5),
           f0_obs = if_else(failed == 1, NA_real_, f0_true))
}
fl <- sim_f0_fail()
stopifnot(table(fl$speaker, fl$item, fl$condition) == 1)  # 交差の確認

# --- チャンク: fail-rates ---
rate <- fl |> group_by(condition) |>
  summarise(fail = mean(failed), creak = mean(creak))
rate_ns <- fl |> group_by(noisy, condition) |>
  summarise(fail = mean(failed), creak = mean(creak), .groups = "drop")
rate
rate_ns

# --- チャンク: fail-values ---
fin <- rate[rate$condition == "final", ]; med <- rate[rate$condition == "medial", ]
r_ns <- function(nz, cd) rate_ns[rate_ns$noisy == nz & rate_ns$condition == cd, ]
keep("ch16.fail_fin", 100 * fin$fail, 1)
keep("ch16.fail_med", 100 * med$fail, 1)
keep("ch16.fail_diff", 100 * (fin$fail - med$fail), 1)
keep("ch16.creak_diff", 100 * (fin$creak - med$creak), 1)
keep("ch16.fail_noisy_med", 100 * r_ns(1, "medial")$fail, 1)
keep("ch16.fail_clean_fin", 100 * r_ns(0, "final")$fail, 1)
keep("ch16.creak_noisy_med", 100 * r_ns(1, "medial")$creak, 1)
keep("ch16.creak_clean_fin", 100 * r_ns(0, "final")$creak, 1)

# --- チャンク: fail-glmm ---
m_f0 <- glmer(failed ~ condition + (1 | speaker), family = binomial,
              data = fl)
m_f1 <- glmer(failed ~ condition + creak_aud + cpp + noisy +
                factor(floor) + (1 | speaker),
              family = binomial, data = fl)
rbind(crude = fixef(m_f0), adjusted = fixef(m_f1)[names(fixef(m_f0))])

# --- チャンク: fail-glmm-values ---
or_crude <- exp(fixef(m_f0)[["conditionfinal"]])
or_adj <- exp(fixef(m_f1)[["conditionfinal"]])
or_creak <- exp(fixef(m_f1)[["creak_aud"]])
or_noisy <- exp(fixef(m_f1)[["noisy"]])
# 照合用：生成に使ったきしみ声そのもの（実データには無い）を入れる
m_f2 <- glmer(failed ~ condition + creak + noisy + factor(floor) +
                (1 | speaker), family = binomial, data = fl)
or_true <- exp(fixef(m_f2)[["conditionfinal"]])
keep("ch16.or_crude", or_crude, 2)
keep("ch16.or_adj", or_adj, 2)
keep("ch16.or_true", or_true, 2)
keep("ch16.or_adj2", or_adj, 2)
keep("ch16.or_creak", or_creak, 2)
keep("ch16.or_noisy", or_noisy, 2)

# == 多重代入と感度分析 ==

# --- チャンク: mi ---
cc <- function(dd, y) coef(summary(lmer(reformulate("condition", y) |>
  update(. ~ . + (1 | speaker)), data = dd)))["conditionfinal", 1:2]
b_full <- cc(fl, "f0_true"); b_cc <- cc(fl, "f0_obs")
dd <- data.frame(final = as.numeric(fl$condition == "final"),
                 f0 = fl$f0_obs, creak_aud = fl$creak_aud, cpp = fl$cpp,
                 model.matrix(~ speaker, fl)[, -1])   # 話者のダミー変数
set.seed(21)
imp <- mice(dd, m = 20, method = c("", "pmm", rep("", ncol(dd) - 2)),
            printFlag = FALSE)
fit_i <- function(x) lmer(f0 ~ final + (1 | speaker),
                          data = transform(x, speaker = fl$speaker))
fits <- lapply(1:imp$m, function(i) fit_i(complete(imp, i)))
pooled <- summary(pool(fits))
b_mi <- pooled[pooled$term == "final", ]
keep("ch16.b_full", b_full[["Estimate"]], 1)
keep("ch16.b_cc", b_cc[["Estimate"]], 1)
keep("ch16.shrink", 100 * (1 - b_cc[["Estimate"]] / b_full[["Estimate"]]), 0)
keep("ch16.b_mi", b_mi$estimate, 1)
keep("ch16.se_mi", b_mi$std.error, 1)

# --- チャンク: delta ---
delta_fit <- function(delta) {
  idx <- is.na(dd$f0) & dd$final == 1          # 失敗した文末のトークン
  fits <- lapply(1:imp$m, function(i) {
    x <- complete(imp, i); x$f0[idx] <- x$f0[idx] + delta
    fit_i(x)
  })
  s <- summary(pool(fits))
  s[s$term == "final", c("estimate", "std.error")]
}
deltas <- seq(-30, 30, by = 10)
tip <- do.call(rbind, lapply(deltas, delta_fit))
tip$delta <- deltas
z95 <- qnorm(0.975)
tip$lo <- tip$estimate - z95 * tip$std.error
tip$hi <- tip$estimate + z95 * tip$std.error
tip[, c("delta", "estimate", "lo", "hi")]

# --- チャンク: fig-tip ---
p <- ggplot(tip, aes(delta, estimate)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey80", alpha = 0.7) +
  geom_line(linewidth = 0.7) + geom_point(shape = 16, size = 1.8) +
  labs(x = "補った値に足すずれ δ（Hz）", y = "文末 − 文中の F0 差（Hz）")
save_fig(p, "ch16-tipping", w = 3.92, h = 2.64)

# --- チャンク: tip-values ---
tp <- approx(tip$estimate, tip$delta, xout = 0)$y
tp_lo <- approx(tip$hi, tip$delta, xout = 0)$y
keep("ch16.tip_lo_est", min(tip$estimate), 1)
keep("ch16.tip_hi_est", max(tip$estimate), 1)
keep("ch16.tp_lo", tp_lo, 0)
keep("ch16.tp_lo2", tp_lo, 0)

# == よくある誤り：失敗を除いて平均し、失敗率を声質と読む ==
keep("ch16.shrink2", 100 * (1 - b_cc[["Estimate"]] / b_full[["Estimate"]]), 0)

# == 実測データで確かめる（Lab B） ==

# --- チャンク: pb52 ---
pb <- load_pb52() |> select(speaker, vowel, repetition, f1) |>
  pivot_wider(names_from = repetition, values_from = f1,
              names_prefix = "r")
d_pb <- pb$r2 - pb$r1
bias_pb <- mean(d_pb); sd_pb <- sd(d_pb)
icc_v <- sapply(levels(pb$vowel), function(v) icc(
  pb[pb$vowel == v, c("r1", "r2")], model = "twoway",
  type = "agreement", unit = "single")$value)
round(range(icc_v), 2)
keep("ch16.pb_n", nrow(pb), 0)
keep("ch16.pb_bias", bias_pb, 1)
keep("ch16.pb_sd", sd_pb, 1)
keep("ch16.pb_lo", bias_pb + qnorm(0.025) * sd_pb, 0)
keep("ch16.pb_hi", bias_pb + qnorm(0.975) * sd_pb, 0)
keep("ch16.pb_sdu", sd_pb / sqrt(2), 1)
keep("ch16.pb_icc_lo", min(icc_v), 2)
keep("ch16.pb_icc_hi", max(icc_v), 2)

# == 報告の書き方 ==
keep("ch16.rep_bias", ba[["bias"]], 1)
keep("ch16.rep_sd", ba[["sd"]], 1)
keep("ch16.rep_lo", loa[1], 1)
keep("ch16.rep_hi", loa[2], 1)
keep("ch16.rep_fail", 100 * mean(fl$failed), 1)
keep("ch16.rep_mi", b_mi$estimate, 1)
keep("ch16.rep_mi_se", b_mi$std.error, 1)
keep("ch16.rep_tp", tp_lo, 0)
keep("ch16.rep_bias_en", ba[["bias"]], 1)
keep("ch16.rep_sd_en", ba[["sd"]], 1)
keep("ch16.rep_lo_en", loa[1], 1)
keep("ch16.rep_hi_en", loa[2], 1)
keep("ch16.rep_fail_en", 100 * mean(fl$failed), 1)
keep("ch16.rep_mi_en", b_mi$estimate, 1)
keep("ch16.rep_mi_se_en", b_mi$std.error, 1)
keep("ch16.rep_tp_en", tp_lo, 0)

# == まとめ ==

# == 練習問題 ==

# == 文献案内 ==

# == 参考文献 ==
