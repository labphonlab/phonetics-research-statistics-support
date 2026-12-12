# ベイズ階層モデルと Bayesian workflow
# 『音声研究のための統計解析 ― R で学ぶ統計モデリングと再現可能な研究実践』第2版
# 付属コード。本文（地の文）は含まない。
# 実行は作業ディレクトリを edition2/ にして: Rscript src/ch10.R

# --- チャンク: setup ---
source("R/setup.R"); source("R/sim.R")
suppressPackageStartupMessages({
  library(brms); library(bayesplot); library(posterior)
  library(loo); library(patchwork)
})
dir.create("_cache/brms", recursive = TRUE, showWarnings = FALSE)
bayesplot::color_scheme_set("gray")

# == 本章の問い ==

# == ベイズ推定は何に答えるのか ==

# == データと、生成の母数 ==

# --- チャンク: data ---
vot <- sim_vot()
truth <- attr(vot, "truth")
c(n_obs = nrow(vot), n_speaker = nlevels(vot$speaker),
  n_word = nlevels(vot$word))
keep("ch10.n_spk", nlevels(vot$speaker), 0)
keep("ch10.n_word", nlevels(vot$word), 0)
keep("ch10.n_obs", nrow(vot), 0)
keep("ch10.truth_b", truth$b_voiceless, 0)
keep("ch10.truth_sdslope", truth$sd_slope, 0)
keep("ch10.truth_sdv", truth$sd_resid_voiced, 0)
keep("ch10.truth_sdvl", truth$sd_resid_voiceless, 0)

# --- チャンク: formula ---
f_main <- bf(VOT ~ condition + (1 + condition | speaker) +
               (1 | word))

# --- チャンク: fit-helper ---
fit_brm <- function(name, ..., iter = 2000, warmup = 1000) {
  brm(..., chains = 4, cores = 4, iter = iter, warmup = warmup,
      seed = 1009, refresh = 0, silent = 2,
      file = file.path("_cache/brms", paste0("ch10-", name)),
      file_refit = "on_change")
}

# == 事前分布と事前予測チェック ==

# --- チャンク: priors ---
pr_naive <- c(prior(normal(0, 100), class = Intercept),
              prior(normal(0, 100), class = b),
              prior(exponential(0.01), class = sd),
              prior(exponential(0.01), class = sigma),
              prior(lkj(2), class = cor))
pr_weak <- c(prior(normal(30, 30), class = Intercept),
             prior(normal(0, 30), class = b),
             prior(exponential(0.1), class = sd),
             prior(exponential(0.1), class = sigma),
             prior(lkj(2), class = cor))

# --- チャンク: prior-only ---
m_slope <- fit_brm("slope", f_main, data = vot, prior = pr_weak,
                   control = list(adapt_delta = 0.99))
pp_weak <- update(m_slope, sample_prior = "only",
  seed = 1009, refresh = 0, silent = 2, cores = 4,
  file = "_cache/brms/ch10-prior-weak", file_refit = "on_change")
pp_naive <- fit_brm("prior-naive", f_main, data = vot,
                    prior = pr_naive, sample_prior = "only")
y_w <- posterior_predict(pp_weak, ndraws = 1000)
y_n <- posterior_predict(pp_naive, ndraws = 1000)

# --- チャンク: prior-values ---
rng <- function(y) quantile(y, c(0.025, 0.975))
out <- function(y) 100 * mean(abs(y) > 300)
keep("ch10.pn_lo", rng(y_n)[1], 0)
keep("ch10.pn_hi", rng(y_n)[2], 0)
keep("ch10.pw_lo", rng(y_w)[1], 0)
keep("ch10.pw_hi", rng(y_w)[2], 0)
keep("ch10.pn_out", out(y_n), 0)
keep("ch10.pw_out", out(y_w), 1)

# --- チャンク: fig-prior ---
dp <- bind_rows(
  tibble(prior = "広い事前分布", y = as.vector(y_n)),
  tibble(prior = "尺度を考えた事前分布", y = as.vector(y_w)))
p <- ggplot(dp, aes(y)) +
  geom_histogram(binwidth = 10, fill = "grey60", colour = "grey30",
                 linewidth = 0.47) +
  facet_wrap(~ prior, ncol = 1, scales = "free_y") +
  coord_cartesian(xlim = c(-300, 300)) +
  labs(x = "事前予測の VOT（ms）", y = "度数")
save_fig(p, "ch10-prior-predictive", w = 3.92, h = 2.71)

# == 当てはめと収束の診断 ==

# --- チャンク: diag ---
vars <- c("b_Intercept", "b_conditionvoiceless",
          "sd_speaker__Intercept", "sd_speaker__conditionvoiceless",
          "sd_word__Intercept", "sigma")
dr <- as_draws_df(m_slope)
sm <- summarise_draws(dr, "rhat", "ess_bulk", "ess_tail") |>
  filter(variable != "lp__")
sm |> filter(variable %in% vars) |> print(digits = 3)
np <- nuts_params(m_slope)
c(divergent = sum(np$Value[np$Parameter == "divergent__"]),
  max_rhat = max(sm$rhat, na.rm = TRUE),
  min_ess = min(sm$ess_bulk, sm$ess_tail, na.rm = TRUE))

# --- チャンク: diag-values ---
n_div <- sum(np$Value[np$Parameter == "divergent__"])
keep("ch10.max_rhat", max(sm$rhat, na.rm = TRUE), 3)
keep("ch10.min_ess", min(sm$ess_bulk, sm$ess_tail, na.rm = TRUE), 0)
keep("ch10.n_div", n_div, 0)

# --- チャンク: fig-trace ---
p <- mcmc_trace(m_slope, pars = c("b_conditionvoiceless",
  "sd_speaker__conditionvoiceless"), facet_args = list(ncol = 1)) +
  theme_book() + theme(legend.position = "none")
save_fig(p, "ch10-trace", w = 4.2, h = 2.64)

# == 事後予測チェックとモデルの修正 ==

# --- チャンク: ppc-stat ---
yrep <- posterior_predict(m_slope, ndraws = 1000)
sd_by <- function(y) tapply(y, vot$condition, sd)
sd_obs <- sd_by(vot$VOT)
sd_rep <- t(apply(yrep, 1, sd_by))
ppp <- colMeans(sweep(sd_rep, 2, sd_obs) >= 0)
rbind(observed = sd_obs, rep_mean = colMeans(sd_rep), ppp = ppp)
keep("ch10.sd_obs_vd", sd_obs[["voiced"]], 1)
keep("ch10.sd_obs_vl", sd_obs[["voiceless"]], 1)
keep("ch10.sd_rep_vd", colMeans(sd_rep)[["voiced"]], 1)
keep("ch10.sd_rep_vl", colMeans(sd_rep)[["voiceless"]], 1)
keep("ch10.ppp_vd", ppp[["voiced"]], 2)
keep("ch10.ppp_vl", ppp[["voiceless"]], 2)

# --- チャンク: fig-ppc ---
p1 <- ppc_dens_overlay(vot$VOT, yrep[1:40, ]) + theme_book() +
  labs(x = "VOT（ms）")
p2 <- ppc_stat_grouped(vot$VOT, yrep, group = vot$condition,
                       stat = "sd") + theme_book() +
  theme(legend.position = "none")
save_fig(p1 / p2, "ch10-ppc", w = 4.48, h = 3.82)

# --- チャンク: fit-het ---
f_het <- bf(VOT ~ condition + (1 + condition | speaker) +
              (1 | word), sigma ~ condition)
pr_het <- c(pr_weak[pr_weak$class != "sigma", ],
  prior(normal(1.6, 1), class = Intercept, dpar = sigma),
  prior(normal(0, 1), class = b, dpar = sigma))
m_het <- fit_brm("het", f_het, data = vot, prior = pr_het,
                 control = list(adapt_delta = 0.99))

# --- チャンク: ppc-het ---
yrep2 <- posterior_predict(m_het, ndraws = 1000)
sd_rep2 <- t(apply(yrep2, 1, sd_by))
ppp2 <- colMeans(sweep(sd_rep2, 2, sd_obs) >= 0)
np2 <- nuts_params(m_het)
rh2 <- summarise_draws(as_draws_df(m_het), "rhat", "ess_bulk",
  "ess_tail") |> filter(variable != "lp__")
c(ppp2, divergent = sum(np2$Value[np2$Parameter == "divergent__"]),
  max_rhat = max(rh2$rhat, na.rm = TRUE))
keep("ch10.ppp2_vd", ppp2[["voiced"]], 2)
keep("ch10.ppp2_vl", ppp2[["voiceless"]], 2)
keep("ch10.n_div2", sum(np2$Value[np2$Parameter == "divergent__"]), 0)
keep("ch10.max_rhat2", max(rh2$rhat, na.rm = TRUE), 3)

# == 生成の母数、標本での値、事後平均 ==
keep("ch10.b_truth", truth$b_voiceless, 0)

# --- チャンク: realized ---
set.seed(42)   # sim_vot() と同じ種・同じ順序で引く
spk_int <- rnorm(10, 0, truth$sd_speaker)
spk_slope <- rnorm(10, 0, truth$sd_slope)
word_int <- rnorm(20, 0, truth$sd_word)
wid <- as.integer(sub("word_", "", vot$word))
spk <- as.integer(sub("S", "", vot$speaker))
vl <- vot$condition == "voiceless"
vl_words <- unique(wid[vl]); vd_words <- unique(wid[!vl])
real_b <- truth$b_voiceless + mean(spk_slope) +
  mean(word_int[vl_words]) - mean(word_int[vd_words])
mu <- truth$b0 + spk_int[spk] + word_int[wid] +
  ifelse(vl, truth$b_voiceless + spk_slope[spk], 0)
res_sd <- tapply(vot$VOT - mu, vot$condition, sd)
c(real_b = real_b, res_sd)
keep("ch10.real_b", real_b, 1)
keep("ch10.real_slope", mean(spk_slope), 1)
keep("ch10.real_word", mean(word_int[vl_words]) - mean(word_int[vd_words]), 1)
keep("ch10.res_sd_vd", res_sd[["voiced"]], 1)
keep("ch10.res_sd_vl", res_sd[["voiceless"]], 1)

# --- チャンク: posterior-b ---
dr <- as_draws_df(m_het)
b_post <- dr$b_conditionvoiceless
raw_diff <- diff(tapply(vot$VOT, vot$condition, mean))
c(posterior_mean = mean(b_post), quantile(b_post, c(0.025, 0.975)),
  raw_mean_diff = unname(raw_diff))
keep("ch10.b_post", mean(b_post), 1)
keep("ch10.b_lo", quantile(b_post, 0.025), 1)
keep("ch10.b_hi", quantile(b_post, 0.975), 1)
keep("ch10.raw_diff", raw_diff, 1)

# --- チャンク: fig-three ---
p <- ggplot(tibble(b = b_post), aes(b)) +
  geom_density(fill = "grey85", colour = "grey30") +
  geom_vline(aes(xintercept = truth$b_voiceless, linetype = "生成の母数"),
             linewidth = 0.8) +
  geom_vline(aes(xintercept = real_b, linetype = "標本で実現した値"),
             linewidth = 0.8) +
  geom_vline(aes(xintercept = mean(b_post), linetype = "事後平均"),
             linewidth = 0.8) +
  scale_linetype_manual(values = c("solid", "dashed", "dotted"),
                        name = NULL) +
  labs(x = "無声と有声の VOT の差（ms）", y = "事後密度")
save_fig(p, "ch10-three-values", w = 4.2, h = 2.58)

# --- チャンク: recovery ---
sg_vd <- exp(dr$b_sigma_Intercept)
sg_vl <- exp(dr$b_sigma_Intercept + dr$b_sigma_conditionvoiceless)
post <- list(b = b_post,
  sd_slope = dr$sd_speaker__conditionvoiceless,
  sd_int = dr$sd_speaker__Intercept, sd_word = dr$sd_word__Intercept,
  sigma_vd = sg_vd, sigma_vl = sg_vl)
rec <- tibble(
  parameter = names(post),
  generating = c(truth$b_voiceless, truth$sd_slope, truth$sd_speaker,
                 truth$sd_word, truth$sd_resid_voiced,
                 truth$sd_resid_voiceless),
  realized = c(real_b, sd(spk_slope), sd(spk_int), sd(word_int),
               res_sd[["voiced"]], res_sd[["voiceless"]]),
  post_mean = sapply(post, mean),
  lower = sapply(post, quantile, 0.025),
  upper = sapply(post, quantile, 0.975))
print(rec |> mutate(across(where(is.numeric), ~ round(.x, 1))))

# --- チャンク: rec-values ---
n_cover <- sum(rec$generating >= rec$lower & rec$generating <= rec$upper)
n_cover_real <- sum(rec$realized >= rec$lower & rec$realized <= rec$upper)
keep("ch10.n_cover", n_cover, 0)
keep("ch10.n_cover_real", n_cover_real, 0)
keep("ch10.sdslope_gen", truth$sd_slope, 0)
keep("ch10.sdslope_real", sd(spk_slope), 1)
keep("ch10.sdslope_post", mean(post$sd_slope), 1)

# == 事前分布の感度 ==

# --- チャンク: sens ---
mk <- function(b_sd, sd_rate)
  c(pr_het[!(pr_het$class %in% c("b", "sd") & pr_het$dpar == ""), ],
    prior_string(sprintf("normal(0, %s)", b_sd), class = "b"),
    prior_string(sprintf("exponential(%s)", sd_rate), class = "sd"))
m_wide <- fit_brm("het-wide", f_het, data = vot, prior = mk(100, 0.01),
                  control = list(adapt_delta = 0.9))
m_narrow <- fit_brm("het-narrow", f_het, data = vot,
                    prior = mk(10, 0.3),
                    control = list(adapt_delta = 0.9))

# --- チャンク: sens-tab ---
sens <- function(m, label) {
  d <- as_draws_df(m)
  tibble(prior = label, b_mean = mean(d$b_conditionvoiceless),
         b_lo = quantile(d$b_conditionvoiceless, 0.025),
         b_hi = quantile(d$b_conditionvoiceless, 0.975),
         sd_slope = mean(d$sd_speaker__conditionvoiceless))
}
sens_tab <- bind_rows(sens(m_wide, "wide"), sens(m_het, "base"),
                      sens(m_narrow, "narrow"))
print(sens_tab |> mutate(across(where(is.numeric), ~ round(.x, 1))))
keep("ch10.sens_wide", sens_tab$b_mean[1], 1)
keep("ch10.sens_base", sens_tab$b_mean[2], 1)
keep("ch10.sens_narrow", sens_tab$b_mean[3], 1)
keep("ch10.sens_pull", sens_tab$b_mean[2] - sens_tab$b_mean[3], 1)

# == 新しい話者の予測 ==

# --- チャンク: newspk ---
nd <- tibble(condition = factor(c("voiced", "voiceless"),
                                levels(vot$condition)),
             speaker = "new", word = c("new1", "new2"))
ep_avg <- posterior_epred(m_het, newdata = nd, re_formula = NA)
ep_spk <- posterior_epred(m_het, newdata = nd,
  re_formula = ~ (1 + condition | speaker),
  allow_new_levels = TRUE, sample_new_levels = "gaussian")
y_new <- posterior_predict(m_het, newdata = nd,
  allow_new_levels = TRUE, sample_new_levels = "gaussian")
dif <- tibble(avg = ep_avg[, 2] - ep_avg[, 1],
              new_spk = ep_spk[, 2] - ep_spk[, 1],
              new_obs = y_new[, 2] - y_new[, 1])
round(sapply(dif, quantile, c(0.025, 0.5, 0.975)), 1)

# --- チャンク: newspk-values ---
qs <- sapply(dif, quantile, c(0.025, 0.975))
gen_obs <- sqrt(truth$sd_slope^2 + 2 * truth$sd_word^2 +
  truth$sd_resid_voiced^2 + truth$sd_resid_voiceless^2)
gen_spk <- truth$sd_slope
keep("ch10.q_avg_lo", qs[1, "avg"], 1)
keep("ch10.q_avg_hi", qs[2, "avg"], 1)
keep("ch10.q_spk_lo", qs[1, "new_spk"], 1)
keep("ch10.q_spk_hi", qs[2, "new_spk"], 1)
keep("ch10.q_obs_lo", qs[1, "new_obs"], 1)
keep("ch10.q_obs_hi", qs[2, "new_obs"], 1)
keep("ch10.gen_spk_w", 1.96 * gen_spk, 1)
keep("ch10.gen_obs_w", 1.96 * gen_obs, 1)

# --- チャンク: fig-newspk ---
dl <- pivot_longer(dif, everything(), names_to = "target",
  values_to = "diff") |>
  mutate(target = factor(target, c("avg", "new_spk", "new_obs"),
    c("平均的な話者", "新しい話者", "新しい発話")))
p <- ggplot(dl, aes(diff, linetype = target)) +
  geom_density(linewidth = 0.8) +
  geom_vline(xintercept = truth$b_voiceless, colour = "grey50") +
  scale_linetype_manual(values = c("solid", "dashed", "dotted"),
                        name = NULL) +
  labs(x = "無声 − 有声の VOT の差（ms）", y = "予測密度")
p <- p + theme(plot.margin = margin(5.5, 10, 5.5, 5.5))
save_fig(p, "ch10-new-speaker", w = 4.2, h = 2.58)

# == モデル比較：LOO と話者単位の交差検証 ==

# --- チャンク: fit-int ---
pr_int <- pr_weak[pr_weak$class != "cor", ]
m_int <- fit_brm("int", bf(VOT ~ condition + (1 | speaker) +
                             (1 | word)), data = vot, prior = pr_int,
                 control = list(adapt_delta = 0.9))

# --- チャンク: loo ---
models <- list(int = m_int, slope = m_slope, het = m_het)
loos <- lapply(models, loo)
loo_compare(loos)

# --- チャンク: kfold ---
folds <- loo::kfold_split_grouped(K = 10, x = vot$speaker)
sig <- paste(sapply(models, function(m)
  round(sum(as_draws_matrix(m)[1:20, 1]), 5)), collapse = "_")
kf_file <- "_cache/brms/ch10-kfold.rds"
same <- file.exists(kf_file) && identical(readRDS(kf_file)$sig, sig)
kf <- if (same) readRDS(kf_file)$kf else {
  op <- options(mc.cores = 4, future.globals.maxSize = 4 * 1024^3)
  kf <- lapply(models, kfold, folds = folds)
  options(op); saveRDS(list(sig = sig, kf = kf), kf_file); kf }
loo_compare(kf)

# --- チャンク: cv-values ---
lc <- as.data.frame(loo_compare(loos))
kc <- as.data.frame(loo_compare(kf))
row_of <- function(d, m) d[d$model == m, ]
pw <- sapply(kf, function(k) k$pointwise[, "elpd_kfold"])
se_spk <- function(a, b) {   # 話者ごとに差を合計してから標準誤差を出す
  d <- tapply(pw[, a] - pw[, b], vot$speaker, sum)
  sqrt(length(d) * var(d))
}
keep("ch10.loo_best", lc$model[1], 0)
keep("ch10.loo_second", lc$model[2], 0)
keep("ch10.loo_gap", abs(lc$elpd_diff[2]), 1)
keep("ch10.loo_gap_se", lc$se_diff[2], 1)
keep("ch10.pareto_max", max(sapply(loos, function(l) max(pareto_k_values(l)))), 2)
keep("ch10.pareto_n", sum(sapply(loos, function(l) sum(pareto_k_values(l) > 0.7))), 0)
keep("ch10.cv_best", kc$model[1], 0)
keep("ch10.cv_second", kc$model[2], 0)
keep("ch10.kf_gap", abs(kc$elpd_diff[2]), 1)
keep("ch10.kf_gap_se", kc$se_diff[2], 1)
keep("ch10.kf_gap_se_spk", se_spk("het", "slope"), 1)
keep("ch10.kf_int_gap", abs(row_of(kc, "int")$elpd_diff), 1)
keep("ch10.kf_int_se", row_of(kc, "int")$se_diff, 1)
keep("ch10.kf_int_se_spk", se_spk("het", "int"), 1)

# == よくある誤り：診断を見ずに結果を読む ==

# --- チャンク: short ---
m_short <- suppressWarnings(update(m_slope, iter = 200, warmup = 100,
  seed = 2, refresh = 0, silent = 2, cores = 4,
  file = "_cache/brms/ch10-short", file_refit = "on_change"))
sm_s <- summarise_draws(as_draws_df(m_short), "rhat", "ess_bulk")
sm_s |> filter(variable %in% vars[c(2, 4)]) |> print(digits = 3)

# --- チャンク: short-values ---
np_s <- nuts_params(m_short)
b_s <- as_draws_df(m_short)$b_conditionvoiceless
keep("ch10.short_rhat", sm_s$rhat[sm_s$variable == "b_conditionvoiceless"], 3)
keep("ch10.short_ess", sm_s$ess_bulk[sm_s$variable == "b_conditionvoiceless"], 0)
keep("ch10.short_ess_sd", sm_s$ess_bulk[sm_s$variable == "sd_speaker__conditionvoiceless"], 0)
keep("ch10.short_b", mean(b_s), 1)

# == 実測データで確かめる（Lab B） ==

# --- チャンク: h95 ---
h95 <- load_h95() |>
  filter(group %in% c("男性", "女性"),
         vowel %in% c("i", "e", "u", "o", "I", "E", "U", "V")) |>
  mutate(tense = factor(if_else(vowel %in% c("i", "e", "u", "o"),
                                "tense", "lax"), c("lax", "tense")),
         log_dur = log(dur), vowel = factor(vowel))
pr_h <- c(prior(normal(5.5, 1), class = Intercept),
          prior(normal(0, 0.5), class = b),
          prior(exponential(5), class = sd),
          prior(exponential(5), class = sigma),
          prior(lkj(2), class = cor))
m_h <- fit_brm("h95", bf(log_dur ~ tense + (1 + tense | speaker) +
  (1 | vowel)), data = h95, prior = pr_h, iter = 4000,
  warmup = 2000, control = list(adapt_delta = 0.95))
d_h <- as_draws_df(m_h)
ratio <- exp(d_h$b_tensetense)
c(mean = mean(ratio), quantile(ratio, c(0.025, 0.975)))

# --- チャンク: h95-values ---
sm_h <- summarise_draws(d_h, "rhat", "ess_bulk", "ess_tail")
keep("ch10.h95_ratio", mean(ratio), 2)
keep("ch10.h95_lo", quantile(ratio, 0.025), 2)
keep("ch10.h95_hi", quantile(ratio, 0.975), 2)
keep("ch10.h95_nspk", nlevels(droplevels(h95$speaker)), 0)
keep("ch10.h95_n", nrow(h95), 0)
keep("ch10.h95_rhat", max(sm_h$rhat, na.rm = TRUE), 3)
keep("ch10.h95_ess", min(sm_h$ess_bulk, sm_h$ess_tail, na.rm = TRUE), 0)

# == 報告の書き方 ==
keep("ch10.rep_rhat", max(rh2$rhat, na.rm = TRUE), 3)
keep("ch10.rep_ess", min(rh2$ess_bulk, rh2$ess_tail, na.rm = TRUE), 0)
keep("ch10.rep_div", sum(np2$Value[np2$Parameter == "divergent__"]), 0)
keep("ch10.rep_b", mean(b_post), 1)
keep("ch10.rep_lo", quantile(b_post, 0.025), 1)
keep("ch10.rep_hi", quantile(b_post, 0.975), 1)
keep("ch10.rep_q_lo", qs[1, "new_spk"], 1)
keep("ch10.rep_q_hi", qs[2, "new_spk"], 1)
keep("ch10.rep_wide", sens_tab$b_mean[1], 1)
keep("ch10.rep_rhat_en", max(rh2$rhat, na.rm = TRUE), 3)
keep("ch10.rep_ess_en", min(rh2$ess_bulk, rh2$ess_tail, na.rm = TRUE), 0)
keep("ch10.rep_div_en", sum(np2$Value[np2$Parameter == "divergent__"]), 0)
keep("ch10.rep_b_en", mean(b_post), 1)
keep("ch10.rep_lo_en", quantile(b_post, 0.025), 1)
keep("ch10.rep_hi_en", quantile(b_post, 0.975), 1)
keep("ch10.rep_q_lo_en", qs[1, "new_spk"], 1)
keep("ch10.rep_q_hi_en", qs[2, "new_spk"], 1)
keep("ch10.rep_wide_en", sens_tab$b_mean[1], 1)

# == まとめ ==

# == 練習問題 ==

# == 文献案内 ==

# == 参考文献 ==
