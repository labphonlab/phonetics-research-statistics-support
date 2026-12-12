# ch10 の実習（edition2/ で実行する。Quarto なら quarto render src/ch10.qmd でもよい）
source("R/setup.R"); source("R/sim.R")

# -------- ベイズ階層モデルと Bayesian workflow
suppressPackageStartupMessages({
  library(brms); library(bayesplot); library(posterior)
  library(loo); library(patchwork)
})
dir.create("_cache/brms", recursive = TRUE, showWarnings = FALSE)
bayesplot::color_scheme_set("gray")

# -------- 本章の問い

# -------- ベイズ推定は何に答えるのか

# -------- データと、生成の母数
vot <- sim_vot()
truth <- attr(vot, "truth")
c(n_obs = nrow(vot), n_speaker = nlevels(vot$speaker),
  n_word = nlevels(vot$word))
f_main <- bf(VOT ~ condition + (1 + condition | speaker) +
               (1 | word))
fit_brm <- function(name, ..., iter = 2000, warmup = 1000) {
  brm(..., chains = 4, cores = 4, iter = iter, warmup = warmup,
      seed = 1009, refresh = 0, silent = 2,
      file = file.path("_cache/brms", paste0("ch10-", name)),
      file_refit = "on_change")
}

# -------- 事前分布と事前予測チェック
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
m_slope <- fit_brm("slope", f_main, data = vot, prior = pr_weak,
                   control = list(adapt_delta = 0.99))
pp_weak <- update(m_slope, sample_prior = "only",
  seed = 1009, refresh = 0, silent = 2, cores = 4,
  file = "_cache/brms/ch10-prior-weak", file_refit = "on_change")
pp_naive <- fit_brm("prior-naive", f_main, data = vot,
                    prior = pr_naive, sample_prior = "only")
y_w <- posterior_predict(pp_weak, ndraws = 1000)
y_n <- posterior_predict(pp_naive, ndraws = 1000)
rng <- function(y) quantile(y, c(0.025, 0.975))
out <- function(y) 100 * mean(abs(y) > 300)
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

# -------- 当てはめと収束の診断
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
n_div <- sum(np$Value[np$Parameter == "divergent__"])
p <- mcmc_trace(m_slope, pars = c("b_conditionvoiceless",
  "sd_speaker__conditionvoiceless"), facet_args = list(ncol = 1)) +
  theme_book() + theme(legend.position = "none")
save_fig(p, "ch10-trace", w = 4.2, h = 2.64)

# -------- 事後予測チェックとモデルの修正
yrep <- posterior_predict(m_slope, ndraws = 1000)
sd_by <- function(y) tapply(y, vot$condition, sd)
sd_obs <- sd_by(vot$VOT)
sd_rep <- t(apply(yrep, 1, sd_by))
ppp <- colMeans(sweep(sd_rep, 2, sd_obs) >= 0)
rbind(observed = sd_obs, rep_mean = colMeans(sd_rep), ppp = ppp)
p1 <- ppc_dens_overlay(vot$VOT, yrep[1:40, ]) + theme_book() +
  labs(x = "VOT（ms）")
p2 <- ppc_stat_grouped(vot$VOT, yrep, group = vot$condition,
                       stat = "sd") + theme_book() +
  theme(legend.position = "none")
save_fig(p1 / p2, "ch10-ppc", w = 4.48, h = 3.82)
f_het <- bf(VOT ~ condition + (1 + condition | speaker) +
              (1 | word), sigma ~ condition)
pr_het <- c(pr_weak[pr_weak$class != "sigma", ],
  prior(normal(1.6, 1), class = Intercept, dpar = sigma),
  prior(normal(0, 1), class = b, dpar = sigma))
m_het <- fit_brm("het", f_het, data = vot, prior = pr_het,
                 control = list(adapt_delta = 0.99))
yrep2 <- posterior_predict(m_het, ndraws = 1000)
sd_rep2 <- t(apply(yrep2, 1, sd_by))
ppp2 <- colMeans(sweep(sd_rep2, 2, sd_obs) >= 0)
np2 <- nuts_params(m_het)
rh2 <- summarise_draws(as_draws_df(m_het), "rhat", "ess_bulk",
  "ess_tail") |> filter(variable != "lp__")
c(ppp2, divergent = sum(np2$Value[np2$Parameter == "divergent__"]),
  max_rhat = max(rh2$rhat, na.rm = TRUE))

# -------- 生成の母数、標本での値、事後平均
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
dr <- as_draws_df(m_het)
b_post <- dr$b_conditionvoiceless
raw_diff <- diff(tapply(vot$VOT, vot$condition, mean))
c(posterior_mean = mean(b_post), quantile(b_post, c(0.025, 0.975)),
  raw_mean_diff = unname(raw_diff))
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
n_cover <- sum(rec$generating >= rec$lower & rec$generating <= rec$upper)
n_cover_real <- sum(rec$realized >= rec$lower & rec$realized <= rec$upper)

# -------- 事前分布の感度
mk <- function(b_sd, sd_rate)
  c(pr_het[!(pr_het$class %in% c("b", "sd") & pr_het$dpar == ""), ],
    prior_string(sprintf("normal(0, %s)", b_sd), class = "b"),
    prior_string(sprintf("exponential(%s)", sd_rate), class = "sd"))
m_wide <- fit_brm("het-wide", f_het, data = vot, prior = mk(100, 0.01),
                  control = list(adapt_delta = 0.9))
m_narrow <- fit_brm("het-narrow", f_het, data = vot,
                    prior = mk(10, 0.3),
                    control = list(adapt_delta = 0.9))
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

# -------- 新しい話者の予測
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
qs <- sapply(dif, quantile, c(0.025, 0.975))
gen_obs <- sqrt(truth$sd_slope^2 + 2 * truth$sd_word^2 +
  truth$sd_resid_voiced^2 + truth$sd_resid_voiceless^2)
gen_spk <- truth$sd_slope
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

# -------- モデル比較：LOO と話者単位の交差検証
pr_int <- pr_weak[pr_weak$class != "cor", ]
m_int <- fit_brm("int", bf(VOT ~ condition + (1 | speaker) +
                             (1 | word)), data = vot, prior = pr_int,
                 control = list(adapt_delta = 0.9))
models <- list(int = m_int, slope = m_slope, het = m_het)
loos <- lapply(models, loo)
loo_compare(loos)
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
lc <- as.data.frame(loo_compare(loos))
kc <- as.data.frame(loo_compare(kf))
row_of <- function(d, m) d[d$model == m, ]
pw <- sapply(kf, function(k) k$pointwise[, "elpd_kfold"])
se_spk <- function(a, b) {   # 話者ごとに差を合計してから標準誤差を出す
  d <- tapply(pw[, a] - pw[, b], vot$speaker, sum)
  sqrt(length(d) * var(d))
}

# -------- よくある誤り：診断を見ずに結果を読む
m_short <- suppressWarnings(update(m_slope, iter = 200, warmup = 100,
  seed = 2, refresh = 0, silent = 2, cores = 4,
  file = "_cache/brms/ch10-short", file_refit = "on_change"))
sm_s <- summarise_draws(as_draws_df(m_short), "rhat", "ess_bulk")
sm_s |> filter(variable %in% vars[c(2, 4)]) |> print(digits = 3)
np_s <- nuts_params(m_short)
b_s <- as_draws_df(m_short)$b_conditionvoiceless

# -------- 実測データで確かめる（Lab B）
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
sm_h <- summarise_draws(d_h, "rhat", "ess_bulk", "ess_tail")

# -------- 報告の書き方

# -------- まとめ

# -------- 練習問題
