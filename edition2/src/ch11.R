# 分布モデル・多変量・関数データ
# 『音声研究のための統計解析 ― R で学ぶ統計モデリングと再現可能な研究実践』第2版
# 付属コード。本文（地の文）は含まない。
# 実行は作業ディレクトリを edition2/ にして: Rscript src/ch11.R

# --- チャンク: setup ---
source("R/setup.R"); source("R/sim.R")
suppressPackageStartupMessages({
  library(glmmTMB); library(lme4); library(lmerTest); library(emmeans)
  library(brms); library(posterior); library(patchwork)
})
dir.create("_cache/brms", recursive = TRUE, showWarnings = FALSE)
fit_brm <- function(name, ..., iter = 2000, warmup = 1000) {
  brm(..., chains = 4, cores = 4, iter = iter, warmup = warmup,
      seed = 1109, refresh = 0, silent = 2,
      file = file.path("_cache/brms", paste0("ch11-", name)),
      file_refit = "on_change")
}

# == 本章の問い ==

# == 分散そのものをモデルにする ==

# --- チャンク: demo-var ---
set.seed(11)
y <- c(rnorm(20, 50, 5), rnorm(20, 50, 15))
g <- rep(c("A", "B"), each = 20)
c(p_mean = t.test(y ~ g)$p.value, sd_A = sd(y[g == "A"]),
  sd_B = sd(y[g == "B"]))
keep("ch11.demo_p", t.test(y ~ g)$p.value, 2)
keep("ch11.demo_sdA", sd(y[g == "A"]), 1)
keep("ch11.demo_sdB", sd(y[g == "B"]), 1)

# --- チャンク: disp ---
vot <- sim_vot(); truth <- attr(vot, "truth")
m_h0 <- glmmTMB(VOT ~ condition + (1 + condition | speaker) +
                  (1 | word), data = vot)
m_h1 <- update(m_h0, dispformula = ~ condition)
an <- anova(m_h0, m_h1)
round(as.data.frame(an)[, c("AIC", "Chisq", "Pr(>Chisq)")], 4)
nd <- data.frame(condition = factor(c("voiced", "voiceless"),
                                    levels(vot$condition)))
sg <- predict(m_h1, nd, type = "disp", re.form = NA,
              allow.new.levels = TRUE)
round(sg, 2)
keep("ch11.sg_vd", sg[1], 1)
keep("ch11.sg_vl", sg[2], 1)
keep("ch11.sg_vd_t", truth$sd_resid_voiced, 0)
keep("ch11.sg_vl_t", truth$sd_resid_voiceless, 0)
keep("ch11.disp_chisq", an$Chisq[2], 1)
keep("ch11.disp_df", an[["Chi Df"]][2], 0)
keep_p("ch11.disp_p", an[["Pr(>Chisq)"]][2])

# == リズムの指標は同じ種類の量ではない ==

# --- チャンク: sim-rhythm ---
sim_rhythm <- function(seed = 5, n_spk = 20, n_utt = 6) {
  set.seed(seed)
  spk_rate <- exp(rnorm(n_spk, 0, 0.15))   # 話速（全区間に効く）
  spk_v <- exp(rnorm(n_spk, 0, 0.10))      # 母音の長めの癖
  one <- function(s, grp) {
    n <- sample(10:14, 1)
    p <- if (grp == "A") c(80, 100, 0.45) else c(95, 75, 0.20)
    v <- p[1] * spk_rate[s] * spk_v[s] * exp(rnorm(n, 0, p[3]))
    k <- p[2] * spk_rate[s] * exp(rnorm(n, 0, 0.3))
    tibble(`%V` = 100 * sum(v) / (sum(v) + sum(k)),
      dC = sd(k), varco = 100 * sd(k) / mean(k),
      nPVI = 100 * mean(abs(diff(v)) / ((v[-1] + v[-n]) / 2)))
  }
  expand_grid(spk = seq_len(n_spk), utt = seq_len(n_utt)) |>
    mutate(group = if_else(spk <= n_spk / 2, "A", "B"),
           speaker = factor(sprintf("S%02d", spk))) |>
    mutate(m = map2(spk, group, one)) |> unnest(m)
}
rh <- sim_rhythm()

# --- チャンク: rhythm-summary ---
sk <- function(x) mean((x - mean(x))^3) / sd(x)^3
rh |> pivot_longer(c(`%V`, dC, varco, nPVI)) |>
  group_by(metric = name) |>
  summarise(min = min(value), max = max(value),
            skew = sk(value)) |> mutate(across(-metric, ~ round(.x, 2)))

# --- チャンク: fig-rhythm ---
p <- rh |> pivot_longer(c(`%V`, dC, varco, nPVI)) |>
  mutate(name = factor(name, c("%V", "dC", "varco", "nPVI"),
    c("%V（%）", "ΔC（ms）", "varco（%）", "nPVI"))) |>
  ggplot(aes(value)) +
  geom_histogram(bins = 20, fill = "grey60", colour = "grey30",
                 linewidth = 0.47) +
  facet_wrap(~ name, scales = "free", nrow = 1) +
  labs(x = "指標の値", y = "発話数")
save_fig(p, "ch11-rhythm-metrics", w = 5.04, h = 2.09)

# --- チャンク: rhythm-values ---
rs <- rh |> pivot_longer(c(`%V`, dC, varco, nPVI)) |>
  group_by(name) |> summarise(mn = min(value), mx = max(value), s = sk(value))
get_rs <- function(n, col) rs[[col]][rs$name == n]
spk_m <- rh |> group_by(speaker) |>
  summarise(dC = mean(dC), varco = mean(varco))
keep("ch11.pv_min", get_rs("%V", "mn"), 0)
keep("ch11.pv_max", get_rs("%V", "mx"), 0)
keep("ch11.dc_min", get_rs("dC", "mn"), 0)
keep("ch11.dc_max", get_rs("dC", "mx"), 0)
keep("ch11.dc_skew", get_rs("dC", "s"), 2)
keep("ch11.npvi_min", get_rs("nPVI", "mn"), 0)
keep("ch11.npvi_max", get_rs("nPVI", "mx"), 0)
keep("ch11.dc_spk_sd", sd(spk_m$dC), 1)
keep("ch11.vc_cv", 100 * sd(spk_m$varco) / mean(spk_m$varco), 0)
keep("ch11.dc_cv", 100 * sd(spk_m$dC) / mean(spk_m$dC), 0)

# == 割合を応答にする：beta 回帰 ==

# --- チャンク: beta ---
rh <- rh |> mutate(pv = `%V` / 100, group = factor(group))
m_lmm <- lmer(pv ~ group + (1 | speaker), data = rh)
m_beta <- glmmTMB(pv ~ group + (1 | speaker), data = rh,
                  family = beta_family(link = "logit"))
m_naive <- betareg::betareg(pv ~ group, data = rh)
emm <- emmeans(m_beta, ~ group, type = "response")
summary(emm) |> as.data.frame() |>
  dplyr::select(group, response, ends_with("CL"))

# --- チャンク: beta-values ---
b_beta <- coef(summary(m_beta))$cond["groupB", ]
b_naive <- coef(summary(m_naive))$mean["groupB", ]
b_lmm <- coef(summary(m_lmm))["groupB", ]
es <- summary(emm)
phi <- sigma(m_beta)
keep("ch11.emm_a", 100 * es$response[1], 1)
keep("ch11.emm_b", 100 * es$response[2], 1)
keep("ch11.b_beta", b_beta["Estimate"], 2)
keep("ch11.se_beta", b_beta["Std. Error"], 2)
keep("ch11.or_beta", exp(b_beta["Estimate"]), 2)
keep("ch11.phi", phi, 0)
keep("ch11.se_naive", b_naive["Std. Error"], 3)
keep("ch11.se_beta2", b_beta["Std. Error"], 3)

# --- チャンク: sim-creak ---
sim_creak <- function(seed = 21, n_spk = 20, n_utt = 10) {
  set.seed(seed)
  u <- rnorm(n_spk, 0, 0.5)
  expand_grid(spk = seq_len(n_spk), utt = seq_len(n_utt)) |>
    mutate(group = factor(if_else(spk <= n_spk / 2, "A", "B")),
           speaker = factor(sprintf("S%02d", spk)),
           mu = plogis(-1.8 + 0.6 * (group == "B") + u[spk]),
           zero = rbinom(n(), 1, if_else(group == "A", 0.45, 0.25)),
           y = rbeta(n(), mu * 12, (1 - mu) * 12),
           creak = if_else(zero == 1, 0, y))
}
cr <- sim_creak()
c(n = nrow(cr), zeros = sum(cr$creak == 0), ones = sum(cr$creak == 1))
keep("ch11.cr_n", nrow(cr), 0)
keep("ch11.cr_zero", sum(cr$creak == 0), 0)
keep("ch11.cr_zero_pct", 100 * mean(cr$creak == 0), 0)

# --- チャンク: beta-zero ---
tryCatch(glmmTMB(creak ~ group + (1 | speaker), data = cr,
                 family = beta_family()),
         error = function(e) conditionMessage(e))

# --- チャンク: zib ---
m_zib <- fit_brm("zib",
  bf(creak ~ group + (1 | speaker), zi ~ group),
  data = cr, family = zero_inflated_beta(),
  prior = c(prior(normal(0, 1.5), class = b),
            prior(normal(0, 1.5), class = Intercept),
            prior(exponential(2), class = sd)))
fixef(m_zib)[, c("Estimate", "Q2.5", "Q97.5")] |> round(2)

# --- チャンク: zib-values ---
fz <- fixef(m_zib)
sm_z <- summarise_draws(as_draws_df(m_zib), "rhat", "ess_bulk")
keep("ch11.zi_b", fz["zi_groupB", "Estimate"], 2)
keep("ch11.zi_lo", fz["zi_groupB", "Q2.5"], 2)
keep("ch11.zi_hi", fz["zi_groupB", "Q97.5"], 2)
keep("ch11.mu_b", fz["groupB", "Estimate"], 2)
keep("ch11.zi_true", qlogis(0.25) - qlogis(0.45), 2)
keep("ch11.pos_true", 0.6, 1)
keep("ch11.zib_rhat", max(sm_z$rhat, na.rm = TRUE), 3)

# == よくある誤り：割合を線形モデルに入れる ==

# --- チャンク: lmm-bad ---
m_bad <- lmer(creak ~ group + (1 | speaker), data = cr)
ysim <- as.matrix(simulate(m_bad, nsim = 100))
c(share_zero_obs = mean(cr$creak == 0),
  share_negative_sim = mean(ysim < 0))

# --- チャンク: lmm-values ---
ep <- posterior_epred(m_zib, newdata = data.frame(group = c("A", "B")),
                      re_formula = NA)
d_zib <- ep[, 2] - ep[, 1]
d_lmm <- fixef(m_bad)[["groupB"]]
keep("ch11.lmm_zero", 100 * mean(cr$creak == 0), 0)
keep("ch11.lmm_neg", 100 * mean(ysim < 0), 0)
keep("ch11.lmm_diff", d_lmm, 2)
keep("ch11.zib_diff", mean(d_zib), 2)
keep("ch11.zib_diff_lo", quantile(d_zib, 0.025), 2)
keep("ch11.zib_diff_hi", quantile(d_zib, 0.975), 2)

# == 複数の応答を同時にモデルにする ==

# --- チャンク: sim-mv ---
sim_mv <- function(seed = 31, n_spk = 20, n_word = 20) {
  set.seed(seed)
  r2 <- function(r, s) matrix(c(1, r, r, 1), 2) * outer(s, s)
  slope <- MASS::mvrnorm(n_spk, c(0, 0), r2(0.6, c(10, 5)))
  int <- MASS::mvrnorm(n_spk, c(0, 0), r2(0.3, c(6, 12)))
  e <- MASS::mvrnorm(n_spk * n_word, c(0, 0), r2(-0.3, c(7, 6)))
  g <- expand_grid(spk = seq_len(n_spk), w = seq_len(n_word)) |>
    mutate(vl = as.numeric(w %% 2 == 0),
           condition = factor(vl, 0:1, c("voiced", "voiceless")))
  g |> mutate(speaker = factor(sprintf("S%02d", spk)),
    word = factor(w),
    VOT = 20 + 55 * vl + int[spk, 1] + slope[spk, 1] * vl + e[, 1],
    F0 = 130 + 10 * vl + int[spk, 2] + slope[spk, 2] * vl + e[, 2])
}
mv <- sim_mv()
keep("ch11.cor_slope_true", 0.6, 1)
keep("ch11.cor_res_true", -0.3, 1)

# --- チャンク: fit-mv ---
f_mv <- bf(mvbind(VOT, F0) ~ condition +
             (1 + condition | p | speaker) + (1 | word)) +
  set_rescor(TRUE)
pr_mv <- c(prior(normal(30, 30), class = Intercept, resp = VOT),
           prior(normal(130, 30), class = Intercept, resp = F0),
           prior(normal(0, 30), class = b, resp = VOT),
           prior(normal(0, 20), class = b, resp = F0),
           prior(exponential(0.1), class = sd, resp = VOT),
           prior(exponential(0.1), class = sd, resp = F0),
           prior(exponential(0.1), class = sigma, resp = VOT),
           prior(exponential(0.1), class = sigma, resp = F0),
           prior(lkj(2), class = cor), prior(lkj(2), class = rescor))
m_mv <- fit_brm("mv", f_mv, data = mv, prior = pr_mv,
                control = list(adapt_delta = 0.9))

# --- チャンク: mv-summary ---
dm <- as_draws_df(m_mv)
nm <- grep("^cor_speaker__VOT_condition.*F0_condition|^rescor",
           names(dm), value = TRUE)
sm <- summarise_draws(subset_draws(dm, variable = nm), "mean",
  ~ quantile(.x, c(0.025, 0.975)), "rhat")
sm$variable <- ifelse(grepl("^cor_", sm$variable), "slope_cor",
                      "resid_cor")
print(sm, digits = 2)

# --- チャンク: mv-values ---
nm_cor <- nm[grepl("^cor_", nm)]; nm_res <- nm[grepl("^rescor", nm)]
sm_mv <- summarise_draws(subset_draws(dm, variable = c(nm_cor, nm_res)),
  "mean",
  ~ quantile(.x, c(0.025, 0.975)))
keep("ch11.mv_cor", sm_mv$mean[1], 2)
keep("ch11.mv_cor_lo", sm_mv[["2.5%"]][1], 2)
keep("ch11.mv_cor_hi", sm_mv[["97.5%"]][1], 2)
keep("ch11.mv_rescor", sm_mv$mean[2], 2)
keep("ch11.mv_rescor_lo", sm_mv[["2.5%"]][2], 2)
keep("ch11.mv_rescor_hi", sm_mv[["97.5%"]][2], 2)

# == スペクトルモーメントと声質の指標 ==

# --- チャンク: moments ---
spec_moments <- function(f, p) {
  w <- p / sum(p); m <- sum(f * w); v <- sum((f - m)^2 * w)
  c(cog = m, sdev = sqrt(v), skew = sum((f - m)^3 * w) / v^1.5,
    kurt = sum((f - m)^4 * w) / v^2 - 3)
}
fr <- seq(500, 11000, by = 50)
tok <- function(peak, bw) {
  p <- exp(-((fr - rnorm(1, peak, 300))^2) / (2 * rnorm(1, bw, 150)^2))
  spec_moments(fr, p + 0.05 * runif(length(fr)))
}
set.seed(8)
sp <- bind_rows(
  as_tibble(t(replicate(40, tok(7500, 1500)))) |> mutate(fric = "s"),
  as_tibble(t(replicate(40, tok(3800, 1000)))) |> mutate(fric = "sh"))
round(cor(sp[, 1:4]), 2)

# --- チャンク: moments-values ---
cm <- cor(sp[, 1:4]); gm <- sp |> group_by(fric) |>
  summarise(across(cog:kurt, mean))
cm_s <- cor(sp[sp$fric == "s", 1:4])      # カテゴリ内の相関
cm_sh <- cor(sp[sp$fric == "sh", 1:4])
keep("ch11.cog_s", gm$cog[gm$fric == "s"], 0)
keep("ch11.cog_sh", gm$cog[gm$fric == "sh"], 0)
keep("ch11.cor_cog_skew", cm["cog", "skew"], 2)
keep("ch11.cor_skew_kurt", cm["skew", "kurt"], 2)
keep("ch11.cor_cs_s", cm_s["cog", "skew"], 2)
keep("ch11.cor_cs_sh", cm_sh["cog", "skew"], 2)
keep("ch11.cor_sk_s", cm_s["skew", "kurt"], 2)
keep("ch11.cor_sk_sh", cm_sh["skew", "kurt"], 2)

# == 関数データ解析 ==

# --- チャンク: fpca ---
f0d <- sim_f0_traj()
tr <- f0d |> arrange(traj, time)
Y <- matrix(tr$f0, nrow = 21)
tt <- seq(0, 1, length.out = 21)
bs <- fda::create.bspline.basis(c(0, 1), nbasis = 12)
fdo <- fda::smooth.basisPar(tt, Y, bs, lambda = 1e-4)$fd
pc <- fda::pca.fd(fdo, nharm = 3)
round(pc$varprop, 3)

# --- チャンク: fpca-scores ---
meta <- tr |> distinct(traj, speaker, condition)
sc <- bind_cols(meta, as_tibble(pc$scores, .name_repair = ~
  paste0("PC", 1:3)))
fit_pc <- function(pc_name) {
  f <- reformulate("condition + (1 | speaker)", pc_name)
  coef(summary(lmer(f, data = sc)))["conditionB", ]
}
round(t(sapply(c("PC1", "PC2", "PC3"), fit_pc)), 2)

# --- チャンク: fpca-values ---
cs <- t(sapply(c("PC1", "PC2", "PC3"), fit_pc))
v1 <- as.data.frame(VarCorr(lmer(PC1 ~ condition + (1 | speaker), data = sc)))
icc1 <- v1$vcov[1] / sum(v1$vcov)   # PC1 の得点の分散のうち話者間の割合
keep("ch11.pc1_var", 100 * pc$varprop[1], 0)
keep("ch11.pc2_var", 100 * pc$varprop[2], 0)
keep("ch11.pc3_var", 100 * pc$varprop[3], 0)
keep("ch11.pc1_b", cs["PC1", "Estimate"], 1)
keep("ch11.pc2_b", cs["PC2", "Estimate"], 1)
keep("ch11.pc3_b", cs["PC3", "Estimate"], 1)

# --- チャンク: fig-pc ---
ev <- fda::eval.fd(tt, pc$meanfd)[, 1]
pcs <- map_dfr(1:2, function(k) {
  h <- fda::eval.fd(tt, pc$harmonics[k])[, 1]; s <- sqrt(pc$values[k])
  tibble(pc = paste0("PC", k), time = tt, mean = ev,
         up = ev + 2 * s * h, down = ev - 2 * s * h)
})
p <- ggplot(pcs, aes(time)) +
  geom_line(aes(y = mean), linewidth = 0.6) +
  geom_line(aes(y = up), linetype = "dashed") +
  geom_line(aes(y = down), linetype = "dotted") +
  facet_wrap(~ pc) + labs(x = "正規化時間", y = "F0（Hz）")
p <- p + theme(panel.spacing.x = unit(12, "pt"))
save_fig(p, "ch11-fpca", w = 4.48, h = 2.32)
keep("ch11.pc1_icc", 100 * icc1, 0)

# == 実測データで確かめる（Lab B） ==

# --- チャンク: pb52 ---
pb <- load_pb52() |> mutate(log_f0 = log(f0))
m_pb0 <- glmmTMB(log_f0 ~ group + (1 | speaker) + (1 | vowel),
                 data = pb)
m_pb1 <- update(m_pb0, dispformula = ~ group)
an_pb <- anova(m_pb0, m_pb1)
nd_pb <- data.frame(group = factor(levels(pb$group), levels(pb$group)))
sg_pb <- predict(m_pb1, nd_pb, type = "disp", re.form = NA,
                 allow.new.levels = TRUE)
round(setNames(sg_pb, levels(pb$group)), 3)
keep("ch11.pb_nspk", nlevels(droplevels(pb$speaker)), 0)
keep("ch11.pb_n", nrow(pb), 0)
keep("ch11.pb_sd_m", sg_pb[1], 3)
keep("ch11.pb_sd_w", sg_pb[2], 3)
keep("ch11.pb_sd_c", sg_pb[3], 3)
keep("ch11.pb_chisq", an_pb$Chisq[2], 1)
keep("ch11.pb_df", an_pb[["Chi Df"]][2], 0)
keep_p("ch11.pb_p", an_pb[["Pr(>Chisq)"]][2])

# == 報告の書き方 ==
keep("ch11.rep_a", 100 * es$response[1], 1)
keep("ch11.rep_b", 100 * es$response[2], 1)
keep("ch11.rep_diff", b_beta["Estimate"], 2)
keep("ch11.rep_se", b_beta["Std. Error"], 2)
keep("ch11.rep_cor", sm_mv$mean[1], 2)
keep("ch11.rep_rescor", sm_mv$mean[2], 2)
keep("ch11.rep_a_en", 100 * es$response[1], 1)
keep("ch11.rep_b_en", 100 * es$response[2], 1)
keep("ch11.rep_diff_en", b_beta["Estimate"], 2)
keep("ch11.rep_se_en", b_beta["Std. Error"], 2)
keep("ch11.rep_cor_en", sm_mv$mean[1], 2)
keep("ch11.rep_rescor_en", sm_mv$mean[2], 2)

# == まとめ ==

# == 練習問題 ==

# == 文献案内 ==

# == 参考文献 ==
