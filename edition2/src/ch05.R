# 線形回帰・t検定・ANOVA
# 『音声研究のための統計解析 ― R で学ぶ統計モデリングと再現可能な研究実践』第2版
# 付属コード。本文（地の文）は含まない。
# 実行は作業ディレクトリを edition2/ にして: Rscript src/ch05.R

# --- チャンク: setup ---
source("R/setup.R"); source("R/sim.R")
suppressPackageStartupMessages({
  library(sandwich); library(lmtest); library(patchwork)
  library(MASS, exclude = "select")
})

# == 本章の問い ==

# == t 検定と ANOVA は同じ線形モデルである ==

# --- チャンク: data ---
sim_spk_vot <- function(seed = 51, n = 20) {
  set.seed(seed)
  lang <- rep(c("日本語", "英語", "スペイン語"), each = n)
  mu <- c("日本語" = 35, "英語" = 65, "スペイン語" = 25)
  sdv <- c("日本語" = 6, "英語" = 14, "スペイン語" = 5)
  rate <- rnorm(3 * n, 5, 0.8)             # 話速（音節/秒）
  slope <- if_else(lang == "英語", -6, -3)  # 速いほど VOT は短い
  vot <- mu[lang] + slope * (rate - 5) + rnorm(3 * n, 0, sdv[lang])
  tibble(speaker = sprintf("s%02d", 1:(3 * n)),
         lang = factor(lang, c("日本語", "英語", "スペイン語")),
         rate, VOT = unname(vot))
}
d <- sim_spk_vot()
d |> group_by(lang) |>
  summarise(n = n(), mean = mean(VOT), sd = sd(VOT))

# --- チャンク: data-values ---
gs <- d |> group_by(lang) |> summarise(m = mean(VOT), s = sd(VOT))
keep("ch05.n_per", 20, 0)
keep("ch05.m_ja", gs$m[1], 1)
keep("ch05.m_en", gs$m[2], 1)
keep("ch05.m_es", gs$m[3], 1)
keep("ch05.s_en", gs$s[2], 1)
keep("ch05.s_ja", gs$s[1], 1)
keep("ch05.s_es", gs$s[3], 1)

# --- チャンク: same-model ---
je <- d |> filter(lang != "スペイン語") |> droplevels()
m_je <- lm(VOT ~ lang, data = je)
coef(summary(m_je))
t.test(VOT ~ lang, data = je, var.equal = TRUE)$statistic
anova(m_je)

# --- チャンク: same-model-values ---
cf <- coef(summary(m_je)); tv <- cf["lang英語", "t value"]
fv <- anova(m_je)[["F value"]][1]
tw <- t.test(VOT ~ lang, data = je)
# 報告例の HC3：同じ je のモデルに当てる
hc_je <- lmtest::coeftest(m_je, vcov = sandwich::vcovHC(m_je, type = "HC3"))
ci_hc_je <- hc_je["lang英語", 1] +
  c(-1, 1) * qt(.975, df.residual(m_je)) * hc_je["lang英語", 2]
keep("ch05.int", cf["(Intercept)", "Estimate"], 1)
keep("ch05.b_en", cf["lang英語", "Estimate"], 1)
keep("ch05.t_lm", tv, 2)
keep("ch05.F_lm", fv, 1)
keep("ch05.t_sq", tv^2, 1)
keep("ch05.df_welch", tw$parameter, 1)
keep("ch05.df_lm", df.residual(m_je), 0)

# --- チャンク: three ---
m3 <- lm(VOT ~ lang, data = d)
coef(summary(m3))
anova(m3)

# --- チャンク: three-values ---
c3 <- coef(summary(m3)); a3 <- anova(m3)
keep("ch05.c3_en", c3["lang英語", "Estimate"], 1)
keep("ch05.c3_es", c3["langスペイン語", "Estimate"], 1)
keep("ch05.F3", a3[["F value"]][1], 1)

# == 連続予測子と交互作用 ==

# --- チャンク: interaction ---
je <- je |> mutate(rate_c = rate - 5)
m_int <- lm(VOT ~ lang * rate_c, data = je)
coef(summary(m_int))

# --- チャンク: interaction-values ---
ci <- coef(summary(m_int))
p <- ggplot(je, aes(rate, VOT, shape = lang, linetype = lang)) +
  geom_point(size = 1.8) + geom_smooth(method = "lm", se = FALSE,
    colour = "black", linewidth = 0.6) +
  scale_shape_manual(values = BOOK_SHAPES, name = "母語") +
  scale_linetype_manual(values = BOOK_LTY, name = "母語") +
  labs(x = "話速（音節/秒）", y = "話者の平均 VOT（ms）")
save_fig(p, "ch05-interaction", w = 3.64, h = 2.43)
keep("ch05.i_int", ci["(Intercept)", "Estimate"], 1)
keep("ch05.i_rate", ci["rate_c", "Estimate"], 1)
keep("ch05.i_lang", ci["lang英語", "Estimate"], 1)
keep("ch05.i_inter", ci["lang英語:rate_c", "Estimate"], 1)
keep("ch05.i_inter_abs", abs(ci["lang英語:rate_c", "Estimate"]), 1)

# == 診断：残差を見る ==

# --- チャンク: diag-fig ---
dd <- tibble(fitted = fitted(m3), resid = resid(m3), lang = d$lang)
p1 <- ggplot(dd, aes(fitted, resid, shape = lang)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_point(size = 1.6) + scale_shape_manual(values = BOOK_SHAPES, name = "母語") +
  labs(x = "当てはめ値（ms）", y = "残差（ms）")
p2 <- ggplot(dd, aes(sample = resid)) + stat_qq(size = 1.2) + stat_qq_line() +
  labs(x = "理論分位点", y = "残差の分位点（ms）")
p <- p1 + p2 + plot_layout(widths = c(1.15, 1))
save_fig(p, "ch05-diag", w = 4.76, h = 2.3)
rs <- tapply(dd$resid, dd$lang, sd)
keep("ch05.rs_ja", rs[["日本語"]], 1)
keep("ch05.rs_en", rs[["英語"]], 1)
keep("ch05.rs_es", rs[["スペイン語"]], 1)
keep("ch05.rs_ratio", rs[["英語"]] / mean(rs[c("日本語", "スペイン語")]), 1)

# == 前提が崩れたときの代替 ==

# --- チャンク: robust ---
dc <- je
dc$VOT[dc$lang == "英語"][1:2] <- dc$VOT[dc$lang == "英語"][1:2] + 70
m_c <- lm(VOT ~ lang, data = dc)
hc3 <- coeftest(m_c, vcov = vcovHC(m_c, type = "HC3"))
rb <- coef(summary(rlm(VOT ~ lang, data = dc)))
set.seed(5)
boot <- replicate(2000, {
  b <- dc |> group_by(lang) |> slice_sample(prop = 1, replace = TRUE)
  diff(tapply(b$VOT, b$lang, mean))
})
perm <- replicate(2000, {   # ラベルを並べ替え、Welch の t を計算する
  g <- sample(dc$lang); t.test(dc$VOT ~ g)$statistic
})
t_obs <- t.test(VOT ~ lang, data = dc)$statistic
round(quantile(boot, c(.025, .975)), 1)
format.pval((sum(abs(perm) >= abs(t_obs)) + 1) / 2001, eps = 0.001)

# --- チャンク: robust-values ---
wc <- t.test(VOT ~ lang, data = dc)
ci_lm <- confint(m_c)["lang英語", ]
ci_welch <- -rev(wc$conf.int)
ci_hc <- hc3["lang英語", 1] + c(-1, 1) * qt(.975, df.residual(m_c)) * hc3["lang英語", 2]
ci_rb <- rb["lang英語", 1] + c(-1, 1) * qt(.975, df.residual(m_c)) * rb["lang英語", 2]
ci_boot <- unname(quantile(boot, c(.025, .975)))
obs <- diff(tapply(dc$VOT, dc$lang, mean))
res <- tibble(
  method = c("lm（等分散）", "Welch", "HC3 標準誤差", "頑健回帰 rlm", "ブートストラップ"),
  est = c(coef(m_c)[2], diff(wc$estimate), hc3["lang英語", 1], rb["lang英語", 1], obs),
  lo = c(ci_lm[1], ci_welch[1], ci_hc[1], ci_rb[1], ci_boot[1]),
  hi = c(ci_lm[2], ci_welch[2], ci_hc[2], ci_rb[2], ci_boot[2]))
pp <- (sum(abs(perm) >= abs(t_obs)) + 1) / 2001
keep("ch05.r1_e", res$est[1], 1)
keep("ch05.r1_l", res$lo[1], 1)
keep("ch05.r1_h", res$hi[1], 1)
keep("ch05.r2_e", res$est[2], 1)
keep("ch05.r2_l", res$lo[2], 1)
keep("ch05.r2_h", res$hi[2], 1)
keep("ch05.r3_e", res$est[3], 1)
keep("ch05.r3_l", res$lo[3], 1)
keep("ch05.r3_h", res$hi[3], 1)
keep("ch05.r4_e", res$est[4], 1)
keep("ch05.r4_l", res$lo[4], 1)
keep("ch05.r4_h", res$hi[4], 1)
keep("ch05.r5_e", res$est[5], 1)
keep("ch05.r5_l", res$lo[5], 1)
keep("ch05.r5_h", res$hi[5], 1)
keep("ch05.rb_diff", res$est[1] - res$est[4], 1)
keep_p("ch05.perm_p", pp)

# == 変換：差を「比」として読む ==

# --- チャンク: log ---
set.seed(12)
grp <- rep(c("通常", "強調"), each = 30)
dur <- tibble(grp,
  dur = exp(rnorm(60, log(80) + if_else(grp == "強調", 0.25, 0), 0.3)))
m_raw <- lm(dur ~ grp, data = dur)
m_log <- lm(log(dur) ~ grp, data = dur)
sd_by <- function(m) tapply(resid(m), dur$grp, sd)
rbind(raw = sd_by(m_raw), log = sd_by(m_log))
coef(summary(m_log))

# --- チャンク: log-values ---
sr <- sd_by(m_raw); sl <- sd_by(m_log); bl <- coef(m_log)["grp通常"]
bl2 <- -bl
keep("ch05.sd_raw_ratio", sr[["強調"]] / sr[["通常"]], 1)
keep("ch05.sd_log_ratio", sl[["強調"]] / sl[["通常"]], 2)
keep("ch05.b_log", bl, 2)
keep("ch05.ratio_log", exp(bl2), 2)
keep("ch05.pct_log", 100 * (exp(bl2) - 1), 0)

# == よくある誤り：等分散を仮定した検定 ==

# --- チャンク: pooled ---
set.seed(9)
fp <- replicate(5000, {
  a <- rnorm(10, 50, 20); b <- rnorm(40, 50, 5)
  c(pooled = t.test(a, b, var.equal = TRUE)$p.value,
    welch = t.test(a, b)$p.value)
})
rowMeans(fp < 0.05)

# --- チャンク: pooled-values ---
fpr <- rowMeans(fp < 0.05)
keep("ch05.fp_pooled", 100 * fpr[["pooled"]], 0)
keep("ch05.fp_welch", 100 * fpr[["welch"]], 0)

# == 実測データで確かめる（Lab B） ==

# --- チャンク: h95 ---
h <- load_h95() |> group_by(speaker, group) |>
  summarise(log_dur = mean(log(dur)), .groups = "drop")
m_h <- lm(log_dur ~ group, data = h)
anova(m_h)
oneway.test(log_dur ~ group, data = h)$p.value

# --- チャンク: h95-values ---
ah <- anova(m_h); ch <- coef(m_h)
sdh <- tapply(resid(m_h), h$group, sd)
wo <- oneway.test(log_dur ~ group, data = h)
keep("ch05.h_n", nrow(h), 0)
keep("ch05.h_df1", ah$Df[1], 0)
keep("ch05.h_df2", ah$Df[2], 0)
keep("ch05.h_F", ah[["F value"]][1], 1)
keep_p("ch05.h_p", ah[["Pr(>F)"]][1])
keep_p("ch05.h_pw", wo$p.value)
keep("ch05.h_ratio", exp(ch[["group女性"]]), 2)
keep("ch05.h_pct", 100 * (exp(ch[["group女性"]]) - 1), 0)
keep("ch05.h_sd_lo", min(sdh), 2)
keep("ch05.h_sd_hi", max(sdh), 2)

# == 報告の書き方 ==
keep("ch05.rep_n", 20, 0)
keep("ch05.rep_d", cf["lang英語", "Estimate"], 1)
keep("ch05.rep_lo", -tw$conf.int[2], 1)
keep("ch05.rep_hi", -tw$conf.int[1], 1)
keep("ch05.rep_df", tw$parameter, 1)
keep("ch05.rep_t", -tw$statistic, 2)
keep_p("ch05.rep_p", tw$p.value)
keep("ch05.rep_hc_lo", ci_hc_je[1], 1)
keep("ch05.rep_hc_hi", ci_hc_je[2], 1)
keep("ch05.rep_d_en", cf["lang英語", "Estimate"], 1)
keep("ch05.rep_lo_en", -tw$conf.int[2], 1)
keep("ch05.rep_hi_en", -tw$conf.int[1], 1)
keep("ch05.rep_df_en", tw$parameter, 1)
keep("ch05.rep_t_en", -tw$statistic, 2)
keep_p("ch05.rep_p_en", tw$p.value)
keep("ch05.rep_hc_lo_en", ci_hc_je[1], 1)
keep("ch05.rep_hc_hi_en", ci_hc_je[2], 1)

# == まとめ ==

# == 練習問題 ==

# == 文献案内 ==

# == 参考文献 ==
