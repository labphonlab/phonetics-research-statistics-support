# ch05 の実習（edition2/ で実行する。Quarto なら quarto render src/ch05.qmd でもよい）
source("R/setup.R"); source("R/sim.R")

# -------- 線形回帰・t検定・ANOVA
suppressPackageStartupMessages({
  library(sandwich); library(lmtest); library(patchwork)
  library(MASS, exclude = "select")
})

# -------- 本章の問い

# -------- t 検定と ANOVA は同じ線形モデルである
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
gs <- d |> group_by(lang) |> summarise(m = mean(VOT), s = sd(VOT))
je <- d |> filter(lang != "スペイン語") |> droplevels()
m_je <- lm(VOT ~ lang, data = je)
coef(summary(m_je))
t.test(VOT ~ lang, data = je, var.equal = TRUE)$statistic
anova(m_je)
cf <- coef(summary(m_je)); tv <- cf["lang英語", "t value"]
fv <- anova(m_je)[["F value"]][1]
tw <- t.test(VOT ~ lang, data = je)
# 報告例の HC3：同じ je のモデルに当てる
hc_je <- lmtest::coeftest(m_je, vcov = sandwich::vcovHC(m_je, type = "HC3"))
ci_hc_je <- hc_je["lang英語", 1] +
  c(-1, 1) * qt(.975, df.residual(m_je)) * hc_je["lang英語", 2]
m3 <- lm(VOT ~ lang, data = d)
coef(summary(m3))
anova(m3)
c3 <- coef(summary(m3)); a3 <- anova(m3)

# -------- 連続予測子と交互作用
je <- je |> mutate(rate_c = rate - 5)
m_int <- lm(VOT ~ lang * rate_c, data = je)
coef(summary(m_int))
ci <- coef(summary(m_int))
p <- ggplot(je, aes(rate, VOT, shape = lang, linetype = lang)) +
  geom_point(size = 1.8) + geom_smooth(method = "lm", se = FALSE,
    colour = "black", linewidth = 0.6) +
  scale_shape_manual(values = BOOK_SHAPES, name = "母語") +
  scale_linetype_manual(values = BOOK_LTY, name = "母語") +
  labs(x = "話速（音節/秒）", y = "話者の平均 VOT（ms）")
save_fig(p, "ch05-interaction", w = 3.64, h = 2.43)

# -------- 診断：残差を見る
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

# -------- 前提が崩れたときの代替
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

# -------- 変換：差を「比」として読む
set.seed(12)
grp <- rep(c("通常", "強調"), each = 30)
dur <- tibble(grp,
  dur = exp(rnorm(60, log(80) + if_else(grp == "強調", 0.25, 0), 0.3)))
m_raw <- lm(dur ~ grp, data = dur)
m_log <- lm(log(dur) ~ grp, data = dur)
sd_by <- function(m) tapply(resid(m), dur$grp, sd)
rbind(raw = sd_by(m_raw), log = sd_by(m_log))
coef(summary(m_log))
sr <- sd_by(m_raw); sl <- sd_by(m_log); bl <- coef(m_log)["grp通常"]
bl2 <- -bl

# -------- よくある誤り：等分散を仮定した検定
set.seed(9)
fp <- replicate(5000, {
  a <- rnorm(10, 50, 20); b <- rnorm(40, 50, 5)
  c(pooled = t.test(a, b, var.equal = TRUE)$p.value,
    welch = t.test(a, b)$p.value)
})
rowMeans(fp < 0.05)
fpr <- rowMeans(fp < 0.05)

# -------- 実測データで確かめる（Lab B）
h <- load_h95() |> group_by(speaker, group) |>
  summarise(log_dur = mean(log(dur)), .groups = "drop")
m_h <- lm(log_dur ~ group, data = h)
anova(m_h)
oneway.test(log_dur ~ group, data = h)$p.value
ah <- anova(m_h); ch <- coef(m_h)
sdh <- tapply(resid(m_h), h$group, sd)
wo <- oneway.test(log_dur ~ group, data = h)

# -------- 報告の書き方

# -------- まとめ

# -------- 練習問題
