# ch06 の実習（edition2/ で実行する。Quarto なら quarto render src/ch06.qmd でもよい）
source("R/setup.R"); source("R/sim.R")

# -------- コントラスト・交互作用・中心化
suppressPackageStartupMessages(library(car))

# -------- 本章の問い

# -------- カテゴリは数値に変換されている
sim_2x2 <- function(n = c(20, 20, 20, 20), seed = 61) {
  set.seed(seed)
  cell <- tibble(lang = rep(c("日本語", "英語"), each = 2),
                 emph = rep(c("強調なし", "強調あり"), 2),
                 mu = c(33, 35, 37, 66), sd = c(7, 7, 9, 12), n = n)
  d <- cell |> slice(rep(seq_len(n()), n)) |>
    mutate(VOT = rnorm(n(), mu, sd), rate = rnorm(n(), 5, 0.8)) |>
    mutate(VOT = VOT + if_else(lang == "英語", -8, -3) * (rate - 5)) |>
    mutate(lang = factor(lang, c("日本語", "英語")),
           emph = factor(emph, c("強調なし", "強調あり")))
  select(d, lang, emph, rate, VOT)
}
d <- sim_2x2()
contrasts(d$lang)
dev_half <- matrix(c(-0.5, 0.5), ncol = 1,
                   dimnames = list(c("日本語", "英語"), "英語-日本語"))
m_tr <- lm(VOT ~ lang, data = d)
m_s1 <- lm(VOT ~ lang, data = d, contrasts = list(lang = contr.sum))
m_s5 <- lm(VOT ~ lang, data = d, contrasts = list(lang = dev_half))
rbind(treatment = coef(m_tr), `sum(+1/-1)` = coef(m_s1),
      `sum(-0.5/+0.5)` = coef(m_s5))
cs <- rbind(coef(m_tr), coef(m_s1), coef(m_s5))
gm <- tapply(d$VOT, d$lang, mean)
r2 <- c(summary(m_tr)$r.squared, summary(m_s1)$r.squared, summary(m_s5)$r.squared)
tp <- sapply(list(m_tr, m_s1, m_s5), function(m) coef(summary(m))[2, "Pr(>|t|)"])

# -------- 交互作用のあるモデルで主効果を読む
m_tr2 <- lm(VOT ~ lang * emph, data = d)
dev_s <- matrix(c(-0.5, 0.5), ncol = 1)
m_dev <- lm(VOT ~ lang * emph, data = d,
            contrasts = list(lang = dev_s, emph = dev_s))
tb <- cbind(treatment = coef(summary(m_tr2))[, c(1, 4)],
            deviation = coef(summary(m_dev))[, c(1, 4)])
noquote(ifelse(tb < 0.001 & col(tb) %% 2 == 0, "<0.001", round(tb, 3)))
Anova(m_dev, type = 3)
ct <- coef(summary(m_tr2)); cd <- coef(summary(m_dev))
at <- Anova(m_dev, type = 3)
cm <- d |> group_by(lang, emph) |> summarise(m = mean(VOT))
p <- ggplot(cm, aes(emph, m, group = lang, linetype = lang, shape = lang)) +
  geom_line() + geom_point(size = 2.5) +
  scale_linetype_manual(values = BOOK_LTY, name = "母語") +
  scale_shape_manual(values = BOOK_SHAPES, name = "母語") +
  labs(x = "対象語の読み方", y = "平均 VOT（ms）")
save_fig(p, "ch06-cell-means", w = 3.36, h = 2.4)

# -------- 不均衡データの落とし穴
du <- sim_2x2(c(30, 10, 10, 30), seed = 62)
table(du$lang, du$emph)
cell_m <- du |> group_by(lang, emph) |> summarise(m = mean(VOT))
c(overall = mean(du$VOT), mean_of_cells = mean(cell_m$m))
f_lang <- function(f) anova(lm(f, data = du))["lang", "F value"]
c(lang_first = f_lang(VOT ~ lang + emph),
  lang_second = f_lang(VOT ~ emph + lang))
m_du <- lm(VOT ~ lang * emph, data = du,
           contrasts = list(lang = dev_s, emph = dev_s))
a3 <- Anova(m_du, type = 3)

# -------- 3水準以上：Helmert コーディング
set.seed(63)
lv <- c("スペイン語", "日本語", "英語")
d3 <- tibble(lang3 = factor(rep(lv, each = 20), lv),
             VOT = rnorm(60, rep(c(25, 35, 65), each = 20), 8))
contrasts(d3$lang3) <- contr.helmert(3)
m_h <- lm(VOT ~ lang3, data = d3)
mm <- tapply(d3$VOT, d3$lang3, mean)
tibble(term = names(coef(m_h)), lm = coef(m_h),
       by_hand = c(mean(mm), (mm[2] - mm[1]) / 2,
                   (mm[3] - mean(mm[1:2])) / 3))
crossprod(contr.helmert(3))

# -------- 連続予測子の中心化とスケーリング
ds <- d |> filter(emph == "強調あり") |>
  mutate(rate_c = rate - mean(rate), rate_z = as.numeric(scale(rate)))
m_raw <- lm(VOT ~ lang * rate, data = ds)
m_c <- lm(VOT ~ lang * rate_c, data = ds)
m_z <- lm(VOT ~ lang * rate_z, data = ds)
tab <- function(m, j) coef(summary(m))[1:2, j]
rbind(raw = tab(m_raw, 1), centered = tab(m_c, 1),
      se_raw = tab(m_raw, 2), se_cen = tab(m_c, 2))
cr <- coef(summary(m_raw)); cc <- coef(summary(m_c)); cz <- coef(summary(m_z))
rg <- range(ds$rate)
pf <- tidyr::expand_grid(lang = levels(ds$lang), rate = seq(0, 7.5, length.out = 50))
pf$VOT <- predict(m_raw, pf)
p <- ggplot(ds, aes(rate, VOT, shape = lang)) +
  geom_vline(xintercept = c(0, mean(ds$rate)), linetype = "dotted") +
  geom_line(data = pf, aes(linetype = lang, shape = NULL)) +
  geom_point(size = 1.6) +
  scale_shape_manual(values = BOOK_SHAPES, name = "母語") +
  scale_linetype_manual(values = BOOK_LTY, name = "母語") +
  labs(x = "話速（音節/秒）", y = "平均 VOT（ms）")
p <- p + theme(legend.box = "vertical", legend.spacing.y = unit(0, "pt"))
save_fig(p, "ch06-centering", w = 3.64, h = 2.43)

# -------- よくある誤り：コーディングを書かずに係数を読む
coef(lm(VOT ~ lang, data = d, contrasts = list(lang = contr.sum)))
contrasts(d$lang) <- contr.sum(2)
contrasts(d$lang)

# -------- 実測データで確かめる（Lab B）
pb <- load_pb52() |> group_by(speaker, group) |>
  summarise(lf0 = mean(log(f0)), .groups = "drop")
table(pb$group)
m_t <- lm(lf0 ~ group, data = pb)
m_hh <- lm(lf0 ~ group, data = pb,
           contrasts = list(group = contr.helmert))
gmn <- tapply(pb$lf0, pb$group, mean)
c(overall = mean(pb$lf0), mean_of_groups = mean(gmn),
  treat = coef(m_t)[[1]], helmert = coef(m_hh)[[1]])
bh <- coef(m_hh)

# -------- 報告の書き方
# 強調の水準ごとの母語の差（英語 − 日本語）と95%区間
ci_s <- confint(lm(VOT ~ emph / lang, data = model.frame(m_tr2)))[3:4, ]
stopifnot(all(grepl("lang英語", rownames(ci_s))))

# -------- まとめ

# -------- 練習問題
