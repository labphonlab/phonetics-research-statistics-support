# ch07 の実習（edition2/ で実行する。Quarto なら quarto render src/ch07.qmd でもよい）
source("R/setup.R"); source("R/sim.R")

# -------- 線形混合効果モデル
suppressPackageStartupMessages({ library(lme4); library(lmerTest) })

# -------- 本章の問い

# -------- なぜ単純な回帰ではいけないのか
vot <- sim_vot()
truth <- attr(vot, "truth")
m_lm <- lm(VOT ~ condition, data = vot)
se_lm <- coef(summary(m_lm))["conditionvoiceless", "Std. Error"]
sim_se <- function(sd_spk, n_spk = 10, m = 20, reps = 200) {
  out <- replicate(reps, {
    spk <- rep(seq_len(n_spk), each = m)
    within <- rep(c(0, 1), length.out = n_spk * m) # 両条件
    between <- as.numeric(spk > n_spk / 2)          # 一方だけ
    y <- rnorm(n_spk, 0, sd_spk)[spk] + rnorm(n_spk * m, 0, 5)
    d <- data.frame(y, within, between, spk = factor(spk))
    f <- suppressMessages(
      lmer(y ~ within + between + (1 | spk), data = d))
    coef(summary(f))[c("within", "between"), "Std. Error"]
  })
  data.frame(sd_spk, se_within = mean(out[1, ]),
             se_between = mean(out[2, ]))
}
set.seed(1)
de <- do.call(rbind, lapply(c(0.5, 2, 5, 10), sim_se))
de

# -------- 図で見る話者差
spk_means <- vot |> group_by(speaker, condition) |>
  summarise(VOT = mean(VOT))
grand <- vot |> group_by(condition) |> summarise(VOT = mean(VOT))
p <- ggplot(spk_means, aes(condition, VOT, group = speaker)) +
  geom_line(colour = "grey55", linewidth = 0.46) +
  geom_point(colour = "grey40", size = 1) +
  geom_line(data = grand, aes(group = 1), linewidth = 1.3) +
  labs(x = "条件", y = "平均 VOT（ms）")
save_fig(p, "ch07-speaker-lines", w = 3.64, h = 2.77)

# -------- モデルを当てて出力を読む
m1 <- lmer(VOT ~ condition + (1 + condition | speaker) + (1 | word),
           data = vot)
summary(m1, correlation = FALSE)
fe <- coef(summary(m1))
vc <- as.data.frame(VarCorr(m1))
sd_of <- function(grp, v1, v2 = NA) vc$sdcor[vc$grp == grp & vc$var1 %in% v1 & (is.na(v2) & is.na(vc$var2) | vc$var2 %in% v2)]
b1 <- fe["conditionvoiceless", "Estimate"]; se1 <- fe["conditionvoiceless", "Std. Error"]
df1 <- fe["conditionvoiceless", "df"]
s_word <- sd_of("word", "(Intercept)"); s_int <- sd_of("speaker", "(Intercept)")
s_slope <- sd_of("speaker", "conditionvoiceless"); s_res <- sd_of("Residual", NA)
rho <- vc$sdcor[vc$grp == "speaker" & !is.na(vc$var2)]
set.seed(42); drawn_sd <- { invisible(rnorm(10, 0, 6)); sd(rnorm(10, 0, 10)) }

# -------- ランダム傾きを許すと何が変わるか
m0 <- lmer(VOT ~ condition + (1 | speaker) + (1 | word), data = vot)
fe0 <- coef(summary(m0))
tb <- rbind(slope = fe["conditionvoiceless", ],
            intercept_only = fe0["conditionvoiceless", ])
data.frame(round(tb[, 1:4], 2), check.names = FALSE,
           p = format.pval(tb[, 5], digits = 2, eps = 0.001))

# -------- 部分プーリング
fit_thin <- function(keep_n) {
  thin <- vot |> group_by(speaker, condition) |>
    filter(speaker != "S02" | is.na(keep_n) | row_number() <= keep_n) |>
    ungroup()
  f <- lmer(VOT ~ condition + (1 + condition | speaker) + (1 | word),
            data = thin)
  raw <- thin |> filter(speaker == "S02") |> group_by(condition) |>
    summarise(m = mean(VOT))
  tibble(n = sum(thin$speaker == "S02"), raw = diff(raw$m),
         model = coef(f)$speaker["S02", "conditionvoiceless"],
         grand = fixef(f)[["conditionvoiceless"]])
}
pool <- map_dfr(list(NA, 4, 1), fit_thin) |>
  mutate(moved_pct = 100 * (raw - model) / (raw - grand))
pool

# -------- ランダム効果の構造：相関を外す
m_diag <- lmer(VOT ~ condition + diag(1 + condition | speaker) +
                 (1 | word), data = vot)
VarCorr(m_diag)
m_bar <- lmer(VOT ~ condition + (1 + condition || speaker) +
                (1 | word), data = vot)
VarCorr(m_bar)
vc_bar <- as.data.frame(VarCorr(m_bar))
rho_bar <- vc_bar$sdcor[!is.na(vc_bar$var2)][1]
vc_diag <- as.data.frame(VarCorr(m_diag))
s_slope_diag <- vc_diag$sdcor[vc_diag$grp == "speaker" & vc_diag$var1 == "conditionvoiceless" & is.na(vc_diag$var2)]

# -------- よくある誤り：推定できないランダム傾き
m_bad <- lmer(VOT ~ condition + (1 + condition | speaker) +
                (1 + condition | word), data = vot)
c(default = isSingular(m_bad), tol_1e3 = isSingular(m_bad, tol = 1e-3))
as.data.frame(VarCorr(m_bad)) |> filter(grp == "word")
vb <- as.data.frame(VarCorr(m_bad)); rho_bad <- vb$sdcor[vb$grp == "word" & !is.na(vb$var2)]

# -------- 診断と収束
d_res <- tibble(fitted = fitted(m1), resid = resid(m1),
                condition = vot$condition)
p <- ggplot(d_res, aes(fitted, resid, shape = condition)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_point(size = 1.3) +
  scale_shape_manual(values = c(1, 16), name = "条件") +
  labs(x = "当てはめ値（ms）", y = "残差（ms）")
save_fig(p, "ch07-resid", w = 3.92, h = 2.45)
res_sd <- tapply(d_res$resid, d_res$condition, sd)
# 残差の SD を条件ごとに変えたモデル（固定効果とランダム効果は m1 と同じ）
m_het <- glmmTMB::glmmTMB(VOT ~ condition + (1 + condition | speaker) +
                            (1 | word), dispformula = ~ condition,
                          data = vot, REML = TRUE)
fe_het <- coef(summary(m_het))$cond["conditionvoiceless", ]
sd_het <- exp(cumsum(glmmTMB::fixef(m_het)$disp))

# -------- 実測データで確かめる（Lab B）
h95 <- load_h95() |>
  filter(group %in% c("男性", "女性")) |>
  filter(vowel %in% c("i", "e", "u", "o", "I", "E", "U", "V")) |>
  mutate(tense = if_else(vowel %in% c("i", "e", "u", "o"),
                         "緊張", "弛緩"),
         tense = factor(tense, c("弛緩", "緊張")),
         log_dur = log(dur))
m_h <- lmer(log_dur ~ tense + (1 + tense | speaker) + (1 | vowel),
            data = h95)
summary(m_h, correlation = FALSE)$coefficients
bh <- fixef(m_h)[["tense緊張"]]; ci_h <- confint(m_h, parm = "tense緊張", method = "Wald")

# -------- 報告の書き方

# -------- まとめ

# -------- 練習問題
