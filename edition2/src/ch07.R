# 線形混合効果モデル
# 『音声研究のための統計解析 ― R で学ぶ統計モデリングと再現可能な研究実践』第2版
# 付属コード。本文（地の文）は含まない。
# 実行は作業ディレクトリを edition2/ にして: Rscript src/ch07.R

# --- チャンク: setup ---
source("R/setup.R"); source("R/sim.R")
suppressPackageStartupMessages({ library(lme4); library(lmerTest) })

# == 本章の問い ==

# == なぜ単純な回帰ではいけないのか ==

# --- チャンク: data ---
vot <- sim_vot()
truth <- attr(vot, "truth")
m_lm <- lm(VOT ~ condition, data = vot)
se_lm <- coef(summary(m_lm))["conditionvoiceless", "Std. Error"]
keep("ch07.n_spk", nlevels(vot$speaker), 0)
keep("ch07.n_word_per", 20, 0)
keep("ch07.n_obs", nrow(vot), 0)
keep("ch07.se_lm", se_lm, 2)

# --- チャンク: design-effect ---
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
keep("ch07.de_sd_lo", de$sd_spk[1], 1)
keep("ch07.de_sd_hi", de$sd_spk[4], 0)
keep("ch07.de_w_lo", de$se_within[1], 2)
keep("ch07.de_w_hi", de$se_within[4], 2)
keep("ch07.de_b_lo", de$se_between[1], 2)
keep("ch07.de_b_hi", de$se_between[4], 2)

# == 図で見る話者差 ==

# --- チャンク: fig-lines ---
spk_means <- vot |> group_by(speaker, condition) |>
  summarise(VOT = mean(VOT))
grand <- vot |> group_by(condition) |> summarise(VOT = mean(VOT))
p <- ggplot(spk_means, aes(condition, VOT, group = speaker)) +
  geom_line(colour = "grey55", linewidth = 0.46) +
  geom_point(colour = "grey40", size = 1) +
  geom_line(data = grand, aes(group = 1), linewidth = 1.3) +
  labs(x = "条件", y = "平均 VOT（ms）")
save_fig(p, "ch07-speaker-lines", w = 3.64, h = 2.77)

# == モデルを当てて出力を読む ==

# --- チャンク: fit ---
m1 <- lmer(VOT ~ condition + (1 + condition | speaker) + (1 | word),
           data = vot)
summary(m1, correlation = FALSE)

# --- チャンク: fit-values ---
fe <- coef(summary(m1))
vc <- as.data.frame(VarCorr(m1))
sd_of <- function(grp, v1, v2 = NA) vc$sdcor[vc$grp == grp & vc$var1 %in% v1 & (is.na(v2) & is.na(vc$var2) | vc$var2 %in% v2)]
b1 <- fe["conditionvoiceless", "Estimate"]; se1 <- fe["conditionvoiceless", "Std. Error"]
df1 <- fe["conditionvoiceless", "df"]
s_word <- sd_of("word", "(Intercept)"); s_int <- sd_of("speaker", "(Intercept)")
s_slope <- sd_of("speaker", "conditionvoiceless"); s_res <- sd_of("Residual", NA)
rho <- vc$sdcor[vc$grp == "speaker" & !is.na(vc$var2)]
set.seed(42); drawn_sd <- { invisible(rnorm(10, 0, 6)); sd(rnorm(10, 0, 10)) }
keep("ch07.n_obs2", nrow(vot), 0)
keep("ch07.s_word", s_word, 2)
keep("ch07.s_int", s_int, 2)
keep("ch07.s_slope", s_slope, 2)
keep("ch07.s_res", s_res, 2)
keep("ch07.b1", b1, 1)
keep("ch07.se1", se1, 2)
keep("ch07.df1", df1, 1)
keep("ch07.se_lm2", se_lm, 2)
keep("ch07.se1b", se1, 2)
keep("ch07.se_ratio", se1 / se_lm, 1)
keep("ch07.s_slope2", s_slope, 1)
keep("ch07.s_slope3", s_slope, 1)
keep("ch07.truth_slope", truth$sd_slope, 0)
keep("ch07.drawn_sd", drawn_sd, 1)
keep("ch07.rho", rho, 2)

# == ランダム傾きを許すと何が変わるか ==

# --- チャンク: fit-int ---
m0 <- lmer(VOT ~ condition + (1 | speaker) + (1 | word), data = vot)
fe0 <- coef(summary(m0))
tb <- rbind(slope = fe["conditionvoiceless", ],
            intercept_only = fe0["conditionvoiceless", ])
data.frame(round(tb[, 1:4], 2), check.names = FALSE,
           p = format.pval(tb[, 5], digits = 2, eps = 0.001))
keep("ch07.se0", fe0["conditionvoiceless", "Std. Error"], 2)

# == 部分プーリング ==

# --- チャンク: pooling ---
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
keep("ch07.pool_raw20", pool$raw[1], 1)
keep("ch07.pool_mod20", pool$model[1], 1)
keep("ch07.pool_pct20", pool$moved_pct[1], 0)
keep("ch07.pool_pct2", pool$moved_pct[3], 0)

# == ランダム効果の構造：相関を外す ==
as.character(packageVersion("lme4"))

# --- チャンク: diag ---
m_diag <- lmer(VOT ~ condition + diag(1 + condition | speaker) +
                 (1 | word), data = vot)
VarCorr(m_diag)

# --- チャンク: doublebar ---
m_bar <- lmer(VOT ~ condition + (1 + condition || speaker) +
                (1 | word), data = vot)
VarCorr(m_bar)

# --- チャンク: diag-values ---
vc_bar <- as.data.frame(VarCorr(m_bar))
rho_bar <- vc_bar$sdcor[!is.na(vc_bar$var2)][1]
vc_diag <- as.data.frame(VarCorr(m_diag))
s_slope_diag <- vc_diag$sdcor[vc_diag$grp == "speaker" & vc_diag$var1 == "conditionvoiceless" & is.na(vc_diag$var2)]
keep("ch07.rho_bar", rho_bar, 2)
keep("ch07.s_slope_diag", s_slope_diag, 2)

# == よくある誤り：推定できないランダム傾き ==

# --- チャンク: bad-slope ---
m_bad <- lmer(VOT ~ condition + (1 + condition | speaker) +
                (1 + condition | word), data = vot)
c(default = isSingular(m_bad), tol_1e3 = isSingular(m_bad, tol = 1e-3))
as.data.frame(VarCorr(m_bad)) |> filter(grp == "word")

# --- チャンク: bad-values ---
vb <- as.data.frame(VarCorr(m_bad)); rho_bad <- vb$sdcor[vb$grp == "word" & !is.na(vb$var2)]
keep("ch07.rho_bad", rho_bad, 3)

# == 診断と収束 ==

# --- チャンク: diag-plot ---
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
keep("ch07.res_sd_vl", res_sd[["voiceless"]], 2)
keep("ch07.res_sd_v", res_sd[["voiced"]], 2)
keep("ch07.het_sd_v", sd_het[[1]], 2)
keep("ch07.het_sd_vl", sd_het[[2]], 2)
keep("ch07.het_b", fe_het[["Estimate"]], 1)
keep("ch07.het_se", fe_het[["Std. Error"]], 2)

# == 実測データで確かめる（Lab B） ==

# --- チャンク: h95 ---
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

# --- チャンク: h95-values ---
bh <- fixef(m_h)[["tense緊張"]]; ci_h <- confint(m_h, parm = "tense緊張", method = "Wald")
keep("ch07.h95_nspk", nlevels(droplevels(h95$speaker)), 0)
keep("ch07.h95_n", nrow(h95), 0)
keep("ch07.h95_ratio", exp(bh), 2)
keep("ch07.h95_lo", exp(ci_h[1]), 2)
keep("ch07.h95_hi", exp(ci_h[2]), 2)

# == 報告の書き方 ==
keep("ch07.rep_b", b1, 1)
keep("ch07.rep_se", se1, 2)
keep("ch07.rep_df", df1, 1)
keep("ch07.rep_t", fe["conditionvoiceless", "t value"], 2)
keep("ch07.rep_sslope", s_slope, 1)
keep("ch07.rep_hb", fe_het[["Estimate"]], 1)
keep("ch07.rep_hse", fe_het[["Std. Error"]], 2)
keep("ch07.rep_b_en", b1, 1)
keep("ch07.rep_se_en", se1, 2)
keep("ch07.rep_df_en", df1, 1)
keep("ch07.rep_t_en", fe["conditionvoiceless", "t value"], 2)
keep("ch07.rep_sslope_en", s_slope, 1)
keep("ch07.rep_hb_en", fe_het[["Estimate"]], 1)
keep("ch07.rep_hse_en", fe_het[["Std. Error"]], 2)

# == まとめ ==

# == 練習問題 ==

# == 文献案内 ==

# == 参考文献 ==
