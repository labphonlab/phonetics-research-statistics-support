# 研究質問・仮説・推定対象
# 『音声研究のための統計解析 ― R で学ぶ統計モデリングと再現可能な研究実践』第2版
# 付属コード。本文（地の文）は含まない。
# 実行は作業ディレクトリを edition2/ にして: Rscript src/ch01.R

# --- チャンク: setup ---
source("R/setup.R"); source("R/sim.R")
suppressPackageStartupMessages({ library(lme4); library(lmerTest) })
Sys.setenv(LANGUAGE = "en")

# == 本章の問い ==

# == 問いから推定値まで ==

# == 分析の単位と母集団 ==

# == 同じデータ、三つの推定対象 ==

# --- チャンク: unbalanced ---
vot <- sim_vot()
truth <- attr(vot, "truth")
spk_eff <- vot |>
  summarise(m = mean(VOT), .by = c(speaker, condition)) |>
  pivot_wider(names_from = condition, values_from = m) |>
  mutate(eff = voiceless - voiced)
n_by <- spk_eff |> arrange(eff) |>
  mutate(n = c(2, 2, 3, 3, 4, 6, 8, 10, 10, 10)) |>
  select(speaker, n)
set.seed(11)
unb <- vot |> left_join(n_by, by = "speaker") |>
  slice_sample(prop = 1) |>
  group_by(speaker, condition) |>
  filter(row_number() <= n[1]) |> ungroup()
with(unb, table(condition, speaker))
keep("ch01.n_unb", nrow(unb), 0)

# --- チャンク: three ---
f_tok <- lm(VOT ~ condition, data = unb)
tok <- coef(summary(f_tok))["conditionvoiceless", ]
spk <- unb |>
  summarise(m = mean(VOT), .by = c(speaker, condition)) |>
  pivot_wider(names_from = condition, values_from = m) |>
  mutate(d = voiceless - voiced)
tt <- t.test(spk$d)
f_lmm <- lmer(VOT ~ condition + (1 + condition | speaker) +
                (1 | word), data = unb)
fe <- coef(summary(f_lmm))["conditionvoiceless", ]
vc <- as.data.frame(VarCorr(f_lmm))
sd_new <- vc$sdcor[vc$grp == "speaker" &
                   vc$var1 == "conditionvoiceless" & is.na(vc$var2)]
pred <- fe[["Estimate"]] +
  c(-1, 1) * 1.96 * sqrt(fe[["Std. Error"]]^2 + sd_new^2)

# --- チャンク: three-values ---
set.seed(42); invisible(rnorm(10, 0, 6))
real_eff <- truth$b_voiceless + mean(rnorm(10, 0, 10))
ci_lmm <- fe[["Estimate"]] +
  c(-1, 1) * qt(.975, fe[["df"]]) * fe[["Std. Error"]]
keep("ch01.truth", truth$b_voiceless, 0)
keep("ch01.truth_sd", truth$sd_slope, 0)
keep("ch01.real", real_eff, 1)

# --- チャンク: three-table ---
est <- tibble(
  推定対象 = c("発話の平均の差\n（発話を等重み）",
               "話者の平均の差\n（話者を等重み）",
               "平均の差\n（混合効果モデル）",
               "新しい話者1人の差\n（個人差の分布）"),
  推定値 = c(tok[["Estimate"]], unname(tt$estimate), fe[["Estimate"]],
             fe[["Estimate"]]),
  下 = c(tok[["Estimate"]] - 1.96 * tok[["Std. Error"]], tt$conf.int[1],
         ci_lmm[1], pred[1]),
  上 = c(tok[["Estimate"]] + 1.96 * tok[["Std. Error"]], tt$conf.int[2],
         ci_lmm[2], pred[2]),
  区間 = c("信頼区間", "信頼区間", "信頼区間", "予測区間")) |>
  mutate(推定対象 = factor(推定対象, rev(推定対象)))
p <- ggplot(est, aes(推定値, 推定対象, shape = 区間)) +
  geom_vline(xintercept = truth$b_voiceless, linetype = "dotted") +
  geom_vline(xintercept = real_eff, linetype = "dashed",
             colour = "grey45") +
  geom_linerange(aes(xmin = 下, xmax = 上)) +
  geom_point(size = 2.4) + scale_shape_manual(values = c(16, 1)) +
  labs(x = "無声 − 有声の VOT の差（ms）", y = NULL, shape = NULL)
save_fig(p, "ch01-estimands", w = 4.2, h = 2.18)
keep("ch01.tok", tok[["Estimate"]], 1)
keep("ch01.spk", tt$estimate, 1)
keep("ch01.gap", tok[["Estimate"]] - tt$estimate, 1)
keep("ch01.se_tok", tok[["Std. Error"]], 2)
keep("ch01.se_spk", tt$stderr, 2)
keep("ch01.lmm", fe[["Estimate"]], 1)
keep("ch01.spk2", tt$estimate, 1)
keep("ch01.pred_lo", pred[1], 0)
keep("ch01.pred_hi", pred[2], 0)
keep("ch01.sd_new", sd_new, 0)
keep("ch01.lmm_rep", fe[["Estimate"]], 0)
keep("ch01.p_pos", 100 * pnorm(fe[["Estimate"]] / sd_new), 1)

# == 係数が推定するものと、欲しいもの ==

# --- チャンク: coding ---
d <- vot |> mutate(gender = factor(gender, c("F", "M")))
f_tr <- lm(VOT ~ condition * gender, data = d)
d$cond_sum <- ifelse(d$condition == "voiceless", 0.5, -0.5)
d$gen_sum <- ifelse(d$gender == "M", 0.5, -0.5)
f_sum <- lm(VOT ~ cond_sum * gen_sum, data = d)
c(treatment = coef(f_tr)[["conditionvoiceless"]],
  sum = coef(f_sum)[["cond_sum"]])
keep("ch01.b_tr", coef(f_tr)[["conditionvoiceless"]], 1)
keep("ch01.b_sum", coef(f_sum)[["cond_sum"]], 1)

# == 一般化の範囲と、区間の意味 ==
keep("ch01.reps", 100, 0)

# --- チャンク: coverage ---
one <- function(s) {
  d <- sim_vot(seed = s)
  f1 <- lm(VOT ~ condition, data = d)
  ci1 <- confint(f1)["conditionvoiceless", ]
  sp <- d |> summarise(m = mean(VOT), .by = c(speaker, condition)) |>
    pivot_wider(names_from = condition, values_from = m) |>
    mutate(dd = voiceless - voiced)
  t2 <- t.test(sp$dd)
  f3 <- suppressWarnings(lmer(VOT ~ condition +
          (1 + condition | speaker) + (1 | word), data = d))
  e3 <- coef(summary(f3))["conditionvoiceless", ]
  ci3 <- e3[1] + c(-1, 1) * qt(.975, e3[3]) * e3[2]
  tibble(method = c("発話を独立とみなす lm", "話者ごとの差の t 検定",
                    "混合効果モデル"),
         est = c(coef(f1)[[2]], t2$estimate, e3[[1]]),
         lo = c(ci1[1], t2$conf.int[1], ci3[1]),
         hi = c(ci1[2], t2$conf.int[2], ci3[2]))
}
res <- map_dfr(1:100, one)
cvr <- res |> summarise(width = mean(hi - lo), sd_est = sd(est),
  cover = mean(lo <= truth$b_voiceless & truth$b_voiceless <= hi),
  .by = method)
cvr

# --- チャンク: coverage-values ---
cv <- setNames(cvr$cover, cvr$method)
wd <- setNames(cvr$width, cvr$method)

# == よくある誤り：発話を単位にして、話者の母集団を語る ==
keep("ch01.cov_lm", 100 * cv[["発話を独立とみなす lm"]], 0)
keep("ch01.w_lm", wd[["発話を独立とみなす lm"]], 1)
keep("ch01.sd_est", cvr$sd_est[1], 1)
keep("ch01.w_spk", wd[["話者ごとの差の t 検定"]], 1)
keep("ch01.cov_spk", 100 * cv[["話者ごとの差の t 検定"]], 0)
keep("ch01.w_lmm", wd[["混合効果モデル"]], 1)
keep("ch01.cov_lmm", 100 * cv[["混合効果モデル"]], 0)

# == 分析計画を先に書く ==

# == 問いから手法を選ぶ ==

# == 実測データで確かめる（Lab B） ==

# --- チャンク: h95 ---
h95 <- load_h95() |>
  filter(group %in% c("男性", "女性"),
         vowel %in% c("i", "e", "u", "o", "I", "E", "U", "V")) |>
  droplevels() |>
  mutate(tense = factor(if_else(vowel %in% c("i", "e", "u", "o"),
                                "緊張", "弛緩"), c("弛緩", "緊張")),
         log_dur = log(dur))
m_spk <- lmer(log_dur ~ tense + (1 + tense | speaker), data = h95)
ci_spk <- confint(m_spk, parm = "tense緊張", method = "Wald")
vm <- h95 |> summarise(ld = mean(log_dur), .by = c(vowel, tense))
t_vow <- t.test(ld ~ tense, data = vm)
c(speaker_model = exp(fixef(m_spk)[["tense緊張"]]),
  vowel_means = exp(diff(unname(t_vow$estimate))))

# --- チャンク: h95-values ---
ci_vow <- exp(-t_vow$conf.int)
keep("ch01.h_ratio", exp(fixef(m_spk)[["tense緊張"]]), 2)
keep("ch01.h_lo", exp(ci_spk[1]), 2)
keep("ch01.h_hi", exp(ci_spk[2]), 2)
keep("ch01.h_nspk", nlevels(h95$speaker), 0)
keep("ch01.h_n", nrow(h95), 0)
keep("ch01.v_ratio", exp(diff(t_vow$estimate)), 2)
keep("ch01.v_lo", ci_vow[2], 2)
keep("ch01.v_hi", ci_vow[1], 2)

# == 報告の書き方 ==
keep("ch01.rep_b", fe[["Estimate"]], 1)
keep("ch01.rep_lo", ci_lmm[1], 1)
keep("ch01.rep_hi", ci_lmm[2], 1)
keep("ch01.rep_plo", pred[1], 0)
keep("ch01.rep_phi", pred[2], 0)
keep("ch01.rep_b_en", fe[["Estimate"]], 1)
keep("ch01.rep_lo_en", ci_lmm[1], 1)
keep("ch01.rep_hi_en", ci_lmm[2], 1)
keep("ch01.rep_plo_en", pred[1], 0)
keep("ch01.rep_phi_en", pred[2], 0)

# == まとめ ==

# == 練習問題 ==

# == 文献案内 ==

# == 参考文献 ==
