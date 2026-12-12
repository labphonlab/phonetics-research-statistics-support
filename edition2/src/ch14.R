# 事後推定・効果量・同等性検定
# 『音声研究のための統計解析 ― R で学ぶ統計モデリングと再現可能な研究実践』第2版
# 付属コード。本文（地の文）は含まない。
# 実行は作業ディレクトリを edition2/ にして: Rscript src/ch14.R

# --- チャンク: setup ---
source("R/setup.R"); source("R/sim.R")
suppressPackageStartupMessages({
  library(lme4); library(lmerTest); library(emmeans)
  library(marginaleffects)
})
emm_options(lmer.df = "satterthwaite")
tab <- function(x, digits = 3) {
  s <- as.data.frame(x)
  s[] <- lapply(s, function(v) if (is.numeric(v)) round(v, digits) else v)
  s
}

# == 本章の問い ==

# == モデルから対比を取り出す ==

# --- チャンク: data ---
sim_place <- function(seed = 12, n_spk = 12, n_word = 8,
                      mu = c(labial = 52, alveolar = 56, velar = 70),
                      sd_spk = 6, sd_word = 4, sd_res = 7) {
  set.seed(seed)
  w <- data.frame(word = sprintf("w%02d", seq_len(3 * n_word)),
                  place = rep(names(mu), each = n_word))
  w$u_w <- rnorm(nrow(w), 0, sd_word)
  s <- data.frame(speaker = sprintf("S%02d", seq_len(n_spk)),
                  u_s = rnorm(n_spk, 0, sd_spk))
  d <- merge(s, w)
  d$vot <- mu[d$place] + d$u_s + d$u_w + rnorm(nrow(d), 0, sd_res)
  d$place <- factor(d$place, names(mu)); d$speaker <- factor(d$speaker)
  d$word <- factor(d$word)
  attr(d, "truth") <- list(mu = mu, sd_res = sd_res, sd_spk = sd_spk,
                           sd_word = sd_word)
  as_tibble(d)
}
vot <- sim_place(); truth <- attr(vot, "truth")
m <- lmer(vot ~ place + (1 | speaker) + (1 | word), data = vot)
keep("ch14.n_spk", nlevels(vot$speaker), 0)
keep("ch14.n_word", 8, 0)
keep("ch14.n_word_all", nlevels(vot$word), 0)
keep("ch14.n_obs", nrow(vot), 0)

# --- チャンク: emm ---
em <- emmeans(m, ~ place)
tab(summary(em, infer = TRUE)[, c("place", "emmean", "SE", "df",
                                  "lower.CL", "upper.CL")], 2)
keep("ch14.em_lab", summary(em)$emmean[1], 1)
keep("ch14.em_alv", summary(em)$emmean[2], 1)
keep("ch14.em_vel", summary(em)$emmean[3], 1)

# --- チャンク: pairs ---
adj <- c("none", "tukey", "holm", "bonferroni")
pw <- lapply(adj, function(a) summary(pairs(em, adjust = a)))
ptab <- data.frame(contrast = pw[[1]]$contrast, est = pw[[1]]$estimate,
                   SE = pw[[1]]$SE, sapply(pw, function(x) x$p.value))
names(ptab)[4:7] <- adj
tab(ptab, 4)

# --- チャンク: pairs-values ---
pla <- ptab[ptab$contrast == "labial - alveolar", ]
keep("ch14.d_la", pla$est, 1)
keep("ch14.se_la", pla$SE, 1)
keep_p("ch14.p_la_none", pla$none)
keep_p("ch14.p_la_tukey", pla$tukey)
keep_p("ch14.p_la_holm", pla$holm)
keep_p("ch14.p_la_bonf", pla$bonferroni)

# --- チャンク: me ---
cmp <- avg_comparisons(m, variables = list(place = "pairwise"))
tab(cmp[, c("contrast", "estimate", "std.error", "p.value")], 3)

# --- チャンク: me-values ---
cmp_la <- cmp[cmp$contrast == "alveolar - labial" |
                cmp$contrast == "labial - alveolar", ]
keep("ch14.me_la", abs(cmp_la$estimate), 1)
keep_p("ch14.me_p", cmp_la$p.value)
keep_p("ch14.me_p2", pla$none)

# --- チャンク: custom ---
ct <- contrast(em, list(velar_vs_rest = c(-0.5, -0.5, 1)))
tab(summary(ct, infer = TRUE)[, c("contrast", "estimate", "SE", "df",
                                  "lower.CL", "upper.CL", "p.value")],
    3)
keep("ch14.ct_est", summary(ct)$estimate, 1)
keep("ch14.ct_lo", summary(ct, infer = TRUE)$lower.CL, 1)
keep("ch14.ct_hi", summary(ct, infer = TRUE)$upper.CL, 1)

# == 多重比較の調整 ==

# --- チャンク: fwer ---
set.seed(14)
one_rep <- function(n = 10) {
  g <- factor(rep(1:3, each = n)); y <- rnorm(3 * n)
  p <- pairwise.t.test(y, g, p.adjust.method = "none")$p.value
  p <- p[!is.na(p)]
  c(none = min(p), holm = min(p.adjust(p, "holm")),
    bonferroni = min(p.adjust(p, "bonferroni")),
    tukey = min(TukeyHSD(aov(y ~ g))$g[, "p adj"]))
}
pm <- t(replicate(6000, one_rep()))
round(colMeans(pm < 0.05), 3)
keep("ch14.fwer_none", 100 * mean(pm[, "none"] < 0.05), 1)
keep("ch14.fwer_theory", 100 * (1 - 0.95^3), 1)
keep("ch14.fwer_holm", 100 * mean(pm[, "holm"] < 0.05), 1)
keep("ch14.fwer_bonf", 100 * mean(pm[, "bonferroni"] < 0.05), 1)
keep("ch14.fwer_tukey", 100 * mean(pm[, "tukey"] < 0.05), 1)
keep("ch14.fwer_se", 100 * sqrt(0.05 * 0.95 / 6000), 1)

# == 効果量 ==

# --- チャンク: es ---
sig_res <- sigma(m)
vc <- as.data.frame(VarCorr(m))
sig_tot <- sqrt(sum(vc$vcov))
es_res <- eff_size(em, sigma = sig_res, edf = df.residual(m))
es_tot <- eff_size(em, sigma = sig_tot, edf = df.residual(m))
data.frame(contrast = summary(es_res)$contrast,
           raw_ms = round(summary(pairs(em))$estimate, 1),
           d_resid = round(summary(es_res)$effect.size, 2),
           d_total = round(summary(es_tot)$effect.size, 2))
keep("ch14.es_raw", summary(pairs(em))$estimate[1], 1)
keep("ch14.sig_res", sig_res, 1)
keep("ch14.d_res", summary(es_res)$effect.size[1], 2)
keep("ch14.sig_tot", sig_tot, 1)
keep("ch14.d_tot", summary(es_tot)$effect.size[1], 2)

# == よくある誤り：一方は有意、他方は有意でない ==

# --- チャンク: diffsig ---
sim_group <- function(seed = 24, n_spk = 12, n_item = 10, eff = 4,
                      sd_slope = 6, sd_res = 10) {
  set.seed(seed)
  d <- expand.grid(item = 1:n_item, cond = c("a", "b"),
                   speaker = 1:(2 * n_spk))
  d$group <- ifelse(d$speaker <= n_spk, "native", "learner")
  us <- rnorm(2 * n_spk, 0, 5); ub <- rnorm(2 * n_spk, 0, sd_slope)
  d$y <- 50 + us[d$speaker] + (eff + ub[d$speaker]) * (d$cond == "b") +
    rnorm(nrow(d), 0, sd_res)
  d$speaker <- factor(d$speaker); d$group <- factor(d$group)
  d
}
dg <- sim_group()

# --- チャンク: diffsig2 ---
fit_g <- function(g) {
  f <- lmer(y ~ cond + (1 | speaker), data = subset(dg, group == g))
  coef(summary(f))["condb", c("Estimate", "Pr(>|t|)")]
}
m_int <- lmer(y ~ cond * group + (1 | speaker), data = dg)
rbind(native = fit_g("native"), learner = fit_g("learner"),
      interaction = coef(summary(m_int))["condb:groupnative",
                                         c("Estimate", "Pr(>|t|)")])

# --- チャンク: diffsig-values ---
rn <- fit_g("native"); rl <- fit_g("learner")
ri <- coef(summary(m_int))["condb:groupnative", ]
keep("ch14.g_nat", rn[["Estimate"]], 1)
keep_p("ch14.p_nat", rn[["Pr(>|t|)"]])
keep("ch14.g_lea", rl[["Estimate"]], 1)
keep_p("ch14.p_lea", rl[["Pr(>|t|)"]])
keep("ch14.g_int", ri[["Estimate"]], 1)
keep_p("ch14.p_int", ri[["Pr(>|t|)"]])

# --- チャンク: diffsig-sim ---
set.seed(15)
sd_d <- sqrt(6^2 + 2 * 10^2 / 10)
r <- replicate(5000, {
  a <- rnorm(12, 4, sd_d); b <- rnorm(12, 4, sd_d)
  c(pa = t.test(a)$p.value, pb = t.test(b)$p.value,
    pint = t.test(a, b)$p.value)
})
sig <- r < 0.05
c(one_only = mean(xor(sig["pa", ], sig["pb", ])),
  both = mean(sig["pa", ] & sig["pb", ]),
  interaction = mean(sig["pint", ]))
keep("ch14.sim_one", 100 * mean(xor(sig["pa", ], sig["pb", ])), 0)
keep("ch14.sim_both", 100 * mean(sig["pa", ] & sig["pb", ]), 0)
keep("ch14.sim_int", 100 * mean(sig["pint", ]), 1)

# == SESOI と同等性検定 ==

# --- チャンク: tost-sim ---
sim_small <- function(seed = 11, n_spk = 24, n_item = 30, eff = 0.8,
                      sd_spk = 6, sd_slope = 1.5, sd_item = 3,
                      sd_res = 7) {
  set.seed(seed)
  d <- expand.grid(item = seq_len(n_item), cond = c("slow", "fast"),
                   speaker = seq_len(n_spk))
  us <- rnorm(n_spk, 0, sd_spk); ub <- rnorm(n_spk, 0, sd_slope)
  ui <- rnorm(n_item, 0, sd_item)
  d$vot <- 60 + us[d$speaker] + ui[d$item] +
    (eff + ub[d$speaker]) * (d$cond == "fast") +
    rnorm(nrow(d), 0, sd_res)
  d$speaker <- factor(d$speaker); d$item <- factor(d$item)
  d$cond <- factor(d$cond, c("slow", "fast")); d
}
sm <- sim_small()
m_s <- lmer(vot ~ cond + (1 + cond | speaker) + (1 | item), data = sm)
em_s <- emmeans(m_s, ~ cond)
cs <- contrast(em_s, "revpairwise")
sesoi <- 3
cols <- c("estimate", "SE", "df", "p.value")
tab(rbind(
  difference = summary(cs, infer = TRUE)[, cols],
  equivalence = summary(test(cs, delta = sesoi,
                             side = "equivalence"))[, cols]), 3)

# --- チャンク: tost-values ---
sc <- summary(cs, infer = TRUE, level = 0.90)
st <- summary(test(cs, delta = sesoi, side = "equivalence"))
sc95 <- summary(cs, infer = TRUE)
keep("ch14.s_est", sc95$estimate, 2)
keep("ch14.s_se", sc95$SE, 2)
keep_p("ch14.s_p", sc95$p.value)
keep_p("ch14.s_peq", st$p.value)
keep("ch14.sesoi", sesoi, 0)
keep("ch14.s_lo90", sc$lower.CL, 2)
keep("ch14.s_hi90", sc$upper.CL, 2)
keep("ch14.sesoi2", sesoi, 0)

# --- チャンク: tost-small ---
sm8 <- sim_small(seed = 110, n_spk = 8)
m_8 <- lmer(vot ~ cond + (1 + cond | speaker) + (1 | item), data = sm8)
cs8 <- contrast(emmeans(m_8, ~ cond), "revpairwise")
s8 <- summary(cs8, infer = TRUE, level = 0.90)
s8e <- summary(test(cs8, delta = sesoi, side = "equivalence"))
round(c(est = s8$estimate, lo90 = s8$lower.CL, hi90 = s8$upper.CL,
        p_equiv = s8e$p.value), 2)
keep("ch14.s8_lo", s8$lower.CL, 1)
keep("ch14.s8_hi", s8$upper.CL, 1)
keep_p("ch14.s8_p", s8e$p.value)

# --- チャンク: fig-tost ---
ci <- function(x, lab) {
  a <- summary(x, infer = TRUE, level = 0.90); b <- summary(x, infer = TRUE)
  data.frame(lab = lab, est = a$estimate, lo90 = a$lower.CL,
             hi90 = a$upper.CL, lo95 = b$lower.CL, hi95 = b$upper.CL)
}
dd <- rbind(ci(cs, "話者24名"), ci(cs8, "話者8名"))
p <- ggplot(dd, aes(est, lab)) +
  annotate("rect", xmin = -sesoi, xmax = sesoi, ymin = -Inf, ymax = Inf,
           fill = "grey85") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_linerange(aes(xmin = lo95, xmax = hi95), linewidth = 0.46) +
  geom_linerange(aes(xmin = lo90, xmax = hi90), linewidth = 1.3) +
  geom_point(size = 2.2) + labs(x = "速い発話 − 遅い発話の VOT（ms）", y = NULL)
save_fig(p, "ch14-tost", w = 4.2, h = 1.87)

# --- チャンク: toster ---
spk_m <- aggregate(vot ~ speaker + cond, sm, mean)
wide <- reshape(spk_m, idvar = "speaker", timevar = "cond",
                direction = "wide")
tt <- TOSTER::t_TOST(x = wide$vot.fast, y = wide$vot.slow,
                     paired = TRUE, eqb = sesoi, hypothesis = "EQU",
                     smd_ci = "t")
tab(tt$TOST, 3)
keep_p("ch14.tt_p", max(tt$TOST$p.value[-1]))
keep_p("ch14.tt_p2", st$p.value)

# == ベイズの ROPE との関係 ==

# --- チャンク: rope ---
mu <- sc95$estimate; se <- sc95$SE; dfs <- sc95$df
p_rope <- pt((sesoi - mu) / se, dfs) - pt((-sesoi - mu) / se, dfs)
keep("ch14.rope_d", sesoi, 0)
keep("ch14.rope_p", 100 * p_rope, 2)

# --- チャンク: brms-rope（本文では実行しない例） ---
# library(brms)
# fit <- brm(vot ~ cond + (1 + cond | speaker) + (1 | item), data = sm,
#            prior = prior(normal(0, 5), class = b),
#            file = "_cache/brms/ch14-rope", file_refit = "on_change",
#            seed = 14)
# mean(abs(as_draws_df(fit)$b_condfast) < 3)   # ROPE に入る事後確率

# == 実測データで確かめる（Lab B） ==

# --- チャンク: h95 ---
h95 <- load_h95() |>
  filter(group %in% c("男性", "女性"),
         vowel %in% c("i", "e", "u", "o", "I", "E", "U", "V")) |>
  mutate(tense = factor(if_else(vowel %in% c("i", "e", "u", "o"),
                                "緊張", "弛緩"), c("弛緩", "緊張")),
         sex = droplevels(group), log_dur = log(dur))
m_h <- lmer(log_dur ~ tense * sex + (1 + tense | speaker) + (1 | vowel),
            data = h95)
em_h <- emmeans(m_h, ~ tense | sex)
cn <- contrast(em_h, "revpairwise")
rat_l <- summary(cn, infer = TRUE)
ia_l <- summary(pairs(cn, by = NULL), infer = TRUE)
tab(rat_l[, c("sex", "estimate", "SE", "lower.CL", "upper.CL")], 3)
keep("ch14.h_m", exp(rat_l$estimate[1]), 2)
keep("ch14.h_m_lo", exp(rat_l$lower.CL[1]), 2)
keep("ch14.h_m_hi", exp(rat_l$upper.CL[1]), 2)
keep("ch14.h_f", exp(rat_l$estimate[2]), 2)
keep("ch14.h_f_lo", exp(rat_l$lower.CL[2]), 2)
keep("ch14.h_f_hi", exp(rat_l$upper.CL[2]), 2)
keep("ch14.h_ia", exp(ia_l$estimate), 2)
keep("ch14.h_ia_lo", exp(ia_l$lower.CL), 2)
keep("ch14.h_ia_hi", exp(ia_l$upper.CL), 2)

# == 報告の書き方 ==
keep("ch14.rep_la", pla$est, 1)
keep("ch14.rep_se", pla$SE, 1)
keep_p("ch14.rep_p", pla$tukey)
keep("ch14.rep_d", summary(es_res)$effect.size[1], 2)
keep("ch14.rep_s", sc95$estimate, 2)
keep("ch14.rep_sesoi", sesoi, 0)
keep_p("ch14.rep_peq", st$p.value)
keep("ch14.rep_lo", sc$lower.CL, 2)
keep("ch14.rep_hi", sc$upper.CL, 2)
keep("ch14.rep_la_en", pla$est, 1)
keep("ch14.rep_se_en", pla$SE, 1)
keep_p("ch14.rep_p_en", pla$tukey)
keep("ch14.rep_d_en", summary(es_res)$effect.size[1], 2)
keep("ch14.rep_sesoi_en", sesoi, 0)
keep("ch14.rep_s_en", sc95$estimate, 2)
keep_p("ch14.rep_peq_en", st$p.value)
keep("ch14.rep_lo_en", sc$lower.CL, 2)
keep("ch14.rep_hi_en", sc$upper.CL, 2)

# == まとめ ==

# == 練習問題 ==

# == 文献案内 ==

# == 参考文献 ==
