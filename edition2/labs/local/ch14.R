# ch14 の実習（edition2/ で実行する。Quarto なら quarto render src/ch14.qmd でもよい）
source("R/setup.R"); source("R/sim.R")

# -------- 事後推定・効果量・同等性検定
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

# -------- 本章の問い

# -------- モデルから対比を取り出す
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
em <- emmeans(m, ~ place)
tab(summary(em, infer = TRUE)[, c("place", "emmean", "SE", "df",
                                  "lower.CL", "upper.CL")], 2)
adj <- c("none", "tukey", "holm", "bonferroni")
pw <- lapply(adj, function(a) summary(pairs(em, adjust = a)))
ptab <- data.frame(contrast = pw[[1]]$contrast, est = pw[[1]]$estimate,
                   SE = pw[[1]]$SE, sapply(pw, function(x) x$p.value))
names(ptab)[4:7] <- adj
tab(ptab, 4)
pla <- ptab[ptab$contrast == "labial - alveolar", ]
cmp <- avg_comparisons(m, variables = list(place = "pairwise"))
tab(cmp[, c("contrast", "estimate", "std.error", "p.value")], 3)
cmp_la <- cmp[cmp$contrast == "alveolar - labial" |
                cmp$contrast == "labial - alveolar", ]
ct <- contrast(em, list(velar_vs_rest = c(-0.5, -0.5, 1)))
tab(summary(ct, infer = TRUE)[, c("contrast", "estimate", "SE", "df",
                                  "lower.CL", "upper.CL", "p.value")],
    3)

# -------- 多重比較の調整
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

# -------- 効果量
sig_res <- sigma(m)
vc <- as.data.frame(VarCorr(m))
sig_tot <- sqrt(sum(vc$vcov))
es_res <- eff_size(em, sigma = sig_res, edf = df.residual(m))
es_tot <- eff_size(em, sigma = sig_tot, edf = df.residual(m))
data.frame(contrast = summary(es_res)$contrast,
           raw_ms = round(summary(pairs(em))$estimate, 1),
           d_resid = round(summary(es_res)$effect.size, 2),
           d_total = round(summary(es_tot)$effect.size, 2))

# -------- よくある誤り：一方は有意、他方は有意でない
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
fit_g <- function(g) {
  f <- lmer(y ~ cond + (1 | speaker), data = subset(dg, group == g))
  coef(summary(f))["condb", c("Estimate", "Pr(>|t|)")]
}
m_int <- lmer(y ~ cond * group + (1 | speaker), data = dg)
rbind(native = fit_g("native"), learner = fit_g("learner"),
      interaction = coef(summary(m_int))["condb:groupnative",
                                         c("Estimate", "Pr(>|t|)")])
rn <- fit_g("native"); rl <- fit_g("learner")
ri <- coef(summary(m_int))["condb:groupnative", ]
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

# -------- SESOI と同等性検定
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
sc <- summary(cs, infer = TRUE, level = 0.90)
st <- summary(test(cs, delta = sesoi, side = "equivalence"))
sc95 <- summary(cs, infer = TRUE)
sm8 <- sim_small(seed = 110, n_spk = 8)
m_8 <- lmer(vot ~ cond + (1 + cond | speaker) + (1 | item), data = sm8)
cs8 <- contrast(emmeans(m_8, ~ cond), "revpairwise")
s8 <- summary(cs8, infer = TRUE, level = 0.90)
s8e <- summary(test(cs8, delta = sesoi, side = "equivalence"))
round(c(est = s8$estimate, lo90 = s8$lower.CL, hi90 = s8$upper.CL,
        p_equiv = s8e$p.value), 2)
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
spk_m <- aggregate(vot ~ speaker + cond, sm, mean)
wide <- reshape(spk_m, idvar = "speaker", timevar = "cond",
                direction = "wide")
tt <- TOSTER::t_TOST(x = wide$vot.fast, y = wide$vot.slow,
                     paired = TRUE, eqb = sesoi, hypothesis = "EQU",
                     smd_ci = "t")
tab(tt$TOST, 3)

# -------- ベイズの ROPE との関係
mu <- sc95$estimate; se <- sc95$SE; dfs <- sc95$df
p_rope <- pt((sesoi - mu) / se, dfs) - pt((-sesoi - mu) / se, dfs)
# （本文では実行しない例）
# library(brms)
# fit <- brm(vot ~ cond + (1 + cond | speaker) + (1 | item), data = sm,
#            prior = prior(normal(0, 5), class = b),
#            file = "_cache/brms/ch14-rope", file_refit = "on_change",
#            seed = 14)
# mean(abs(as_draws_df(fit)$b_condfast) < 3)   # ROPE に入る事後確率

# -------- 実測データで確かめる（Lab B）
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

# -------- 報告の書き方

# -------- まとめ

# -------- 練習問題
