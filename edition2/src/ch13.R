# 知覚（2）信号検出理論・順序評定・反応時間
# 『音声研究のための統計解析 ― R で学ぶ統計モデリングと再現可能な研究実践』第2版
# 付属コード。本文（地の文）は含まない。
# 実行は作業ディレクトリを edition2/ にして: Rscript src/ch13.R

# --- チャンク: setup ---
source("R/setup.R"); source("R/sim.R")
suppressPackageStartupMessages({
  library(lme4); library(lmerTest); library(ordinal)
})

# == 本章の問い ==

# == 正答率は感度と基準を混ぜている ==

# --- チャンク: dc ---
dc <- data.frame(listener = c("A", "B", "C"),
                 hit_n = c(84, 95, 73), fa_n = c(16, 27, 5))
dc$hit <- dc$hit_n / 100; dc$fa <- dc$fa_n / 100
dc$accuracy <- (dc$hit_n + 100 - dc$fa_n) / 200
dc$dprime <- qnorm(dc$hit) - qnorm(dc$fa)
dc$crit <- -(qnorm(dc$hit) + qnorm(dc$fa)) / 2
dc[, c("listener", "hit", "fa", "accuracy", "dprime", "crit")]
keep("ch13.acc_A", dc$accuracy[1], 2)
keep("ch13.d_A", dc$dprime[1], 2)
keep("ch13.d_B", dc$dprime[2], 2)
keep("ch13.c_A", round(dc$crit[1], 2) + 0, 2)
keep("ch13.c_B", dc$crit[2], 2)
keep("ch13.c_C", dc$crit[3], 2)

# == ヒット率 100% と誤警報率 0% ==

# --- チャンク: corr ---
dprime_c <- function(h, f, ns, nn,
                     how = c("loglinear", "extreme", "none")) {
  how <- match.arg(how)
  if (how == "loglinear") {
    H <- (h + 0.5) / (ns + 1); F <- (f + 0.5) / (nn + 1)
  } else {
    H <- h / ns; F <- f / nn
    if (how == "extreme") {
      H <- min(max(H, 1 / (2 * ns)), 1 - 1 / (2 * ns))
      F <- min(max(F, 1 / (2 * nn)), 1 - 1 / (2 * nn))
    }
  }
  qnorm(H) - qnorm(F)
}
sapply(c("none", "extreme", "loglinear"),
       function(w) dprime_c(50, 3, 50, 50, w))
keep("ch13.corr_none", dprime_c(50, 3, 50, 50, "none"), 2)
keep("ch13.corr_ext", dprime_c(50, 3, 50, 50, "extreme"), 2)
keep("ch13.corr_ll", dprime_c(50, 3, 50, 50, "loglinear"), 2)

# --- チャンク: corr-sim ---
set.seed(13)
n_l <- 30; nt <- 40; d_true <- 2.5
h <- rbinom(n_l, nt, pnorm(d_true / 2))
f <- rbinom(n_l, nt, pnorm(-d_true / 2))
d_none <- qnorm(h / nt) - qnorm(f / nt)
d_ll <- qnorm((h + 0.5) / (nt + 1)) - qnorm((f + 0.5) / (nt + 1))
c(n_inf = sum(!is.finite(d_none)),
  mean_drop = mean(d_none[is.finite(d_none)]),
  mean_loglin = mean(d_ll))

# --- チャンク: corr-expect ---
# 期待値（40試行のすべてのヒット数・誤警報数について確率で重みづける）
g <- expand.grid(h = 0:nt, f = 0:nt)
w <- dbinom(g$h, nt, pnorm(d_true / 2)) * dbinom(g$f, nt, pnorm(-d_true / 2))
dg <- qnorm(g$h / nt) - qnorm(g$f / nt)
e_drop <- sum((w * dg)[is.finite(dg)]) / sum(w[is.finite(dg)])
e_ll <- sum(w * (qnorm((g$h + 0.5) / (nt + 1)) -
                   qnorm((g$f + 0.5) / (nt + 1))))
keep("ch13.n_inf", sum(!is.finite(d_none)), 0)
keep("ch13.d_true", d_true, 1)
keep("ch13.mean_drop", mean(d_none[is.finite(d_none)]), 2)
keep("ch13.mean_ll", mean(d_ll), 2)
keep("ch13.e_drop", e_drop, 2)
keep("ch13.e_ll", e_ll, 2)

# == ROC：基準を動かして感度を見る ==

# --- チャンク: roc ---
set.seed(21)
nS <- nN <- 400
x_n <- rnorm(nN, 0, 1)
x_s <- rnorm(nS, 1.2, 1.25)   # 信号の分散は大きい
cut <- c(-0.5, 0.3, 1.0, 1.7, 2.4)
r_n <- findInterval(x_n, cut) + 1; r_s <- findInterval(x_s, cut) + 1
roc <- data.frame(k = 1:5, fa = sapply(1:5, function(k) mean(r_n > k)),
                  hit = sapply(1:5, function(k) mean(r_s > k)))
roc$zH <- qnorm(roc$hit); roc$zF <- qnorm(roc$fa)
zfit <- lm(zH ~ zF, data = roc)
pts <- rbind(c(1, 1), as.matrix(roc[, c("fa", "hit")]), c(0, 0))
auc <- sum(diff(pts[, 1]) * -(pts[-1, 2] + pts[-nrow(pts), 2]) / 2)
round(c(slope_zROC = coef(zfit)[[2]], AUC = auc), 3)

# --- チャンク: fig-roc ---
p <- ggplot(roc, aes(fa, hit)) +
  geom_abline(linetype = "dotted", colour = "grey50") +
  geom_line() + geom_point(size = 2.2) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "誤警報率", y = "ヒット率")
save_fig(p, "ch13-roc", w = 2.52, h = 2.52)
keep("ch13.auc", auc, 2)
keep("ch13.zslope", coef(zfit)[[2]], 2)
keep("ch13.sd_s", 1.25, 2)

# == 感度の差と個人差を GLMM で推定する ==

# --- チャンク: sdt-sim ---
sim_sdt <- function(seed = 13, n_l = 30, n_trial = 60,
                    d = c(easy = 2.2, hard = 1.2), sd_d = 0.4,
                    sd_c = 0.4) {
  set.seed(seed)
  L <- data.frame(listener = factor(seq_len(n_l)),
                  u = rnorm(n_l, 0, sd_d), cc = rnorm(n_l, 0, sd_c))
  g <- expand.grid(listener = L$listener, pair = c("easy", "hard"),
                   signal = c(-0.5, 0.5), trial = seq_len(n_trial))
  g <- merge(g, L)
  g$dd <- d[as.character(g$pair)] + g$u
  g$yes <- rbinom(nrow(g), 1, pnorm(g$signal * g$dd - g$cc))
  g$pairc <- ifelse(g$pair == "hard", 0.5, -0.5)
  g
}
sdt <- sim_sdt()
m_sdt <- glmer(yes ~ signal * pairc + (1 + signal | listener),
               family = binomial("probit"), data = sdt)
round(coef(summary(m_sdt)), 3)

# --- チャンク: sdt-values ---
fs <- fixef(m_sdt)
vc_s <- as.data.frame(VarCorr(m_sdt))
sd_d_hat <- vc_s$sdcor[vc_s$var1 == "signal" & is.na(vc_s$var2)]
two <- aggregate(yes ~ listener + pair + signal, sdt, mean)
w <- reshape(two, idvar = c("listener", "pair"), timevar = "signal",
             direction = "wide")
nn <- 60
d_i <- with(w, qnorm((`yes.0.5` * nn + 0.5) / (nn + 1)) -
              qnorm((`yes.-0.5` * nn + 0.5) / (nn + 1)))
sd_d_two <- sd(tapply(d_i, w$listener, mean))
keep("ch13.d_mean", fs[["signal"]], 2)
keep("ch13.d_truth", 1.7, 1)
keep("ch13.d_diff", fs[["signal:pairc"]], 2)
keep("ch13.d_diff_truth", -1.0, 1)
keep("ch13.sd_glmm", sd_d_hat, 2)
keep("ch13.sd_two", sd_d_two, 2)
keep("ch13.sd_truth", 0.4, 1)

# == 評定は順序尺度である ==

# --- チャンク: rating-sim ---
sim_rating <- function(seed = 1, n_rater = 20, n_spk = 40, b_task = 1,
                       b_native = -3, sd_rater = 0.6, sd_spk = 0.4,
                       thr = c(-1, 0.5, 1.5, 2.5)) {
  set.seed(seed)
  spk <- data.frame(speaker = factor(seq_len(n_spk)),
                    l1 = rep(c("native", "learner"), each = n_spk / 2),
                    u_s = rnorm(n_spk, 0, sd_spk))
  rat <- data.frame(rater = factor(seq_len(n_rater)),
                    u_r = rnorm(n_rater, 0, sd_rater))
  d <- merge(merge(expand.grid(rater = rat$rater, speaker = spk$speaker,
                               task = c("read", "spont")), rat), spk)
  d$lat <- b_native * (d$l1 == "native") +
    b_task * (d$task == "spont") + d$u_r + d$u_s + rlogis(nrow(d))
  d$rating <- findInterval(d$lat, thr) + 1
  d$l1 <- factor(d$l1, c("learner", "native"))
  d$task <- factor(d$task, c("read", "spont"))
  d
}
rate <- sim_rating()
round(prop.table(table(rate$l1, rate$rating), 1), 2)
keep("ch13.b_task", 1, 1)

# --- チャンク: clmm ---
rate$rating_f <- factor(rate$rating, ordered = TRUE)
m_clmm <- clmm(rating_f ~ l1 * task + (1 | rater) + (1 | speaker),
               data = rate)
round(coef(summary(m_clmm)), 3)

# --- チャンク: clmm-values ---
cf <- coef(summary(m_clmm))
b_int <- cf["l1native:taskspont", "Estimate"]
p_int <- cf["l1native:taskspont", "Pr(>|z|)"]
sd_rat <- attr(VarCorr(m_clmm)$rater, "stddev")
sd_spk_h <- attr(VarCorr(m_clmm)$speaker, "stddev")
keep("ch13.b_int", b_int, 2)
keep_p("ch13.p_int", p_int)
keep("ch13.sd_rater", sd_rat, 2)
keep("ch13.sd_spk", sd_spk_h, 2)

# == よくある誤り：評定を数値として平均する ==

# --- チャンク: obs-scale ---
# 生成値から、評定の平均の期待値を計算する（ランダム効果は0）
e_rating <- function(eta) 1 + sum(1 - plogis(c(-1, 0.5, 1.5, 2.5) - eta))
up_l <- e_rating(1) - e_rating(0)          # 学習者：朗読 → 自発
up_n <- e_rating(-3 + 1) - e_rating(-3)    # 母語話者

# --- チャンク: false-pos ---
cache_f <- "_cache/ch13/falsepos.rds"
if (file.exists(cache_f)) fp <- readRDS(cache_f) else {
  fp <- t(sapply(1:200, function(i) {
    d <- sim_rating(seed = 100 + i, n_rater = 10, n_spk = 20,
                    sd_rater = 0, sd_spk = 0)
    p_lm <- summary(lm(rating ~ l1 * task, d))$coefficients[4, 4]
    f <- clm(factor(rating, ordered = TRUE) ~ l1 * task, data = d)
    c(lm = p_lm, clm = summary(f)$coefficients["l1native:taskspont", 4])
  }))
  dir.create("_cache/ch13", recursive = TRUE, showWarnings = FALSE)
  saveRDS(fp, cache_f)
}
colMeans(fp < 0.05)
keep("ch13.fp_lm", 100 * mean(fp[, "lm"] < 0.05), 1)
keep("ch13.fp_clm", 100 * mean(fp[, "clm"] < 0.05), 1)
keep("ch13.mcse", 100 * sqrt(0.05 * 0.95 / 200), 1)
keep("ch13.up_l", up_l, 2)
keep("ch13.up_n", up_n, 2)

# == 反応時間の分布とモデル ==

# --- チャンク: rt-sim ---
sim_rt <- function(seed = 3, n_subj = 30, n_item = 40, b = 0.08,
                   p_fast = 0.03, p_slow = 0.02) {
  set.seed(seed)
  d <- expand.grid(subj = seq_len(n_subj), item = seq_len(n_item))
  d$cond <- factor(ifelse((d$subj + d$item) %% 2 == 0, "easy", "hard"),
                   c("easy", "hard"))
  us <- rnorm(n_subj, 0, 0.20); ui <- rnorm(n_item, 0, 0.10)
  ndt <- rnorm(n_subj, 250, 20)
  core <- ndt[d$subj] + exp(log(350) + b * (d$cond == "hard") +
            us[d$subj] + ui[d$item] + rnorm(nrow(d), 0, 0.30))
  u <- runif(nrow(d))
  slow <- core + runif(nrow(d), 1000, 3000)
  d$rt <- ifelse(u < p_fast, runif(nrow(d), 120, 260),
                 ifelse(u > 1 - p_slow, slow, core))
  d$subj <- factor(d$subj); d$item <- factor(d$item); d
}
rt <- sim_rt()
summary(rt$rt)

# --- チャンク: rt-truth ---
set.seed(99)    # 条件効果の「真値」：汚染と個人差のない大標本で測る
big <- 350 * exp(0.3 * rnorm(2e5)) + 250
big_h <- 350 * exp(0.08 + 0.3 * rnorm(2e5)) + 250
truth_pct <- 100 * (exp(mean(log(big_h)) - mean(log(big))) - 1)

# --- チャンク: fig-rt ---
p <- ggplot(rt, aes(rt)) + geom_histogram(bins = 50, fill = "grey60",
                                            colour = "white") +
  facet_wrap(~ cond, labeller = as_labeller(c(easy = "容易", hard = "困難"))) +
  labs(x = "反応時間（ms）", y = "試行数")
save_fig(p, "ch13-rt-dist", w = 3.92, h = 2.11)

# --- チャンク: rt-fit ---
m_log <- lmer(log(rt) ~ cond + (1 | subj) + (1 | item), data = rt)
m_raw <- lmer(rt ~ cond + (1 | subj) + (1 | item), data = rt)
m_gam <- glmer(rt ~ cond + (1 | subj) + (1 | item), data = rt,
               family = Gamma(link = "identity"),
               control = glmerControl(optimizer = "bobyqa"))
rbind(log = coef(summary(m_log))["condhard", 1:2],
      raw_ms = coef(summary(m_raw))["condhard", 1:2],
      gamma_ms = coef(summary(m_gam))["condhard", 1:2])

# --- チャンク: rt-values ---
bl <- coef(summary(m_log))["condhard", ]
br <- coef(summary(m_raw))["condhard", ]
bgm <- coef(summary(m_gam))["condhard", ]
keep("ch13.b_log", bl[["Estimate"]], 3)
keep("ch13.pct_log", 100 * (exp(bl[["Estimate"]]) - 1), 1)
keep("ch13.b_raw", br[["Estimate"]], 1)
keep("ch13.se_raw", br[["Std. Error"]], 1)
keep("ch13.b_gam", bgm[["Estimate"]], 1)
keep("ch13.se_gam", bgm[["Std. Error"]], 1)

# == 除外基準の感度分析 ==

# --- チャンク: sens ---
rules <- list(
  "除外なし" = function(d) rep(TRUE, nrow(d)),
  "< 200 ms を除く" = function(d) d$rt >= 200,
  "< 300 ms を除く" = function(d) d$rt >= 300,
  "> 2000 ms を除く" = function(d) d$rt <= 2000,
  "200〜2000 ms" = function(d) d$rt >= 200 & d$rt <= 2000,
  "話者ごとに ±2.5 SD（対数）" = function(d) {
    z <- ave(log(d$rt), d$subj, FUN = function(x) (x - mean(x)) / sd(x))
    abs(z) <= 2.5 },
  "話者ごとに 3 MAD（対数）" = function(d) {
    z <- ave(log(d$rt), d$subj,
             FUN = function(x) abs(x - median(x)) / mad(x))
    z <= 3 })
sens <- do.call(rbind, lapply(names(rules), function(nm) {
  keep_i <- rules[[nm]](rt); dd <- rt[keep_i, ]
  f <- lmer(log(rt) ~ cond + (1 | subj) + (1 | item), data = dd)
  s <- coef(summary(f))["condhard", ]
  data.frame(rule = nm, n_drop = sum(!keep_i), est = s[["Estimate"]],
             se = s[["Std. Error"]])
}))
sens$pct <- 100 * (exp(sens$est) - 1)
sens$lo <- 100 * (exp(sens$est - 1.96 * sens$se) - 1)
sens$hi <- 100 * (exp(sens$est + 1.96 * sens$se) - 1)
transform(sens[, c("rule", "n_drop", "pct", "lo", "hi")],
          pct = round(pct, 1), lo = round(lo, 1), hi = round(hi, 1))

# --- チャンク: fig-sens ---
sens$rule <- factor(sens$rule, rev(sens$rule))
p <- ggplot(sens, aes(pct, rule)) +
  geom_vline(xintercept = truth_pct, linetype = "dashed",
             colour = "grey40") +
  geom_linerange(aes(xmin = lo, xmax = hi)) +
  geom_point(size = 2) + labs(x = "困難条件での反応時間の増加（%）", y = NULL)
save_fig(p, "ch13-sensitivity", w = 4.2, h = 2.4)
keep("ch13.sens_none", sens$pct[sens$rule == "除外なし"], 1)
keep("ch13.sens_200", sens$pct[sens$rule == "< 200 ms を除く"], 1)
keep("ch13.sens_range", sens$pct[sens$rule == "200〜2000 ms"], 1)
keep("ch13.drop_min", min(sens$n_drop), 0)
keep("ch13.drop_max", max(sens$n_drop), 0)
keep("ch13.truth_pct", truth_pct, 1)
keep("ch13.sens_lo", min(sens$pct), 1)
keep("ch13.sens_hi", max(sens$pct), 1)
keep("ch13.sens_w", mean(sens$hi - sens$lo), 0)
keep("ch13.none_lo", sens$lo[1], 1)
keep("ch13.none_hi", sens$hi[1], 1)
keep("ch13.oth_lo", min(sens$lo[-1]), 1)

# == 実測データで確かめる（Lab B） ==

# --- チャンク: h95 ---
h95_import <- load_h95()
h95 <- h95_import |> filter(group %in% c("男性", "女性")) |>
  group_by(speaker) |>
  mutate(across(c(f1, f2, dur), ~ as.numeric(scale(.x)),
                .names = "{.col}_n")) |>
  ungroup()
dprime_pair <- function(d, v1, v2, cue) {
  x1 <- d[[cue]][d$vowel == v1]; x2 <- d[[cue]][d$vowel == v2]
  (mean(x1) - mean(x2)) / sqrt((var(x1) + var(x2)) / 2)
}
cues <- c("f1_n", "f2_n", "dur_n")
c(imported = nrow(h95_import), adult_rows_for_scaling = nrow(h95),
  pair_i_I = sum(h95$vowel %in% c("i", "I")),
  pair_E_ae = sum(h95$vowel %in% c("E", "{")))
rbind("i-I" = sapply(cues, function(k) dprime_pair(h95, "i", "I", k)),
      "E-ae" = sapply(cues, function(k) dprime_pair(h95, "E", "{", k)))

# --- チャンク: h95-values ---
dd <- sapply(cues, function(k) dprime_pair(h95, "i", "I", k))
de <- sapply(cues, function(k) dprime_pair(h95, "E", "{", k))
keep("ch13.h_iI_f2", abs(dd[["f2_n"]]), 2)
keep("ch13.h_iI_dur", abs(dd[["dur_n"]]), 2)
keep("ch13.h_iI_f1", abs(dd[["f1_n"]]), 2)
keep("ch13.h_Ea_dur", abs(de[["dur_n"]]), 2)
keep("ch13.h_Ea_f2", abs(de[["f2_n"]]), 2)
keep("ch13.h_Ea_f1", abs(de[["f1_n"]]), 2)

# == 報告の書き方 ==
keep("ch13.rep_diff", fs[["signal:pairc"]], 2)
keep("ch13.rep_drop", sens$n_drop[sens$rule == "200〜2000 ms"], 0)
keep("ch13.rep_lo", min(sens$pct), 1)
keep("ch13.rep_hi", max(sens$pct), 1)
keep("ch13.rep_drop_en", sens$n_drop[sens$rule == "200〜2000 ms"], 0)
keep("ch13.rep_lo_en", min(sens$pct), 1)
keep("ch13.rep_hi_en", max(sens$pct), 1)

# == まとめ ==

# == 練習問題 ==

# == 文献案内 ==

# == 参考文献 ==
