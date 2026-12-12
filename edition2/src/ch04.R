# 確率分布と統計的推論
# 『音声研究のための統計解析 ― R で学ぶ統計モデリングと再現可能な研究実践』第2版
# 付属コード。本文（地の文）は含まない。
# 実行は作業ディレクトリを edition2/ にして: Rscript src/ch04.R

# --- チャンク: setup ---
source("R/setup.R"); source("R/sim.R")
suppressPackageStartupMessages({ library(lme4); library(lmerTest) })

# == 本章の問い ==

# == 母集団と標本分布 ==
keep("ch04.mu", 70, 0)
keep("ch04.sigma", 18, 0)
keep("ch04.reps", 2000, 0)

# --- チャンク: sampling ---
mu <- 70; sigma <- 18
set.seed(4)
sampling <- map_dfr(c(5, 20, 80), function(n) {
  tibble(n = n, mean = replicate(2000, mean(rnorm(n, mu, sigma))))
})
sampling |> group_by(n) |>
  summarise(sd_of_means = sd(mean), theory = sigma / sqrt(first(n)))

# --- チャンク: sampling-fig ---
sd_means <- sampling |> group_by(n) |> summarise(s = sd(mean))
p <- ggplot(sampling, aes(mean)) +
  geom_histogram(bins = 40, fill = "grey60", colour = "white") +
  geom_vline(xintercept = mu, linetype = "dashed") +
  facet_wrap(~ paste0("n = ", n), ncol = 1) +
  labs(x = "標本平均 VOT（ms）", y = "標本の数")
p <- p + theme(plot.margin = margin(5.5, 10, 5.5, 5.5))
save_fig(p, "ch04-sampling-dist", w = 3.64, h = 3.32)
keep("ch04.sd5", sd_means$s[1], 1)
keep("ch04.sd20", sd_means$s[2], 1)
keep("ch04.sd80", sd_means$s[3], 1)

# == 信頼区間と被覆率 ==

# --- チャンク: ci-one ---
set.seed(11)
x <- rnorm(20, mu, sigma)
c(mean = mean(x), sd = sd(x), se = sd(x) / sqrt(20))
t.test(x)$conf.int

# --- チャンク: ci-one-values ---
ci1 <- t.test(x)$conf.int
keep("ch04.x_mean", mean(x), 1)
keep("ch04.x_lo", ci1[1], 1)
keep("ch04.x_hi", ci1[2], 1)
keep("ch04.mu2", mu, 0)
keep("ch04.ci_reps", 5000, 0)

# --- チャンク: coverage ---
cover <- function(n, reps = 5000, z_only = FALSE) {
  hit <- replicate(reps, {
    x <- rnorm(n, mu, sigma)
    h <- (if (z_only) 1.96 else qt(0.975, n - 1)) * sd(x) / sqrt(n)
    abs(mean(x) - mu) < h
  })
  mean(hit)
}
set.seed(5)
cv <- c(t_n20 = cover(20), t_n5 = cover(5),
        z_n5 = cover(5, z_only = TRUE))
cv
keep("ch04.cov_t20", 100 * cv[["t_n20"]], 0)
keep("ch04.cov_t5", 100 * cv[["t_n5"]], 0)
keep("ch04.cov_z5", 100 * cv[["z_n5"]], 0)

# --- チャンク: ci-fig ---
set.seed(12)
ints <- map_dfr(1:40, function(i) {
  x <- rnorm(20, mu, sigma); h <- qt(0.975, 19) * sd(x) / sqrt(20)
  tibble(i, m = mean(x), lo = m - h, hi = m + h)
}) |> mutate(hit = lo < mu & mu < hi)
p <- ggplot(ints, aes(y = i, colour = hit)) +
  geom_vline(xintercept = mu, linetype = "dashed") +
  geom_segment(aes(x = lo, xend = hi, linetype = hit)) +
  geom_point(aes(x = m, shape = hit), size = 1.4) +
  scale_colour_manual(values = c("grey10", "grey60"), guide = "none") +
  scale_linetype_manual(values = c("solid", "dotted"), guide = "none") +
  scale_shape_manual(values = c(16, 1), guide = "none") +
  labs(x = "平均 VOT と95%信頼区間（ms）", y = "標本の番号")
save_fig(p, "ch04-ci-coverage", w = 3.64, h = 3.19)
keep("ch04.n_miss", sum(!ints$hit), 0)

# == 分布が歪んでいるとき ==

# --- チャンク: cover-lnorm ---
cover_ln <- function(n, sdlog = 0.8, reps = 2000) {
  m_true <- exp(sdlog^2 / 2)                 # meanlog = 0 の母平均
  mean(replicate(reps, {
    x <- rlnorm(n, 0, sdlog); h <- qt(0.975, n - 1) * sd(x) / sqrt(n)
    abs(mean(x) - m_true) < h
  }))
}
set.seed(6)
cl <- c(n10 = cover_ln(10), n40 = cover_ln(40), n160 = cover_ln(160))
cl
keep("ch04.cl10", 100 * cl[["n10"]], 0)
keep("ch04.cl40", 100 * cl[["n40"]], 0)
keep("ch04.cl160", 100 * cl[["n160"]], 0)

# == p 値は何であり、何でないか ==
keep("ch04.delta", 8, 0)
keep("ch04.p_reps", 5000, 0)

# --- チャンク: pvalues ---
sim_p <- function(delta, n = 15, reps = 5000) {
  res <- replicate(reps, {
    a <- rnorm(n, mu, sigma); b <- rnorm(n, mu + delta, sigma)
    c(p = t.test(a, b)$p.value, est = mean(b) - mean(a))
  })
  tibble(delta, p = res["p", ], est = res["est", ])
}
set.seed(7)
ps <- bind_rows(sim_p(0), sim_p(8))
ps |> group_by(delta) |>
  summarise(share_p05 = mean(p < 0.05),
            mean_est_if_sig = mean(abs(est[p < 0.05])))

# --- チャンク: pvalues-fig ---
ps_sum <- ps |> group_by(delta) |>
  summarise(sig = mean(p < 0.05), est_sig = mean(abs(est[p < 0.05])))
ps <- ps |> mutate(lab = if_else(delta == 0, "真の差 0 ms", "真の差 8 ms"))
p <- ggplot(ps, aes(p)) +
  geom_histogram(breaks = seq(0, 1, 0.05), fill = "grey60", colour = "white") +
  geom_vline(xintercept = 0.05, linetype = "dashed") +
  facet_wrap(vars(lab), ncol = 1) +
  labs(x = "p 値", y = "標本の数")
save_fig(p, "ch04-pvalue-dist", w = 3.64, h = 3.01)
keep("ch04.sig0", 100 * ps_sum$sig[1], 2)
keep("ch04.p_reps2", 5000, 0)
keep("ch04.mcse", 100 * sqrt(0.05 * 0.95 / 5000), 1)
keep("ch04.sig8", 100 * ps_sum$sig[2], 0)
keep("ch04.est_sig8", ps_sum$est_sig[2], 1)

# == 「有意差なし」は「差なし」ではない ==

# --- チャンク: nonsig ---
set.seed(21)
a <- rnorm(8, mu, sigma); b <- rnorm(8, mu + 8, sigma)
tt <- t.test(b, a)
c(diff = unname(diff(rev(tt$estimate))), p = tt$p.value)
tt$conf.int

# --- チャンク: nonsig-values ---
ns <- 1 - power.t.test(n = 8, delta = 8, sd = sigma)$power
keep("ch04.ns_diff", unname(tt$estimate[1] - tt$estimate[2]), 1)
keep("ch04.ns_p", tt$p.value, 2)
keep("ch04.ns_lo", tt$conf.int[1], 1)
keep("ch04.ns_hi", tt$conf.int[2], 1)
keep("ch04.ns_rate", 100 * ns, 0)

# == 音声データによくある分布 ==

# --- チャンク: dists ---
set.seed(3)
n <- 1000
dists <- tibble(
  `正規（F0 の誤差など）` = rnorm(n, 0, 8),
  `対数正規（持続時間）` = rlnorm(n, log(90), 0.35),
  `二項（20語中の正答数）` = rbinom(n, 20, 0.7),
  `ポアソン（1発話の言い直し）` = rpois(n, 1.5)
) |> pivot_longer(everything(), names_to = "dist", values_to = "x") |>
  mutate(dist = factor(dist, unique(dist)))
p <- ggplot(dists, aes(x)) +
  geom_histogram(bins = 30, fill = "grey60", colour = "white") +
  facet_wrap(~ dist, scales = "free", ncol = 2) +
  labs(x = "値", y = "度数")
save_fig(p, "ch04-distributions", w = 4.2, h = 2.96)
dsum <- dists |> group_by(dist) |> summarise(m = mean(x), v = var(x))
keep("ch04.d_norm_m", dsum$m[1], 1)
keep("ch04.d_norm_v", dsum$v[1], 1)
keep("ch04.d_ln_m", dsum$m[2], 1)
keep("ch04.d_ln_v", dsum$v[2], 0)
keep("ch04.d_bin_m", dsum$m[3], 1)
keep("ch04.d_bin_v", dsum$v[3], 1)
keep("ch04.d_pois_m", dsum$m[4], 1)
keep("ch04.d_pois_v", dsum$v[4], 1)

# == よくある誤り：疑似反復 ==
keep("ch04.s_res", 10, 0)
keep("ch04.pr_reps", 300, 0)

# --- チャンク: pseudorep ---
sim_one <- function(s_spk, n_spk = 10, m = 20, s_res = 10) {
  spk <- rep(seq_len(n_spk), each = m)
  grp <- rep(c("A", "B"), each = n_spk / 2 * m)
  y <- 70 + rnorm(n_spk, 0, s_spk)[spk] + rnorm(n_spk * m, 0, s_res)
  d <- data.frame(y, grp, spk = factor(spk))
  sm <- aggregate(y ~ grp + spk, d, mean)
  f <- suppressWarnings(suppressMessages(
    lmer(y ~ grp + (1 | spk), data = d)))
  c(token = t.test(y ~ grp, d, var.equal = TRUE)$p.value,
    speaker = t.test(y ~ grp, sm, var.equal = TRUE)$p.value,
    lmm = coef(summary(f))["grpB", "Pr(>|t|)"])
}
set.seed(2)
fpr <- map_dfr(c(0, 3, 6, 12), function(s) {
  p <- replicate(300, sim_one(s))
  tibble(s_spk = s, icc = s^2 / (s^2 + 10^2)) |>
    bind_cols(as_tibble_row(rowMeans(p < 0.05)))
})
fpr

# --- チャンク: pseudorep-fig ---
long <- fpr |> pivot_longer(c(token, speaker, lmm), names_to = "method",
                            values_to = "fpr") |>
  mutate(method = factor(method, c("token", "speaker", "lmm"),
    c("(a) 200件を独立に扱う", "(b) 話者の平均", "(c) 混合効果モデル")))
p <- ggplot(long, aes(icc, fpr, linetype = method, shape = method)) +
  geom_hline(yintercept = 0.05, colour = "grey50") +
  geom_line() + geom_point(size = 2) +
  scale_linetype_manual(values = BOOK_LTY, name = NULL) +
  scale_shape_manual(values = BOOK_SHAPES, name = NULL) +
  labs(x = "話者内相関（ICC）", y = "有意になった割合\n（偽陽性率）")
p <- p + guides(linetype = guide_legend(nrow = 2, byrow = TRUE), shape = guide_legend(nrow = 2, byrow = TRUE))
save_fig(p, "ch04-pseudorep", w = 3.92, h = 2.67)
f_tok <- long |> filter(str_detect(method, "^\\(a")) |> pull(fpr)
f_spk <- long |> filter(str_detect(method, "^\\(b")) |> pull(fpr)
f_lmm <- long |> filter(str_detect(method, "^\\(c")) |> pull(fpr)
keep("ch04.icc0", fpr$icc[1], 2)
keep("ch04.fpr_a0", 100 * f_tok[1], 0)
keep("ch04.icc6", fpr$icc[3], 2)
keep("ch04.fpr_a6", 100 * f_tok[3], 0)
keep("ch04.icc12", fpr$icc[4], 2)
keep("ch04.fpr_a12", 100 * f_tok[4], 0)
keep("ch04.fpr_b_lo", 100 * min(f_spk, f_lmm), 0)
keep("ch04.fpr_b_hi", 100 * max(f_spk, f_lmm), 0)
keep("ch04.icc_ref", fpr$icc[3], 2)
keep("ch04.de_ref", 1 + 19 * fpr$icc[3], 1)
keep("ch04.se_infl", sqrt(1 + 19 * fpr$icc[3]), 1)

# == 実測データで確かめる（Lab B） ==

# --- チャンク: pb52 ---
pb <- load_pb52() |> filter(group == "男性")
rand_split <- function(d) {
  spk <- levels(droplevels(d$speaker))
  g <- setNames(sample(rep(c("A", "B"), length.out = length(spk))), spk)
  d$grp <- g[as.character(d$speaker)]
  sm <- d |> group_by(speaker, grp) |> summarise(f0 = mean(f0))
  c(token = t.test(f0 ~ grp, d)$p.value,
    speaker = t.test(f0 ~ grp, sm)$p.value)
}
set.seed(13)
rs <- replicate(1000, rand_split(pb))
rowMeans(rs < 0.05)

# --- チャンク: pb52-values ---
n_spk <- n_distinct(pb$speaker); n_tok <- nrow(pb)
fp <- rowMeans(rs < 0.05)
icc_pb <- {
  m <- lmer(f0 ~ 1 + (1 | speaker), data = pb)
  v <- as.data.frame(VarCorr(m))$vcov; v[1] / sum(v)
}
keep("ch04.pb_nspk", n_spk, 0)
keep("ch04.pb_ntok", n_tok, 0)
keep("ch04.pb_reps", ncol(rs), 0)
keep("ch04.pb_ntok2", n_tok, 0)
keep("ch04.pb_fp_tok", 100 * fp[["token"]], 0)
keep("ch04.pb_fp_spk", 100 * fp[["speaker"]], 0)
keep("ch04.pb_icc", icc_pb, 2)

# == 報告の書き方 ==
keep("ch04.rep_m", mean(x), 1)
keep("ch04.rep_sd", sd(x), 1)
keep("ch04.rep_se", sd(x) / sqrt(20), 1)
keep("ch04.rep_lo", ci1[1], 1)
keep("ch04.rep_hi", ci1[2], 1)
keep("ch04.rep_diff", unname(tt$estimate[1] - tt$estimate[2]), 1)
keep("ch04.rep_dlo", tt$conf.int[1], 1)
keep("ch04.rep_dhi", tt$conf.int[2], 1)
keep("ch04.rep_p", tt$p.value, 2)
keep("ch04.rep_m_en", mean(x), 1)
keep("ch04.rep_sd_en", sd(x), 1)
keep("ch04.rep_se_en", sd(x) / sqrt(20), 1)
keep("ch04.rep_lo_en", ci1[1], 1)
keep("ch04.rep_hi_en", ci1[2], 1)
keep("ch04.rep_diff_en", unname(tt$estimate[1] - tt$estimate[2]), 1)
keep("ch04.rep_dlo_en", tt$conf.int[1], 1)
keep("ch04.rep_dhi_en", tt$conf.int[2], 1)
keep("ch04.rep_p_en", tt$p.value, 2)

# == まとめ ==

# == 練習問題 ==

# == 文献案内 ==

# == 参考文献 ==
