# ch04 の実習（edition2/ で実行する。Quarto なら quarto render src/ch04.qmd でもよい）
source("R/setup.R"); source("R/sim.R")

# -------- 確率分布と統計的推論
suppressPackageStartupMessages({ library(lme4); library(lmerTest) })

# -------- 本章の問い

# -------- 母集団と標本分布
mu <- 70; sigma <- 18
set.seed(4)
sampling <- map_dfr(c(5, 20, 80), function(n) {
  tibble(n = n, mean = replicate(2000, mean(rnorm(n, mu, sigma))))
})
sampling |> group_by(n) |>
  summarise(sd_of_means = sd(mean), theory = sigma / sqrt(first(n)))
sd_means <- sampling |> group_by(n) |> summarise(s = sd(mean))
p <- ggplot(sampling, aes(mean)) +
  geom_histogram(bins = 40, fill = "grey60", colour = "white") +
  geom_vline(xintercept = mu, linetype = "dashed") +
  facet_wrap(~ paste0("n = ", n), ncol = 1) +
  labs(x = "標本平均 VOT（ms）", y = "標本の数")
p <- p + theme(plot.margin = margin(5.5, 10, 5.5, 5.5))
save_fig(p, "ch04-sampling-dist", w = 3.64, h = 3.32)

# -------- 信頼区間と被覆率
set.seed(11)
x <- rnorm(20, mu, sigma)
c(mean = mean(x), sd = sd(x), se = sd(x) / sqrt(20))
t.test(x)$conf.int
ci1 <- t.test(x)$conf.int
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

# -------- 分布が歪んでいるとき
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

# -------- p 値は何であり、何でないか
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
ps_sum <- ps |> group_by(delta) |>
  summarise(sig = mean(p < 0.05), est_sig = mean(abs(est[p < 0.05])))
ps <- ps |> mutate(lab = if_else(delta == 0, "真の差 0 ms", "真の差 8 ms"))
p <- ggplot(ps, aes(p)) +
  geom_histogram(breaks = seq(0, 1, 0.05), fill = "grey60", colour = "white") +
  geom_vline(xintercept = 0.05, linetype = "dashed") +
  facet_wrap(vars(lab), ncol = 1) +
  labs(x = "p 値", y = "標本の数")
save_fig(p, "ch04-pvalue-dist", w = 3.64, h = 3.01)

# -------- 「有意差なし」は「差なし」ではない
set.seed(21)
a <- rnorm(8, mu, sigma); b <- rnorm(8, mu + 8, sigma)
tt <- t.test(b, a)
c(diff = unname(diff(rev(tt$estimate))), p = tt$p.value)
tt$conf.int
ns <- 1 - power.t.test(n = 8, delta = 8, sd = sigma)$power

# -------- 音声データによくある分布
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

# -------- よくある誤り：疑似反復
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

# -------- 実測データで確かめる（Lab B）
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
n_spk <- n_distinct(pb$speaker); n_tok <- nrow(pb)
fp <- rowMeans(rs < 0.05)
icc_pb <- {
  m <- lmer(f0 ~ 1 + (1 | speaker), data = pb)
  v <- as.data.frame(VarCorr(m))$vcov; v[1] / sum(v)
}

# -------- 報告の書き方

# -------- まとめ

# -------- 練習問題
