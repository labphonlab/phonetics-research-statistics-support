# ch17 の実習（edition2/ で実行する。Quarto なら quarto render src/ch17.qmd でもよい）
source("R/setup.R"); source("R/sim.R")

# -------- 交絡・因果・研究者の自由度
suppressPackageStartupMessages({
  library(lme4); library(lmerTest); library(dagitty)
})

# -------- 本章の問い

# -------- 相関は因果ではない：DAG で考える
nodes <- tribble(
  ~panel, ~name, ~x, ~y,
  "交絡", "Z 発話速度", 1, 1, "交絡", "X 頻度", 0, 0, "交絡", "Y 持続時間", 2, 0,
  "媒介", "X 強調", 0, 0, "媒介", "M 発話速度", 1, 1, "媒介", "Y 持続時間", 2, 0,
  "合流点", "X 強勢", 0, 1, "合流点", "Y 持続時間", 2, 1, "合流点", "C 解析に残る", 1, 0)
edges <- tribble(
  ~panel, ~from, ~to,
  "交絡", "Z 発話速度", "X 頻度", "交絡", "Z 発話速度", "Y 持続時間",
  "交絡", "X 頻度", "Y 持続時間",
  "媒介", "X 強調", "M 発話速度", "媒介", "M 発話速度", "Y 持続時間",
  "媒介", "X 強調", "Y 持続時間",
  "合流点", "X 強勢", "C 解析に残る", "合流点", "Y 持続時間", "C 解析に残る",
  "合流点", "X 強勢", "Y 持続時間")
e2 <- edges |>
  left_join(nodes, by = c("panel", "from" = "name")) |>
  left_join(nodes, by = c("panel", "to" = "name"), suffix = c("", "end"))
p <- ggplot() +
  geom_segment(data = e2, aes(x = x, y = y, xend = xend, yend = yend,
                              linetype = (panel == "合流点" & to == "Y 持続時間")),
               arrow = arrow(length = unit(2.5, "mm")), colour = "grey25",
               show.legend = FALSE) +
  geom_label(data = nodes, aes(x, y, label = name), size = 3,
             family = .book_font, linewidth = 0.3) +
  scale_linetype_manual(values = c("solid", "dashed")) +
  facet_wrap(~panel) + coord_cartesian(xlim = c(-0.6, 2.6), ylim = c(-0.3, 1.3)) +
  theme_void(base_family = .book_font) + theme(strip.text = element_text(size = 10))
save_fig(p, "ch17-dag", w = 6.2, h = 2.2)
g <- dagitty("dag { Z -> X; Z -> Y; X -> Y; X -> M; M -> Y;
                  X -> C; Y -> C }")
adj_total <- adjustmentSets(g, exposure = "X", outcome = "Y",
                            effect = "total")
adj_direct <- adjustmentSets(g, exposure = "X", outcome = "Y",
                             effect = "direct")
adj_total
adj_direct
set.seed(17)
n <- 5000
# 交絡: Z 発話速度 → X 頻度、Z → Y。X の真の効果は 2 ms/単位
z <- rnorm(n); x1 <- 0.8 * z + rnorm(n)
y1 <- 2 * x1 - 6 * z + rnorm(n, 0, 5)
# 媒介: X 強調（0/1）→ M → Y。直接効果 10、M 経由 -6.4
# （総効果 3.6）
x2 <- rbinom(n, 1, 0.5); m2 <- 0.8 * x2 + rnorm(n)
y2 <- 10 * x2 - 8 * m2 + rnorm(n, 0, 5)
# 合流点: X と Y は無関係（真の効果 0）。C は X と Y の両方で決まる
x3 <- rnorm(n); y3 <- rnorm(n, 0, 5)
c3 <- x3 + y3 / 5 + rnorm(n, 0, 0.5)
b <- function(f, term) coef(f)[[term]]
res3 <- tibble(
  構造 = c("交絡", "媒介", "合流点"),
  統制しない = c(b(lm(y1 ~ x1), "x1"), b(lm(y2 ~ x2), "x2"),
              b(lm(y3 ~ x3), "x3")),
  統制する = c(b(lm(y1 ~ x1 + z), "x1"), b(lm(y2 ~ x2 + m2), "x2"),
             b(lm(y3 ~ x3 + c3), "x3")),
  選択のみ = c(NA, NA, b(lm(y3[c3 > 0] ~ x3[c3 > 0]), "x3[c3 > 0]")))
res3
r <- res3

# -------- 観察データの限界
set.seed(18)
n_spk <- 20; m <- 30
spk <- tibble(speaker = factor(1:n_spk), base_rate = rnorm(n_spk, 5, 1),
              base_dur = 140 - 12 * (base_rate - 5) +
                rnorm(n_spk, 0, 3))
sp <- spk |> slice(rep(1:n_spk, each = m)) |>
  mutate(rate = base_rate + rnorm(n(), 0, 0.5),
         dur = base_dur + 6 * (rate - base_rate) + rnorm(n(), 0, 8))
sp <- sp |> group_by(speaker) |>
  mutate(rate_w = rate - mean(rate)) |> ungroup()
b_pool <- coef(lm(dur ~ rate, sp))[["rate"]]
b_within <- coef(lm(dur ~ rate_w + speaker, sp))[["rate_w"]]

# -------- 研究者の自由度と分岐の庭
fork_once <- function(n = 20) {
  d <- tibble(g = rep(0:1, each = n), sex = rep(c("M", "F"), n),
              y1 = rnorm(2 * n), y2 = rnorm(2 * n), y3 = rnorm(2 * n))
  grid <- expand.grid(y = c("y1", "y2", "y3"), out = c(Inf, 3, 2.5),
                      cov = c(FALSE, TRUE), sub = c("all", "M", "F"),
                      stringsAsFactors = FALSE)
  p <- apply(grid, 1, function(r) {
    dd <- d; dd$yy <- dd[[r[["y"]]]]
    dd <- dd[abs(scale(dd$yy)) < as.numeric(r[["out"]]), ]
    if (r[["sub"]] != "all") dd <- dd[dd$sex == r[["sub"]], ]
    use_cov <- r[["cov"]] == "TRUE" && r[["sub"]] == "all"
    f <- if (use_cov) yy ~ g + sex else yy ~ g
    coef(summary(lm(f, dd)))["g", 4]
  })
  c(first = p[1], min = min(p))
}
set.seed(19)
fk <- t(replicate(1000, fork_once()))
c(single = mean(fk[, 1] < 0.05), any_of_all = mean(fk[, 2] < 0.05))
n_paths <- 3 * 3 * 2 * 3
opt_stop <- function(n0 = 20, add = 10, max_add = 3) {
  g <- rep(0:1, each = n0); y <- rnorm(2 * n0)
  for (k in 0:max_add) {
    p <- coef(summary(lm(y ~ g)))["g", 4]
    if (p < 0.05 || k == max_add) return(p < 0.05)
    g <- c(g, rep(0:1, each = add)); y <- c(y, rnorm(2 * add))
  }
}
set.seed(20)
fpr_opt <- mean(replicate(4000, opt_stop()))

# -------- 多元宇宙分析
h <- load_h95() |> mutate(log_dur = log(dur))
vs_a <- list(t = c("i", "e", "u", "o"), l = c("I", "E", "U", "V"))
vs_b <- list(t = c("i", "u"), l = c("I", "U"))
run_one <- function(adult, vs, resp, trim, mod) {
  d <- h |> filter(vowel %in% c(vs$t, vs$l))
  if (adult) d <- filter(d, group %in% c("男性", "女性"))
  d$y <- d[[resp]]; d$tense <- as.numeric(d$vowel %in% vs$t)
  if (trim) d <- d[abs(scale(d$y)) < 2.5, ]
  f <- if (mod == "lm") lm(y ~ tense, d) else
    lmer(y ~ tense + (1 | speaker), d)
  cf <- coef(summary(f))["tense", ]
  tibble(est = cf[[1]] / sd(d$y), se = cf[[2]] / sd(d$y))
}
mv <- expand.grid(adult = c(TRUE, FALSE), set = c("a", "b"),
                  resp = c("dur", "log_dur"), trim = c(FALSE, TRUE),
                  mod = c("lm", "lmer"), stringsAsFactors = FALSE)
mv <- bind_cols(mv, bind_rows(lapply(seq_len(nrow(mv)), function(i)
  with(mv[i, ], run_one(adult, if (set == "a") vs_a else vs_b,
                        resp, trim, mod)))))
mv <- mv |> mutate(lo = est - 1.96 * se, hi = est + 1.96 * se) |>
  arrange(est) |> mutate(rank = row_number())
summary(mv$est)
p <- ggplot(mv, aes(rank, est)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_linerange(aes(ymin = lo, ymax = hi), colour = "grey60") +
  geom_point(aes(shape = mod), size = 1.8) +
  scale_shape_manual(values = c(16, 1), name = "モデル") +
  labs(x = "分析の番号（推定値の順）", y = "標準化した差（SD 単位）")
save_fig(p, "ch17-multiverse", w = 5.2, h = 3.2)

# -------- 事前登録

# -------- よくある誤り：共変量を全部入れる、有意になるまで探す

# -------- 実測データで確かめる（Lab B）
pb <- load_pb52() |> filter(vowel == "A") |>
  group_by(speaker, group) |> summarise(f0 = mean(f0), f1 = mean(f1))
b_raw <- coef(lm(f1 ~ f0, pb))[["f0"]]
b_grp <- coef(lm(f1 ~ f0 + group, pb))[["f0"]]
r_raw <- cor(pb$f0, pb$f1)

# -------- 報告の書き方

# -------- まとめ

# -------- 練習問題
