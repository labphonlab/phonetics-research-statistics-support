# 交絡・因果・研究者の自由度
# 『音声研究のための統計解析 ― R で学ぶ統計モデリングと再現可能な研究実践』第2版
# 付属コード。本文（地の文）は含まない。
# 実行は作業ディレクトリを edition2/ にして: Rscript src/ch17.R

# --- チャンク: setup ---
source("R/setup.R"); source("R/sim.R")
suppressPackageStartupMessages({
  library(lme4); library(lmerTest); library(dagitty)
})

# == 本章の問い ==

# == 相関は因果ではない：DAG で考える ==

# --- チャンク: dag-fig ---
nodes <- tribble(
  ~panel, ~name, ~x, ~y,
  "交絡", "Z 発話速度", 1, 1, "交絡", "X 頻度", 0, 0, "交絡", "Y 持続時間", 2, 0,
  "媒介", "X 強調", 0, 0, "媒介", "M 発話速度", 1, 1, "媒介", "Y 持続時間", 2, 0,
  "合流点", "X 強勢", 0, 1, "合流点", "Y 持続時間", 2, 1, "合流点", "C 解析に残る", 1, 0)
# パネルの並びは、キャプションと直後の箇条書き、res3 の「構造」の列と同じ順にする。
# 文字のままだと facet_wrap が並べ替えてしまい、交絡・合流点・媒介 の順になる。
.panel_lv <- c("交絡", "媒介", "合流点")
nodes <- mutate(nodes, panel = factor(panel, levels = .panel_lv))
edges <- tribble(
  ~panel, ~from, ~to,
  "交絡", "Z 発話速度", "X 頻度", "交絡", "Z 発話速度", "Y 持続時間",
  "交絡", "X 頻度", "Y 持続時間",
  "媒介", "X 強調", "M 発話速度", "媒介", "M 発話速度", "Y 持続時間",
  "媒介", "X 強調", "Y 持続時間",
  "合流点", "X 強勢", "C 解析に残る", "合流点", "Y 持続時間", "C 解析に残る",
  "合流点", "X 強勢", "Y 持続時間") |>
  mutate(panel = factor(panel, levels = .panel_lv))
# 矢印はノードの中心どうしを結ぶと、ラベルの箱と文字を貫く。箱の縁で止める。
# 箱の半分の大きさをデータの単位で見積もり、線分を両端で切り詰める。
.fig_w <- 5.04; .fig_h <- 1.79              # 図の寸法（置き幅に合わせる。下の切り詰めの計算にも使う）
.lab_pt <- 3 * .pt / 72.27                      # ラベルの文字の高さ（インチ）
.em <- function(s) {                            # 全角は1em、半角は0.5em として幅を測る
  ch <- strsplit(s, "")[[1]]
  sum(ifelse(grepl("[ -~]", ch), 0.5, 1))
}
.x_in <- (.fig_w / 3 - 0.18) / 3.2                 # x の1単位が何インチか（パネル幅 ÷ x の幅）
.y_in <- (.fig_h - 0.40) / 1.6                     # y の1単位が何インチか
.half <- nodes |>
  mutate(hw = (.em(name) * .lab_pt / 2 + 0.10) / .x_in,   # 0.10 は余白＋安全の見込み
         hh = (.lab_pt * 0.75 + 0.09) / .y_in)
e2 <- edges |>
  left_join(.half, by = c("panel", "from" = "name")) |>
  left_join(.half, by = c("panel", "to" = "name"), suffix = c("", "end")) |>
  mutate(dx = xend - x, dy = yend - y, len = sqrt(dx^2 + dy^2),
         ux = dx / len, uy = dy / len,
         # 中心から箱の縁までの距離（長方形と半直線の交点）
         s0 = pmin(ifelse(abs(ux) > 1e-9, hw / abs(ux), Inf),
                   ifelse(abs(uy) > 1e-9, hh / abs(uy), Inf)),
         s1 = pmin(ifelse(abs(ux) > 1e-9, hwend / abs(ux), Inf),
                   ifelse(abs(uy) > 1e-9, hhend / abs(uy), Inf)),
         x = x + ux * s0, y = y + uy * s0,
         xend = xend - ux * s1, yend = yend - uy * s1)
p <- ggplot() +
  geom_segment(data = e2, aes(x = x, y = y, xend = xend, yend = yend,
                              linetype = (panel == "合流点" & to == "Y 持続時間")),
               arrow = arrow(length = unit(2, "mm"), type = "closed"),
               colour = "grey25", linewidth = 0.46, show.legend = FALSE) +
  geom_label(data = nodes, aes(x, y, label = name), size = 3,
             family = .book_font, linewidth = 0.3,
             label.padding = unit(0.18, "lines"), fill = "white") +
  scale_linetype_manual(values = c("solid", "dashed")) +
  facet_wrap(~panel) + coord_cartesian(xlim = c(-0.6, 2.6), ylim = c(-0.3, 1.3)) +
  theme_void(base_family = .book_font) + theme(strip.text = element_text(size = 10))
p <- p + theme(plot.margin = margin(3, 0, 0, 0))
save_fig(p, "ch17-dag", w = .fig_w, h = .fig_h)

# --- チャンク: dagitty ---
g <- dagitty("dag { Z -> X; Z -> Y; X -> Y; X -> M; M -> Y;
                  X -> C; Y -> C }")
adj_total <- adjustmentSets(g, exposure = "X", outcome = "Y",
                            effect = "total")
adj_direct <- adjustmentSets(g, exposure = "X", outcome = "Y",
                             effect = "direct")
adj_total
adj_direct

# --- チャンク: three ---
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

# --- チャンク: three-values ---
r <- res3
keep("ch17.conf_naive", r$統制しない[1], 2)
keep("ch17.conf_adj", r$統制する[1], 2)
keep("ch17.med_naive", r$統制しない[2], 2)
keep("ch17.med_adj", r$統制する[2], 2)
keep("ch17.col_adj", r$統制する[3], 2)
keep("ch17.col_sel", r$選択のみ[3], 2)

# == 観察データの限界 ==

# --- チャンク: simpson ---
set.seed(18)
n_spk <- 20; m <- 30
spk <- tibble(speaker = factor(1:n_spk), base_rate = rnorm(n_spk, 5, 1),
              base_dur = 140 - 12 * (base_rate - 5) +
                rnorm(n_spk, 0, 3))
sp <- spk |> slice(rep(1:n_spk, each = m)) |>
  mutate(rate = base_rate + rnorm(n(), 0, 0.5),
         dur = base_dur + 6 * (rate - base_rate) + rnorm(n(), 0, 8))
sp <- sp |> group_by(speaker) |>
  mutate(rate_m = mean(rate), rate_w = rate - rate_m) |> ungroup()
b_pool <- coef(lm(dur ~ rate, sp))[["rate"]]
m_wb <- lmer(dur ~ rate_w + rate_m + (1 | speaker), sp)

# --- チャンク: simpson-values ---
b_within <- fixef(m_wb)[["rate_w"]]
b_between <- fixef(m_wb)[["rate_m"]]
keep("ch17.b_pool", b_pool, 1)
keep("ch17.b_within", b_within, 1)
keep("ch17.b_between", b_between, 1)

# == 研究者の自由度と分岐の庭 ==

# --- チャンク: forking ---
fork_once <- function(n = 20) {
  d <- tibble(g = rep(0:1, each = n), sex = rep(c("M", "F"), n),
              y1 = rnorm(2 * n), y2 = rnorm(2 * n), y3 = rnorm(2 * n))
  grid <- expand.grid(y = c("y1", "y2", "y3"), out = c(Inf, 3, 2.5),
                      cov = c(FALSE, TRUE), sub = c("all", "M", "F"),
                      stringsAsFactors = FALSE)
  grid <- grid[grid$sub == "all" | !grid$cov, ]  # 男女別は共変量なし
  p <- apply(grid, 1, function(r) {
    dd <- d; dd$yy <- dd[[r[["y"]]]]
    dd <- dd[abs(scale(dd$yy)) < as.numeric(r[["out"]]), ]
    if (r[["sub"]] != "all") dd <- dd[dd$sex == r[["sub"]], ]
    f <- if (r[["cov"]] == "TRUE") yy ~ g + sex else yy ~ g
    coef(summary(lm(f, dd)))["g", 4]
  })
  c(first = p[1], min = min(p))
}
set.seed(19)
fk <- t(replicate(1000, fork_once()))
c(single = mean(fk[, 1] < 0.05), any_of_all = mean(fk[, 2] < 0.05))

# --- チャンク: fork-values ---
n_paths <- 3 * 3 * (2 + 1 + 1)  # 応答 × 外れ値 × (全員2・男1・女1)
keep("ch17.fpr_single", 100 * mean(fk[, 1] < 0.05), 1)
keep("ch17.n_paths", n_paths, 0)
keep("ch17.fpr_any", 100 * mean(fk[, 2] < 0.05), 1)
keep("ch17.n_paths2", n_paths, 0)

# --- チャンク: optional ---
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
keep("ch17.fpr_opt", 100 * fpr_opt, 1)

# == 多元宇宙分析 ==

# --- チャンク: multiverse ---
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

# --- チャンク: fig-multiverse ---
# 対象と母音の集合ごとに枠を分け、尺度は形、モデルは塗りで示す
mv_f <- mv |> arrange(desc(adult), set, est) |>
  mutate(target = fct_inorder(paste0(if_else(adult, "成人", "全員"), "\n",
                                     if_else(set == "a", "8母音", "4母音")))) |>
  group_by(target) |> mutate(r = row_number()) |> ungroup()
p <- ggplot(mv_f, aes(r, est)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_linerange(aes(ymin = lo, ymax = hi, colour = mod)) +
  geom_point(aes(shape = resp, fill = mod), size = 1.8) +
  scale_shape_manual(values = c(dur = 21, log_dur = 24), name = "尺度",
                     labels = c("ms", "対数")) +
  scale_fill_manual(values = c(lm = "white", lmer = "black"),
                    name = "モデル", labels = c("lm（参考）", "lmer")) +
  scale_colour_manual(values = c(lm = "grey65", lmer = "grey20"),
                      guide = "none") +
  guides(fill = guide_legend(override.aes = list(shape = 21))) +
  facet_grid(~ target) +
  scale_x_continuous(breaks = NULL, expand = expansion(add = 0.8)) +
  labs(x = "枠の中は推定値の順", y = "標準化した差（SD 単位）")
save_fig(p, "ch17-multiverse", w = 4.2, h = 2.58)
keep("ch17.mv_min", min(mv$est), 2)
keep("ch17.mv_max", max(mv$est), 2)
keep("ch17.mv_sig", sum(mv$lo[mv$mod == "lmer"] > 0), 0)
keep("ch17.mv_n", sum(mv$mod == "lmer"), 0)
keep("ch17.se_lm", mean(mv$se[mv$mod == "lm"]), 3)
keep("ch17.se_lmer", mean(mv$se[mv$mod == "lmer"]), 3)

# == 事前登録 ==

# == よくある誤り：共変量を全部入れる、有意になるまで探す ==
keep("ch17.fpr_single2", 100 * mean(fk[, 1] < 0.05), 1)
keep("ch17.fpr_any2", 100 * mean(fk[, 2] < 0.05), 1)

# == 実測データで確かめる（Lab B） ==

# --- チャンク: pb52 ---
pb <- load_pb52() |> filter(vowel == "A") |>
  group_by(speaker, group) |> summarise(f0 = mean(f0), f1 = mean(f1))
b_raw <- coef(lm(f1 ~ f0, pb))[["f0"]]
b_grp <- coef(lm(f1 ~ f0 + group, pb))[["f0"]]
r_raw <- cor(pb$f0, pb$f1)
keep("ch17.pb_r", r_raw, 2)
keep("ch17.pb_raw", b_raw, 2)
keep("ch17.pb_grp", b_grp, 2)

# == 報告の書き方 ==
keep("ch17.rep_n", nrow(mv), 0)
keep("ch17.rep_min", min(mv$est), 2)
keep("ch17.rep_max", max(mv$est), 2)
keep("ch17.rep_n_en", nrow(mv), 0)
keep("ch17.rep_min_en", min(mv$est), 2)
keep("ch17.rep_max_en", max(mv$est), 2)

# == まとめ ==

# == 練習問題 ==

# == 文献案内 ==

# == 参考文献 ==
