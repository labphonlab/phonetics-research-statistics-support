# ch03 の実習（edition2/ で実行する。Quarto なら quarto render src/ch03.qmd でもよい）
source("R/setup.R"); source("R/sim.R")

# -------- 記述統計・可視化・変換
Sys.setenv(LANGUAGE = "en")
ipa_font <- BOOK_IPA_FONT  # 図の中の IPA は Charis SIL（R/setup.R）
vcode <- c("i" = "i", "I" = "ɪ", "E" = "ɛ", "{" = "æ", "A" = "ɑ",
           "O" = "ɔ", "U" = "ʊ", "u" = "u", "V" = "ʌ", "3'" = "ɝ",
           "e" = "e", "o" = "o")

# -------- 本章の問い

# -------- 尺度水準：何が測れて、何ができないか

# -------- 分布を見る
skew <- function(x) mean((x - mean(x))^3) / mean((x - mean(x))^2)^1.5
vot <- sim_vot()
desc <- vot |>
  summarise(n = n(), mean = mean(VOT), median = median(VOT),
            sd = sd(VOT), iqr = IQR(VOT), skew = skew(VOT),
            .by = condition)
desc |> mutate(across(where(is.double), \(x) round(x, 2)))
dv <- desc |> filter(condition == "voiced")
dl <- desc |> filter(condition == "voiceless")
set.seed(2)
p <- ggplot(vot, aes(condition, VOT)) +
  geom_violin(colour = "grey35", fill = "grey92") +
  geom_boxplot(width = 0.14, outlier.shape = NA, fill = "white") +
  geom_jitter(width = 0.07, height = 0, size = 0.8, colour = "grey30") +
  scale_x_discrete(labels = c("有声", "無声")) +
  labs(x = "条件", y = "VOT（ms）")
save_fig(p, "ch03-vot-dist", w = 3.36, h = 2.56)

# -------- よくある誤り：歪度が0なら対称だと考える
set.seed(3)
lag <- rgamma(700, shape = 3, scale = 15)   # 正の VOT：右に裾
z <- rnorm(300)
mk <- function(c0) c(lag, c0 + 15 * z)      # 前有声化の塊を c0 に置く
c0 <- uniroot(\(c) skew(mk(c)), c(-300, 0))$root
x <- mk(c0)
c(skewness = skew(x), mean = mean(x), median = median(x))
asym <- function(x) {
  r <- 2 * median(x) - x             # 中央値のまわりの折り返し
  g <- sort(c(x, r))
  max(abs(ecdf(x)(g) - ecdf(r)(g)))
}
set.seed(4)
nrm <- rnorm(1000, 30, 40)           # 左右対称の比較対象
c(construct = asym(x), normal = asym(nrm))
a_x <- asym(x); a_n <- asym(nrm)
refl <- tibble(v = 2 * median(x) - x)
p <- ggplot(tibble(v = x), aes(v)) +
  geom_density(linewidth = 0.8, colour = "grey10") +
  geom_density(data = refl, linewidth = 0.8, linetype = "dashed",
               colour = "grey45") +
  geom_vline(xintercept = median(x), linetype = "dotted") +
  labs(x = "VOT（ms）", y = "密度")
save_fig(p, "ch03-skew0", w = 3.64, h = 2.29)

# -------- 話者正規化：何が消え、何が残るか
pb <- load_pb52() |>
  mutate(ipa = factor(vowel, names(vcode), vcode))
raw_i <- pb |> filter(vowel == "i") |>
  summarise(F1 = mean(f1), F2 = mean(f2), .by = group)
raw_i
r_m <- raw_i |> filter(group == "男性"); r_w <- raw_i |> filter(group == "女性")
r_c <- raw_i |> filter(group == "子ども")
pbn <- pb |>
  mutate(f1z = as.numeric(scale(f1)), f2z = as.numeric(scale(f2)),
         .by = speaker)
norm_i <- pbn |> filter(vowel == "i") |>
  summarise(F1z = mean(f1z), F2z = mean(f2z), .by = group)
norm_i
n_m <- norm_i |> filter(group == "男性"); n_c <- norm_i |> filter(group == "子ども")
n_w <- norm_i |> filter(group == "女性")
r2_raw <- summary(lm(f2 ~ group, data = pb))$r.squared
r2_z <- summary(lm(f2z ~ group, data = pbn))$r.squared
ord <- c("i", "ɪ", "ɛ", "æ", "ɑ", "ɔ", "ʊ", "u")
vm <- pbn |>
  summarise(Hz_F1 = mean(f1), Hz_F2 = mean(f2), Z_F1 = mean(f1z),
            Z_F2 = mean(f2z), .by = c(group, ipa)) |>
  pivot_longer(-c(group, ipa), names_to = c("scale", "formant"),
               names_sep = "_", values_to = "v") |>
  pivot_wider(names_from = formant, values_from = v) |>
  mutate(scale = factor(scale, c("Hz", "Z"), c("生の Hz", "Lobanov（z）")))
path <- vm |> filter(ipa %in% ord) |> mutate(ipa = factor(ipa, ord)) |>
  arrange(group, scale, ipa)
p <- ggplot(vm, aes(F2, F1, linetype = group, shape = group)) +
  geom_path(data = path, linewidth = 0.5) + geom_point(size = 1.5) +
  geom_text(data = vm |> filter(group == "男性"), aes(label = ipa),
            family = ipa_font, size = 3.4, vjust = -0.7,
            show.legend = FALSE) +
  scale_x_reverse() +
  scale_y_reverse(expand = expansion(mult = 0.1)) +
  scale_linetype_manual(values = c("solid", "dashed", "dotted"), name = NULL) +
  scale_shape_manual(values = c(16, 1, 17), name = NULL) +
  facet_wrap(~scale, scales = "free") +
  labs(x = "F2", y = "F1")
save_fig(p, "ch03-vowel-norm", w = 5.32, h = 2.75)

# -------- よくある誤り：正規化で「解剖学の差だけ」を除いたと考える
wm <- \(x, g) mean(x[g == "女性"]) - mean(x[g == "男性"])  # 女性 - 男性
sv <- pbn |> filter(group != "子ども") |>
  summarise(f1z = mean(f1z), f2z = mean(f2z),
            .by = c(speaker, group, ipa))
gap <- sv |>
  summarise(F1 = wm(f1z, group), F2 = wm(f2z, group), .by = ipa) |>
  arrange(desc(abs(F1)))
gap |> mutate(across(where(is.double), \(x) round(x, 2)))
top <- gap |> arrange(desc(F1))
low <- gap |> arrange(F1)
t_ae <- t.test(f1z ~ group, data = sv |> filter(ipa == "æ"))
pbn2 <- pbn |>
  mutate(nm = mean(c(log(f1), log(f2))), n1 = log(f1) - nm,
         n2 = log(f2) - nm, .by = speaker)
gap_n <- pbn2 |> filter(group != "子ども") |>
  summarise(n1 = mean(n1), .by = c(speaker, group, ipa)) |>
  summarise(F1 = wm(n1, group), .by = ipa) |>
  mutate(std = F1 / sd(pbn2$n1[pbn2$group != "子ども"]))
c(lobanov = mean(abs(gap$F1)) / sd(pbn$f1z[pbn$group != "子ども"]),
  nearey = mean(abs(gap_n$std)))
std_l <- gap$F1 / sd(pbn$f1z[pbn$group != "子ども"])
i_lob <- std_l[gap$ipa == "i"]
i_near <- gap_n$std[gap_n$ipa == "i"]

# -------- 周波数の尺度
st <- \(f, ref = 100) 12 * log2(f / ref)
c(low_Hz = 110 - 100, high_Hz = 220 - 200,
  low_ST = st(110) - st(100), high_ST = st(220) - st(200))
bark <- \(f) 26.81 / (1 + 1960 / f) - 0.53
f1m <- pb |> summarise(F1 = mean(f1), .by = vowel) |>
  filter(vowel %in% c("i", "I", "V", "A")) |> deframe()
tibble(pair = c("i-ɪ", "ʌ-ɑ"),
       Hz = c(f1m[["I"]] - f1m[["i"]], f1m[["A"]] - f1m[["V"]]),
       Bark = c(bark(f1m[["I"]]) - bark(f1m[["i"]]),
                bark(f1m[["A"]]) - bark(f1m[["V"]])))
b_lo <- bark(f1m[["I"]]) - bark(f1m[["i"]])
b_hi <- bark(f1m[["A"]]) - bark(f1m[["V"]])
h_lo <- f1m[["I"]] - f1m[["i"]]; h_hi <- f1m[["A"]] - f1m[["V"]]

# -------- 持続時間と対数変換
h95 <- load_h95() |> filter(group %in% c("男性", "女性"))
c(raw = skew(h95$dur), log = skew(log(h95$dur)))
c(arith = mean(h95$dur), geom = exp(mean(log(h95$dur))),
  median = median(h95$dur))
gm <- exp(mean(log(h95$dur)))
dd <- bind_rows(tibble(v = h95$dur, s = "生の持続時間（ms）"),
                tibble(v = log(h95$dur), s = "対数をとった持続時間"))
p <- ggplot(dd, aes(v)) +
  geom_histogram(bins = 30, fill = "grey75", colour = "grey35") +
  facet_wrap(~s, scales = "free") + labs(x = NULL, y = "件数")
save_fig(p, "ch03-dur-log", w = 4.48, h = 2.16)

# -------- 時間の尺度：実時間と相対時間
mk_traj <- function(cond, offset) {
  dur <- if (cond == "A") rnorm(1, 400, 30) else rnorm(1, 600, 40)
  t_ms <- seq(0, dur, by = 10)
  t_rel <- t_ms / dur
  f0 <- 120 + offset + 30 * exp(-(t_rel - 0.4)^2 / (2 * 0.15^2)) -
    10 * t_rel + rnorm(length(t_ms), 0, 2)
  tibble(t_ms, t_rel, f0, dur)
}
set.seed(5)
off <- rnorm(12, 0, 12)                       # 話者ごとの F0 の高さ
d <- expand_grid(speaker = 1:12, cond = c("A", "B"), tok = 1:8) |>
  mutate(tr = pmap(list(cond, off[speaker]), mk_traj)) |>
  unnest(tr)
pk <- d |>
  summarise(peak_ms = t_ms[which.max(f0)],
            peak_rel = t_rel[which.max(f0)],
            dur = first(dur), .by = c(speaker, cond, tok)) |>
  summarise(across(c(peak_ms, peak_rel, dur), mean),
            .by = c(speaker, cond)) |>
  pivot_wider(names_from = cond,
              values_from = c(peak_ms, peak_rel, dur))
t_ms <- t.test(pk$peak_ms_B, pk$peak_ms_A, paired = TRUE)
t_rel <- t.test(pk$peak_rel_B, pk$peak_rel_A, paired = TRUE)
c(abs_ms = unname(t_ms$estimate), rel = unname(t_rel$estimate))
cur <- \(g, w) d |> mutate(g = round(.data[[g]] / w) * w) |>
  filter(g <= if (w == 10) 400 else 1) |>
  summarise(f0 = mean(f0), .by = c(cond, g)) |>
  pivot_wider(names_from = cond, values_from = f0) |>
  mutate(dd = B - A)
cur_abs <- cur("t_ms", 10); cur_rel <- cur("t_rel", 0.05)
mc <- bind_rows(
  d |> mutate(g = round(t_ms / 10) * 10) |>
    summarise(f0 = mean(f0), n = n(), .by = c(cond, g)) |>
    filter(n >= 0.8 * max(n), .by = cond) |> select(-n) |>
    mutate(axis = "実時間（ms）"),
  d |> mutate(g = round(t_rel / 0.05) * 0.05) |>
    summarise(f0 = mean(f0), .by = c(cond, g)) |>
    mutate(axis = "相対時間（0〜1）")) |>
  mutate(axis = factor(axis, c("実時間（ms）", "相対時間（0〜1）")))
p <- ggplot(mc, aes(g, f0, linetype = cond)) + geom_line(linewidth = 0.6) +
  scale_linetype_manual(values = c("solid", "dashed"), name = "条件") +
  facet_wrap(~axis, scales = "free_x") +
  labs(x = "時間", y = "F0（Hz）")
save_fig(p, "ch03-timenorm", w = 5.04, h = 2.44)

# -------- よくある誤り：時間正規化を無条件に行う

# -------- 論文用の図

# -------- 実測データで確かめる（Lab B）
h <- load_h95() |> filter(group %in% c("男性", "女性")) |>
  mutate(f1z = as.numeric(scale(f1)), f2z = as.numeric(scale(f2)),
         .by = speaker)
hv <- h |> summarise(f1z = mean(f1z), f2z = mean(f2z),
                     .by = c(speaker, group, vowel))
hg <- hv |>
  summarise(F1 = wm(f1z, group), F2 = wm(f2z, group), .by = vowel) |>
  arrange(desc(abs(F1)))
hg |> slice(1:4) |> mutate(across(where(is.double), \(x) round(x, 2)))
hv_max <- hg |> slice(1)

# -------- 報告の書き方

# -------- まとめ

# -------- 練習問題
