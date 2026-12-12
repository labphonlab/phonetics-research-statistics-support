# 記述統計・可視化・変換
# 『音声研究のための統計解析 ― R で学ぶ統計モデリングと再現可能な研究実践』第2版
# 付属コード。本文（地の文）は含まない。
# 実行は作業ディレクトリを edition2/ にして: Rscript src/ch03.R

# --- チャンク: setup ---
source("R/setup.R"); source("R/sim.R")
Sys.setenv(LANGUAGE = "en")
ipa_font <- BOOK_IPA_FONT  # 図の中の IPA は Charis SIL（R/setup.R）
vcode <- c("i" = "i", "I" = "ɪ", "E" = "ɛ", "{" = "æ", "A" = "ɑ",
           "O" = "ɔ", "U" = "ʊ", "u" = "u", "V" = "ʌ", "3'" = "ɝ",
           "e" = "e", "o" = "o")

# == 本章の問い ==

# == 尺度水準：何が測れて、何ができないか ==

# == 分布を見る ==

# --- チャンク: desc ---
skew <- function(x) mean((x - mean(x))^3) / mean((x - mean(x))^2)^1.5
vot <- sim_vot()
desc <- vot |>
  summarise(n = n(), mean = mean(VOT), median = median(VOT),
            sd = sd(VOT), iqr = IQR(VOT), skew = skew(VOT),
            .by = condition)
desc |> mutate(across(where(is.double), \(x) round(x, 2)))

# --- チャンク: desc-values ---
dv <- desc |> filter(condition == "voiced")
dl <- desc |> filter(condition == "voiceless")
keep("ch03.m_v", dv$mean, 1)
keep("ch03.med_v", dv$median, 1)
keep("ch03.sk_v", dv$skew, 2)
keep("ch03.sd_vl", dl$sd, 1)
keep("ch03.sd_v", dv$sd, 1)
keep("ch03.sd_ratio", dl$sd / dv$sd, 1)
keep("ch03.iqr_vl", dl$iqr, 1)
keep("ch03.iqr_v", dv$iqr, 1)

# --- チャンク: fig-dist ---
set.seed(2)
p <- ggplot(vot, aes(condition, VOT)) +
  geom_violin(colour = "grey35", fill = "grey92") +
  geom_boxplot(width = 0.14, outlier.shape = NA, fill = "white") +
  geom_jitter(width = 0.07, height = 0, size = 0.8, colour = "grey30") +
  scale_x_discrete(labels = c("有声", "無声")) +
  labs(x = "条件", y = "VOT（ms）")
save_fig(p, "ch03-vot-dist", w = 3.36, h = 2.56)

# == よくある誤り：歪度が0なら対称だと考える ==

# --- チャンク: skew0 ---
set.seed(3)
lag <- rgamma(700, shape = 3, scale = 15)   # 正の VOT：右に裾
z <- rnorm(300)
mk <- function(c0) c(lag, c0 + 15 * z)      # 前有声化の塊を c0 に置く
c0 <- uniroot(\(c) skew(mk(c)), c(-300, 0))$root
x <- mk(c0)
c(skewness = skew(x), mean = mean(x), median = median(x))
keep("ch03.sk_x", skew(x), 3)
keep("ch03.x_mean", mean(x), 1)
keep("ch03.x_med", median(x), 1)
keep("ch03.x_gap", mean(x) - median(x), 1)

# --- チャンク: asym ---
asym <- function(x) {
  r <- 2 * median(x) - x             # 中央値のまわりの折り返し
  g <- sort(c(x, r))
  max(abs(ecdf(x)(g) - ecdf(r)(g)))
}
set.seed(4)
nrm <- rnorm(1000, 30, 40)           # 左右対称の比較対象
c(construct = asym(x), normal = asym(nrm))

# --- チャンク: asym-values ---
a_x <- asym(x); a_n <- asym(nrm)
keep("ch03.asym_x", a_x, 2)
keep("ch03.asym_n", a_n, 2)
keep("ch03.asym_ratio", a_x / a_n, 1)

# --- チャンク: fig-skew0 ---
refl <- tibble(v = 2 * median(x) - x)
p <- ggplot(tibble(v = x), aes(v)) +
  geom_density(linewidth = 0.8, colour = "grey10") +
  geom_density(data = refl, linewidth = 0.8, linetype = "dashed",
               colour = "grey45") +
  geom_vline(xintercept = median(x), linetype = "dotted") +
  labs(x = "VOT（ms）", y = "密度")
save_fig(p, "ch03-skew0", w = 3.64, h = 2.29)

# == 話者正規化：何が消え、何が残るか ==

# --- チャンク: pb ---
pb <- load_pb52() |>
  mutate(ipa = factor(vowel, names(vcode), vcode))
raw_i <- pb |> filter(vowel == "i") |>
  summarise(F1 = mean(f1), F2 = mean(f2), .by = group)
raw_i

# --- チャンク: pb-values ---
r_m <- raw_i |> filter(group == "男性"); r_w <- raw_i |> filter(group == "女性")
r_c <- raw_i |> filter(group == "子ども")
keep("ch03.i_m", r_m$F2, 0)
keep("ch03.i_w", r_w$F2, 0)
keep("ch03.i_c", r_c$F2, 0)
keep("ch03.i_gap", r_c$F2 - r_m$F2, 0)

# --- チャンク: lobanov ---
pbn <- pb |>
  mutate(f1z = as.numeric(scale(f1)), f2z = as.numeric(scale(f2)),
         .by = speaker)
norm_i <- pbn |> filter(vowel == "i") |>
  summarise(F1z = mean(f1z), F2z = mean(f2z), .by = group)
norm_i

# --- チャンク: lobanov-values ---
n_m <- norm_i |> filter(group == "男性"); n_c <- norm_i |> filter(group == "子ども")
n_w <- norm_i |> filter(group == "女性")
r2_raw <- summary(lm(f2 ~ group, data = pb))$r.squared
r2_z <- summary(lm(f2z ~ group, data = pbn))$r.squared
keep("ch03.z_gap", n_c$F2z - n_m$F2z, 2)
keep("ch03.z_gap_w", n_w$F2z - n_m$F2z, 2)
keep("ch03.r2_raw", 100 * r2_raw, 1)
keep("ch03.r2_z", 100 * r2_z, 1)

# --- チャンク: fig-vowel ---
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

# == よくある誤り：正規化で「解剖学の差だけ」を除いたと考える ==

# --- チャンク: resid ---
wm <- \(x, g) mean(x[g == "女性"]) - mean(x[g == "男性"])  # 女性 - 男性
sv <- pbn |> filter(group != "子ども") |>
  summarise(f1z = mean(f1z), f2z = mean(f2z),
            .by = c(speaker, group, ipa))
gap <- sv |>
  summarise(F1 = wm(f1z, group), F2 = wm(f2z, group), .by = ipa) |>
  arrange(desc(abs(F1)))
gap |> mutate(across(where(is.double), \(x) round(x, 2)))

# --- チャンク: resid-values ---
top <- gap |> arrange(desc(F1))
low <- gap |> arrange(F1)
t_ae <- t.test(f1z ~ group, data = sv |> filter(ipa == "æ"))
as.character(top$ipa[1])
keep("ch03.gap_top", top$F1[1], 2)
as.character(low$ipa[1])
keep("ch03.gap_low", abs(low$F1[1]), 2)
keep_p("ch03.p_ae", t_ae$p.value)

# --- チャンク: nearey ---
pbn2 <- pbn |>
  mutate(nm = mean(c(log(f1), log(f2))), n1 = log(f1) - nm,
         n2 = log(f2) - nm, .by = speaker)
gap_n <- pbn2 |> filter(group != "子ども") |>
  summarise(n1 = mean(n1), .by = c(speaker, group, ipa)) |>
  summarise(F1 = wm(n1, group), .by = ipa) |>
  mutate(std = F1 / sd(pbn2$n1[pbn2$group != "子ども"]))
c(lobanov = mean(abs(gap$F1)) / sd(pbn$f1z[pbn$group != "子ども"]),
  nearey = mean(abs(gap_n$std)))

# --- チャンク: nearey-values ---
std_l <- gap$F1 / sd(pbn$f1z[pbn$group != "子ども"])
i_lob <- std_l[gap$ipa == "i"]
i_near <- gap_n$std[gap_n$ipa == "i"]
keep("ch03.res_lob", mean(abs(std_l)), 2)
keep("ch03.res_near", mean(abs(gap_n$std)), 2)
keep("ch03.i_lob", i_lob, 2)
keep("ch03.i_near", i_near, 2)

# == 周波数の尺度 ==

# --- チャンク: st ---
st <- \(f, ref = 100) 12 * log2(f / ref)
c(low_Hz = 110 - 100, high_Hz = 220 - 200,
  low_ST = st(110) - st(100), high_ST = st(220) - st(200))
keep("ch03.st_diff", st(110) - st(100), 2)

# --- チャンク: bark ---
bark <- \(f) 26.81 / (1 + 1960 / f) - 0.53
f1m <- pb |> summarise(F1 = mean(f1), .by = vowel) |>
  filter(vowel %in% c("i", "I", "V", "A")) |> deframe()
tibble(pair = c("i-ɪ", "ʌ-ɑ"),
       Hz = c(f1m[["I"]] - f1m[["i"]], f1m[["A"]] - f1m[["V"]]),
       Bark = c(bark(f1m[["I"]]) - bark(f1m[["i"]]),
                bark(f1m[["A"]]) - bark(f1m[["V"]])))

# --- チャンク: bark-values ---
b_lo <- bark(f1m[["I"]]) - bark(f1m[["i"]])
b_hi <- bark(f1m[["A"]]) - bark(f1m[["V"]])
h_lo <- f1m[["I"]] - f1m[["i"]]; h_hi <- f1m[["A"]] - f1m[["V"]]
keep("ch03.hz_lo", h_lo, 0)
keep("ch03.hz_hi", h_hi, 0)
keep("ch03.hz_ratio", h_lo / h_hi, 1)
keep("ch03.bk_lo", b_lo, 2)
keep("ch03.bk_hi", b_hi, 2)
keep("ch03.bk_ratio", b_lo / b_hi, 1)

# == 持続時間と対数変換 ==

# --- チャンク: dur ---
h95 <- load_h95() |> filter(group %in% c("男性", "女性"))
c(raw = skew(h95$dur), log = skew(log(h95$dur)))
c(arith = mean(h95$dur), geom = exp(mean(log(h95$dur))),
  median = median(h95$dur))

# --- チャンク: dur-values ---
gm <- exp(mean(log(h95$dur)))
keep("ch03.sk_raw", skew(h95$dur), 2)
keep("ch03.sk_log", skew(log(h95$dur)), 2)
keep("ch03.dur_arith", mean(h95$dur), 0)
keep("ch03.dur_med", median(h95$dur), 0)
keep("ch03.dur_geom", gm, 0)

# --- チャンク: fig-dur ---
dd <- bind_rows(tibble(v = h95$dur, s = "生の持続時間（ms）"),
                tibble(v = log(h95$dur), s = "対数をとった持続時間"))
p <- ggplot(dd, aes(v)) +
  geom_histogram(bins = 30, fill = "grey75", colour = "grey35") +
  facet_wrap(~s, scales = "free") + labs(x = NULL, y = "件数")
save_fig(p, "ch03-dur-log", w = 4.48, h = 2.16)

# == 時間の尺度：実時間と相対時間 ==

# --- チャンク: timenorm-fn ---
mk_traj <- function(cond, offset) {
  dur <- if (cond == "A") rnorm(1, 400, 30) else rnorm(1, 600, 40)
  t_ms <- seq(0, dur, by = 10)
  t_rel <- t_ms / dur
  f0 <- 120 + offset + 30 * exp(-(t_rel - 0.4)^2 / (2 * 0.15^2)) -
    10 * t_rel + rnorm(length(t_ms), 0, 2)
  tibble(t_ms, t_rel, f0, dur)
}

# --- チャンク: timenorm ---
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

# --- チャンク: timenorm-values ---
cur <- \(g, w) d |> mutate(g = round(.data[[g]] / w) * w) |>
  filter(g <= if (w == 10) 400 else 1) |>
  summarise(f0 = mean(f0), .by = c(cond, g)) |>
  pivot_wider(names_from = cond, values_from = f0) |>
  mutate(dd = B - A)
cur_abs <- cur("t_ms", 10); cur_rel <- cur("t_rel", 0.05)
keep("ch03.pk_ms", t_ms$estimate, 0)
keep("ch03.pk_ms_lo", t_ms$conf.int[1], 0)
keep("ch03.pk_ms_hi", t_ms$conf.int[2], 0)
keep("ch03.pk_rel", t_rel$estimate, 3)
keep("ch03.pk_rel_lo", t_rel$conf.int[1], 3)
keep("ch03.pk_rel_hi", t_rel$conf.int[2], 3)
keep("ch03.cur_abs", max(abs(cur_abs$dd), na.rm = TRUE), 0)
keep("ch03.cur_rel", max(abs(cur_rel$dd)), 1)

# --- チャンク: fig-timenorm ---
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

# == よくある誤り：時間正規化を無条件に行う ==

# == 論文用の図 ==

# == 実測データで確かめる（Lab B） ==

# --- チャンク: h95-norm ---
h <- load_h95() |> filter(group %in% c("男性", "女性")) |>
  mutate(f1z = as.numeric(scale(f1)), f2z = as.numeric(scale(f2)),
         .by = speaker)
hv <- h |> summarise(f1z = mean(f1z), f2z = mean(f2z),
                     .by = c(speaker, group, vowel))
hg <- hv |>
  summarise(F1 = wm(f1z, group), F2 = wm(f2z, group), .by = vowel) |>
  arrange(desc(abs(F1)))
hg |> slice(1:4) |> mutate(across(where(is.double), \(x) round(x, 2)))

# --- チャンク: h95-values ---
hv_max <- hg |> slice(1)
vcode[as.character(hv_max$vowel)]
keep("ch03.h_gap_max", hv_max$F1, 2)
keep("ch03.h_gap_mean", mean(abs(hg$F1)), 2)
keep("ch03.h_gap_f2", mean(abs(hg$F2)), 2)
keep("ch03.pb_gap_mean", mean(abs(gap$F1)), 2)

# == 報告の書き方 ==
keep("ch03.rep_max", max(abs(gap$F1)), 2)
keep("ch03.rep_mean", mean(abs(gap$F1)), 2)
keep("ch03.rep_max_en", max(abs(gap$F1)), 2)
keep("ch03.rep_mean_en", mean(abs(gap$F1)), 2)

# == まとめ ==

# == 練習問題 ==

# == 文献案内 ==

# == 参考文献 ==
