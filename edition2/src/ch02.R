# データ構造と品質管理
# 『音声研究のための統計解析 ― R で学ぶ統計モデリングと再現可能な研究実践』第2版
# 付属コード。本文（地の文）は含まない。
# 実行は作業ディレクトリを edition2/ にして: Rscript src/ch02.R

# --- チャンク: setup ---
source("R/setup.R"); source("R/sim.R")
Sys.setenv(LANGUAGE = "en")

# == 本章の問い ==

# == 1行は何を表すか ==

# --- チャンク: vot ---
vot <- sim_vot()
head(vot, 4)
keep("ch02.n_row", nrow(vot), 0)
keep("ch02.n_spk", nlevels(vot$speaker), 0)
keep("ch02.n_word", n_distinct(vot$word), 0)

# --- チャンク: wide ---
wide <- vot |>
  summarise(VOT = mean(VOT), .by = c(speaker, condition)) |>
  pivot_wider(names_from = condition, values_from = VOT)
head(wide, 4)

# --- チャンク: pivot-back ---
long <- wide |>
  pivot_longer(c(voiced, voiceless), names_to = "condition",
               values_to = "mean_VOT")
c(rows_wide = nrow(wide), rows_long = nrow(long))

# == 擬似データの設計 ==
keep("ch02.b0", attr(vot, "truth")$b0, 0)
keep("ch02.b1", attr(vot, "truth")$b_voiceless, 0)
keep("ch02.sd_spk", attr(vot, "truth")$sd_speaker, 0)
keep("ch02.sd_slope", attr(vot, "truth")$sd_slope, 0)
keep("ch02.sd_word", attr(vot, "truth")$sd_word, 0)
keep("ch02.sd_rv", attr(vot, "truth")$sd_resid_voiced, 0)
keep("ch02.sd_rvl", attr(vot, "truth")$sd_resid_voiceless, 0)

# == よくある誤り：生成の順序 ==

# --- チャンク: bad-gen ---
set.seed(1)
n <- 200
condition <- rep(c("voiced", "voiceless"), times = n / 2)   # 交互
gender <- rep(c("M", "F"), each = n / 2)                    # 前半と後半
bad <- c(rnorm(n / 2, 20, 4), rnorm(n / 2, 75, 8))          # 連結
tapply(bad, list(condition, gender), mean) |> round(0)

# == 型・欠測・結合を点検する ==

# --- チャンク: check ---
check_data <- function(d) {
  tibble(column = names(d),
         type = map_chr(d, \(x) class(x)[1]),
         n_na = map_int(d, \(x) sum(is.na(x))),
         n_unique = map_int(d, n_distinct))
}
check_data(vot)

# --- チャンク: coerce ---
x <- c("45", "52", "N/A", "61", "")
vot_num <- as.numeric(x)
c(n_na_after = sum(is.na(vot_num)), n = length(x))

# --- チャンク: join ---
spk_info <- tibble(speaker = levels(vot$speaker),
                   age = c(21, 24, 22, 31, 28, 25, 23, 40, 27, 26))
dup <- bind_rows(spk_info, spk_info[3, ])      # S03 が二重に登録された
c(before = nrow(vot),
  clean = nrow(left_join(vot, spk_info, by = "speaker")),
  duplicated = nrow(left_join(vot, dup, by = "speaker")))
dup |> count(speaker) |> filter(n > 1)
keep("ch02.n_join_bad", nrow(suppressWarnings(left_join(vot, dup, by = "speaker"))), 0)
keep("ch02.n_join_ok", nrow(vot), 0)

# == VOT をランドマークから作る ==

# --- チャンク: landmarks ---
lm_tbl <- sim_vot_landmarks()
lm_tbl <- lm_tbl |>
  mutate(VOT_ms = (t_voice - t_burst) * 1000,
         seg_ms = (seg_end - seg_start) * 1000)
lm_tbl |> select(token, condition, t_burst, t_voice, VOT_ms) |> head(4)

# --- チャンク: vot-by-cond ---
vot_sum <- lm_tbl |>
  summarise(n = n(), mean_VOT = mean(VOT_ms),
            n_prevoiced = sum(VOT_ms < 0), .by = condition)
vot_sum
keep("ch02.n_prev", vot_sum$n_prevoiced[1], 0)
keep("ch02.n_voiced", vot_sum$n[1], 0)
keep("ch02.m_voiced", vot_sum$mean_VOT[1], 1)
keep("ch02.m_voiceless", vot_sum$mean_VOT[2], 1)

# == よくある誤り：強制アライメントの区間長を VOT とみなす ==

# --- チャンク: wrong ---
cmp <- lm_tbl |>
  mutate(dif = seg_ms - VOT_ms)
cmp |> summarise(VOT = mean(VOT_ms), seg = mean(seg_ms),
                 dif_mean = mean(dif), dif_sd = sd(dif),
                 r = cor(VOT_ms, seg_ms), .by = condition)

# --- チャンク: wrong-values ---
g <- cmp |> summarise(vot = mean(VOT_ms), seg = mean(seg_ms),
                      gap = mean(dif), sdgap = sd(dif),
                      r = cor(VOT_ms, seg_ms), .by = condition)
d_vot <- diff(g$vot); d_seg <- diff(g$seg)
all_r <- cor(cmp$VOT_ms, cmp$seg_ms)
prev <- cmp |> filter(VOT_ms < 0)
n_early <- sum(prev$t_voice < prev$seg_start)
keep("ch02.seg_v", g$seg[1], 0)
keep("ch02.seg_vl", g$seg[2], 0)
keep("ch02.gap_v", g$gap[1], 0)
keep("ch02.gap_vl", g$gap[2], 0)
keep("ch02.sdgap_v", g$sdgap[1], 0)
keep("ch02.sdgap_vl", g$sdgap[2], 0)
keep("ch02.r_all", all_r, 2)
keep("ch02.n_prev2", nrow(prev), 0)
keep("ch02.prev_vot", mean(prev$VOT_ms), 0)
keep("ch02.prev_seg", mean(prev$seg_ms), 0)

# --- チャンク: wrong-fig ---
p <- ggplot(cmp, aes(VOT_ms, seg_ms, shape = condition)) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_point(size = 1.6) +
  scale_shape_manual(values = c(16, 1), name = "条件",
                     labels = c("有声", "無声")) +
  labs(x = "ランドマークから計算した VOT（ms）",
       y = "子音の区間長（ms）")
save_fig(p, "ch02-seg-vs-vot", w = 3.92, h = 2.78)
keep("ch02.d_vot", d_vot, 0)
keep("ch02.d_seg", d_seg, 0)
keep("ch02.d_gap", d_vot - d_seg, 0)
keep("ch02.n_prev3", nrow(prev), 0)
keep("ch02.n_early", n_early, 0)

# == よくある誤り：秒と ms ==

# --- チャンク: units ---
lm_tbl |>
  mutate(wrong = t_voice - t_burst) |>
  summarise(VOT_ms = mean(VOT_ms), as_sec = mean(wrong),
            .by = condition)
keep("ch02.wrong_unit", mean(lm_tbl$t_voice - lm_tbl$t_burst), 3)

# == 測定の来歴を列に残す ==

# --- チャンク: prov ---
set.seed(3)
f0_tbl <- tibble(
  speaker = rep(c("S01", "S02", "S03", "S04"), each = 25),
  f0 = rnorm(100, 130, 12),
  tool = "Praat",
  version = rep(c("6.3", "6.4"), each = 50),
  f0_range = rep(c("75-300", "75-300", "75-300", "50-500"), each = 25))
f0_tbl |> count(tool, version, f0_range)

# == 自分のデータを本書の形にする ==

# --- チャンク: import（本文では実行しない例） ---
# raw <- read_csv("praat_output.csv") |>
#   rename(speaker = Group, word = Label)
# lm_tbl <- raw |>
#   mutate(VOT_ms = (t_voice - t_burst) * 1000)   # 秒から ms へ

# == 実測データで確かめる（Lab B） ==

# --- チャンク: pb52 ---
pb <- load_pb52()
check_data(pb)
keep("ch02.pb_n", nrow(pb), 0)

# --- チャンク: pb52-count ---
pb |> count(speaker) |> count(n, name = "n_speakers")

# --- チャンク: pb52-values ---
cnt <- pb |> count(speaker)
vcode <- c("i" = "i", "I" = "ɪ", "E" = "ɛ", "{" = "æ", "A" = "ɑ",
           "O" = "ɔ", "U" = "ʊ", "u" = "u", "V" = "ʌ", "3'" = "ɝ")
rng <- pb |> reframe(across(c(f0, f1, f2, f3), \(x) c(min(x), max(x))))
keep("ch02.pb_rows", unique(cnt$n), 0)
keep("ch02.pb_na", sum(is.na(pb)), 0)
keep("ch02.f1_min", rng$f1[1], 0)
keep("ch02.f1_max", rng$f1[2], 0)
keep("ch02.f2_min", rng$f2[1], 0)
keep("ch02.f2_max", rng$f2[2], 0)

# --- チャンク: ipa ---
pb <- pb |> mutate(ipa = factor(vowel, names(vcode), vcode))
vcode[levels(pb$vowel)]
table(pb$ipa)

# == 報告の書き方 ==
keep("ch02.rep_prev", vot_sum$n_prevoiced[1], 0)
keep("ch02.rep_dvot", d_vot, 0)
keep("ch02.rep_dseg", d_seg, 0)
keep("ch02.rep_prev_en", vot_sum$n_prevoiced[1], 0)
keep("ch02.rep_dvot_en", d_vot, 0)
keep("ch02.rep_dseg_en", d_seg, 0)

# == まとめ ==

# == 練習問題 ==

# == 文献案内 ==

# == 参考文献 ==
