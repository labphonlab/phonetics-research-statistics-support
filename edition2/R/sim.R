# 本書の擬似データの生成関数。各章はここから呼ぶ（同じ関数・同じ種なら、誰が実行しても同じ値）。
# 値の桁は、引用する文献が報告する平均・SD の桁に合わせてある。生成時の母数（真値）を
# 返り値の属性 "truth" に入れておき、推定値と見比べられるようにする（第10章 C09）。

# ---- VOT（第1版の共通データと同じ手順・同じ種） ---------------------------------
# 10名 × 20語。語は有声・無声のどちらか一方に属する（語は条件の中に入れ子）。
sim_vot <- function(seed = 42, n_speaker = 10, n_word = 20) {
  set.seed(seed)
  n_obs <- n_speaker * n_word
  speaker_idx <- rep(seq_len(n_speaker), each = n_word)
  word_idx <- rep(seq_len(n_word), times = n_speaker)
  condition <- rep(c("voiced", "voiceless"), times = n_obs / 2)
  truth <- list(b0 = 20, b_voiceless = 55, sd_speaker = 6, sd_slope = 10,
                sd_word = 3, sd_resid_voiced = 4, sd_resid_voiceless = 8)
  spk_int <- rnorm(n_speaker, 0, truth$sd_speaker)
  spk_slope <- rnorm(n_speaker, 0, truth$sd_slope)
  word_int <- rnorm(n_word, 0, truth$sd_word)
  d <- tibble(
    speaker = paste0("S", sprintf("%02d", speaker_idx)),
    word = paste0("word_", word_idx),
    gender = rep(rep(c("M", "F"), each = n_speaker / 2), each = n_word),
    condition = condition,
    VOT = truth$b0 + if_else(condition == "voiceless", truth$b_voiceless, 0) +
      spk_int[speaker_idx] + if_else(condition == "voiceless", spk_slope[speaker_idx], 0) +
      word_int[word_idx] +
      rnorm(n_obs, 0, if_else(condition == "voiced", truth$sd_resid_voiced, truth$sd_resid_voiceless)),
    F0 = rnorm(n_obs, 130, 15)
  ) |>
    mutate(speaker = factor(speaker), word = factor(word), gender = factor(gender),
           condition = factor(condition, levels = c("voiced", "voiceless")))
  attr(d, "truth") <- truth
  d
}

# ---- VOT をランドマークから作るための時刻データ（第2章 C01） ----------------------
# 1トークンにつき、MFA が返す子音区間（seg_start, seg_end, 秒）と、人が付けた
# 破裂の開放（t_burst）・声帯振動の開始（t_voice）の時刻（秒）を持つ。
# 有声の一部は前有声化（声帯振動が破裂より先に始まる → VOT が負）。
sim_vot_landmarks <- function(seed = 7, n = 120) {
  set.seed(seed)
  cond <- rep(c("voiced", "voiceless"), length.out = n)
  prevoiced <- cond == "voiced" & runif(n) < 0.3
  vot_ms <- case_when(prevoiced ~ -rgamma(n, shape = 8, rate = 0.1),   # 約 −80 ms
                      cond == "voiced" ~ rgamma(n, shape = 6, rate = 0.4),  # 約 15 ms
                      TRUE ~ rgamma(n, shape = 12, rate = 0.17))          # 約 70 ms
  utt_on <- runif(n, 0.2, 1.5)                     # 発話の中での位置（秒）
  closure_ms <- rnorm(n, 70, 12)                   # 閉鎖の長さ
  t_burst <- utt_on + closure_ms / 1000
  t_voice <- t_burst + vot_ms / 1000
  # MFA の子音区間：閉鎖の始まりから母音の始まり（≒声帯振動の開始か破裂の開放の遅い方）まで。
  # 境界には 10 ms 単位の量子化と、SD 12 ms 程度の誤差が乗る（第16章で扱う）。
  seg_start <- round((utt_on + rnorm(n, 0, 0.012)) / 0.01) * 0.01
  seg_end <- round((pmax(t_voice, t_burst) + rnorm(n, 0, 0.012)) / 0.01) * 0.01
  tibble(token = sprintf("t%03d", seq_len(n)), condition = factor(cond, c("voiced", "voiceless")),
         seg_start, seg_end, t_burst, t_voice)
}

# ---- F0 軌跡（第9章 C08：非線形で、条件によって形が変わる） --------------------------
# 上昇–下降の山。条件 B では山の位置が遅れ（ピークの遅延）、山がやや高い。
# 話者ごとに高さと山の位置がずれ、同じ発話の中の残差は AR(1)（rho）で相関する。
sim_f0_traj <- function(seed = 2024, n_speaker = 12, n_item = 8, n_point = 21,
                        rho = 0.6, sd_resid = 4) {
  set.seed(seed)
  truth <- list(peak_A = 0.40, peak_B = 0.55, height_A = 30, height_B = 36,
                base = 120, sd_speaker = 15, sd_peak = 0.04, rho = rho, sd_resid = sd_resid)
  spk <- tibble(speaker = sprintf("S%02d", seq_len(n_speaker)),
                spk_level = rnorm(n_speaker, 0, truth$sd_speaker),
                spk_peak = rnorm(n_speaker, 0, truth$sd_peak))
  grid <- expand_grid(speaker = spk$speaker, item = sprintf("w%02d", seq_len(n_item)),
                      condition = c("A", "B")) |>
    mutate(traj = sprintf("%s_%s_%s", speaker, item, condition)) |>
    left_join(spk, by = "speaker")
  d <- grid |>
    mutate(data = map(seq_len(n()), function(i) {
      t <- seq(0, 1, length.out = n_point)
      e <- as.numeric(arima.sim(list(ar = rho), n = n_point, sd = sd_resid * sqrt(1 - rho^2)))
      tibble(time = t, e = e)
    })) |>
    unnest(data) |>
    mutate(peak = if_else(condition == "A", truth$peak_A, truth$peak_B) + spk_peak,
           height = if_else(condition == "A", truth$height_A, truth$height_B),
           f0_true = truth$base + spk_level + height * exp(-((time - peak)^2) / (2 * 0.12^2)) -
             10 * time,
           f0 = f0_true + e) |>
    mutate(speaker = factor(speaker), item = factor(item),
           condition = factor(condition, c("A", "B")), traj = factor(traj)) |>
    dplyr::select(speaker, item, condition, traj, time, f0, f0_true)
  attr(d, "truth") <- truth
  d
}

# ---- 実測データ（phonTools、BSD-2-Clause） --------------------------------------
# Peterson & Barney (1952) と Hillenbrand et al. (1995)。phonTools が無い環境では
# data/ の CSV（同じ内容の控え）を読む。
load_pb52 <- function() {
  if (requireNamespace("phonTools", quietly = TRUE)) {
    e <- new.env(); utils::data("pb52", package = "phonTools", envir = e); d <- e$pb52
  } else d <- read.csv("data/pb52.csv")
  as_tibble(d) |>
    mutate(group = factor(type, c("m", "w", "c"), c("男性", "女性", "子ども")),
           speaker = factor(sprintf("pb%02d", speaker)),
           vowel = factor(vowel))
}
load_h95 <- function() {
  if (requireNamespace("phonTools", quietly = TRUE)) {
    e <- new.env(); utils::data("h95", package = "phonTools", envir = e); d <- e$h95
  } else d <- read.csv("data/h95.csv")
  as_tibble(d) |>
    mutate(group = factor(type, c("m", "w", "b", "g"), c("男性", "女性", "男児", "女児")),
           speaker = factor(sprintf("h%03d", speaker)),
           vowel = factor(vowel))
}
