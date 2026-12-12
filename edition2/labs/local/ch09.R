# ch09 の実習（edition2/ で実行する。Quarto なら quarto render src/ch09.qmd でもよい）
source("R/setup.R"); source("R/sim.R")

# -------- 一般化加法混合モデル
suppressPackageStartupMessages({
  library(mgcv); library(gratia); library(itsadug)
})

# -------- 本章の問い

# -------- 時点ごとの検定では何が失われるか
f0d <- sim_f0_traj()
truth <- attr(f0d, "truth")
c(n_row = nrow(f0d), n_traj = nlevels(f0d$traj),
  n_speaker = nlevels(f0d$speaker))
spk_m <- f0d |> group_by(speaker, condition, time) |>
  summarise(f0 = mean(f0))
grand <- f0d |> group_by(condition, time) |> summarise(f0 = mean(f0))
p <- ggplot(spk_m, aes(time, f0, group = interaction(speaker, condition),
                       linetype = condition)) +
  geom_line(colour = "grey55", linewidth = 0.46) +
  geom_line(data = grand, aes(group = condition), linewidth = 1.1) +
  scale_linetype_manual(values = c("solid", "dashed"), name = "条件") +
  labs(x = "正規化時間", y = "F0（Hz）")
save_fig(p, "ch09-trajectories", w = 4.2, h = 2.58)
spk_t <- f0d |> group_by(speaker, condition, time) |>
  summarise(f0 = mean(f0)) |> ungroup() |>
  pivot_wider(names_from = condition, values_from = f0)
tt <- spk_t |> group_by(time) |>
  summarise(p = t.test(B, A, paired = TRUE)$p.value)
c(uncorrected = sum(tt$p < 0.05),
  holm = sum(p.adjust(tt$p, "holm") < 0.05))

# -------- 平滑化項と edf
prep9 <- function(d) {
  d <- d |> arrange(traj, time) |>
    mutate(cond_o = ordered(condition, c("A", "B")),
           start = time == 0) |> as.data.frame()
  contrasts(d$cond_o) <- "contr.treatment"
  d
}
d9 <- prep9(f0d)
# mgcv が出す「同じ変数の1次元平滑化項が重複する」警告は、この定石では想定内
quiet <- function(e) withCallingHandlers(e, warning = function(w)
  if (grepl("repeated 1-d", conditionMessage(w)))
    invokeRestart("muffleWarning"))
m_lin <- bam(f0 ~ cond_o * time + s(speaker, bs = "re"), data = d9)
m_sm <- quiet(bam(f0 ~ cond_o + s(time, k = 10) +
                    s(time, by = cond_o, k = 10) +
                    s(speaker, bs = "re"), data = d9))
c(AIC_linear = AIC(m_lin), AIC_smooth = AIC(m_sm))
round(summary(m_sm)$s.table[1:2, "edf"], 2)
b_lin <- summary(m_lin)$p.table["cond_oB:time", ]
edf_sm <- summary(m_sm)$s.table[, "edf"]
nd <- expand_grid(time = seq(0, 1, length.out = 101),
                  condition = c("A", "B"), speaker = "S01") |>
  mutate(cond_o = factor(condition, c("A", "B"), ordered = TRUE))
nd$sm <- predict(m_sm, nd, exclude = "s(speaker)")
nd$lin <- predict(m_lin, nd, exclude = "s(speaker)")
p <- ggplot(nd, aes(time)) +
  geom_point(data = grand, aes(y = f0), shape = 1, colour = "grey30") +
  geom_line(aes(y = sm), linewidth = 0.9) +
  geom_line(aes(y = lin), linetype = "dashed", linewidth = 0.8) +
  facet_wrap(~ condition) + labs(x = "正規化時間", y = "F0（Hz）")
p <- p + theme(panel.spacing.x = unit(12, "pt"))
save_fig(p, "ch09-lin-vs-smooth", w = 4.48, h = 2.24)

# -------- モデルを当てて出力を読む
f_main <- f0 ~ cond_o + s(time, k = 10) +
  s(time, by = cond_o, k = 10) +
  s(time, speaker, bs = "fs", m = 1, k = 8)
m_noar <- quiet(bam(f_main, data = d9, method = "fREML"))
round(summary(m_noar)$s.table[, 1:3], 2)
st0 <- summary(m_noar)$s.table
pt0 <- summary(m_noar)$p.table
kc <- k.check(m_noar)
round(kc[, c("k'", "edf", "k-index")], 2)

# -------- 自己相関への対処
acf0 <- acf_resid(m_noar, plot = FALSE, split_pred = list(d9$traj))
rho_hat <- unname(acf0[2])
round(acf0[1:5], 2)
m_ar <- quiet(bam(f_main, data = d9, method = "fREML",
                  rho = rho_hat, AR.start = start))
acf1 <- acf_resid(m_ar, plot = FALSE, split_pred = list(d9$traj))
c(before = unname(acf0[2]), after = unname(acf1[2]))
pt1 <- summary(m_ar)$p.table
st1 <- summary(m_ar)$s.table

# -------- 差分曲線と、差のある区間
g <- draw(m_ar, select = c("s(time)", "s(time):cond_oB"),
          ci_level = 0.95)
save_fig(g, "ch09-gratia-draw", w = 4.48, h = 2.08)
seed_keep <- function(seed, expr) {
  old <- .Random.seed; on.exit(assign(".Random.seed", old, globalenv()))
  set.seed(seed); expr
}
diff_band <- function(m, n = 101, nsim = 10000, seed = 1) {
  nd <- data.frame(time = seq(0, 1, length.out = n), speaker = "S01")
  X <- lapply(c("A", "B"), function(l) {
    nd$cond_o <- factor(l, c("A", "B"), ordered = TRUE)
    predict(m, nd, type = "lpmatrix", exclude = "s(time,speaker)")
  })
  L <- X[[2]] - X[[1]]
  est <- drop(L %*% coef(m)); se <- sqrt(rowSums((L %*% m$Vp) * L))
  b <- seed_keep(seed, mgcv::rmvn(nsim, rep(0, ncol(L)), m$Vp))
  crit <- unname(quantile(apply(abs(L %*% t(b)) / se, 2, max), 0.95))
  tibble(time = nd$time, est, se, crit,
         lo_pw = est - 1.96 * se, hi_pw = est + 1.96 * se,
         lo_sim = est - crit * se, hi_sim = est + crit * se)
}
b_noar <- diff_band(m_noar); b_ar <- diff_band(m_ar)
c(crit_noar = b_noar$crit[1], crit_ar = b_ar$crit[1])
ci_g <- seed_keep(2, confint(m_ar, parm = "s(time):cond_oB",
  type = "simultaneous", nsim = 5000, n = 101))
unique(round(ci_g$.crit, 2))
d9$cond_f <- factor(d9$condition)
m_f <- quiet(bam(f0 ~ cond_f + s(time, by = cond_f, k = 10) +
  s(time, speaker, bs = "fs", m = 1, k = 8),
  data = d9, rho = rho_hat, AR.start = start))
ds <- difference_smooths(m_f, select = "s(time)",
                         group_means = TRUE, n = 101)
c(max_est_gap = max(abs(-ds$.diff - b_ar$est)),
  max_se_gap = max(abs(ds$.se - b_ar$se)))
windows <- function(b, lo, hi) {
  s <- ifelse(b[[lo]] > 0, 1, ifelse(b[[hi]] < 0, -1, 0))
  r <- rle(s); e <- cumsum(r$lengths)
  tibble(from = b$time[e - r$lengths + 1], to = b$time[e],
         sign = r$values) |> filter(sign != 0)
}
wtxt <- function(w) paste0(ifelse(w$sign < 0, "B<A ", "B>A "),
  formatC(w$from, 2, format = "f"), "〜",
  formatC(w$to, 2, format = "f"), collapse = "、")
w_all <- list(noar_pw = windows(b_noar, "lo_pw", "hi_pw"),
              noar_sim = windows(b_noar, "lo_sim", "hi_sim"),
              ar_pw = windows(b_ar, "lo_pw", "hi_pw"),
              ar_sim = windows(b_ar, "lo_sim", "hi_sim"))
for (n in names(w_all))
  cat(sprintf("%-9s %s\n", n, wtxt(w_all[[n]])))
qq <- qnorm(ppoints(400), 0, truth$sd_peak); tt0 <- b_ar$time
cur <- function(pk, h) sapply(tt0, function(t)
  mean(h * exp(-((t - (pk + qq))^2) / (2 * 0.12^2))))
b_ar$truth <- cur(truth$peak_B, truth$height_B) -
  cur(truth$peak_A, truth$height_A)
b_noar$truth <- b_ar$truth
cross <- tt0[which(b_ar$truth > 0)[1]]
# このデータの12名の山の位置のずれ（sim_f0_traj() と同じ種・順序で引く）
pk_shift <- seed_keep(2024, { rnorm(12, 0, truth$sd_speaker)
  mean(rnorm(12, 0, truth$sd_peak)) })
bb <- bind_rows(`AR(1) なし` = b_noar, `AR(1) あり` = b_ar,
                .id = "model") |>
  mutate(model = factor(model, c("AR(1) なし", "AR(1) あり")))
p <- ggplot(bb, aes(time)) +
  geom_ribbon(aes(ymin = lo_sim, ymax = hi_sim), fill = "grey85") +
  geom_ribbon(aes(ymin = lo_pw, ymax = hi_pw), fill = "grey60") +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_line(aes(y = truth), linetype = "dashed", linewidth = 0.7) +
  geom_line(aes(y = est), linewidth = 0.9) +
  facet_wrap(~ model, ncol = 1) +
  labs(x = "正規化時間（0〜1）", y = "B − A の差（Hz）")
save_fig(p, "ch09-difference", w = 4.48, h = 3.48)

# -------- よくある誤り：自己相関を無視した「有意な区間」
relabel <- function(d) {
  d |> filter(condition == "A") |> group_by(speaker) |>
    mutate(lab = sample(rep(c("A", "B"), length.out = 8))[
      as.integer(item)]) |> ungroup() |>
    mutate(condition = factor(lab, c("A", "B"))) |> select(-lab)
}
any_sig <- function(b) c(pw = any(b$lo_pw > 0 | b$hi_pw < 0),
                         sim = any(b$lo_sim > 0 | b$hi_sim < 0))
null_rep <- function(d0) {
  d <- prep9(relabel(d0))
  m0 <- quiet(bam(f_main, data = d, method = "fREML"))
  r <- unname(acf_resid(m0, plot = FALSE, split_pred = list(d$traj))[2])
  m1 <- quiet(bam(f_main, data = d, method = "fREML",
                  rho = r, AR.start = start))
  c(rho = r, noar = any_sig(diff_band(m0, nsim = 2000)),
    ar = any_sig(diff_band(m1, nsim = 2000)))
}
set.seed(901)
null_res <- t(sapply(1:30, function(i) null_rep(f0d)))
round(colMeans(null_res), 2)
nr <- colMeans(null_res)

# -------- 診断：k と軌跡の構造
f15 <- update(f_main, . ~ . - s(time, k = 10) -
  s(time, by = cond_o, k = 10) + s(time, k = 15) +
  s(time, by = cond_o, k = 15))
m15 <- quiet(bam(f15, data = d9, method = "fREML",
                 rho = rho_hat, AR.start = start))
b15 <- diff_band(m15)
c(max_gap = max(abs(b15$est - b_ar$est)),
  edf_diff = summary(m15)$s.table[2, "edf"])

# -------- 二値の時系列：視覚世界パラダイム
sim_vw <- function(seed = 11, n_subj = 15, n_trial = 20) {
  set.seed(seed)
  g <- expand_grid(subj = sprintf("P%02d", 1:n_subj), trial = 1:n_trial,
                   time = seq(0, 1, length.out = 21)) |>
    mutate(cond = factor(if_else(trial %% 2 == 1, "一致", "不一致")),
           trial_id = factor(paste(subj, trial)))
  u_s <- rnorm(n_subj, 0, 0.3)
  u_t <- rnorm(n_subj * n_trial, 0, 0.8)
  e <- unlist(lapply(seq_len(n_subj * n_trial), function(i)
    as.numeric(arima.sim(list(ar = 0.8), 21,
                         sd = 0.5 * sqrt(1 - 0.64)))))
  onset <- if_else(g$cond == "一致", 0.30, 0.50)
  eta <- -2 + 4 * plogis((g$time - onset) / 0.1) +
    u_s[match(g$subj, unique(g$subj))] +
    u_t[as.integer(g$trial_id)] + e
  g |> mutate(y = rbinom(n(), 1, plogis(eta)), subj = factor(subj))
}
vw <- sim_vw()
c(rows = nrow(vw), trials = nlevels(vw$trial_id), mean_y = mean(vw$y))
f_vw <- y ~ cond + s(time, by = cond, k = 8) +
  s(time, subj, bs = "fs", m = 1)
m_v0 <- bam(f_vw, data = vw, family = binomial)
m_v1 <- bam(update(f_vw, . ~ . + s(trial_id, bs = "re")),
            data = vw, family = binomial)
c(AIC_subject_only = AIC(m_v0), AIC_with_trial = AIC(m_v1))
lag1 <- function(m) {
  r <- residuals(m, type = "pearson")
  z <- tibble(r, trial = vw$trial_id) |> group_by(trial) |>
    mutate(r2 = lead(r)) |> ungroup() |> drop_na()
  cor(z$r, z$r2)
}
se_vw <- function(m, ex) {
  nd <- data.frame(time = seq(0, 1, length.out = 51), subj = "P01",
                   trial_id = vw$trial_id[1])
  X <- lapply(c("一致", "不一致"), function(l) {
    nd$cond <- factor(l, levels(vw$cond))
    predict(m, nd, type = "lpmatrix", exclude = ex)
  })
  L <- X[[2]] - X[[1]]
  sqrt(rowSums((L %*% m$Vp) * L))
}
sev0 <- se_vw(m_v0, "s(time,subj)")
sev1 <- se_vw(m_v1, c("s(time,subj)", "s(trial_id)"))

# -------- 実測データについて

# -------- 報告の書き方
stopifnot(identical(as.numeric(w_all$ar_sim$sign), c(-1, 1)))
span_txt <- function(i, sep) paste(formatC(unlist(
  w_all$ar_sim[i, c("from", "to")]), 2, format = "f"), collapse = sep)

# -------- まとめ

# -------- 練習問題
