# ch12 の実習（edition2/ で実行する。Quarto なら quarto render src/ch12.qmd でもよい）
source("R/setup.R"); source("R/sim.R")

# -------- 知覚（1）心理測定関数と手がかり重み
suppressPackageStartupMessages({ library(lme4); library(numDeriv) })

# -------- 本章の問い

# -------- 同定曲線と心理測定関数
sim_ident <- function(seed = 12, n_listener = 24, n_rep = 6,
                      shift = 3, ratio = c(A = 0.15, B = 0.30)) {
  set.seed(seed)
  truth <- list(boundary = c(A = 37, B = 37 + shift), slope = 0.085,
                ratio = ratio, sd_boundary = 4, sd_slope_log = 0.3,
                sd_ratio = 0.05)
  grp <- rep(c("A", "B"), each = n_listener / 2)
  L <- data.frame(listener = sprintf("L%02d", seq_len(n_listener)),
                  group = grp,
                  b = rnorm(n_listener, truth$boundary[grp],
                            truth$sd_boundary),
                  bV = truth$slope * exp(rnorm(n_listener, 0,
                                               truth$sd_slope_log)),
                  ratio = rnorm(n_listener, truth$ratio[grp],
                                truth$sd_ratio))
  stim <- expand.grid(vot = seq(10, 70, by = 10),
                      f0 = seq(220, 280, by = 15))
  d <- merge(L, stim)
  d <- d[rep(seq_len(nrow(d)), each = n_rep), ]
  d <- d[order(d$listener, d$f0, d$vot), ]
  d$eta <- d$bV * (d$vot - d$b) + d$bV * d$ratio * (d$f0 - 250)
  d$resp <- rbinom(nrow(d), 1, plogis(d$eta))
  d$listener <- factor(d$listener); d$group <- factor(d$group)
  d$vot_c <- d$vot - 40; d$f0_c <- d$f0 - 250
  attr(d, "truth") <- truth
  as_tibble(d)
}
perc <- sim_ident()
truth <- attr(perc, "truth")
agg <- perc |> filter(f0 == 250) |>
  group_by(listener, vot) |> summarise(p = mean(resp))
mean_p <- agg |> group_by(vot) |> summarise(p = mean(p))
p <- ggplot(agg, aes(vot, p)) +
  geom_line(aes(group = listener), colour = "grey55", linewidth = 0.46) +
  geom_line(data = mean_p, linewidth = 1.2) +
  geom_point(data = mean_p, size = 2) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey40") +
  labs(x = "VOT（ms）", y = "無声と答えた割合")
save_fig(p, "ch12-ident-listeners", w = 3.92, h = 2.73)

# -------- ロジスティック混合効果モデルで境界と傾きを推定する
m1 <- glmer(resp ~ vot_c + f0_c + (1 + vot_c | listener),
            family = binomial, data = perc)
round(coef(summary(m1)), 4)
b <- fixef(m1)
bd_fun <- function(b, f0 = 250)
  unname(40 - (b["(Intercept)"] + b["f0_c"] * (f0 - 250)) / b["vot_c"])
wt_fun <- function(b) unname(b["f0_c"] / b["vot_c"])
bd1 <- bd_fun(b); w1 <- wt_fun(b)
cf1 <- coef(m1)$listener   # 聞き手ごとの境界の平均
bd_mean <- mean(40 - cf1[["(Intercept)"]] / cf1[["vot_c"]])
mean_curve <- function(vot) {
  mean(plogis(cf1[["(Intercept)"]] + cf1[["vot_c"]] * (vot - 40))) - 0.5
}
bd_mean_curve <- uniroot(mean_curve, range(perc$vot))$root
round(c(fixed_effect_boundary_ms = bd1,
        mean_listener_boundary_ms = bd_mean,
        mean_curve_boundary_ms = bd_mean_curve), 2)

# -------- 境界と重みの信頼区間
V <- as.matrix(vcov(m1))
delta <- function(f, fit = m1, vc = V) {
  g <- numDeriv::grad(f, fixef(fit))
  se <- sqrt(drop(t(g) %*% vc %*% g))
  est <- f(fixef(fit))
  c(est = est, se = se, lo = est - 1.96 * se, hi = est + 1.96 * se)
}
dl <- rbind(boundary = delta(bd_fun), weight = delta(wt_fun))
round(dl, 3)
m_fast <- update(m1, nAGQ = 0)   # 当て直しを速くする近似
set.seed(12)
stat <- function(m) c(bd_fun(fixef(m)), wt_fun(fixef(m)))
boot <- bootMer(m_fast, stat, nsim = 100)
bt <- boot$t
cat("有効な反復数（境界、重み）:", colSums(is.finite(bt)), "/", nrow(bt), "\n")
bt[!is.finite(bt)] <- NA_real_
ci_bt <- apply(bt, 2, quantile, c(0.025, 0.975), na.rm = TRUE)
colnames(ci_bt) <- c("boundary", "weight"); round(ci_bt, 3)

# -------- 手がかりの重み：換算と標準化
sd_vot <- sd(sort(unique(perc$vot))); sd_f0 <- sd(sort(unique(perc$f0)))
bz <- c(vot = b[["vot_c"]] * sd_vot, f0 = b[["f0_c"]] * sd_f0)
share <- abs(bz) / sum(abs(bz))
round(rbind(std_coef = bz, share = share), 3)
narrow <- perc |> filter(f0 %in% c(235, 250, 265))
m_n <- glmer(resp ~ vot_c + f0_c + (1 + vot_c | listener),
             family = binomial, data = narrow)
b_n <- fixef(m_n)
sd_f0n <- sd(c(235, 250, 265))
bz_n <- c(vot = b_n[["vot_c"]] * sd_vot, f0 = b_n[["f0_c"]] * sd_f0n)
round(c(ratio_ms_per_Hz = wt_fun(b_n), share_f0 = bz_n[["f0"]] /
          sum(abs(bz_n))), 3)
shift <- delta(function(b) bd_fun(b, 220) - bd_fun(b, 280))
grid <- expand.grid(vot_c = seq(-30, 30, length.out = 100),
                    f0_c = c(-30, 0, 30))
grid$p <- plogis(b[["(Intercept)"]] + b[["vot_c"]] * grid$vot_c +
                   b[["f0_c"]] * grid$f0_c)
grid$vot <- grid$vot_c + 40
grid$F0 <- factor(grid$f0_c + 250)
obs <- perc |> filter(f0 %in% c(220, 250, 280)) |>
  group_by(vot, F0 = factor(f0)) |> summarise(p = mean(resp))
p <- ggplot(grid, aes(vot, p, linetype = F0)) + geom_line() +
  geom_point(data = obs, aes(shape = F0), size = 1.8) +
  scale_linetype_manual(values = BOOK_LTY[1:3], name = "onset F0（Hz）") +
  scale_shape_manual(values = BOOK_SHAPES[1:3], name = "onset F0（Hz）") +
  geom_hline(yintercept = 0.5, colour = "grey60", linewidth = 0.3) +
  labs(x = "VOT（ms）", y = "無声と答える確率")
save_fig(p, "ch12-curves-f0", w = 3.92, h = 2.59)

# -------- 聞き手の違い
vc <- as.data.frame(VarCorr(m1))
sd_int <- vc$sdcor[vc$var1 == "(Intercept)" & is.na(vc$var2)]
sd_vot_re <- vc$sdcor[vc$var1 == "vot_c" & is.na(vc$var2)]
perc$g <- ifelse(perc$group == "B", 0.5, -0.5)
m_g <- glmer(resp ~ (vot_c + f0_c) * g + (1 + vot_c | listener),
             family = binomial, data = perc)
bg <- fixef(m_g); Vg <- as.matrix(vcov(m_g))
real_gd <- with(distinct(perc, listener, group, b),
                mean(b[group == "B"]) - mean(b[group == "A"]))
bd_g <- function(b, g) 40 - (b[["(Intercept)"]] + b[["g"]] * g) /
  (b[["vot_c"]] + b[["vot_c:g"]] * g)
wt_g <- function(b, g) (b[["f0_c"]] + b[["f0_c:g"]] * g) /
  (b[["vot_c"]] + b[["vot_c:g"]] * g)
f_bd <- function(b) bd_g(b, 0.5) - bd_g(b, -0.5)
f_wt <- function(b) wt_g(b, 0.5) - wt_g(b, -0.5)
dlt <- rbind(boundary_diff = delta(f_bd, m_g, Vg),
             weight_diff = delta(f_wt, m_g, Vg))
round(dlt, 3)

# -------- 診断：外挿と lapse
cf <- coef(m1)$listener
bd_i <- 40 - cf[["(Intercept)"]] / cf[["vot_c"]]
true_i <- perc |> distinct(listener, group, b) |> arrange(listener)
c(min = min(bd_i), max = max(bd_i), n_out = sum(bd_i < 10 | bd_i > 70))
set.seed(3)
st <- rep(seq(10, 70, by = 10), each = 300)
p_true <- 0.05 + 0.90 * plogis(0.15 * (st - 40))
y <- rbinom(length(st), 1, p_true)
f_naive <- glm(y ~ I(st - 40), binomial)
nll <- function(par) {      # par[3] は lapse 率（0〜0.2）の ロジット
  lam <- 0.2 * plogis(par[3])
  p <- lam + (1 - 2 * lam) * plogis(par[1] + par[2] * (st - 40))
  -sum(dbinom(y, 1, p, log = TRUE))
}
f_lapse <- optim(c(0, 0.1, -2), nll, method = "BFGS")
c(truth = 0.15, naive = coef(f_naive)[[2]], with_lapse = f_lapse$par[2])

# -------- よくある誤り：聞き手ごとに境界を出してから検定する
two_stage <- function(d) {
  d <- d[d$f0 == 250, ]
  out <- lapply(split(d, d$listener), function(x) {
    f <- suppressWarnings(glm(resp ~ vot_c, binomial, data = x))
    cf <- coef(f)
    data.frame(group = x$group[1], bd = 40 - cf[[1]] / cf[[2]])
  })
  do.call(rbind, out)
}
ts1 <- two_stage(perc)
c(range(ts1$bd), n_out = sum(ts1$bd < 10 | ts1$bd > 70))
c(sd_two_stage = sd(ts1$bd), sd_true = sd(true_i$b))
aggregate(bd ~ group, ts1, mean)  # 群内の個人境界の等重み平均
ts_sim <- do.call(rbind, lapply(1:300, function(i) {
  d <- sim_ident(seed = 5000 + i, shift = 0)
  s <- two_stage(d); tb <- unique(d[, c("listener", "b")])
  data.frame(p = t.test(bd ~ group, s)$p.value, sd_ts = sd(s$bd),
             sd_true = sd(tb$b), out = mean(s$bd < 10 | s$bd > 70),
             ext = max(abs(s$bd - 40)))
}))

# -------- 実測データで確かめる（Lab B）
h95_import <- load_h95()
h95 <- h95_import |> filter(group %in% c("男性", "女性"),
                            vowel %in% c("E", "{")) |>
  mutate(is_ae = as.numeric(vowel == "{"), f1_z = as.numeric(scale(f1)),
         f2_z = as.numeric(scale(f2)), dur_z = as.numeric(scale(dur)))
m_h <- glmer(is_ae ~ f1_z + f2_z + dur_z + (1 | speaker),
             family = binomial, data = h95)
c(imported = nrow(h95_import), analysed = nobs(m_h))
round(coef(summary(m_h)), 3)
h95 |> group_by(group, vowel) |>
  summarise(across(c(f1, f2, dur), mean), .groups = "drop")

# -------- 報告の書き方

# -------- まとめ

# -------- 練習問題
