# ch15 の実習（edition2/ で実行する。Quarto なら quarto render src/ch15.qmd でもよい）
source("R/setup.R"); source("R/sim.R")

# -------- 設計・標本サイズ・シミュレーション
suppressPackageStartupMessages({
  library(lme4); library(lmerTest); library(simr)
})
dir.create("_cache/ch15", showWarnings = FALSE, recursive = TRUE)
cached <- function(name, expr) {
  f <- file.path("_cache/ch15", paste0(name, ".rds"))
  if (file.exists(f)) return(readRDS(f))
  val <- expr; saveRDS(val, f); val
}

# -------- 本章の問い

# -------- 検定力を「当てはまる割合」として数える
sim_power_t <- function(n, delta, sd = 15, nsim = 2000, seed = 13) {
  set.seed(seed)
  p <- replicate(nsim, t.test(rnorm(n, 0, sd), rnorm(n, delta, sd),
                              var.equal = TRUE)$p.value)
  mean(p < 0.05)
}
res <- expand.grid(n = c(10, 20, 40, 80), delta = c(5, 10))
res$simulation <- mapply(sim_power_t, res$n, res$delta)
res$theory <- mapply(function(n, d)
  power.t.test(n = n, delta = d, sd = 15)$power, res$n, res$delta)
round(res, 3)
r80 <- res[res$n == 80 & res$delta == 5, ]
r20 <- res[res$n == 20 & res$delta == 10, ]
gap <- max(abs(res$simulation - res$theory))

# -------- 混合効果モデルの検定力
gen_mm <- function(n_spk, n_item, effect, design = c("A", "B"),
                   sd_spk = 6, sd_slope = 4, sd_item = 5,
                   sd_item_slope = 0, sd_res = 10) {
  design <- match.arg(design)
  if (design == "A") {
    d <- expand.grid(speaker = seq_len(n_spk), item = seq_len(n_item))
    d$cond <- ifelse(d$item %% 2 == 0, 0.5, -0.5)    # 項目ごとに一方
  } else {
    d <- expand.grid(speaker = seq_len(n_spk), item = seq_len(n_item),
                     cond = c(-0.5, 0.5))              # 各項目が両条件
  }
  us <- rnorm(n_spk, 0, sd_spk); vs <- rnorm(n_spk, 0, sd_slope)
  wi <- rnorm(n_item, 0, sd_item); vi <- rnorm(n_item, 0, sd_item_slope)
  d$y <- 100 + (effect + vs[d$speaker] + vi[d$item]) * d$cond +
    us[d$speaker] + wi[d$item] + rnorm(nrow(d), 0, sd_res)
  d$speaker <- factor(d$speaker); d$item <- factor(d$item); d
}
chk <- gen_mm(20, 20, 3, "B")
min(tapply(chk$cond, chk$speaker, function(x) length(unique(x))))
one_fit <- function(n_spk, n_item, effect, design,
                    item_slope_in_model = FALSE, ...) {
  d <- gen_mm(n_spk, n_item, effect, design, ...)
  form <- if (item_slope_in_model) y ~ cond + (1 + cond | speaker) +
    (1 + cond | item) else y ~ cond + (1 + cond | speaker) + (1 | item)
  warn <- FALSE
  f <- withCallingHandlers(
    tryCatch(suppressMessages(lmer(form, data = d)),
             error = function(e) NULL),
    warning = function(w) {
      warn <<- TRUE; invokeRestart("muffleWarning")
    })
  if (is.null(f)) return(c(p = NA, sing = NA, warn = NA))
  c(p = coef(summary(f))["cond", "Pr(>|t|)"], sing = isSingular(f),
    warn = warn)
}
power_cell <- function(cell, nsim = 100) {
  set.seed(cell$seed)
  r <- t(replicate(nsim, do.call(one_fit, cell$args)))
  c(power = mean(r[, "p"] < 0.05, na.rm = TRUE),   # エラーの反復は除く
    colMeans(r[, c("sing", "warn")], na.rm = TRUE),
    n_ok = sum(!is.na(r[, "p"])))                   # 有効な反復数
}
cells <- list()
add <- function(design, n_spk, n_item, seed)
  cells[[length(cells) + 1]] <<- list(
    design = design, n_spk = n_spk, n_item = n_item, seed = seed,
    args = list(n_spk = n_spk, n_item = n_item, effect = 3,
                design = design))
sd_ <- 100
for (dsg in c("A", "B")) {
  for (s in c(10, 20, 40)) add(dsg, s, 20, sd_ <- sd_ + 1)
  for (k in c(10, 40)) add(dsg, 20, k, sd_ <- sd_ + 1)
}
res_grid <- cached("grid", {
  out <- parallel::mclapply(cells, power_cell, mc.cores = 6)
  do.call(rbind, lapply(seq_along(cells), function(i)
    data.frame(design = cells[[i]]$design, n_spk = cells[[i]]$n_spk,
               n_item = cells[[i]]$n_item, t(out[[i]]))))
})
res_grid$mcse <- with(res_grid, sqrt(power * (1 - power) / n_ok))
g <- res_grid[, c("design", "n_spk", "n_item", "power", "mcse", "sing")]
g[4:6] <- round(g[4:6], 2)
g
gp <- function(dsg, s, k) res_grid$power[res_grid$design == dsg &
                           res_grid$n_spk == s & res_grid$n_item == k]

# -------- 項目ごとの効果のばらつきという仮定
cells2 <- list()
sdd <- 200
for (eff in c(3, 0)) for (isl in c(FALSE, TRUE)) {
  sdd <- sdd + 1
  cells2[[length(cells2) + 1]] <- list(
    effect = eff, isl = isl, seed = sdd,
    args = list(n_spk = 20, n_item = 20, effect = eff, design = "B",
                item_slope_in_model = isl, sd_item_slope = 6))
}
res_isl <- cached("item_slope", {
  out <- parallel::mclapply(cells2, power_cell, nsim = 200,
                            mc.cores = 4)
  do.call(rbind, lapply(seq_along(cells2), function(i)
    data.frame(effect = cells2[[i]]$effect,
               item_slope = cells2[[i]]$isl, t(out[[i]]))))
})
round(res_isl, 3)
rr <- function(eff, isl) res_isl[res_isl$effect == eff &
                                   res_isl$item_slope == isl, ]

# -------- 既存のモデルから `simr` で求める
set.seed(15)
pilot <- gen_mm(10, 10, 3, "B")
m_pilot <- lmer(y ~ cond + (1 + cond | speaker) + (1 | item),
                data = pilot)
fixef(m_pilot)["cond"] <- 3               # 検出したい最小の効果に置く
m_ext <- extend(m_pilot, along = "speaker", n = 20)
ps <- cached("simr_slope", powerSim(m_ext, test = fixed("cond", "t"),
                                    nsim = 100, progress = FALSE))
ps
ps_ci <- confint(ps)
vp <- as.data.frame(VarCorr(m_pilot))
sd_p <- function(g, v) vp$sdcor[vp$grp == g & vp$var1 %in% v &
                                  is.na(vp$var2)]

# -------- 話者・項目・反復：設計効果との関係
pow_t <- function(delta, se, df, alpha = 0.05) {
  tc <- qt(1 - alpha / 2, df)
  1 - pt(tc, df, ncp = delta / se) + pt(-tc, df, ncp = delta / se)
}
pow_within <- function(n, m, delta, tau_s = 4, sigma = 10)
  pow_t(delta, sqrt((tau_s^2 + 2 * sigma^2 / m) / n), n - 1)
pow_between <- function(n, m, delta, tau_0 = 6, sigma = 10)
  pow_t(delta, sqrt(4 * (tau_0^2 + sigma^2 / (2 * m)) / n), n - 2)
m_grid <- c(5, 10, 20, 40, 80, 1000)
round(rbind(m = m_grid,
            within = pow_within(20, m_grid, 3),
            between = pow_between(20, m_grid, 3)), 2)
mm <- 2^seq(1, 8, length.out = 60)
dd <- rbind(
  data.frame(m = mm, power = pow_within(20, mm, 3), type = "話者内要因"),
  data.frame(m = mm, power = pow_between(20, mm, 3), type = "話者間要因"))
p <- ggplot(dd, aes(m, power, linetype = type)) + geom_line() +
  scale_x_log10() + ylim(0, 1) +
  scale_linetype_manual(values = BOOK_LTY[1:2], name = NULL) +
  labs(x = "1話者・1条件あたりの反復数（対数軸）", y = "検定力")
save_fig(p, "ch15-reps", w = 3.92, h = 2.51)

# -------- 割り付けの設計：カウンターバランスとラテン方格
cyc <- function(k) outer(0:(k - 1), 0:(k - 1), "+") %% k
williams <- function(k) {          # k は偶数
  s <- integer(k); lo <- 1; hi <- k - 1
  for (j in 2:k) if (j %% 2 == 0) { s[j] <- lo; lo <- lo + 1 } else
    { s[j] <- hi; hi <- hi - 1 }
  t(sapply(0:(k - 1), function(i) (s + i) %% k))
}
carry <- function(sq) {
  k <- ncol(sq)
  tb <- table(from = factor(sq[, -k], 0:(k - 1)),
              to = factor(sq[, -1], 0:(k - 1)))
  diag(tb) <- NA; tb
}
W4 <- williams(4)
matrix(LETTERS[1 + W4], nrow = nrow(W4))
rbind(cyclic = range(carry(cyc(4)), na.rm = TRUE),
      williams = range(carry(williams(4)), na.rm = TRUE))

# -------- 検定力が低いと何が起きるか：Type M と Type S
retro <- function(true, se, alpha = 0.05, n = 1e6, seed = 1) {
  set.seed(seed)
  z <- qnorm(1 - alpha / 2)
  power <- 1 - pnorm(z - true / se) + pnorm(-z - true / se)
  est <- true + se * rnorm(n); sig <- abs(est) > z * se
  c(se = se, power = power,
    type_s = mean(sign(est[sig]) != sign(true)),
    type_m = mean(abs(est[sig])) / true)
}
round(t(sapply(c(1.5, 3, 5), function(s) retro(5, s))), 3)
tm <- t(sapply(c(1.5, 3, 5), function(s) retro(5, s)))

# -------- よくある誤り：実験のあとに検定力を計算する
set.seed(16)
sims <- t(replicate(3000, {
  t <- t.test(rnorm(20), rnorm(20, 0.5), var.equal = TRUE)
  tc <- qt(0.975, 38); tt <- abs(unname(t$statistic))
  c(p = t$p.value, post_power = 1 - pt(tc, 38, ncp = tt) +
      pt(-tc, 38, ncp = tt))
}))
cor(sims[, "p"], sims[, "post_power"], method = "spearman")

# -------- 実測データで確かめる（Lab B）
h95 <- load_h95() |>
  filter(group %in% c("男性", "女性"),
         vowel %in% c("i", "e", "u", "o", "I", "E", "U", "V")) |>
  mutate(tense = factor(if_else(vowel %in% c("i", "e", "u", "o"),
                                "緊張", "弛緩"), c("弛緩", "緊張")),
         log_dur = log(dur))
m_h <- lmer(log_dur ~ tense + (1 + tense | speaker) + (1 | vowel),
            data = h95)
vc <- as.data.frame(VarCorr(m_h))
tau_s_h <- vc$sdcor[vc$grp == "speaker" & vc$var1 == "tense緊張" &
                      is.na(vc$var2)]
c(tau_s = tau_s_h, sigma = sigma(m_h))
sig_h <- sigma(m_h)
b_h <- fixef(m_h)[["tense緊張"]]
n_need <- function(delta, m = 4, power = 0.8) {
  n <- 3; while (pow_within(n, m, delta, tau_s_h, sig_h) < power) n <- n + 1
  n
}

# -------- 報告の書き方

# -------- まとめ

# -------- 練習問題
