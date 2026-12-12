# ch08 の実習（edition2/ で実行する。Quarto なら quarto render src/ch08.qmd でもよい）
source("R/setup.R"); source("R/sim.R")

# -------- 一般化線形混合モデル
suppressPackageStartupMessages({
  library(lme4); library(lmerTest); library(glmmTMB)
  library(DHARMa); library(marginaleffects); library(nnet)
})

# -------- 本章の問い

# -------- 二値の応答：ロジスティック GLMM
sim_ident <- function(seed = 81, n_lis = 16, n_word = 24) {
  set.seed(seed)
  d <- expand_grid(listener = sprintf("L%02d", 1:n_lis),
                   word = sprintf("w%02d", 1:n_word),
                   noise = c("なし", "あり"))
  u <- rnorm(n_lis, 0, 0.6); us <- rnorm(n_lis, 0, 0.3)
  w <- rnorm(n_word, 0, 0.5)
  li <- as.integer(factor(d$listener)); wi <- as.integer(factor(d$word))
  eta <- 1.2 + (-0.9 + us[li]) * (d$noise == "あり") + u[li] + w[wi]
  d$correct <- rbinom(nrow(d), 1, plogis(eta))
  d$noise <- factor(d$noise, c("なし", "あり"))
  d
}
d <- sim_ident()
m <- glmer(correct ~ noise + (1 + noise | listener) + (1 | word),
           family = binomial, data = d)
coef(summary(m))
cf <- coef(summary(m)); vc <- as.data.frame(VarCorr(m))
sd_lis <- vc$sdcor[vc$grp == "listener" & vc$var1 == "(Intercept)" & is.na(vc$var2)]
sd_word <- vc$sdcor[vc$grp == "word"]
b0 <- cf["(Intercept)", 1]; b1 <- cf["noiseあり", 1]

# -------- 尺度を行き来する
c(clean = plogis(b0), noisy = plogis(b0 + b1))
p0 <- plogis(b0); p1 <- plogis(b0 + b1)

# -------- 条件付きの確率と、母集団平均の確率
cond <- plogis(1)                           # 切片 1 の条件付き確率
marg <- sapply(c(0.5, 1, 2, 3),
               function(s) integrate(function(u)
                 plogis(1 + u) * dnorm(u, 0, s), -Inf, Inf)$value)
round(rbind(sd = c(0.5, 1, 2, 3), cond = cond, marginal = marg), 3)
S <- VarCorr(m)$listener; v_w <- VarCorr(m)$word[1, 1]
new_p <- function(x) {            # x：雑音なし = 0、あり = 1
  z <- c(1, x); s <- sqrt(drop(z %*% S %*% z) + v_w)
  integrate(function(e) plogis(sum(fixef(m) * z) + e) * dnorm(e, 0, s),
            -Inf, Inf)$value
}
c(clean = new_p(0), noisy = new_p(1))
ob <- suppressWarnings(avg_predictions(m, by = "noise"))
ob <- ob$estimate[match(c("なし", "あり"), ob$noise)]
nw <- c(new_p(0), new_p(1))
cols <- c("estimate", "conf.low", "conf.high")
avg_predictions(m, by = "noise", re.form = NA)[, c("noise", cols)]
avg_comparisons(m, variables = "noise", re.form = NA)[, cols]
ap <- avg_predictions(m, by = "noise", re.form = NA)
ac <- avg_comparisons(m, variables = "noise", re.form = NA)

# -------- 診断：DHARMa のシミュレーション残差
res <- simulateResiduals(m, n = 250, seed = 1)
testUniformity(res, plot = FALSE)$p.value
testDispersion(res, plot = FALSE)$p.value
pu <- testUniformity(res, plot = FALSE)$p.value
pd <- testDispersion(res, plot = FALSE)$p.value

# -------- よくある誤り：割合に集計してから検定する
agg_once <- function(n_lis = 20, n_item = 10, sd_item = 0.8) {
  n_w <- 2 * n_item
  d <- expand_grid(listener = factor(1:n_lis), word = factor(1:n_w))
  d$grp <- factor(if_else(as.integer(d$word) <= n_item, "A", "B"))
  u <- rnorm(n_lis, 0, 0.6); w <- rnorm(n_w, 0, sd_item)
  d$y <- rbinom(nrow(d), 1, plogis(0.5 + u[d$listener] + w[d$word]))
  by_lis <- d |> group_by(listener, grp) |> summarise(p = mean(y)) |>
    pivot_wider(names_from = grp, values_from = p)
  by_item <- d |> group_by(word, grp) |> summarise(p = mean(y))
  f <- suppressMessages(glmer(y ~ grp + (1 | listener) + (1 | word),
                              family = binomial, data = d))
  c(by_listener = t.test(by_lis$A, by_lis$B, paired = TRUE)$p.value,
    by_item = t.test(p ~ grp, data = by_item)$p.value,
    glmm = coef(summary(f))["grpB", 4])
}
set.seed(31)
agg <- replicate(150, agg_once())
rowMeans(agg < 0.05)
fpr <- rowMeans(agg < 0.05)

# -------- 計数の応答：ポアソンと負の二項
set.seed(32)
sty <- c("読み上げ", "会話")
dc <- expand_grid(speaker = factor(1:20), utt = 1:12,
                  style = factor(sty, sty))
u <- rnorm(20, 0, 0.4)
mu <- exp(-0.3 + 0.8 * (dc$style == "会話") + u[dc$speaker])
dc$n <- rnbinom(nrow(dc), mu = mu, size = 1.2)
f_cnt <- n ~ style + (1 | speaker)
m_pois <- glmmTMB(f_cnt, family = poisson, data = dc)
m_nb <- glmmTMB(f_cnt, family = nbinom2, data = dc)
c(AIC_pois = AIC(m_pois), AIC_nb = AIC(m_nb))
r_p <- simulateResiduals(m_pois, n = 250, seed = 2)
r_n <- simulateResiduals(m_nb, n = 250, seed = 2)
dsp_p <- testDispersion(r_p, plot = FALSE); dsp_n <- testDispersion(r_n, plot = FALSE)
bp <- fixef(m_pois)$cond[["style会話"]]; bn <- fixef(m_nb)$cond[["style会話"]]
sep <- coef(summary(m_pois))$cond["style会話", 2]
sen <- coef(summary(m_nb))$cond["style会話", 2]
qq <- bind_rows(
  tibble(model = "ポアソン", obs = sort(r_p$scaledResiduals)),
  tibble(model = "負の二項", obs = sort(r_n$scaledResiduals))) |>
  group_by(model) |> mutate(theory = ppoints(n()))
p <- ggplot(qq, aes(theory, obs)) +
  geom_abline(linetype = "dashed", colour = "grey40") +
  geom_point(size = 0.6) + facet_wrap(vars(model)) +
  labs(x = "一様分布の分位点", y = "スケール化残差")
save_fig(p, "ch08-dharma-qq", w = 4.2, h = 2.26)

# -------- 多項の応答：アクセント型を例に
sim_accent <- function(seed = 88, n = 600) {
  set.seed(seed)
  n_mora <- sample(2:5, n, replace = TRUE)
  type <- vapply(n_mora, function(m) {
    p <- c(平板 = 0.4, 頭高 = 0.2, 中高 = 0.2 * (m >= 3), 尾高 = 0.2)
    sample(names(p), 1, prob = p)
  }, "")
  mid <- function(m) if (m == 3) 2L else sample(2:(m - 1), 1)
  peak <- case_when(type == "頭高" ~ 1L,
                    type == "中高" ~ vapply(n_mora, mid, 0L),
                    TRUE ~ n_mora)
  shift <- sample(c(0, -1, 1), n, TRUE, prob = c(0.85, 0.1, 0.05))
  peak_obs <- pmin(pmax(peak + shift, 1), n_mora)       # 測定のずれ
  drop <- if_else(type == "尾高", rnorm(n, 3.5, 1), rnorm(n, 0.3, 0.8))
  tibble(type = factor(type, c("平板", "頭高", "中高", "尾高")),
         n_mora, peak_rel = peak_obs / n_mora, particle_drop = drop)
}
da <- sim_accent()
m_w <- multinom(type ~ peak_rel + n_mora, data = da, trace = FALSE)
m_p <- multinom(type ~ peak_rel + n_mora + particle_drop, data = da,
                trace = FALSE)
cm <- function(m) table(正解 = da$type, 予測 = predict(m))
cm(m_w)
cm(m_p)
a_w <- cm(m_w); a_p <- cm(m_p)
acc_w <- sum(diag(a_w)) / sum(a_w); acc_p <- sum(diag(a_p)) / sum(a_p)
conf_w <- (a_w["平板", "尾高"] + a_w["尾高", "平板"]) / sum(a_w[c("平板", "尾高"), ])
conf_p <- (a_p["平板", "尾高"] + a_p["尾高", "平板"]) / sum(a_p[c("平板", "尾高"), ])
nd <- expand_grid(peak_rel = 1, n_mora = 3, particle_drop = seq(-1, 6, 0.25))
pr <- predict(m_p, nd, type = "probs") |> as_tibble() |> bind_cols(nd)
pw <- predict(m_w, nd[1, ], type = "probs")
long <- pr |> select(particle_drop, 平板, 尾高) |>
  pivot_longer(c(平板, 尾高), names_to = "type", values_to = "p") |>
  mutate(model = "助詞を含む")
base <- tibble(particle_drop = rep(range(nd$particle_drop), 2),
               type = rep(c("平板", "尾高"), each = 2),
               p = rep(c(pw[["平板"]], pw[["尾高"]]), each = 2),
               model = "語内のみ")
p <- ggplot(bind_rows(long, base),
            aes(particle_drop, p, linetype = interaction(type, model))) +
  geom_line() +
  scale_linetype_manual(values = c("solid", "dashed", "dotted", "dotdash"),
                        name = NULL) +
  labs(x = "助詞の F0 の下がり（半音）", y = "予測確率")
p <- p + guides(linetype = guide_legend(nrow = 2))
save_fig(p, "ch08-accent", w = 3.92, h = 2.51)

# -------- 二山に分かれる連続量：二部モデルと単一モデル
sim_prevoice <- function(seed = 87, n_spk = 16, n_word = 20) {
  set.seed(seed)
  d <- expand_grid(speaker = factor(1:n_spk), word = factor(1:n_word),
                   cond = factor(c("通常", "速い"), c("通常", "速い")))
  u <- rnorm(n_spk, 0, 0.6); v <- rnorm(n_spk, 0, 0.15)
  w <- rnorm(n_word, 0, 0.3)
  fast <- d$cond == "速い"
  d$uses <- rbinom(nrow(d), 1, plogis(0.4 - 1.0 * fast + u[d$speaker] +
                                        w[d$word]))
  d$pre_dur <- NA_real_
  k <- d$uses == 1
  d$pre_dur[k] <- rlnorm(sum(k), log(60) + v[d$speaker[k]], 0.3)
  other <- rgamma(nrow(d), shape = 6.25, rate = 6.25 / 15)  # 正の値のみ
  d$VOT <- if_else(d$uses == 1, -d$pre_dur, other)
  d
}
dp <- sim_prevoice()
mA <- glmer(uses ~ cond + (1 | speaker) + (1 | word), family = binomial,
            data = dp)
mB <- lmer(log(pre_dur) ~ cond + (1 | speaker), data = dp)
mC <- lmer(VOT ~ cond + (1 | speaker) + (1 | word), data = dp)
c(A_logodds = fixef(mA)[[2]], B_log = fixef(mB)[[2]],
  C_ms = fixef(mC)[[2]])
tA <- coef(summary(mA))[2, ]; tB <- coef(summary(mB))[2, ]; tC <- coef(summary(mC))[2, ]
stopifnot(all((dp$VOT < 0) == (dp$uses == 1)))   # 符号とラベルの一致
cmp <- dp |> group_by(cond) |>
  summarise(p = mean(uses), pre = mean(VOT[uses == 1]),
            oth = mean(VOT[uses == 0]), all = mean(VOT))
pr_rate <- setNames(cmp$p, cmp$cond)
ciA <- exp(confint(mA, parm = "cond速い", method = "Wald"))
ciB <- exp(confint(mB, parm = "cond速い", method = "Wald"))
res_c <- simulateResiduals(mC, n = 250, seed = 3)
pu_c <- testUniformity(res_c, plot = FALSE)$p.value

# -------- 実測データで確かめる（Lab B）
vs <- c("i", "e", "u", "o", "I", "E", "U", "V")
hi <- c("i", "I", "u", "U")
h <- load_h95() |> filter(group %in% c("男性", "女性")) |>
  filter(vowel %in% vs) |> select(speaker, vowel, f0) |>
  group_by(speaker) |>
  mutate(z_f0 = as.numeric(scale(log(f0))),
         high = as.integer(vowel %in% hi)) |> ungroup()
m_full <- glmer(high ~ z_f0 + (1 + z_f0 | speaker), family = binomial,
                data = h)
isSingular(m_full)
m_h <- glmer(high ~ z_f0 + (1 | speaker), family = binomial, data = h)
coef(summary(m_h))
ch <- coef(summary(m_h))
pph <- avg_predictions(m_h, newdata = datagrid(z_f0 = c(-1, 1)),
                       by = "z_f0", re.form = NA)
rh <- simulateResiduals(m_h, n = 250, seed = 4)
pu_h <- testUniformity(rh, plot = FALSE)$p.value
sing <- isSingular(m_full)

# -------- 報告の書き方

# -------- まとめ

# -------- 練習問題
