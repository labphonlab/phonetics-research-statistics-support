# 生成AIを使った統計解析とその検証
# 『音声研究のための統計解析 ― R で学ぶ統計モデリングと再現可能な研究実践』第2版
# 付属コード。本文（地の文）は含まない。
# 実行は作業ディレクトリを edition2/ にして: Rscript src/ch20.R

# --- チャンク: setup ---
source("R/setup.R"); source("R/sim.R")
suppressPackageStartupMessages({ library(lme4); library(lmerTest) })

# == 本章の問い ==

# == 前提：AI の利用は任意である ==

# == 検証の三原則 ==

# == 誤り1：疑似反復（トークンを独立と見なす） ==

# --- チャンク: pseudo-data ---
sim_between <- function(n_spk = 12, m = 20, sd_spk = 10, sd_res = 15) {
  g <- rep(c("A", "B"), each = n_spk / 2)   # 話者間要因。真の差は 0
  u <- rnorm(n_spk, 0, sd_spk)
  spk <- rep(seq_len(n_spk), each = m)
  data.frame(speaker = factor(spk), group = g[spk],
             VOT = 60 + u[spk] + rnorm(n_spk * m, 0, sd_res))
}
p_ai <- function(d) t.test(VOT ~ group, data = d)$p.value  # AI のコード
p_spk <- function(d) {                       # 話者を単位にする
  sm <- aggregate(VOT ~ speaker + group, data = d, FUN = mean)
  t.test(VOT ~ group, data = sm)$p.value
}
p_lmm <- function(d) {
  f <- lmer(VOT ~ group + (1 | speaker), data = d)
  coef(summary(f))["groupB", "Pr(>|t|)"]
}

# --- チャンク: pseudo-run ---
set.seed(2001)
pv <- replicate(300, {
  d <- sim_between()
  c(ai = p_ai(d), speaker = p_spk(d), lmm = p_lmm(d))
})
fp <- rowMeans(pv < 0.05)
round(fp, 3)
keep("ch20.fp_ai", fp[["ai"]] * 100, 0)
keep("ch20.fp_spk", fp[["speaker"]] * 100, 0)
keep("ch20.fp_lmm", fp[["lmm"]] * 100, 0)

# == 誤り2：交差検証での情報漏洩 ==

# --- チャンク: leak-data ---
sim_leak <- function(n_spk = 30, m = 30) {
  spk <- rep(seq_len(n_spk), each = m)
  grp <- rep(c("JP", "EN"), length.out = n_spk)  # 特徴とは無関係
  mu <- matrix(rnorm(n_spk * 3), n_spk, 3)       # 話者ごとの特徴の中心
  x <- mu[spk, ] + matrix(rnorm(n_spk * m * 3, 0, 0.5), ncol = 3)
  data.frame(speaker = spk, group = factor(grp[spk]),
             x1 = x[, 1], x2 = x[, 2], x3 = x[, 3])
}
acc <- function(train, test) {
  v <- c("x1", "x2", "x3")
  pred <- class::knn(train[, v], test[, v], train$group, k = 5)
  mean(pred == test$group)
}

# --- チャンク: leak-run ---
set.seed(2002)
res <- replicate(30, {
  d <- sim_leak()
  i <- sample(nrow(d), 0.8 * nrow(d))           # AI の分割
  j <- d$speaker %in% sample(unique(d$speaker), 24)  # 話者を分ける
  c(random = acc(d[i, ], d[-i, ]), by_speaker = acc(d[j, ], d[!j, ]))
})
round(rowMeans(res), 3)
keep("ch20.acc_rand", mean(res["random", ]) * 100, 0)
keep("ch20.acc_spk", mean(res["by_speaker", ]) * 100, 0)

# == 誤り3：「有意差なし」を「効果なし」と書く ==

# --- チャンク: nosig ---
sim_small <- function(n_spk = 8, beta = 8, sd_d = 8, sd_res = 12,
                      m = 5) {
  d_spk <- rnorm(n_spk, beta, sd_d)             # 話者ごとの真の差
  rowMeans(replicate(m, d_spk + rnorm(n_spk, 0, sd_res * sqrt(2))))
}
set.seed(2003)
sig <- replicate(2000, t.test(sim_small())$p.value < 0.05)
power <- mean(sig)
set.seed(2004)
repeat { d1 <- sim_small(); if (t.test(d1)$p.value > .05) break }
tt <- t.test(d1); ci90 <- t.test(d1, conf.level = 0.90)$conf.int
c(p = tt$p.value, est = unname(tt$estimate),
  lo = tt$conf.int[1], hi = tt$conf.int[2])
keep("ch20.power", power * 100, 0)
keep("ch20.miss", (1 - power) * 100, 0)
keep_p("ch20.p_small", tt$p.value)
keep("ch20.est_small", tt$estimate, 1)
keep("ch20.ci_lo", tt$conf.int[1], 1)
keep("ch20.ci_hi", tt$conf.int[2], 1)
keep("ch20.ci90_lo", ci90[1], 1)
keep("ch20.ci90_hi", ci90[2], 1)

# == 誤り4：産出のデータから知覚を述べる ==

# --- チャンク: prod-perc ---
set.seed(2008)
vowel <- rep(c("a", "b"), 15 * 20)
prod <- data.frame(speaker = rep(1:20, each = 30), vowel = vowel,
                   F2 = 1500 + rep(rnorm(20, 0, 80), each = 30) +
                     ifelse(vowel == "b", 10, 0) + rnorm(600, 0, 100))
sm <- aggregate(F2 ~ speaker + vowel, data = prod, FUN = mean)
t_prod <- t.test(sm$F2[sm$vowel == "a"], sm$F2[sm$vowel == "b"],
                  paired = TRUE)
acc_l <- rbinom(24, 40, 0.70) / 40   # 聞き手24名、各40試行（偶然 0.5）
t_perc <- t.test(acc_l, mu = 0.5)
c(production_p = t_prod$p.value, perception_p = t_perc$p.value)
keep("ch20.diff_prod", -t_prod$estimate, 1)
keep_p("ch20.p_prod", t_prod$p.value)
keep("ch20.acc_perc", mean(acc_l) * 100, 0)
keep_p("ch20.p_perc", t_perc$p.value)

# == 誤り5：収束の警告と特異な当てはめを無視する ==

# --- チャンク: conv ---
v <- sim_vot(seed = 3, n_speaker = 6, n_word = 8)
msgs <- character()
note <- function(m) msgs <<- c(msgs, conditionMessage(m))
f_max <- withCallingHandlers(
  lmer(VOT ~ condition + (1 + condition | speaker) +
         (1 + condition | word), data = v),
  message = function(m) { note(m); invokeRestart("muffleMessage") },
  warning = function(w) { note(w); invokeRestart("muffleWarning") })
c(singular = isSingular(f_max), n_messages = length(msgs))
substr(msgs, 1, 50)
keep("ch20.n_msg", length(msgs), 0)

# --- チャンク: conv-fix ---
f_ok <- lmer(VOT ~ condition + (1 + condition | speaker) + (1 | word),
             data = v)
rbind(max = coef(summary(f_max))["conditionvoiceless", 1:2],
      design = coef(summary(f_ok))["conditionvoiceless", 1:2])
c(singular_max = isSingular(f_max), singular_design = isSingular(f_ok))
keep("ch20.b_max", fixef(f_max)[["conditionvoiceless"]], 1)
keep("ch20.b_ok", fixef(f_ok)[["conditionvoiceless"]], 1)
keep("ch20.se_max", coef(summary(f_max))["conditionvoiceless", 2], 2)
keep("ch20.se_ok", coef(summary(f_ok))["conditionvoiceless", 2], 2)

# == 誤り6：実行していない結果と、存在しない文献 ==

# --- チャンク: claims ---
m <- lmer(VOT ~ condition + (1 + condition | speaker) + (1 | word),
          data = sim_vot())
fe <- coef(summary(m))["conditionvoiceless", ]
claims <- c(estimate = 48.3, se = 3.1, df = 198, t = 15.6)
actual <- c(estimate = fe[["Estimate"]], se = fe[["Std. Error"]],
            df = fe[["df"]], t = fe[["t value"]])
check <- data.frame(claimed = claims, actual = round(actual, 2),
                    ok = abs(claims - actual) <= 0.05 * abs(actual))
check
keep("ch20.act_est", actual[["estimate"]], 1)
keep("ch20.cl_est", claims[["estimate"]], 1)
keep("ch20.act_df", actual[["df"]], 1)
keep("ch20.cl_df", claims[["df"]], 0)

# --- チャンク: crossref ---
crossref_check <- function(doi, author, year) {
  url <- paste0("https://api.crossref.org/works/",
                utils::URLencode(doi, reserved = TRUE))
  r <- tryCatch(httr::GET(url, httr::timeout(10)), error = \(e) NULL)
  code <- if (is.null(r)) 0 else httr::status_code(r)
  out <- data.frame(result = "照会失敗", title = NA)
  if (code == 404) out$result <- "記録なし"
  if (code == 200) {
    m <- httr::content(r, as = "parsed")$message
    same <- identical(m$author[[1]]$family, author) &&
      m$issued$`date-parts`[[1]][[1]] == year
    out$result <- if (same) "著者・年が一致" else "書誌不一致"
    out$title <- substr(m$title[[1]], 1, 24)
  }
  out
}
rbind(real = crossref_check("10.1016/j.jml.2012.11.001", "Barr", 2013),
      invented = crossref_check("10.1016/j.wocn.2021.101234",
                                "Kobayashi", 2021))

# == 検証のチェックリスト ==

# == 分析コードを頼むときの仕様書 ==

# == 分析の仕様 ==

# == 報告の書き方 ==

# == まとめ ==
keep("ch20.fp_ai2", fp[["ai"]] * 100, 0)
keep("ch20.acc_rand2", mean(res["random", ]) * 100, 0)

# == 練習問題 ==

# == 文献案内 ==

# == 参考文献 ==
