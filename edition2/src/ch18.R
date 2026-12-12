# 分類・クラスタリング・予測
# 『音声研究のための統計解析 ― R で学ぶ統計モデリングと再現可能な研究実践』第2版
# 付属コード。本文（地の文）は含まない。
# 実行は作業ディレクトリを edition2/ にして: Rscript src/ch18.R

# --- チャンク: setup ---
source("R/setup.R"); source("R/sim.R")
suppressPackageStartupMessages({
  library(MASS); library(nnet); library(class); library(mclust); library(diptest)
})
select <- dplyr::select

# == 本章の問い ==

# == 「未知の話者への一般化」の定義 ==

# == 話者単位の交差検証 ==

# --- チャンク: data ---
pb <- load_pb52() |>
  group_by(speaker) |>
  mutate(across(c(f1, f2, f3), ~ (.x - mean(.x)) / sd(.x),
                .names = "{.col}_z")) |>
  ungroup()
n_spk <- nlevels(pb$speaker); chance <- 1 / nlevels(pb$vowel)
keep("ch18.n_spk", n_spk, 0)
keep("ch18.n_tok", nrow(pb), 0)
keep("ch18.chance", 100 * chance, 0)

# --- チャンク: cv-fun ---
spk_folds <- function(spk, k = 5, seed = 1) {
  set.seed(seed); u <- unique(spk)
  f <- sample(rep_len(1:k, length(u))); f[match(spk, u)]
}
fit_pred <- function(method, tr, te, feats, k_nn = 5) {
  form <- reformulate(feats, "vowel")
  if (method == "knn") {                       # スケールは訓練話者から
    sc <- scale(tr[feats])
    te_s <- scale(te[feats], attr(sc, "scaled:center"),
                  attr(sc, "scaled:scale"))
    return(class::knn(sc, te_s, tr$vowel, k = k_nn))
  }
  switch(method,
    lda = predict(MASS::lda(form, tr), te)$class,
    qda = predict(MASS::qda(form, tr), te)$class,
    multinom = predict(nnet::multinom(form, tr, trace = FALSE), te))
}

# --- チャンク: cv-run ---
cv_acc <- function(d, method, feats, reps = 10, k = 5, by = "speaker",
                   ...) {
  sapply(seq_len(reps), function(r) {
    fold <- if (by == "speaker") spk_folds(d$speaker, k, r) else {
      set.seed(r); sample(rep_len(1:k, nrow(d))) }
    mean(unlist(lapply(1:k, function(i) fit_pred(method, d[fold != i, ],
      d[fold == i, ], feats, ...) == d$vowel[fold == i])))
  })
}
f_raw <- c("f1", "f2"); f_z <- c("f1_z", "f2_z")
meths <- c("lda", "qda", "multinom")
acc <- expand.grid(method = meths, feat = c("raw", "z"),
                   stringsAsFactors = FALSE) |>
  mutate(a = map2(method, feat, ~ cv_acc(pb, .x, if (.y == "raw") f_raw
                                         else f_z)),
         mean = map_dbl(a, mean), sd = map_dbl(a, sd))
acc[, c("method", "feat", "mean", "sd")]

# --- チャンク: cv-values ---
g <- function(m, f) acc[acc$method == m & acc$feat == f, ]
keep("ch18.lda_raw", 100 * g("lda", "raw")$mean, 1)
keep("ch18.lda_z", 100 * g("lda", "z")$mean, 1)
keep("ch18.lda_z_sd", 100 * g("lda", "z")$sd, 1)
keep("ch18.qda_z", 100 * g("qda", "z")$mean, 1)
keep("ch18.mn_z", 100 * g("multinom", "z")$mean, 1)
keep("ch18.chance2", 100 * chance, 0)

# --- チャンク: calibration ---
pb2 <- filter(pb, repetition == 2)     # 学習と評価は2回目だけ
pb_cal <- pb |> group_by(speaker) |>   # 平均と SD は1回目から
  mutate(across(c(f1, f2), ~ (.x - mean(.x[repetition == 1])) /
                  sd(.x[repetition == 1]), .names = "{.col}_c")) |>
  ungroup() |> filter(repetition == 2)
cal <- c(batch = mean(cv_acc(pb2, "lda", f_z)),
         calibration = mean(cv_acc(pb_cal, "lda", c("f1_c", "f2_c"))))
keep("ch18.cal", 100 * cal[["calibration"]], 1)
keep("ch18.batch2", 100 * cal[["batch"]], 1)

# --- チャンク: confusion ---
fold <- spk_folds(pb$speaker, 5, 1)
pred <- factor(rep(NA, nrow(pb)), levels(pb$vowel))
for (i in 1:5) pred[fold == i] <- fit_pred("lda", pb[fold != i, ],
                                           pb[fold == i, ], f_z)
cm <- table(正解 = pb$vowel, 予測 = pred)
recall <- diag(cm) / rowSums(cm)
sort(round(recall, 2))[1:4]
names(which.min(recall))
keep("ch18.recall_min", 100 * min(recall), 0)
keep("ch18.recall_max", 100 * max(recall), 0)

# == 評価を甘くする3つのしかけ ==

# --- チャンク: leak-record ---
f4 <- c("f0", "f1", "f2", "f3")
cmp <- function(method, feats, ...)
  c(token = mean(cv_acc(pb, method, feats, by = "token", ...)),
    speaker = mean(cv_acc(pb, method, feats, ...)))
rec <- rbind(lda = cmp("lda", f4), knn1 = cmp("knn", f4, k_nn = 1))
rec
keep("ch18.tok_lda", 100 * rec["lda", "token"], 1)
keep("ch18.spk_lda", 100 * rec["lda", "speaker"], 1)
keep("ch18.tok_knn", 100 * rec["knn1", "token"], 1)
keep("ch18.spk_knn", 100 * rec["knn1", "speaker"], 1)
keep("ch18.tok_gap", 100 * (rec["knn1", "token"] - rec["knn1", "speaker"]), 1)

# --- チャンク: leak-select ---
set.seed(18)
n_s <- 40; m <- 5; p <- 500
y <- rbinom(n_s * m, 1, 0.5); spk <- rep(1:n_s, each = m)
X <- matrix(rnorm(n_s * m * p), ncol = p)
top10 <- function(X, y) order(abs(cor(X, y)), decreasing = TRUE)[1:10]
fold <- sample(rep_len(1:5, n_s))[spk]
run <- function(select_inside) {
  mean(sapply(1:5, function(i) {
    tr <- fold != i; sel <- top10(X[if (select_inside) tr else TRUE, ],
                                  y[if (select_inside) tr else TRUE])
    f <- lda(X[tr, sel], y[tr])
    mean(predict(f, X[!tr, sel])$class == y[!tr])
  }))
}
c(select_all = run(FALSE), select_train = run(TRUE))
keep("ch18.sel_all", 100 * run(FALSE), 1)
keep("ch18.sel_in", 100 * run(TRUE), 1)

# --- チャンク: nested ---
ks <- seq(1, 41, by = 4)
tune_k <- function(tr, feats, inner = 5) {
  fold <- spk_folds(tr$speaker, inner, 99)
  a <- sapply(ks, function(kk) mean(unlist(lapply(1:inner, function(i)
    fit_pred("knn", tr[fold != i, ], tr[fold == i, ], feats, kk) ==
      tr$vowel[fold == i]))))
  ks[which.max(a)]
}
outer <- function(d, feats, seed) {
  fold <- spk_folds(d$speaker, 5, seed)
  r <- lapply(1:5, function(i) {
    tr <- d[fold != i, ]; te <- d[fold == i, ]
    acc_k <- sapply(ks, function(kk)
      mean(fit_pred("knn", tr, te, feats, kk) == te$vowel))
    list(acc_k = acc_k, nested = acc_k[match(tune_k(tr, feats), ks)])
  })
  c(flat = max(rowMeans(sapply(r, `[[`, "acc_k"))),
    nested = mean(sapply(r, `[[`, "nested")))
}
nv <- t(sapply(1:6, function(s) outer(pb, c("f1", "f2", "f3"), s)))
colMeans(nv)
keep("ch18.flat", 100 * mean(nv[, 1]), 1)
keep("ch18.nest", 100 * mean(nv[, 2]), 1)
keep("ch18.nest_gap", 100 * (mean(nv[, 1]) - mean(nv[, 2])), 1)

# == 主成分分析と多次元尺度構成法 ==

# --- チャンク: pca ---
Z <- pb |> select(f1_z, f2_z, f3_z)
pc <- prcomp(Z)
prop <- summary(pc)$importance["Proportion of Variance", ]
vm <- pb |> group_by(vowel) |>
  summarise(across(c(f1_z, f2_z, f3_z), mean))
mds <- cmdscale(dist(vm[, -1]), k = 2)
round(prop, 3)
keep("ch18.pc1", 100 * prop[1], 0)
keep("ch18.pc12", 100 * sum(prop[1:2]), 0)

# --- チャンク: fig-mds ---
dm <- tibble(vowel = vm$vowel, d1 = mds[, 1], d2 = mds[, 2])
p <- ggplot(dm, aes(d1, d2, label = vowel)) +
  geom_point(shape = 1, size = 2.5) +
  geom_text(nudge_y = 0.08, family = .book_font, size = 3.5) +
  labs(x = "第1次元", y = "第2次元") + coord_equal()
save_fig(p, "ch18-mds", w = 3.08, h = 2.59)

# == 前処理の適否は問いで変わる ==

# --- チャンク: sex ---
h <- load_h95() |> filter(group %in% c("男性", "女性")) |>
  group_by(speaker) |>
  mutate(across(c(f0, f1, f2), ~ (.x - mean(.x)) / sd(.x),
                .names = "{.col}_z")) |> ungroup() |>
  mutate(vowel = droplevels(group))   # 目的変数を vowel にそろえる
a_sex_raw <- cv_acc(h, "lda", c("f0", "f1", "f2"))
a_sex_z <- cv_acc(h, "lda", c("f0_z", "f1_z", "f2_z"))
base <- max(table(h$group)) / nrow(h)
keep("ch18.sex_raw", 100 * mean(a_sex_raw), 1)
keep("ch18.sex_z", 100 * mean(a_sex_z), 1)
keep("ch18.sex_base", 100 * base, 1)

# == 二峰性と混合分布 ==

# --- チャンク: bimodal ---
f0_tok <- pb$f0
f0_spk <- (pb |> group_by(speaker) |>
  summarise(f0 = mean(f0)))$f0
dip_tok <- dip.test(f0_tok); dip_spk <- dip.test(f0_spk)
mc <- Mclust(f0_spk, G = 1:4, verbose = FALSE)
c(p_token = dip_tok$p.value, p_speaker = dip_spk$p.value, G = mc$G)
keep("ch18.n_tok2", length(f0_tok), 0)
keep_p("ch18.p_tok", dip_tok$p.value)
keep("ch18.n_spk2", length(f0_spk), 0)
keep("ch18.p_spk", dip_spk$p.value, 4)
keep("ch18.n_tok3", length(f0_tok), 0)
keep("ch18.mc_g", mc$G, 0)

# == よくある誤り：評価の設計を、結果を見て変える ==
keep("ch18.gap2", 100 * (rec["knn1", "token"] - rec["knn1", "speaker"]), 1)
keep("ch18.sel_all2", 100 * run(FALSE), 1)

# == 報告の書き方 ==
keep("ch18.rep_acc", 100 * g("lda", "z")$mean, 1)
keep("ch18.rep_chance", 100 * chance, 0)
keep("ch18.rep_cal", 100 * cal[["calibration"]], 1)
keep("ch18.rep_acc_en", 100 * g("lda", "z")$mean, 1)
keep("ch18.rep_chance_en", 100 * chance, 0)
keep("ch18.rep_cal_en", 100 * cal[["calibration"]], 1)

# == まとめ ==

# == 練習問題 ==

# == 文献案内 ==

# == 参考文献 ==
