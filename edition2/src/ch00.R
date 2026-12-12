# 序章　実習環境とR
# 『音声研究のための統計解析 ― R で学ぶ統計モデリングと再現可能な研究実践』第2版
# 付属コード。本文（地の文）は含まない。
# 実行は作業ディレクトリを edition2/ にして: Rscript src/ch00.R

# --- チャンク: setup ---
source("R/setup.R"); source("R/sim.R")
Sys.setenv(LANGUAGE = "en")   # エラーメッセージを英語で固定する（環境で表示が変わらないように）

# == 本章の問い ==
keep("ch00.first_row", nrow(sim_vot()), 0)
keep("ch00.first_col", ncol(sim_vot()), 0)

# == 実習環境は三層で使い分ける ==

# == 手元に環境を作る（L3） ==

# --- チャンク: renv（本文では実行しない例） ---
# install.packages("renv")
# renv::init()       # プロジェクトに専用のライブラリを作る
# renv::snapshot()   # 使っているパッケージの版を renv.lock に記録する
# renv::restore()    # 別の機械で、renv.lock どおりの版を入れ直す

# --- チャンク: versions ---
R.version.string
pk <- c("tidyverse", "lme4", "mgcv")
ver <- sapply(pk, \(p) as.character(packageVersion(p)))
ver
keep("ch00.rver", sub("R version ([0-9.]+).*", "\\1", R.version.string))
keep("ch00.lme4ver", ver[["lme4"]])

# == 付属リポジトリを手に入れる ==

# --- チャンク: first-run ---
source("R/setup.R")
source("R/sim.R")
vot <- sim_vot()
dim(vot)
head(vot, 3)
keep("ch00.n_row", nrow(vot), 0)
keep("ch00.n_col", ncol(vot), 0)

# == R の最小限の語彙 ==

# == オブジェクトと関数 ==

# --- チャンク: objects ---
vot_ms <- c(15, 78, 22, 65)   # 4つの値を1本の並び（ベクトル）にまとめる
vot_ms
mean(vot_ms)

# --- チャンク: args ---
set.seed(1)    # 乱数の種。同じ値を再現するために固定する
round(rnorm(5, mean = 15, sd = 4), 1)

# == パッケージ ==

# == パイプ ==

# --- チャンク: pipe ---
round(mean(vot_ms), 1)
vot_ms |> mean() |> round(1)

# == データフレーム ==

# --- チャンク: df ---
vot |> count(condition, gender)
keep("ch00.n_cell", nrow(vot) / 4, 0)

# == エラーメッセージを読む ==

# --- チャンク: errors ---
catch <- function(expr) {
  tryCatch({ expr; invisible() },
           error = \(e) cat(class(e)[1], ":",
                            conditionMessage(e), "\n"))
}
catch(mene(vot_ms))           # 関数名の綴りの誤り
catch(mean(vot_mean))         # まだ作っていない名前
catch(library(notapackage))   # 入れていないパッケージ

# --- チャンク: null ---
x <- vot$VOTT
is.null(x)

# --- チャンク: parse ---
res <- try(parse(text = "mean(c(10, 20, 30)"), silent = TRUE)
cat(conditionMessage(attr(res, "condition")))

# == 警告とメッセージ ==

# --- チャンク: warn ---
as.numeric(c("12", "N/A", "30"))

# == この本のコードの読み方 ==

# == まとめ ==

# == 練習問題 ==

# == 文献案内 ==

# == 参考文献 ==
