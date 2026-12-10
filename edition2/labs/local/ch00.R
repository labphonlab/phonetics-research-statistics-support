# ch00 の実習（edition2/ で実行する。Quarto なら quarto render src/ch00.qmd でもよい）
source("R/setup.R"); source("R/sim.R")

# -------- 序章　実習環境とR
Sys.setenv(LANGUAGE = "en")   # エラーメッセージを英語で固定する（環境で表示が変わらないように）

# -------- 本章の問い

# -------- 実習環境は三層で使い分ける

# -------- 手元に環境を作る（L3）
# （本文では実行しない例）
# install.packages("renv")
# renv::init()       # プロジェクトに専用のライブラリを作る
# renv::snapshot()   # 使っているパッケージの版を renv.lock に記録する
# renv::restore()    # 別の機械で、renv.lock どおりの版を入れ直す
R.version.string
pk <- c("tidyverse", "lme4", "mgcv")
ver <- sapply(pk, \(p) as.character(packageVersion(p)))
ver

# -------- 付属リポジトリを手に入れる
source("R/setup.R")
source("R/sim.R")
vot <- sim_vot()
dim(vot)
head(vot, 3)

# -------- R の最小限の語彙

# -------- オブジェクトと関数
vot_ms <- c(15, 78, 22, 65)   # 4つの値を1本の並び（ベクトル）にまとめる
vot_ms
mean(vot_ms)
set.seed(1)    # 乱数の種。同じ値を再現するために固定する
round(rnorm(5, mean = 15, sd = 4), 1)

# -------- パッケージ

# -------- パイプ
round(mean(vot_ms), 1)
vot_ms |> mean() |> round(1)

# -------- データフレーム
vot |> count(condition, gender)

# -------- エラーメッセージを読む
catch <- function(expr) {
  tryCatch({ expr; invisible() },
           error = \(e) cat(class(e)[1], ":",
                            conditionMessage(e), "\n"))
}
catch(mene(vot_ms))           # 関数名の綴りの誤り
catch(mean(vot_mean))         # まだ作っていない名前
catch(library(notapackage))   # 入れていないパッケージ
x <- vot$VOTT
is.null(x)
res <- try(parse(text = "mean(c(10, 20, 30)"), silent = TRUE)
cat(conditionMessage(attr(res, "condition")))

# -------- 警告とメッセージ
as.numeric(c("12", "N/A", "30"))

# -------- この本のコードの読み方

# -------- まとめ

# -------- 練習問題
