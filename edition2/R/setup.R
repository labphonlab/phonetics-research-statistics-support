# 第2版の共通設定。各章の qmd の先頭で source("R/setup.R") する。
# 1. パッケージ  2. 図の様式（白黒で読める）  3. 数値の台帳（本文の数値を実行結果から埋める）
# 4. 数値の書式  5. knitr の設定
# Colab・Posit Cloud・ローカルのどれでも同じ結果になるよう、乱数の種は各章で set.seed() する。

suppressPackageStartupMessages({
  library(tidyverse)
  library(jsonlite)
})
options(width = 72, dplyr.summarise.inform = FALSE, pillar.width = 72,
        tibble.print_min = 6, tibble.print_max = 8, digits = 4,
        mc.cores = 1, brms.backend = "rstan")

# ---- 2. 図 ---------------------------------------------------------------
# 本文と同じ原ノ味角ゴシックを使う（TeX Live に入っている）。無い環境では
# ヒラギノ、最後に Noto Sans JP（要ネット接続）を使う。
.book_font <- local({
  fam <- "bookfont"
  cand <- c(suppressWarnings(tryCatch(system("kpsewhich HaranoAjiGothic-Regular.otf",
                                             intern = TRUE), error = function(e) "")),
            "/System/Library/Fonts/ヒラギノ角ゴシック W3.ttc")
  cand <- cand[nzchar(cand) & file.exists(cand)]
  if (requireNamespace("showtext", quietly = TRUE)) {
    if (length(cand)) sysfonts::font_add(fam, cand[1]) else
      tryCatch(sysfonts::font_add_google("Noto Sans JP", fam), error = function(e) NULL)
    showtext::showtext_auto(); showtext::showtext_opts(dpi = 300)
  }
  fam
})

# IPA 記号（ɪ ɛ ɔ ʊ など）は和文の書体に無いので、図の中の IPA は Charis SIL（本文の欧文・IPA と同じ）で描く。
# 使い方: geom_text(..., family = BOOK_IPA_FONT)
BOOK_IPA_FONT <- local({
  fam <- "ipafont"
  f <- suppressWarnings(tryCatch(system("kpsewhich CharisSIL-Regular.ttf", intern = TRUE),
                                 error = function(e) ""))
  if (length(f) && nzchar(f[1]) && file.exists(f[1]) && requireNamespace("sysfonts", quietly = TRUE)) {
    sysfonts::font_add(fam, f[1]); fam
  } else if (requireNamespace("sysfonts", quietly = TRUE) &&
             !inherits(try(sysfonts::font_add_google("Noto Sans", fam), silent = TRUE), "try-error")) fam
  else "sans"
})

theme_book <- function(base_size = 10) {
  theme_minimal(base_size = base_size, base_family = .book_font) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = "grey88", linewidth = 0.3),
          axis.line = element_line(colour = "grey30", linewidth = 0.4),
          legend.position = "bottom", plot.title = element_blank(),
          strip.text = element_text(face = "plain"))
}
theme_set(theme_book())
# 系列は濃淡・線種・記号で区別する（KDP の紙版はモノクロ）。色は電子版で補助的に見える程度。
BOOK_GREYS  <- c("grey10", "grey55", "grey75", "grey35")
BOOK_LTY    <- c("solid", "dashed", "dotted", "dotdash")
BOOK_SHAPES <- c(16, 1, 17, 2)
scale_colour_book <- function(...) scale_colour_manual(values = BOOK_GREYS, ...)
scale_fill_book   <- function(...) scale_fill_manual(values = BOOK_GREYS, ...)

FIG_DIR <- Sys.getenv("BOOK_FIG_DIR", "figures")
save_fig <- function(p, id, w = 5.6, h = 3.4) {
  dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)
  f <- file.path(FIG_DIR, paste0(id, ".png"))
  ragg::agg_png(f, width = w, height = h, units = "in", res = 300)
  print(p); invisible(dev.off())
  invisible(f)
}

# ---- 3. 数値の台帳 ----------------------------------------------------------
# 本文に書く数値は、すべて keep() を通して出す。keep() は値を台帳に記録し、書式を
# 整えた文字列を返す。本文では `r keep("ch07.se_cond", se, 2)` のように書く。
# 章を knit し終えると、tools/knit.R が台帳を verification/values/chNN.json に書き出す。
# tools/check_values.R は、前回承認した値（verification/values_approved/）との違いを報告する。
.book_values <- new.env()
fmt <- function(x, digits = 1) {
  if (is.character(x)) return(x)
  if (length(x) != 1) stop("fmt() は長さ1の値だけを受け付ける")
  if (is.na(x)) return("NA")
  s <- if (digits == 0) format(round(x), big.mark = ",", scientific = FALSE) else
    formatC(round(x, digits), format = "f", digits = digits, big.mark = ",")
  sub("^-", "\u2212", s)   # 負号は全角のマイナス（−）で組む
}
keep <- function(name, x, digits = 1) {
  s <- fmt(x, digits)
  assign(name, list(value = if (is.numeric(x)) unname(x) else x, text = s,
                    digits = digits), envir = .book_values)
  s
}
# p 値の書式（APA に倣い、0.001 未満は不等号で書く）
fmt_p <- function(p) if (p < 0.001) "< 0.001" else paste("=", formatC(p, format = "f", digits = 3))
keep_p <- function(name, p) { s <- fmt_p(p); keep(name, s); s }
book_values_list <- function() {
  nm <- sort(ls(.book_values, all.names = TRUE))
  setNames(lapply(nm, function(n) get(n, envir = .book_values)), nm)
}

# ---- 5. knitr --------------------------------------------------------------
if (requireNamespace("knitr", quietly = TRUE)) {
  knitr::opts_chunk$set(comment = "#>", collapse = TRUE, echo = TRUE,
                        message = FALSE, warning = TRUE, fig.show = "hide",
                        R.options = list(width = 72))
}

# 警告・メッセージは1行が長いので、72 字で折り返して載せる（紙版の版面に収める）
if (requireNamespace("knitr", quietly = TRUE)) {
  .wrap_hook <- function(type) {
    old <- knitr::knit_hooks$get(type)
    function(x, options) {
      x <- paste(strwrap(x, width = 68, exdent = 2), collapse = "\n")
      old(paste0(x, "\n"), options)
    }
  }
  knitr::knit_hooks$set(warning = .wrap_hook("warning"), message = .wrap_hook("message"))
}
