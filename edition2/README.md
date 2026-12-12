# 『音声研究のための統計解析』第2版 付属リポジトリ

音声学ライブラリ 第3巻『音声研究のための統計解析 ― Rで学ぶ統計モデリングと再現可能な研究実践』（第2版、石原健、語音出版）の、コード・データ・練習問題の解答・正誤表を置いてある。

紙面では、ここのファイルの位置を `gh:` で始まる表記で示す。`gh:` の後ろは、この `edition2/` を起点としたパスである。たとえば `gh:solutions/ch07.md` は `edition2/solutions/ch07.md` を指す。

**第1版**（『― RとColaboratoryで学ぶ実践ハンドブック』、2026年9月）のコードとノートブックは、タグ `v1.0.0` に残してある。第1版の章番号と第2版の章番号は対応しない。第1版の正誤は、下の `ERRATA.md` の「第1版」の節にまとめた。

刊行時点のファイルは [第2版の固定版 v2.0.0](https://github.com/labphonlab/phonetics-research-statistics-support/releases/tag/v2.0.0) から取得できます。

## 中身

| 場所 | 中身 |
|---|---|
| `src/chNN.R` | 章ごとのコード。本文の数値と図を作る計算が、本文に出てくる順で入っている |
| `R/setup.R`・`R/sim.R` | 共通の設定（図の様式・数値の書式）と、擬似データ・実測データを用意する関数 |
| `data/` | 実測データの控えと、そのライセンス |
| `labs/webr/` | webR の対話教材の qmd（L1。第7章の1本） |
| `labs/colab/`・`labs/local/` | Colab のノートブックと、Posit Cloud・手元の R で動くスクリプト（L2・L3） |
| `solutions/chNN.md` | 練習問題の解答の例（全22章） |
| `renv.lock`・`DESCRIPTION` | 本書の実行に使ったパッケージの版 |
| `ERRATA.md` | 正誤表（第2版・第1版） |

## 使い方

```r
# 手元の R で、本書と同じパッケージの版をそろえる
install.packages("renv")
renv::restore()
```

実習の環境は三層ある。webR（ブラウザの中で動く R）の対話教材の qmd（`labs/webr/`。[ブラウザで実行する第7章の対話教材](https://labphonlab.github.io/phonetics-library/support/statistics/webr/ch07_partial_pooling.html)）、Colab と Posit Cloud（`labs/colab/`）、手元の RStudio と renv（`labs/local/`）である。選び方は本書の序章と「本書の使い方」に書いた。

### 章ごとのコードの走らせ方

`edition2/` を作業フォルダにして、章ごとに走らせる。

```sh
Rscript src/ch02.R
```

**本書の本文は入っていない。**入っているのは、本文の数値と図を作る計算だけである。本文の数値は `keep("章.名前", 式, 桁)` という形で現れる。この関数は値を書式に整えて記録するので、本の紙面に出ている数値がどの計算から出たのかを、1つずつ追える。

本文の数値は、すべてこのコードを実行したときの値がそのまま本に埋め込まれている。手で書き写した数値は本に無い。乱数を使う箇所は `set.seed()` で種を固定してあるが、R やパッケージの版が違えば小数点以下で違う値になることがある。`renv.lock` を使えば執筆時と同じ版をそろえられる。

ベイズの章（第10〜12章）は、モデルを当てはめ直すので時間がかかる。

## データ

実測データは、R パッケージ phonTools に収録されている次の2つの控えである。どちらも BSD-2-Clause のライセンスで再配布が許されている（`data/LICENSE_phonTools.txt`）。

- `data/pb52.csv` — Peterson & Barney (1952) の米英語10母音
- `data/h95.csv` — Hillenbrand et al. (1995) の米英語12母音

CSJ や CEJC などのコーパスの音声・転記・派生値は、本にもここにも置いていない。利用には各コーパスの利用許諾が要る。「研究への応用」の課題には、手続きのコードだけを置いた。

## 誤りの指摘と問い合わせ

誤りに気づいたとき、説明が分かりにくいとき、コードが動かないときは、次のどちらからでも知らせてほしい。確かめた誤りは `ERRATA.md` に載せ、電子版は次の更新で直す。

- **Issues** — <https://github.com/labphonlab/phonetics-research-statistics-support/issues>　やり取りが公開されるので、同じところでつまずいた人の助けになる。GitHub のアカウントが要る。
- **問い合わせフォーム** — <https://forms.gle/1TBzQpmQDeLTYmTi7>　アカウントは要らない。

## ライセンス

リポジトリのライセンスは `../LICENSE`。`data/` の2つのデータは phonTools 由来で、`data/LICENSE_phonTools.txt` に従う。

### 第12章の固定版確認

固定版の確認例 `statistics-v2-p1-check` では、展開した実習フォルダで `Rscript --vanilla labs/local/ch12.R` を実行する。確認環境はmacOS・R 4.6.1。実測部は h95 の1,668行を取り込み、成人の /ɛ/ と /æ/ の186行を使う。配布時に同じ版を特定できる取得先をサポートページに記録する。Colab・Posit Cloudのクラウド環境はこの確認の対象外である。
