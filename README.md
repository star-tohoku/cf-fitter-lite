# フェムトスコピー相関関数フレームワーク

フェムトスコピー相関関数 \(C(k^*)\) を計算する C++/Python フレームワークです。2 つの手法を実装しています。

- **Lednický–Lyuboshitz (LL)** — 解析式
- **Koonin–Pratt (KP)** — 数値積分（Numerov ソルバ）

主な用途は \(\phi p\)、\(\phi\alpha\) の相関関数の生成・検証・（任意で）ROOT によるフィットです。

理論の詳細・検証結果は [writeup.md](writeup.md)（英語）を参照してください。

---

## ディレクトリ構成

| ファイル | 役割 |
|----------|------|
| [FemtoModels.hpp](FemtoModels.hpp) | コアライブラリ（ヘッダのみ、ROOT 不要） |
| `debug.cpp` | 位相シフト・波動関数の動作確認（入門用） |
| `debug2.cpp` | 方形井戸ポテンシャル vs 数値解のベンチマーク |
| `validate.cpp` | LL と KP の一致確認 |
| `make_cf.cpp` | \(\phi p\) / \(\phi\alpha\) の CSV 生成 |
| `plot_cf.py` | CSV から相関関数図を描画 |
| `make_figs.py` | 散乱長・位相シフトの教育用 PDF |
| `fitCorrelation.C` | ROOT によるフィット（任意） |
| [writeup.md](writeup.md) | 理論・検証の詳細（英語） |

---

## 必要環境

### 必須（基本ワークフロー）

- `g++`（C++17 対応）
- `make`
- Python 3 + `numpy` + `matplotlib`

### 任意

- `scipy` — `make_figs.py` の Dawson 関数（なければ粗い fallback が使われます）
- ROOT 6 — `fitCorrelation.C` のみ

環境確認:

```bash
g++ --version
python3 -c "import numpy, matplotlib"
# ROOT を使う場合のみ
root-config --version
```

---

## クイックスタート

初めて触る場合は、次の 5 ステップを順に実行してください。

```bash
cd original
make              # 全 C++ をビルド
./debug           # 動作確認
./validate        # LL/KP 一致確認
./make_cf         # CSV 生成
python3 plot_cf.py   # 図の生成
```

期待される出力ファイル:

| コマンド | 生成物 |
|----------|--------|
| `./make_cf` | `cf_phip.csv`, `cf_phialpha.csv` |
| `python3 plot_cf.py` | `cf_phip.png`, `cf_phip.pdf`, `cf_phialpha.png`, `cf_phialpha.pdf` |

---

## ビルド方法

### Makefile（推奨）

| ターゲット | 生成物 | 元ファイル |
|------------|--------|------------|
| `make` / `all` | 全バイナリ | 下記 4 つ |
| `debug` | `debug` | `debug.cpp` |
| `debug2` | `debug2` | `debug2.cpp` |
| `validate` | `validate` | `validate.cpp` |
| `make_cf` | `make_cf` | `make_cf.cpp` |
| `clean` | バイナリ削除 | — |

```bash
make          # 全ターゲットをビルド
make debug    # 個別ビルドも可能
make clean    # バイナリを削除
```

共通コンパイルフラグ: `-O2 -std=c++17`

### 個別ビルド（Makefile なしでも可）

```bash
g++ -O2 -std=c++17 debug.cpp    -o debug
g++ -O2 -std=c++17 debug2.cpp   -o debug2
g++ -O2 -std=c++17 validate.cpp -o validate
g++ -O2 -std=c++17 make_cf.cpp  -o make_cf
```

---

## 各プログラムの実行方法

### `./debug` — 入門用の動作確認

```bash
./debug
```

ガウスポテンシャル（±40 MeV）で引力的・斥力的な位相シフト \(\delta_0\) と、小さい \(r\) における \(|\psi_0|\) を表示します。環境が正しく動いているか確認する第一歩です。

### `./debug2` — 方形井戸のベンチマーク

```bash
./debug2
```

方形井戸ポテンシャル（\(V_0 = -40\) MeV, 半径 1 fm）について、Numerov 解と解析解の位相シフトを比較します。抽出した \(f_0\)、\(d_0\) の精度も確認できます。

### `./validate` — LL と KP の一致確認

```bash
./validate
```

同一スピン 0 ボソン系で、LL と KP の \(C(k^*)\) を \(R = 1.2, 2.0, 3.0, 5.0\) fm で比較します。差が数 % 以内であれば正常です。

### `./make_cf` — 相関関数 CSV の生成

```bash
./make_cf
```

**\(\phi p\)**（3 シナリオ）→ `cf_phip.csv`

- HAL QCD 風（\(^4S_{3/2}\) のみ）
- bound \(^2S_{1/2}\) を追加したシナリオ
- 有効複素 \(f_0\)（LL のみ; 吸収チャンネル）

**\(\phi\alpha\)**（weak / near-unitary / bound）→ `cf_phialpha.csv`

実行時にターミナルへ \(V_0\)、\(f_0\)、\(d_0\)、結合エネルギー（該当する場合）が表示されます。

### `python3 plot_cf.py` — 相関関数の図

```bash
python3 plot_cf.py
```

**前提:** 同ディレクトリに `cf_phip.csv` と `cf_phialpha.csv` があること（先に `./make_cf` を実行）。

生成物: `cf_phip.png/pdf`, `cf_phialpha.png/pdf`（実線: LL、破線: KP）

### `python3 make_figs.py` — 教育用の図（独立実行可）

```bash
python3 make_figs.py
```

散乱長・位相シフト・相関関数の概念を説明する `wavefunctions.pdf` を生成します。他のプログラムの出力に依存しません。

### `fitCorrelation.C` — ROOT フィット（任意）

```bash
# デモデータで LL/KP フィット → cf_fit.pdf
root -l fitCorrelation.C

# 実データ（ROOT ファイル内のヒストグラム）
root -l 'fitCorrelation.C("cf.root","hCF")'
```

ROOT がインストールされている環境でのみ使用します。基本ワークフロー（ビルド → CSV → 図）には ROOT は不要です。

---

## 処理の流れ

```mermaid
flowchart TD
    H[FemtoModels.hpp]
    debug[debug / debug2]
    validate[validate]
    make_cf[make_cf]
    plot[plot_cf.py]
    figs[make_figs.py]
    fit[fitCorrelation.C]

    H --> debug
    H --> validate
    H --> make_cf
    H --> fit
    make_cf -->|"cf_phip.csv, cf_phialpha.csv"| plot
    plot --> png["cf_phip.png, cf_phialpha.png"]
    figs --> pdf1[wavefunctions.pdf]
    fit --> pdf2[cf_fit.pdf]
```

---

## 記号・単位の注意

- 長さは fm、運動量は fm⁻¹（MeV/\(c\) から \(\hbar c = 197.327\) MeV·fm で変換）
- **フェムトスコピー慣習:** \(f_0 = -a_0\)（核物理の散乱長 \(a_0\) とは符号が逆）
- 詳細な定義・検証は [writeup.md](writeup.md) §1 を参照

---

## トラブルシューティング

| 症状 | 対処 |
|------|------|
| `plot_cf.py` で `FileNotFoundError` | 先に `./make_cf` を実行して CSV を生成する |
| `g++` が C++17 非対応 | `-std=c++17` 対応のコンパイラに更新する |
| ROOT がない | 基本ワークフローは ROOT 不要。`fitCorrelation.C` のみ ROOT が必要 |
| LL と KP の差が大きい | 小さい \(R\) や bound 状態では LL の既知の限界。詳細は [writeup.md](writeup.md) §5 |

---

## さらに詳しく

- 理論・検証・制限事項 → [writeup.md](writeup.md)
- コードを拡張する場合 → `FemtoModels.hpp` の `LLModel` / `KPModel` / `RadialSolverS` から着手
