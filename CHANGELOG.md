# 変更履歴

## 2026.12.0

### 計算結果が変わる変更

- **SCF の密度混合と DIIS**: 全エネルギーの評価に混合前の密度(P_in)を使うようにした。DIIS の既定値と内部キーをそろえ、Pulay 型の密度混合を実装した。1 反復目は DIIS から減衰法へ切り替え、rho と Fock 行列の減衰を省く。反復ごとの全エネルギーと反復回数が変わることがある。
- **grid-free 法の LYP・Becke88**: x=0 で連続になるように修正し、固有値の閾値を引き上げた。
- **ROKS**: エネルギーの計算、Roothaan の有効 Fock 行列、密度フィッティングを修正した。
- **XC フィッティング**: RKS・UKS・ROKS で使えるようにした。
- **格子の生成**: 決定的にした。並列実行で結果がぶれる問題を直した。

### 新機能

- **cuBLAS による CD 法の K 行列**(ビルドで `USE_CUBLAS=ON`、入力で `linear_algebra_package/K = cublas`): FP64 の模擬(Ozaki 法)を使える。GPU メモリの確認と上限、タイル化、P の低ランク分解にも対応した。既定のビルドでは無効。
- **力(勾配)**: UKS・ROKS の HF・LDA・GGA の力、並列版の UKS・ROKS の力、SSWeight の格子重みの微分に対応した。
- **K 行列**: `CD/update_relaxation_cutoff` を追加した。更新の緩和が止まったとき、K を作り直す。
- **ROKS・UKS の Fock 行列**: ScaLAPACK でも構築できるようにした。
- **`pdf-pop-mulliken`**: `-P`・`-S`・`-D` のオプションを追加した。

### そのほか

- 原子のラベルがない、または長さ 0 の文字列を、MessagePack から読み込んだときに `None` になる問題を修正した。
- 一部のキーワードの綴りを、コードに合わせた。別名を足した。
- 格子の生成で整数がオーバーフローする問題を直した。
- 切り詰めたコレスキー分解が、階数に達したときに止まるようにした。

## 2026.10.0

### 計算結果が変わる変更

- **UKS の GGA(BLYP・B3LYP など)**: 交差スピン項で、逆スピンの密度勾配を使うように修正した。UKS の BLYP・B3LYP の全エネルギーが変わる(閉殻の計算には影響しない)。
- **B3LYP の局所相関(VWN)**: Gaussian・libxc と同じ定義(VWN の RPA パラメータ、von Barth–Hedin の一次補間)にした。開殻の B3LYP の全エネルギーが変わる(O2 で約 3×10⁻⁴ Hartree、エネルギーが上がる方向)。閉殻の計算は変わらない。旧定義は残していない。
- **Becke88 の grid-free 法**: β スピンの微分に誤ってα スピンの量を使っていたのを修正した(UKS・ROKS の grid-free 法のみ)。

### 入力の変更

- `xc-potential` を省略すると、warning を出して `b3lyp` を使う(従来は `unknown XC functional` で異常終了した)。
- `xc_functional` が空のときに未定義動作になる問題を修正した。

### ビルドの変更

- 既定の C++ 標準を C++17 にした。GCC 14 以降でビルドできるようにした。
- `data/pdfkwd.mpac` をビルド時に `data/pdfkwd.yaml` から生成するようにした。**ビルドに `ProteinDF_bridge` の `yml2mpac` が必要になった**(PATH に置くか、CMake の `-DYML2MPAC_EXECUTABLE=` で指定する)。

### そのほか

- 行列ファイルの読み込みに失敗したときや、ScaLAPACK の行列操作でエラーが起きたときは、異常終了せずに `std::runtime_error` を投げるようにした。
- LAPACK 版の対称行列が、必要な約 2 倍のメモリを確保していた問題を修正した(N=10000 で約 780 MB → 約 400 MB)。
- 開発用ツールを追加した(`devtool/`: 差分の検査、回帰テスト、PySCF との比較など。使い方は `CONTRIBUTING.md`)。
