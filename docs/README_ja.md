# MPS-fsi-coupling（日本語）

MPS 法による 2 次元の流体–構造連成解析です。既存の 2 つの粒子法ソルバを分離型で連成します。

- 流体: [MPS-Basic](https://github.com/MPS-Basic/MPS-Basic)。サブモジュール `MPS-Basic/` はフォーク
  [KMYsqHRK/MPS-Basic](https://github.com/KMYsqHRK/MPS-Basic) の `fsi-coupling` ブランチを参照する。
- 弾性体: [MPS_elastic](https://github.com/KMYsqHRK/MPS_elastic)。サブモジュール `MPS_elastic/` は `master` を参照する。
- 連成層・`fsi` 実行ファイル・ベンチマーク: `coupled/`

![ダムブレイクとゴム板](media/dambreak_plate_zoom.gif)

*ダムブレイク × 弾性ゴム板（[ベンチマーク](../coupled/input/dambreak_plate/README.md)、Sun et al. 2019 / Liao et al. 2015）。
H = 0.2 m、l0 = 4/3 mm、板厚 4 mm に 3 粒子、強連成。流体は圧力、板は von Mises 応力（後処理）で色付け。*

## 手法の要点

- 固体粒子ごとに、流体側へ鏡像の壁粒子（ミラー）を置く。
  固体はミラーの位置と速度を更新し、流体はミラーに働く圧力の力を固体に外力として返す。
- 流体の dt をマクロステップとし、固体はサブステップで進める（弾性波の CFL 条件を満たすため）。
- **強連成（既定）**: 界面力の固定点反復に Aitken 緩和を組み合わせる。反復のたびに両エンジンの状態を t^n に戻す。
  ゴムと水のように密度比が 1 に近いと弱連成は added-mass 不安定で発散するが、強連成では安定に解ける
  （平均 3 反復/ステップ）。
- 詳細は [method.md](method.md)、既知の課題は [known_issues.md](known_issues.md) を参照。
  特に、厚み方向の粒子数が少ない薄い構造は曲げ剛性が低めに出る点に注意（3 粒子で 1.6 倍、6 粒子で 1.2 倍のたわみ）。

## ビルドと実行

```bash
git clone --recursive https://github.com/KMYsqHRK/MPS-fsi-coupling.git
cd MPS-fsi-coupling
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
./build/coupled/fsi --setting coupled/input/elastic_gate/coupled.yml --output result/elastic_gate
```

- `--output` には毎回新しいディレクトリを指定する。
- ParaView では `fluid/vtu`・`solid/vtu` の `output_..vtu` を時系列として開き、表示を Points / Point Gaussian にする。
- 動作確認環境: Windows 11、TDM-GCC 10.3、CMake 4.2、Ninja。
  Visual Studio 付属の CMake / Ninja を使う場合は、
  `.../Common7/IDE/CommonExtensions/Microsoft/CMake/{CMake/bin,Ninja}` を PATH に追加する。
- 古い MPS-Basic が Windows で出力したバイナリ VTU は ParaView で開けない。
  `python coupled/tools/fix_binary_vtu.py <vtuディレクトリ>` で修復できる。
- 動画: `solid_stress.py`（固体の von Mises 応力を後処理で計算）、`render_frames.py`（pvpython で描画。
  流体は圧力、固体は応力で色付け）、`frames_to_video.py`（MP4 / GIF 化）を順に実行する。
  手順は [coupled/input/dambreak_plate/README.md](../coupled/input/dambreak_plate/README.md) を参照。

## 例題

| ディレクトリ | 内容 |
|---|---|
| `coupled/input/elastic_gate` | 底を固定した弾性ゲートに水柱（0.10 × 0.145 m）が載る問題。強連成で 1 s（約 8 分） |
| `coupled/input/dambreak_plate` | ダムブレイク流れがゴム板に衝突する問題（Liao et al. 2015 / Sun et al. 2019）。ゲートの引き上げも再現する。ケースはスクリプトで生成する（[README](../coupled/input/dambreak_plate/README.md)） |
| `coupled/validation/elastic_cantilever` | 固体単体: 片持ち梁の曲げと棒の引張を理論値と比較する |

## 開発ルール

`main` ブランチは保護している。変更はプルリクエスト経由で入れる。
