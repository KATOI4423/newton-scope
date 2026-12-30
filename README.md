# Newton Scope

任意の複素関数 $f(z)$ のニュートンフラクタルを描画し、拡大・移動しながら観察できるアプリです。デスクトップ版と、ブラウザで動く Web 版があります。

![z^3 - 1 のニュートンフラクタル](src-tauri/icons/NewtonFractal.png)

各ピクセルを初期値としてニュートン法を反復し、収束するまでの反復回数で色を付けます。

## Web 版

インストールせずに、ブラウザで使用できます: **<https://katoi4423.github.io/newton-scope/>** (WebGL2 に対応したブラウザが必要です)

`WebGL2 is not available` と表示された場合は、ブラウザのハードウェアアクセラレーションの設定を確認するか、別のブラウザで開いてください。

> [!NOTE]
> Web 版は、ブラウザの中で1つのスレッドだけで計算するので、デスクトップ版より遅くなります。
>
> - 大きい画像や、`zeta(z)` などの重い数式を深く拡大した画像では、数十秒以上かかることがあります。計算は途中で止められません。
> - Save で画像を作っている間は、描画や設定の変更も待たされます。
> - 数式によっては、デスクトップ版と一部のピクセルの色が異なります。

## 動作環境

デスクトップ版の動作環境は、次のとおりです。

| OS | 配布形式 |
|---|---|
| Windows | `.msi`, `.exe` |
| macOS (Apple シリコン) | `.dmg` |
| Linux | `.deb` |

- WebGL2 が必要です。
- **x86_64 の CPU では、FMA 命令 (FMA3) が必要です。対応していない CPU では起動できません。**
  v0.2.2 以前のバージョンは、FMA 命令がなくても動作します。

### FMA 命令に対応する CPU

| メーカー | 対応する世代の目安 |
|---|---|
| Intel | 第4世代 Core (Haswell, 2013年) 以降 |
| AMD | Piledriver (2012年) 以降。Ryzen はすべて対応 |

同じ世代でも、Pentium・Celeron・Atom などには対応していない製品があります。次の方法で確認できます。

- Linux: `grep -m1 -ow fma /proc/cpuinfo` を実行し、`fma` と表示されれば対応しています。
- Windows: [CPU-Z](https://www.cpuid.com/softwares/cpu-z.html) などで、命令セットに `FMA3` があるかを確認します。

対応していない CPU で使う場合は、`src-tauri/.cargo/config.toml` の `rustflags` の行を削除してビルドしてください。計算結果は同じですが、深く拡大したときの描画が遅くなります。

## インストール

[Releases](https://github.com/KATOI4423/newton-scope/releases) から、使用する OS のファイルをダウンロードしてください。

## 使い方

| 操作 | 動作 |
|---|---|
| ドラッグ | 表示範囲を移動する |
| マウスホイール | マウスの位置を中心に拡大・縮小する |
| f(z) | 数式を入力し、Enter または `Apply Formula` で適用する。`?` で使用できる構文を表示する |
| Image Size | 画像の1辺のピクセル数。大きいほど計算に時間がかかる |
| Max Iterations | 反復回数の上限。大きいほど境界が鮮明になる |
| Zoom Speed | マウスホイール1回あたりの拡大率。深く拡大するときは大きくする |
| Color Palette | 反復回数に割り当てる色の組を選ぶ。色バーで編集した色は `Custom` になる |
| Color Bar | 色と反復回数の対応を、画像の右側に表示するかどうか。ダブルクリックで色の追加・変更、ドラッグで移動、右クリックで削除ができる |
| Save | 画像を PNG で保存する。数式や表示範囲も一緒に保存される |
| Import | Save で保存した PNG から、数式や表示範囲を復元する |
| Reset | すべての設定を初期値に戻す |

数式の例: `z^3 - 1`, `z^5 - z + 1`, `sin(z) - z/2`, `exp(z) - z`, `gamma(z) - 1`, `beta(z, z) - 1`, `zeta(z)`

深く拡大すると、計算精度が自動で切り替わります。使用中の精度は、画像の下の Precision に表示されます。

| Precision | 有効桁数 | 拡大の限界 (512px) |
|---|---|---|
| f64 | 約16桁 | 約 10^12 倍 |
| F106 | 約32桁 | 約 10^28 倍 |
| F256 | 約77桁 | 約 10^73 倍 |
| F512 | 約154桁 | 約 10^150 倍 |

## ビルド

[Rust](https://www.rust-lang.org/ja/) 1.95.0 以降と、[Tauri の前提パッケージ](https://v2.tauri.app/ja/start/prerequisites/)が必要です。

```bash
cargo install tauri-cli --version "^2"

cd src-tauri
cargo tauri dev     # 開発用に起動する
cargo tauri build   # インストーラーを作成する
cargo test          # テストを実行する
```

FMA 命令の設定 (`src-tauri/.cargo/config.toml`) を反映させるため、`src-tauri` で実行してください。

### Web 版

[wasm-pack](https://github.com/wasm-bindgen/wasm-pack) と [Node.js](https://nodejs.org/) 24 以降が必要です。Tauri の前提パッケージは必要ありません。

```bash
rustup target add wasm32-unknown-unknown
cargo install wasm-pack --locked --version 0.15.0

node scripts/build-web.mjs          # dist-web/ に作成する
node --test scripts/test-web.mjs    # 作成した wasm をテストする
python3 -m http.server -d dist-web  # http://localhost:8000/ で確認する
```

`master` に push すると、GitHub Actions が GitHub Pages に公開します。

## ライセンス

[MIT](LICENSE-MIT) または [Apache-2.0](LICENSE-APACHE) のどちらかを選択できます。

使用している crate のライセンスは、[THIRD_PARTY_LICENSES.txt](src-tauri/THIRD_PARTY_LICENSES.txt) にまとめて、アプリに同梱しています (Web 版では[こちら](https://katoi4423.github.io/newton-scope/THIRD_PARTY_LICENSES.txt))。clone した後に一度だけ次のコマンドを実行すると、`Cargo.lock` の変更をコミットするときに、自動で作り直して同じコミットに含めます ([Node.js](https://nodejs.org/) が必要です)。リリース時にも作り直します。

```bash
cargo install cargo-about --locked --version 0.9.3 --features cli
git config core.hooksPath .githooks
```

手動で作り直す場合は、`node scripts/third-party-licenses.mjs` を実行します。

使用を認めるライセンスは `src-tauri/about.toml` で指定しています。それ以外のライセンスの crate が加わると、エラーになります。
