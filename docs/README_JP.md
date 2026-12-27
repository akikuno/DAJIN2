[![License](https://img.shields.io/badge/License-MIT-9cf.svg)](https://choosealicense.com/licenses/mit/)
[![Test](https://img.shields.io/github/actions/workflow/status/akikuno/dajin2/pytest.yml?branch=main&label=Test&color=brightgreen)](https://github.com/akikuno/dajin2/actions)
[![Python](https://img.shields.io/pypi/pyversions/DAJIN2.svg?label=Python&color=blue)](https://pypi.org/project/DAJIN2/)
[![PyPI](https://img.shields.io/pypi/v/DAJIN2.svg?label=PyPI&color=orange)](https://pypi.org/project/DAJIN2/)
[![Bioconda](https://img.shields.io/conda/v/bioconda/dajin2?label=Bioconda&color=orange)](https://anaconda.org/bioconda/dajin2)
[![DOI](https://zenodo.org/badge/387721337.svg)](https://zenodo.org/badge/latestdoi/387721337)
[![Paper](https://img.shields.io/badge/Plos%20Biol-10.1371/journal.pbio.3001507-lightgreen)](https://journals.plos.org/plosbiology/article?id=10.1371/journal.pbio.3001507)
[![お問い合わせ](https://img.shields.io/badge/お問い合わせ-923DE2)](https://forms.gle/r4YRs1th7NGHfDcS9)


<p align="center">
<img src="https://user-images.githubusercontent.com/15861316/261833016-7f356960-88cf-4574-87e2-36162b174340.png" width="90%">
</p>

DAJIN2は、ターゲットシーケンシングを用いた、ゲノム編集サンプルの遺伝型解析ツールです。

**DAJIN2**の名称は日本語の「一網**打尽**」に由来します。  
「意図した変異も意図しない変異も、一度に網羅的に検出する」という設計思想を表しています。  

---

# 🌟 特徴

+ **網羅的な変異検出**  
  ターゲット領域の解析を通じて、点変異から構造多型まで、あらゆるゲノム編集イベントを検出可能です。  
  特に、**想定外の変異**や、**欠失領域における挿入**など、複合的な変異の検出に優れています。

+ **高感度なアレル分類**  
  モザイクアレルの分類に対応しており、約1%のマイナーアレルも検出可能です。

+ **直感的な可視化**  
  ゲノム編集の結果を視覚的に表示し、変異の迅速かつ容易な識別を支援します。

+ **多サンプル対応**  
  複数サンプルの一括処理に対応しており、大規模な実験や比較研究を効率的に実施できます。

+ **簡単なインストールと操作**  
  特別な計算機環境を必要とせず、一般的なノートパソコンでも動作します。  
  BiocondaやPyPIから簡単に導入でき、コマンドラインから直感的に利用可能です。  

---

# 🛠 インストール

## システム要件

### ハードウェア

- **一般的なノートパソコンで動作可能**
- メモリ推奨：16GB以上

>[!NOTE]
> 前身の[DAJIN](https://github.com/akikuno/DAJIN)は深層学習を使用していたため、GPU付きのPCが必要でした。  
> 一方、**DAJIN2では深層学習を用いておらず、GPUは不要**です。  
> そのため、一般的なノートパソコンでも問題なく動作します。

>[!NOTE]
> macOS (Apple Sillicon)および Linux (x86_64)での実行を確認しています。  

### ソフトウェア

- Python 3.11-3.13
- Unix環境（Linux、macOS、WSL2など）

>[!IMPORTANT]
> **Windowsユーザーの方へ**  
> DAJIN2はLinux環境での実行を前提としています。  
> Windowsをご利用の場合は、[WSL2（Windows Subsystem for Linux 2）](https://learn.microsoft.com/ja-jp/windows/wsl/install)を使用してください。

## [Bioconda](https://anaconda.org/bioconda/DAJIN2)（推奨）

Biocondaをご利用いただくには、conda環境のセットアップが必要です。  
そのため、[Miniforge](https://github.com/conda-forge/miniforge)のインストールを推奨します。  


```bash
conda create -y -n env-dajin2 -c conda-forge -c bioconda DAJIN2
conda activate env-dajin2
```

## [PyPI](https://pypi.org/project/DAJIN2/)

```bash
pip install DAJIN2
```

> [!IMPORTANT]
> **DAJIN2は活発に開発・改良が進められています。**  
> 最新機能をご利用いただくために、ご使用中のバージョンが最新版であることをご確認ください。  
>
> **1. ご利用バージョンの確認**
> ```bash
> DAJIN2 --version
> ```
>
> **2. 最新バージョンの確認**  
> https://github.com/akikuno/DAJIN2/releases/latest
> 
> **3. DAJIN2の再インストール (1と2が異なった場合) **
> ```bash
> conda deactivate
> conda remove -y -n env-dajin2 --all
> conda create -y -n env-dajin2 -c conda-forge -c bioconda DAJIN2
> conda activate env-dajin2
> ```
> または
> ```bash
> pip install -U DAJIN2
> ```


> [!CAUTION]
> インストールに問題が発生した場合は、[トラブルシューティングガイド](https://github.com/akikuno/DAJIN2/blob/main/docs/TROUBLESHOOTING.md)をご覧ください。

---

# 💻 使用方法

## 必要なファイル

### 1. サンプルおよびコントロールファイル

DAJIN2では、ゲノム編集特異的な変異を検出するために、**ゲノム編集を受けていないコントロールサンプル**が必要です。  
ゲノム編集サンプルとコントロールのFASTQ/FASTA（gzip圧縮・非圧縮どちらも対応可能）、またはBAMファイルを含むディレクトリを指定します。

#### [Dorado](https://github.com/nanoporetech/dorado)によるベースコール

* Doradoによるベースコール（[`dorado basecaller`および`dorado demux`](https://software-docs.nanoporetech.com/dorado/latest/barcoding/barcoding/)）では、BAMファイルが出力されます：

```text
bam_pass
├── barcode01
│   └── EXP-PBC096_barcode01.bam
├── barcode02
│   └── EXP-PBC096_barcode02.bam
├── ...
└── unclassified
│   └── EXP-PBC096_unclassified.bam
```

> [!IMPORTANT]
> 各BAMファイルを別々のディレクトリに格納してください。  
> ディレクトリ名は任意です。  


> [!TIP]
> Doradoによるベースコールでのマルチプレックスの使用方法については、[DORADO_HANDLING_JP.md](./DORADO_HANDLING_JP.md)をご覧ください。


* [`dorado correct`](https://software-docs.nanoporetech.com/dorado/latest/assembly/correct/)によるシークエンスエラー補正後に出力されるFASTAファイルも上記と同じく、別々のディレクトリに格納してください。

```text
dorado_correct
├── barcode01
│   └── EXP-PBC096_barcode01.fasta
└── barcode02
    └── EXP-PBC096_barcode02.fasta
```

> [!NOTE]
> `dorado correct`による補正では、ゲノム編集で生じうるマイナーな編集結果がマスクされる可能性があります。  
> そのため、`dorado correct`が必須の場合を除き、`dorado basecaller`および`dorado demux`で出力されたBAMファイルの使用を推奨します。  


#### [Guppy](https://community.nanoporetech.com/docs/prepare/library_prep_protocols/Guppy-protocol/v/gpb_2003_v1_revax_14dec2018/guppy-software-overview)によるベースコール

Guppyによるベースコール後は、以下のようなファイル構成で出力されます：

```text
fastq_pass
├── barcode01
│   ├── fastq_runid_b347657c88dced2d15bf90ee6a1112a3ae91c1af_0_0.fastq.gz
│   ├── fastq_runid_b347657c88dced2d15bf90ee6a1112a3ae91c1af_10_0.fastq.gz
│   └── fastq_runid_b347657c88dced2d15bf90ee6a1112a3ae91c1af_11_0.fastq.gz
└── barcode02
    ├── fastq_runid_b347657c88dced2d15bf90ee6a1112a3ae91c1af_0_0.fastq.gz
    ├── fastq_runid_b347657c88dced2d15bf90ee6a1112a3ae91c1af_10_0.fastq.gz
    └── fastq_runid_b347657c88dced2d15bf90ee6a1112a3ae91c1af_11_0.fastq.gz
```

>[!CAUTION]
> DAJIN2はGuppyによる配列をサポートしていますが、Guppyはすでに開発が終了しています。  
> そのため、今後のベースコールにはDoradoのご利用をお願いします。  

### 2. 想定アレル配列のFASTAファイル

FASTAファイルには、ゲノム編集によって想定されるアレルを記述します。

> [!IMPORTANT]
> コントロールアレルの指定：`>control`というヘッダー名とその配列は必須です。  

事前に想定されるアレルがある場合（例：ノックインやノックアウト）、それらのシーケンスもFASTAファイルに記載してください。これらの想定アレルの名称は任意に設定できます。

以下は、FASTAファイルの一例です：

```text
>control
ACGTACGTACGTACGT
>knock-in
ACGTACGTCCCCACGTACGT
>knock-out
ACGTACGT
```

ここで、`>control`はコントロールアレルの配列を表しており、必須です。  
`>knock-in`と`>knock-out`はそれぞれノックインとノックアウトの想定アレル配列です。  

> [!IMPORTANT]
> **FASTA配列の両端は、アンプリコン配列の両端と一致させてください。**  
> アンプリコンより長い、または短い場合、その差分がIndelとして判定される可能性があります。  



### BEDファイルを用いたゲノム座標の指定

>[!NOTE]
> BEDファイルの指定はオプションです。

参照ゲノムがUCSC提供のものではない場合、あるいはDAJIN2が依存する外部サーバー（UCSC Genome BrowserおよびGGGenome）が停止している場合は、`-b/--bed`オプションでBEDファイルを指定することで、オフラインで動作させられます。  

> [!TIP]  
> UCSC Genome BrowserやGGGenomeは、サーバーにアクセスできない場合があります。  
> そのため、原則として`--genome`ではなく`-b/--bed`の使用を推奨します。  


`-b/--bed`オプションを使用する際の注意点は以下の通りです：

**必ずBED6形式**を使用してください：

```
chr1    1000000    1001000    mm39    195154279    +
```

**各列の説明：**
- 1列目：染色体名（例：chr1、chr2）
- 2列目：開始位置（0インデックス）
- 3列目：終了位置（0インデックス）
- 4列目：名前（**ゲノムID**）
- 5列目：スコア（**染色体サイズを指定**）
- 6列目：鎖（`+` または `-`、**FASTAアレル配列の向きと一致させる必要あり**）

> [!NOTE]  
> 5列目のスコアには、1列目で指定した染色体のサイズを入力してください。  
> BED形式本来のスコアの上限は1000ですが、本ツールでは**染色体サイズを記載して問題ありません**。  

> [!NOTE]
> 染色体サイズは以下のURLから取得できます：  
> `https://hgdownload.soe.ucsc.edu/goldenPath/[genome]/bigZips/[genome].chrom.sizes`  
> （例：https://hgdownload.soe.ucsc.edu/goldenPath/mm39/bigZips/mm39.chrom.sizes）

> [!IMPORTANT]  
> BEDファイルの6列目（鎖：`+`または`-`）は、**参照ゲノム配列に対するFASTAアレル配列の鎖の向きに合わせてください**。  
> - 参照配列が「ACCG」、FASTA配列が「ACCG」 → **フォワード鎖（5'→3'）**：`+`  
> - 参照配列が「ACCG」、FASTA配列が「CGGT」 → **リバース鎖（3'→5'）**：`-`

>[!TIP]
> 詳細なBEDファイルの使用方法については、[BED_COORDINATE_USAGE.md](./BED_COORDINATE_USAGE_JP.md)をご覧ください。

## 単一サンプル解析

DAJIN2では、単一サンプル（1サンプル対1コントロール）の解析が可能です。  
解析コマンドは以下の通りです。

```bash
DAJIN2 <-c|--control> <-s|--sample> <-a|--allele> <-n|--name> \
  [-g|--genome] [-b|--bed] [-t|--threads] [--no-filter] [-h|--help] [-v|--version]

Options:
  -c, --control            Specify the path to the directory containing a control FASTQ/FASTA/BAM file.
  -s, --sample             Specify the path to the directory containing a sample FASTQ/FASTA/BAM file.
  -a, --allele             Specify the path to the FASTA file.
  -n, --name (Optional)    Set the output directory name inside `DAJIN_Results`. An existing directory of the same name is replaced. Default: 'Results'.
  -b, --bed (Optional)     Specify the path to BED6 file containing genomic coordinates. Default: '' (empty string).
  -g, --genome (Optional)  Specify the reference UCSC genome ID (e.g., hg38, mm39). Default: '' (empty string).
  -t, --threads (Optional) Set the number of threads. Default: 1.
  --no-filter (Optional)   Disable minor allele filtering (keep alleles below 0.5%). Default: False.
  -h, --help               Display this help message and exit.
  -v, --version            Display the version number and exit.
```

### 実行例

```bash
# Download the example dataset
curl -LJO https://github.com/akikuno/DAJIN2/raw/main/examples/example_single.tar.gz
tar -xf example_single.tar.gz

# Run DAJIN2
DAJIN2 \
    --control example_single/control \
    --sample example_single/sample \
    --allele example_single/stx2_deletion.fa \
    --name stx2_deletion \
    --bed example_single/stx2_deletion.bed \
    --threads 4
```



### `--no-filter`による希少変異の検出

DAJIN2は標準設定では、ノイズの軽減と精度向上のため、0.5%未満（100,000リードにダウンサンプリングした場合は500リード未満）のアレルを除外しています。  
しかし、希少変異や体細胞モザイクなど、非常に低頻度でマイナーアレルが存在する可能性がある場合は、`--no-filter`オプションを使用してこのフィルタリングを無効化できます。  

このオプションでは、ノックイン候補位置がない場合に、対照配列に割り当てられたリードから複数のアレルを識別する処理も行います。通常のクラスタリングに進む前に、繰り返し観測された配列、短い挿入、複数の置換の組み合わせを調べます。両方向のリードによる支持と対照の誤読を確認し、根拠が十分でない場合は通常のクラスタリングを使います。

20種類または30種類のアレルを含む合成試料24件で、延べ600種類の正解配列をすべて検出しました。各試料は2万リード、対照は1,000リードで、各塩基に独立に1%の確率で置換誤読を加えました。アレルの違いは5か所の置換の組み合わせ、または同じ位置に挿入した4塩基の配列です。混合比は均等、または少数アレルが各100本の条件で調べました。入力が100本のアレルでも報告本数は91～175本でした。別の試験で少数アレルを各10本に減らすと、検出できたのは置換で57種類中16種類、挿入で57種類中17種類でした。検出感度と推定本数の精度は誤読の傾向や周辺配列によって変わります。

24試料で使用した参照配列は3種類です。挿入・欠失の誤読や、特定の位置に偏る誤読は加えていません。アレルに割り当てた479,443本のうち8,182本（1.7%）は別のアレルに由来するリードでした。この多数アレル分類の実試料での性能は未検証です。

少数アレル各10本の条件で検出できた置換16種類は、3試料のうち1試料に集中していました。挿入では3試料中2試料で、正解にない群が1つずつ報告されました。また、検出できた少数挿入アレル17群のうち9群では、リードの過半数が別のアレルに由来していました。少数アレルの本数を解釈する際は個々のリードも確認してください。

**`--no-filter`を使用する場面：**
- 希少体細胞変異の検出（<0.5%の頻度）
- 低レベルモザイクが疑われるサンプルの解析
- 多種類のアレルが混在する可能性がある試料の探索

**使用方法：**
```bash
DAJIN2 \
    --control example_single/control \
    --sample example_single/sample \
    --allele example_single/stx2_deletion.fa \
    --name stx2_deletion \
    --bed example_single/stx2_deletion.bed \
    --threads 4 \
    --no-filter
```

> [!CAUTION]
> `--no-filter`の使用は、結果にノイズや偽陽性を増加させる可能性があります。希少アレルについては、追加の実験手法による検証を推奨します。


## 複数サンプルの一括処理

`batch`サブコマンドを利用することで、複数サンプルの同時処理が可能です。  
サンプル情報をまとめたCSVファイルまたはExcelファイルが必要です。  


**必須列：** `sample`, `control`, `allele`, `name`  
**オプション列：** `genome`, `bed`（または`genome_coordinate`）


**BEDファイルを使用したCSVの例：**
```csv
sample,control,allele,name,bed
/path/to/sample1,/path/to/control1,/path/to/allele1.fa,experiment1,/path/to/coords1.bed
/path/to/sample2,/path/to/control2,/path/to/allele2.fa,experiment2,/path/to/coords2.bed
```

> [!NOTE]
> 列順は任意です。  

> [!NOTE]
> サンプル情報のまとめ方は、[こちら](https://docs.google.com/presentation/d/e/2PACX-1vQMpqzwI9gtGnmMvqh9UFNxmpKDxcnUg74_TgLmd0FbBrrGQTa7CAQZvFlGDC2vxw/embed?start=false&loop=false&delayms=3000)をご参照ください。  

> [!TIP]
> **比較したいサンプル群には、`name`列に同じ名前を使用することを推奨します。**  
> `name`列が同じの名前のサンプル群はひとつのグループとして扱われ、出力をひとつにまとめられます。  
> こちらが一例です 👉 [batch.csv](https://github.com/akikuno/DAJIN2/blob/main/examples/example_batch/batch.csv)

```bash
DAJIN2 batch <-f|--file> [-t|--threads] [--no-filter] [-h]

Options:
  -f, --file                Specify the path to the CSV or Excel file.
  -t, --threads (Optional)  Set the number of threads. Default: 1.
  --no-filter (Optional)    Disable minor allele filtering (keep alleles below 0.5%). Default: False.
  -h, --help                Display this help message and exit.
```

### 実行例

```bash
# Download the example dataset
curl -LJO https://github.com/akikuno/DAJIN2/raw/main/examples/example_batch.tar.gz
tar -xf example_batch.tar.gz

# Run DAJIN2 batch
DAJIN2 batch --file example_batch/batch.csv --threads 4
```

## GUI（Graphical User Interface）モード

DAJIN2は、以下のコマンドでWebアプリを起動することができます：

```bash
DAJIN2 gui
```

実行すると、既定のWebブラウザが開き、`http://localhost:{PORT}/`に以下のようなGUIが表示されます。

<img src="https://raw.githubusercontent.com/akikuno/DAJIN2/refs/heads/main/image/dajin2-gui.png" width="75%">

> [!NOTE]
> ブラウザが自動的に起動しない場合は、お使いのブラウザで`http://localhost:{PORT}/`に手動でアクセスしてください。
>
> GUIは、`DAJIN2 gui`を実行しているコンピュータからのみ開けます。リモートのコンピュータで使う場合は、SSHでポートを転送し（例：`ssh -L {PORT}:localhost:{PORT} user@remote`）、同じURLを開いてください。GUIには認証がないため、同じコンピュータの他のユーザーも開くことができます。


### GUIによる単一サンプル解析

1. **プロジェクトの設定**  
   - **プロジェクト名**：任意の解析名を入力  
   - **ディレクトリアップロード**：サンプルまたはコントロールのFASTQ/FASTA/BAMファイルが含まれるディレクトリを選択  
   - **アレルFASTA**：想定アレル配列を含むFASTAファイルをアップロード  
   - **BEDファイル（任意）**：ゲノム座標を指定するBED6形式ファイルをアップロード
   - **参照ゲノム（任意）**：UCSCゲノムID（例：`hg38`、`mm39`）を指定  

2. **パラメータの設定**  
   - **スレッド数**：使用するCPUスレッド数を指定  
   - **フィルタ無効化**：0.5%未満の希少変異も検出する場合に有効化

3. **解析の実行**  
   「Start Analysis」をクリックすると、リアルタイムで進捗状況が表示されます。

4. **結果の確認**  
   解析完了後、出力フォルダのパスが表示され、結果ファイルにアクセスできます。


### GUIによるバッチ処理

1. **バッチファイルの準備**  
   `sample`、`control`、`allele`、`name` の列を含むCSVまたはExcelファイルを作成します。

2. **バッチファイルのアップロード**  
   「バッチ処理」タブから、作成した設定ファイルをアップロードします。

3. **パラメータの設定**  
   - **スレッド数**：使用するCPUスレッド数を指定  
   - **フィルタ無効化**：0.5%未満の希少変異も検出する場合に有効化

4. **解析の実行**  
   「Start Analysis」をクリックすると、リアルタイムで進捗状況が表示されます。

5. **結果の確認**  
   解析完了後、出力フォルダのパスが表示され、結果ファイルにアクセスできます。

---

# 📈 出力結果

コマンドを実行したディレクトリに`DAJIN_Results/{NAME}`が作られます。処理が完了すると、結果を保存したディレクトリの絶対パスが表示されます。
この`DAJIN_Results/{NAME}`ディレクトリには、以下のファイルが含まれます：  

```text
DAJIN_Results/tyr-substitution
├── BAM
│   ├── control
│   ├── tyr_c230gt_01
│   ├── tyr_c230gt_10
│   └── tyr_c230gt_50
├── DAJIN2_log_20260127_140954_076887.txt
├── FASTA
│   ├── tyr_c230gt_01
│   ├── tyr_c230gt_10
│   └── tyr_c230gt_50
├── HTML
│   ├── tyr_c230gt_01
│   ├── tyr_c230gt_10
│   └── tyr_c230gt_50
├── MUTATION_INFO
│   ├── tyr_c230gt_01.csv
│   ├── tyr_c230gt_10.csv
│   └── tyr_c230gt_50.csv
├── VCF
│   ├── tyr_c230gt_01
│   ├── tyr_c230gt_10
│   └── tyr_c230gt_50
├── launch_report_mac.command
├── launch_report_windows.bat
└── read_summary.xlsx
```

## 1. launch_report_windows.bat / launch_report_mac.command

Windowsの場合は`launch_report_windows.bat`、macOSの場合は`launch_report_mac.command`をダブルクリックすると、  
ブラウザが起動し、レポートが表示されます。

<img src="https://raw.githubusercontent.com/akikuno/logos/refs/heads/main/DAJIN2/DAJIN2-report.jpg" width="100%" />

デモ動画：  

https://github.com/user-attachments/assets/e2de7b56-94c8-4361-a9d3-54c30d53720c

>[!TIP]
> **積み上げ棒グラフにて興味のあるアレルをクリックすると、配列にどのような変異が生じているのかの詳細を閲覧できます（上図右・動画）。**

図中の**Allele type**はアレルの種類を、**Percent of reads**は該当するリードのアレル割合を示しています。  

**Allele type**の種類は以下の通りです：  
- **{アレル名}**：ユーザーがFASTAにより定義したアレルに完全一致するアレル
- **{アレル名} with indels**：ユーザーがFASTAにより定義したアレルに類似しているが、数塩基の置換、欠失、挿入、逆位を含むアレル
- **unassigned insertion/deletion/inversion**：ユーザーが定義していない10塩基以上の欠失、挿入、逆位を含むアレル



> [!WARNING]  
> PCRアンプリコンを用いたターゲットシーケンシングでは、増幅バイアスのため**Percent of reads**がサンプルに存在するアレルの割合と一致しないことがあります。  
> とくに大型欠失が存在する場合、欠失アレルが顕著に増幅されることから、実際のアレル割合を反映しない可能性が高まります。  

## 2. read_summary.xlsx

read_summary.xlsxには、各アレルのリード数と存在割合が記載されています。  
複数のアレルに同じ程度に一致し、どのアレルか決められないリード（アレル間で異なる位置まで届いていないリードなど）は、**Percent of reads**の計算から除かれます。その本数と、分類の対象となった全リードに対する割合は、サンプルごとに**Number of undetermined reads**と**Percent of undetermined reads**に記載されます。**Alleles of undetermined reads**には、どのアレルに一致したかをアレルの組ごとの本数で示します（例：`control / flox: 6`）。この本数が多い場合は、そのアレルの割合が実際より低く見積もられている可能性があります。  
この除外は、クラスタリング前に参照アレルへの帰属を決める段階で行います。その後、`--no-filter`で挿入や置換のパターンから群を分ける際には、複数の群までの距離が等しいリードも1群に割り当てられることがあります。

レポートの積み上げ棒グラフは、`read_summary.xlsx`を可視化したものです。
論文用の図を作成する際などの資料としてご利用ください。  


次の列は、アレル（とくに割合の低いアレル）が実際にサンプルに存在するかを判断する目安です。ファイル名とグラフには、この情報は表示されません。数%以下のアレルは、`intact`と報告されていても、これらの列を確認してください。  

- **Percent of full-length reads**：アレルの両端から50塩基以内まで届いているリードの割合です。PCRアンプリコンで、ほかのアレルより大幅に低い場合は、途中で切れたリードに由来するアレルの可能性があります。PCRで増幅していないサンプルでは参考になりません。  
- **Percent of reads with other large mutations**：そのアレルにはない50塩基以上の欠失、挿入、逆位をもつリードの割合です。コントロールのサンプルより大幅に高い場合は、1つずつは少なすぎてアレルとして報告されない多様な変異が、`intact`と報告されたアレルも含めて、混ざっている可能性があります。欠失アレルでこの割合が高い場合は、似た欠失の集まりであり、報告された配列は一部のリードだけを表しています。  
- **Percent of sample reads with the same mutation**、**Percent of control reads with the same mutation**：その位置で、変異、元の配列、またはほかの報告されたアレルの配列をもつリードのうち、アレルと同じ変異をもつリードの割合です。サンプルのすべてのアレルのリードを対象とします。この値は、変異の周辺の短い配列と、各リードのその位置にアライメントされた塩基との完全一致に基づく推定値です。短い配列の中にシーケンスエラーをもつリードは、分子にも分母にも含めません。アレルに複数の変異がある場合は、リード数が同じか多いアレルと共通の変異を除き、コントロールで最も多く見られる変異の値を示します。除いた変異から10塩基以内にある変異については、その変異だけをもつコントロールのリードを数えます。すべての変異がそのようなアレルと共通の場合は、共通の変異の値を示すため、アレルが存在するかを判断する目安にはなりません。ただし、共通の大型挿入の内部にほかの変異がある場合は、サンプルの列に内部の変異の値を示します。コントロールは挿入配列をもたないため、コントロールの列は空欄になります。コントロールアレルと同じ配列で、よりリード数の多い変異アレルがある場合は、サンプルの列に、多いアレルの変異の位置で元の配列をもつリードの割合を示し、コントロールの列は空欄にします。それ以外のコントロールアレルと同じ配列のアレル、その位置で判定できるコントロールのリードがないアレル、変異に固有の短い配列が得られないアレル（縦列重複、ホモポリマーの短縮など）では空欄になります。  
  コントロールの割合がサンプルの割合に近い場合（9%と3%など）は、ホモポリマーの挿入・欠失のように、その位置で生じやすいシーケンスエラーの可能性があります。サンプルの割合が**Percent of reads**より大幅に低い場合（0%など）は、報告された配列が、異なる配列の混ざったものである可能性があります。すべてのリードがその位置に別のエラーや未読の塩基をもつなど、判定できるリードがない場合も、サンプルの列は0%になります。アレルに複数の変異がある場合、この値が示すのはそのうちの1つだけで、ほかの変異もエラーであることを意味しません（例：実際の大型欠失に、ホモポリマーのエラーが加わったアレル）。シーケンスの実施回が異なるなど、サンプルのリードがコントロールよりエラーを多く含む場合は、エラーでもサンプルの割合がコントロールより大幅に高くなることがあります。このような場合、数%以下のアレルは慎重に判断してください。リード数が多いと、サンプルとコントロールのエラー率のわずかな違いでも有意になるため、P値は示していません。  
- **Possible sequencing errors of**：配列の違いが1〜2塩基で、リード数が10倍以上ある変異アレルです。多いアレルのリードに生じたシーケンスエラーが、別のアレルとして報告されている可能性があります。実際の変異どうしが似ている場合もあるため、BAMファイルで確認してください。コントロールアレルと同じ配列のアレルでは、多いアレルとコントロールの違いが1塩基で、リードの本数が、元の塩基に戻るエラーの平均の割合（コントロールで測定）の2倍で説明できる場合と、元の配列をもつリードが1本もない場合だけ表示します。元の配列の有無は、変異の周辺の短い配列で判定します。そのため後者は、`control intact`と報告されていても、変異の位置に異なるエラーをもつリードが混ざったものである可能性があります。この場合に表示されるアレルが、リードの由来とは限りません。実際に存在するコントロールアレルでも、割合が約1%以下のときや、少数のリードのすべてに変異の近くのエラーがあるときは、表示されることがあります。  
- **Consensus warning** は、近くの変異の組み合わせを支持するリードがない場合、挿入に未読塩基が残る場合、異なる挿入パターンが同じ群に残る場合などに表示します。エラー補正後の最大1,000本で候補が複数ある位置を調べ、隣り合う対象位置の間隔が30塩基以内なら同じ群にまとめます。少数の候補が20%未満でも警告の対象です。代表配列の選び直しには、2本以上で観測され、原則として各位置で20%以上の支持がある組み合わせを使います。対象位置を合わせて80%以上のリードが1か所の挿入を支持する場合は、挿入長ごとに本数を合計し、最多の長さ（同数を含む）で2本以上に共通する組み合わせを候補にします。どの長さも80%に届かなければ警告を付けます。表示本数はクラスタ全体の本数です。BAMで個々のリードを確認してください。空欄でも配列の全長が支持されているとは限りません。
- **Possible PCR chimera of**：前半と後半をつなぐとそのアレルの配列になる、リード数が2倍以上の2つのアレルです（例：2か所のloxPのうち片方だけをもつアレルに対する`Allele01 + Allele02`）。PCRでは、伸長が途中で止まった鎖が別のアレルに結合し、このような配列が生じることがあります。実際のアレルが同じ配列をもつ場合もあり、リードだけでは区別できません。サイクル数を減らしたPCRや、産仔の遺伝子型の確認などの別の方法で確認してください。  

コントロールとの変異の比較は[ampliCan](https://doi.org/10.1101/gr.244293.118)と[CRISPRLungo](https://doi.org/10.1038/s41551-026-01776-7)、よりリード数の多い2つの配列に基づくキメラの検出は[UCHIME](https://doi.org/10.1093/bioinformatics/btr381)と[DADA2](https://doi.org/10.1038/nmeth.3869)の考え方を参考に、DAJIN2で独自に実装したものです。  

### 検出限界

通常のクラスタリングでは、後述するノックイン配列の内部と大きな変異のつなぎ目の近くを除き、コントロールよりサンプルで有意に多い変異を使います。検出限界はリード数と、その位置のシーケンスエラー率によって変わります。`--no-filter`で繰り返し観測された配列から直接群を分ける場合は、個々の位置がこの検定を通るとは限りません。以下の検出限界は、この追加処理には適用できません。
次の表は、1塩基置換をもつアレルがこの検定を95%の確率で通過する、おおよその割合です。サンプルとコントロールのリード数が等しく、アレルの長さが3,000塩基で、コントロールのエラーの本数が期待値どおりの場合を示しています。  

| リード数（サンプル、コントロールそれぞれ） | コントロールのエラーが0% | コントロールのエラーが0.5% |
| ---: | ---: | ---: |
| 200 | 11% | 13% |
| 1,000 | 2.3% | 3.9% |
| 5,000 | 0.5% | 1.6% |
| 10,000 | 0.2% | 1.2% |

この値は理論値です。変異の候補には鎖の偏りやホモポリマーのエラーの判定も行い、その後にリードをクラスタリングするため、実際の検出限界はこれより高くなることがあります。この表は、挿入と欠失には当てはまりません。約3%未満の挿入と欠失は検出できないことがあり、ホモポリマーの中では検出限界がさらに高くなります。別の変異の近く（例：5塩基の欠失から10塩基の位置）にある、ホモポリマー内の1塩基の欠失は、リードの20%がもつ場合でも検出できないことがあります。その場合、そのリードは、この欠失をもたないアレルに含まれます。**レポートにアレルが記載されていなくても、サンプルに存在しないとは限りません。**また、同じ位置の挿入配列が数塩基だけ異なるアレル（40%の6塩基挿入と30%の5塩基挿入など）は、割合にかかわらず、1つのアレルとして報告されることがあります。割合の低いアレルを調べる場合は、サンプルとコントロールの両方のリード数を増やしてください。  

ホモ接合の試料のように、大半のリードが置換をもつ場合、元の塩基をもつ少数のリードはシーケンスエラーと区別できません。その割合が、コントロールで測った同じ種類のエラー率の平均の2倍で説明できるときは、別のアレルとして報告しません。そのため、リードのエラーが多いほど検出限界は高くなり、リード数が多いほど低くなります。多くのリードが共有する挿入、欠失、または互いに10塩基以内にある置換の近くでは、はるかに多い配列と1〜2塩基だけ異なる配列（多くの変異が近接する場合は、違いが散在し、全体の10%以下の配列も含みます）は、その違いをもつリードが、多い配列のリードに対して5%以上（同じ塩基が2つ以上続く箇所での1塩基の欠失ではさらに高い割合）でなければ、多い配列に含めます。そのため、この領域では、表の値より割合が高くても、約5%未満のアレルを検出できないことがあります。主要なアレルの置換のうち2か所以上で元の塩基をもつリードは、原則としてこの処理の対象になりません。ただし、置換の一部だけをもつ別のアレルが多く、そのリードに1か所のエラーが生じただけで説明できる場合は、対象になります。また、繰り返し配列の中の挿入や欠失は、配列の向きによって置かれる位置が変わります。そのため、こうした変異の近くでは、FASTAの配列を逆相補鎖にすると、アレルの割合を含む結果が変わることがあります。

ノックイン配列の内部と、大きな変異のつなぎ目から10塩基以内では、シーケンスエラーの割合をコントロールから見積もれません。そのため、これらの領域では、そのアレルのリードの20〜80%がもつ変異だけを使ってリードを分け、ホモポリマー（同じ塩基が3つ以上続く配列）の挿入と欠失は使いません。これらの領域にあるほかの変異は、別のアレルとして報告されないため、BAMファイルで確認してください。  

## 3. BAMとVCF

参照配列に対応する位置が代表配列で未読塩基（`N`）の場合、VCFではその位置を置換として報告しません。そのため、VCFから復元した配列には、FASTAで `N` の位置に参照塩基が入ることがあります。その位置が読めているかどうかは、FASTAとリードで確認してください。

BAMおよびVCFディレクトリには、アレルごとに分類されたBAMファイルおよびVCFファイルが格納されています。  

> [!NOTE]  
> `--bed`や`--genome`による指定がない場合、入力のFASTAファイルのcontrolアレルにアライメントされます。

## 4. FASTAとHTML

FASTAディレクトリには、各アレルのFASTAファイルが保存されます。  
HTMLディレクトリには、変異箇所が色付けされた各アレルのHTMLファイルが保存されます。  
Tyr点変異（緑色）の例を以下に示します：

<img src="https://raw.githubusercontent.com/akikuno/logos/refs/heads/main/DAJIN2/tyr-substitution.png" width="75%" />

また、DAJIN2はサンプルに含まれる代表的なSVアレル（Insertion, Deletion, Inversion）を抽出し、SV箇所を下線で色付けします。  
以下は、Inversion（下線紫色）の両端に欠失（水色）および挿入（赤色）が認められる例です。  

<img src="https://raw.githubusercontent.com/akikuno/logos/refs/heads/main/DAJIN2/cables2-inversion.png" width="75%" />


---

# 📣 お問い合わせ

ご質問やバグ報告、ご意見・ご要望など、皆さまのフィードバックをお待ちしています。  

ご報告は以下のGoogleフォームからお願いいたします。  
👉 [Googleフォーム](https://forms.gle/r4YRs1th7NGHfDcS9)

また、GitHubアカウントをお持ちの方は、Issueからもご報告いただけます（日本語可）。  
👉 [GitHub Issues](https://github.com/akikuno/DAJIN2/issues/new/choose)  

> [!NOTE]
> よくあるご質問については、[こちら](https://github.com/akikuno/DAJIN2/blob/main/docs/FAQ_JP.md)をご覧ください。


---

# 🤝 行動規範

本プロジェクトは[Contributor Code of Conduct（コントリビューター行動規範）](https://github.com/akikuno/DAJIN2/blob/main/docs/CODE_OF_CONDUCT.md)に基づいて公開されています。  

---

# 📄 参考文献


[Kuno A, et al. (2022) DAJIN enables multiplex genotyping to simultaneously validate intended and unintended target genome editing outcomes. *PLoS Biology* 20(1): e3001507.](https://doi.org/10.1371/journal.pbio.3001507)
