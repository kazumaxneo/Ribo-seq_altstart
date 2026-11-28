# Inner Start Conservation

GTDBで分類群を指定し、細菌の既知CDSと同一フレームにある内部開始候補のコドン・周辺45 bpの保存性を調べるPython CLIです。

**保存性は内部翻訳開始の間接的エビデンスです。翻訳産物の存在や機能を証明するツールではありません。**

## インストール

Linuxで検証しています。外部実行ファイルのあるLinux、またはWSLでの実行を推奨します。

```bash
git clone https://github.com/kazumaxneo/inner-start-conservation.git
cd inner-start-conservation
mamba env create -f environment.yml
mamba activate innerstart
pip install --no-deps -e .
pytest -q
```

## GTDB R232の指定とゲノムの準備

`--gtdb-root`には既存のGTDBリソースのディレクトリを指定します。通常のGTDB配布ディレクトリとGTDB-Tkの`taxonomy/`構造に対応します。明示指定は`--taxonomy /path/to/bac120_taxonomy_r232.tsv.gz`です。**GTDB-TkのスケッチだけではCDS比較はできないため、ゲノムFASTAも必要です。**

```bash
innerstart prepare --gtdb-root /path/to/release232 --release 232 --rank family --taxon Enterobacteriaceae --max-genomes 12 --download --out data/family
```

- `--rank`：domain / phylum / class / order / family / genus / species。
- `--taxon`：その階級の正確なGTDB名。`Enterobacteriaceae`と`f__Enterobacteriaceae`は同じ意味です。曖昧一致はしません。
- `--max-genomes 0`：対象をすべて使う既定値。上限を設けた場合は属の名前順のラウンドロビンによる決定的な部分集合になります。無作為標本やfamily全体の代表性を保証する選択ではありません。
- `--per-species 1`：1種あたり1ゲノム。種代表のみの分類表では、値を増やしても株は増えません。
- `--download`：選ばれたGTDBアクセッションと同じバージョンのゲノムをNCBI Datasetsから取得します。GTDB分類をNCBI分類に置き換えません。

ローカルのゲノムを使う場合は、`--download`の代わりに`--genome-manifest local_genomes.tsv`を指定します。ネットワーク接続は不要です。

```text
accession	genome_path
RS_GCF_000006945.2	/absolute/path/GCF_000006945.2.fna.gz
```

GTDBデータ全体をこのリポジトリに再配布していません。公式配布元から希望するリリースを取得してください。

## 公開Ribo-seqデータを使った実行例

Meydan et al. (2019), GSE122129の大腸菌BWKのRET処理・無処理の**著者作成済みP-site RPMトラック**を取得します。生FASTQの再マッピングではありません。著者の座標系U00096.3と対応するNC_000913.3のGenBank注釈を使用します。

```bash
innerstart fetch-demo --out data/demo
innerstart analyze --reference data/demo/reference/GCF_000005845.2.gbff --candidates data/demo/candidates.tsv --genomes data/family/genomes.tsv --release 232 --background-genes 30 --threads 4 --out results/family
```

デモの候補抽出は、内部のATG/GTG/TTGについて、RET RPM ≥ 10、(RET+1)/(無処理+1) ≥ 5、周辺に対するエンリッチメント ≥ 3、隣接1 nt以内の局所最大を要求します。局所背景は中心±15 ntから±2 ntを除いた平均です。P-siteの開始位置からのずれは、注釈済み開始点の0〜3 nt下流における総シグナルで校正します。デフォルト閾値は検証用の探索的設定であり、論文の候補リストの再現や統計的有意性を主張する設定ではありません。

**デモの重要な制限：**BWKはBW25113由来の株ですが、公開WIGは著者がMG1655のU00096.3へマッピングしたものです。MG1655注釈による候補抽出は座標に基づく探索です。株固有の欠失や変異を検証した実験的開始部位リストではありません。また、この処理・対照の組には生物学的反復がありません。

デモは注釈開始の次のコドンから候補を探索するため、主開始ピークの広がりを拾う可能性があります。`summary.tsv`の`near_annotated_start=1`はCDS内コドン位置2〜8、`distance_from_annotated_start_nt`は翻訳方向の開始点からの距離です。近傍候補は別扱いで確認してください。既知の内部開始部位も含み得るため、抽出数は新規翻訳産物数ではありません。

## 自分のinner peak結果を入力する

ガウス平滑化、薬剤処理と対照の差し引き、一律のベースライン補正などを手元で済ませた場合は、**補正後の信号をそのまま** `call-peaks` に渡せます。`call-peaks` の入力は補正後トラックと参照GenBankです。入力した値を使い、正の局所ピークから同一フレームの内部ATG・GTG・TTG候補を抽出します。

```bash
innerstart call-peaks --reference reference.gbff --plus corrected_plus.bedgraph.gz --minus corrected_minus.bedgraph.gz --min-signal 20 --min-prominence 10 --offset 0 --processing-note 'Gaussian smoothing; treated minus control; subtract 100' --out peaks
innerstart analyze --reference reference.gbff --candidates peaks/candidates.tsv --genomes data/family/genomes.tsv --out results/processed
```

- 正鎖は `--plus`、逆鎖は `--minus` で指定します。片鎖だけでも使えます。両方指定した場合は鎖ごとに探索します。ファイルに登場するコンティグを対象とし、その中の値が省略された座標は0として扱います。コンティグ名は参照GenBankと一致させてください。
- WIG（fixedStep・variableStep、1-based）、bedGraph（0-based、終端を含まない）、または1塩基ごとのTSV/CSV（列名 `contig`, `position`, `signal`、位置は1-based）に対応します。圧縮ファイルは末尾に `.gz` を付けます。**負値も保持**します。描画のために逆鎖の符号を反転して保存したデータでは、`--minus-is-negative` で逆鎖全体の符号を戻せます。
- `--min-signal` はピーク頂点の高さ、`--min-prominence` は周辺の谷に対する頂点の突出量です。どちらも補正後トラックの単位です。例の20・10は入力データに応じて調整してください。突出量の計算範囲は `--prominence-window`（既定31 nt）です。
- `--offset 0` は、信号の座標が開始コドン先頭に対応する場合の設定です。5′末端のカウントなどを渡す場合は、既知の開始位置でずれを確かめ、翻訳方向での符号付き距離を指定してください。`--peak-tolerance` は期待位置から頂点までの許容距離（既定±2 nt）、`--min-codon-position 9` はCDS先頭付近を除く指定です。許容範囲内に複数のコドンがあると、同じ頂点が複数候補に対応する場合があります。
- `candidates.tsv` はそのまま保存性解析に使えます。全探索位置と判定は `all_internal_start_sites.tsv`、使用ファイルのSHA256、閾値、`--processing-note` は `peak_calling.json` に記録します。候補が0件の場合も、同じ形式のファイルを作成します。

すでに開始コドンの座標を決めた候補表がある場合は、そのTSVを直接 `analyze` に渡すこともできます。

注釈付きの全長ゲノムGenBankと、次の列を含むTSVを渡します。既存ピーク検出器の結果をこの形式に変換すれば、ピーク検出を再実行する必要はありません。

```text
peak_id	locus_tag	genome_position
peak_001	b0002	12345
```

- `genome_position`は**1-based、翻訳方向で開始コドンの最初の塩基**です。逆鎖ではコドンの最も大きいゲノム座標になります。
- CDS内位置は1-basedで自動計算します。注釈済みCDSの最初のコドンは内部開始として採用しません。
- 任意列`contig`, `strand` (`+`/`-`), `start_codon`, `cds_codon_position`を含めた場合は整合性を検査します。
- `peak_id`とlocus tagは英数字・`_`・`-`・`.`で構成してください。
- 注釈のtranslation table 11に対応します。部分CDS、偽遺伝子、翻訳例外、翻訳配列との不整合は除外します。円環ゲノムのjoin CDSにも翻訳方向の座標列で対応します。同じlocusの入れ子型注釈は、同一フレーム・同一末端の場合に全長を採用し、記録します。
- 参照ゲノムや同一種を比較から除くには`--exclude-species 's__Escherichia coli'`を指定します。参照自体はアライメントのREF行として保持され、常に保存率の分母から除外されます。比較用manifestに参照株を含めないでください。

## 解析内容と指標

1. 比較ゲノムをProdigalで一貫して遺伝子予測し、完全CDSだけを採用します（標準の細菌遺伝暗号11）。
2. 参照の**全長CDSタンパク質全体**と比較ゲノムのタンパク質全体を双方向BLASTp検索します。BLASTで返る最大5対象について、高スコア順に、両配列で重複せず同じ順序にあるHSPを採用します。このチェーンの座標被覆率、アライメント長で重み付けしたidentity、bitscore合計を使います。相互ベストヒット、identity ≥ 35%、両配列のcoverage ≥ 80%、2位スコア < 1位の90%を要求します。閾値は変更できます。HSPチェーンとパラログ除外は保守的なヒューリスティックで、完全なオルソロジー証明ではありません。
3. MAFFTで全長アミノ酸アライメントを作り、元CDSのコドンへ投影します。内部GTG/TTGはVal/Leuのまま評価し、内部をMetへ置き換えません。
4. 対象コドンにギャップ、不明塩基、終止、周辺±2アミノ酸の非ギャップ割合60%未満がある配列を位置ごとに除外します。この局所カバレッジ条件はアライメント信頼度スコアではありません。必要に応じて保存された全長アライメントを目視確認してください。
5. 有効配列全体でのアミノ酸一致率・開始コドン完全一致率と、**同一アミノ酸に限定した完全一致率**を出します。ATGの条件付き率と同義代替率は意味がないためNA（TSVでは空欄）です。
6. `sequence`では配列を等重み、`species`ではその位置で有効な各種の重みを1にします。同一アミノ酸で条件付けする前に種の重みを定めます。これは株数偏りを抑える処理であり、系統的独立性の補正ではありません。

### バックグラウンド

- 同じCDS内の、入力候補に含まれない内部の同一開始コドンを比較します。
- 加えてゲノムから既定で50遺伝子を固定seedで無作為抽出し、候補遺伝子と合わせた位置集合をゲノム背景とします。`--background-genes 0`で全遺伝子を解析できます。サンプル背景をゲノム全体の完全解析と呼びません。
- 参照コドンが同じ、アミノ酸一致率の差 ≤ 0.1、全長オルソログ平均identityの差 ≤ 0.1、有効種集合のJaccard一致度 ≥ 0.8、最低3有効種を要求します。平均identityは距離の近似であり、系統樹に基づく距離ではありません。
- 背景の条件付き率は条件を満たす**位置ごとの率の算術平均**です。対象との差を報告し、有意差やp値とは解釈しません。該当する背景がない場合はNAです。
- 「inner peakなし」は、**入力された候補リストに含まれない**という操作上の定義です。ピークの不存在を証明するものではありません。既存解析から入力する場合は、除外すべき候補をすべて渡してください。
- 各比較ゲノムで、完全予測CDSの最初・最後のコドンを除いてVal/Leuのコドン使用頻度を出します。
- 同一アミノ酸が保存された比較配列のコドン使用頻度から、条件付き率の期待値と対象との差も出します。sequence/speciesの重みは保存率と揃えます。この期待値も記述的な比較です。

### 45 bpとRBS

開始コドン±7コドンの15コドンを、**参照アミノ酸に対応するアライメント列**から抽出します。比較配列だけの挿入列は45 bpロゴから除き、参照末端で足りない範囲はギャップで埋めます。塩基位置ごとの一致率、完全コドン一致率、アミノ酸一致率、同一アミノ酸で異なるコドンの割合を出します。

同義コドンの差は、参照に対する観測された代替コドンの割合です。進化モデルによる同義置換率、dS、Synplot2の有意性検定ではありません。

45 bpが注釈済みCDSの最初のコドンに重なる場合、その列にはフラグを付け、AA・同義コドンの比較はNAにします。注釈済みGTG/TTG開始はMetとして翻訳されるため、内部のVal/Leuコドンと同じ条件では比較しません。塩基と完全コドンの一致率は保持します。

RBSは挿入・欠失を含む**各配列本来の上流21 nt**で探索します。`AGGAGG`から最大1塩基違いの6-mer、開始まで4〜14 ntのスペーサーを候補とし、ミスマッチ数、スペーサー、モチーフを記録します。複数ある場合はミスマッチが少ないもの、次に短いスペーサーを選びます。上流が21 nt未満または不明塩基を含む場合はRBS評価の分母から除外します。SD様配列の有無と、参照とモチーフ・間隔が完全一致する割合を別々に出します。これはエネルギー計算や生物種固有anti-SD配列によるRBS予測ではありません。

## 出力

| ファイル | 内容 |
|---|---|
| `summary.tsv` | 候補×sequence/speciesの保存率、背景との差、コドン数、除外数、RBS指標 |
| `integration.tsv` | Peak ID、座標、SVGの相対パス。既存の6フレームORF・構造・Pfam図への接続用 |
| `candidates/<Peak ID>/comparison.svg`, `.png` | 45 bp frequency logo、コドン割合、背景分布、塩基・コドン・AA保存性の4パネル |
| `candidates/<Peak ID>/window_45bp.fna` | REFを含む参照に対応付けた45 bp |
| `candidates/<Peak ID>/site_observations.tsv` | 配列ごとのコドン、アミノ酸、除外理由 |
| `candidates/<Peak ID>/base_conservation.tsv` | 塩基位置別の分母・保存率・ACGT頻度 |
| `candidates/<Peak ID>/codon_conservation.tsv` | コドン別の保存率と同義代替割合 |
| `candidates/<Peak ID>/rbs.tsv` | 各配列本来の上流配列、RBS候補とスペーサー |
| `candidates/<Peak ID>/matched_*.tsv` | 実際に比較へ使った背景位置 |
| `alignments/` | 全長AA・コドンアライメントとMAFFTログ |
| `orthologs/ortholog_audit.tsv` | 参照全CDS×比較ゲノムの採用・除外とBLAST情報 |
| `genome_codon_usage.tsv` | 各ゲノムのVal/Leuコドン使用頻度 |
| `background_sites.tsv` | 検討した背景位置のすべて |
| `run.json` | パラメータ、入力SHA256、ゲノムSHA256、外部ツール版、背景に使った遺伝子 |

すべての率は0〜1です。`codon_counts_json`はsequence行では配列数、species行では種重み付き数です。`n_orthologs`はRBH採用数、`n_valid_sequences`は対象位置のQC後の配列数です。`n_orthologs_excluded`は検索ゲノム数からRBH採用数を引いた数です。RBH自体の除外と位置単位の除外を分けています。

既存の6フレームORF・RNA構造・Pfamを描くコードは本リポジトリには含めていません。出力SVGと`integration.tsv`で既存の描画処理へ組み込めます。

大きな解析の条件を変えて再集計する場合は、`--reuse-searches /path/to/completed/results`で完了済み実行の遺伝子予測とBLAST検索を再利用できます。参照と比較ゲノムのSHA256が一致することを検証し、相互ベストヒットのフィルタ、アライメントと保存率は再計算します。出力先には別の空ディレクトリを指定してください。

## テストと実データ検証

`tests/test_core.py`では、正逆鎖、円環join、コドン投影、ATGの扱い、100種の計算例、6種類のLeuコドン、欠損時の分母、種重み、パラログ曖昧性、RBS間隔、分類群の完全一致を検証します。実データでの実行条件と結果は[検証記録](validation/README.md)を参照してください。

## 引用とデータの権利

- Meydan et al. (2019). Retapamulin-Assisted Ribosome Profiling Reveals the Alternative Bacterial Proteome. *Molecular Cell* 74, 481–493.e6. [DOI](https://doi.org/10.1016/j.molcel.2019.02.017), [GSE122129](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE122129)。論文の45 bp保存性・同義置換制約解析を参考にしています。背景との条件付きコドン保存率比較は本ツールの追加設計です。
- [GTDB公式ダウンロード](https://gtdb.ecogenomic.org/downloads)、[GTDB R232](https://data.gtdb.ecogenomic.org/releases/release232/232.0/)。GTDBデータのライセンスと引用要件に従ってください。
- [NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/)、[MAFFT](https://mafft.cbrc.jp/alignment/software/)、[Prodigal](https://github.com/hyattpd/Prodigal)、[BLAST](https://blast.ncbi.nlm.nih.gov/doc/blast-help/)。

コードはMITライセンスです。入力データや外部ソフトウェアのライセンスはそれぞれの提供元に従います。
