# 公開データによる検証記録

2026年11月28日、Linux x86_64のmamba隔離環境で実行しました。正逆鎖・円環座標・種重み・欠損分母・HSP連結などの**20件のテストが合格**しました。`environment-linux-64.lock.txt`に使用環境、`run.json`に実行条件・入力SHA256・外部ツールのバージョンを保存しています。

## データと範囲

- Ribo-seq：Meydan et al. (2019), [GSE122129](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE122129)。RET処理GSM3455900、無処理GSM3455899の著者作成済みP-site RPM WIGを取得しました。生FASTQの再マッピングは行っていません。
- 参照：GCF_000005845.2、NC_000913.3。公開WIGのU00096.3へ明示的なアクセッション対応を設定しています。実験株BW25113 ΔtolCとMG1655参照の差は別途確認が必要です。
- 比較：GTDB R232のEnterobacteriaceaeの種代表表から、属の名前順に12種を選択しました。family全1,194種代表の完全解析ではありません。Escherichia属指定では13種代表を抽出できることも確認しました。
- 背景：候補の24遺伝子と追加30遺伝子（seed 1729）を対象としました。検索と相互ベストヒットの判定には参照の全CDSを使用し、背景用のアライメントだけを抽出しています。

## 結果

| 項目 | 結果 |
|---|---:|
| 探索的内部開始候補 | 24 |
| ATG / GTG / TTG | 13 / 7 / 4 |
| 採用オルソログが得られた候補 | 18 |
| 採用オルソログなし | 6 |
| 注釈済み開始点近傍（CDS内コドン位置2〜8） | 10 |
| sequence / speciesを別々に記録した集計行 | 48 |
| 45 bp・コドン割合・背景・保存性の4パネル図 | 18候補、各PNGとSVG |

候補のうち開始点近傍の10個は、主開始ピークの広がりの可能性を含みます。新規翻訳産物数として扱わないでください。既知の内部開始も含み得ます。

例：逆鎖の`b2592_149`（GTG、NC_000913.3:2733729、翻訳方向のコドン先頭）では、有効10種すべてでValが保存され、GTG 7、GTC 1、GTT 2でした。同一AA条件付きGTG保存率は70.0%、対応する同じCDS内の背景12位置の平均は38.5%、差は+31.5パーセントポイントでした。対応する各種のコドン使用頻度からの期待値は32.5%です。これらは記述的な比較で、有意差検定や翻訳の存在証明ではありません。

![b2592の出力例](example_b2592_149.png)

## 実行コマンド

リポジトリのREADMEに従ってインストールした上で、同じR232の種代表分類表を指定します。

```bash
innerstart fetch-demo --out data/demo
innerstart prepare --gtdb-root /path/to/release232 --release 232 --rank family --taxon Enterobacteriaceae --max-genomes 12 --download --out data/gtdb_family
innerstart analyze --reference data/demo/reference/GCF_000005845.2.gbff --candidates data/demo/candidates.tsv --genomes data/gtdb_family/genomes.tsv --release 232 --background-genes 30 --threads 16 --out results/validated_release
python scripts/validate_results.py results/validated_release
```

`selection.json`の分類表SHA256と`selected_genomes.tsv`のアクセッションを確認してください。GTDBの全ゲノム分類表を用いる場合、同一種内のアクセッションの選択が種代表表の場合と異なることがあります。12種の上限を外すには`--max-genomes 0`、背景の全遺伝子を使うには`--background-genes 0`を指定します。

## 保存した検証資料

- `summary.tsv`：実測値。NAは空欄です。sequence/speciesは同じ種代表データなので、基本的に同じ値になります。
- `input_candidates.tsv`：探索的候補24個の入力。
- `selected_genomes.tsv`, `selection.json`：選択されたGTDBアクセッションと分類表の来歴。公開用にローカルパスを除いています。
- `demo_provenance.json`：WIGの取得URLとSHA256、P-site校正、ピーク抽出条件。
- `run.json`, `execution.log`：最終実行の条件とログ。
- `ortholog_audit.tsv.gz`：参照全CDSと12ゲノムの採用・除外判定。
- `validation_checks.json`：数値範囲、コドン数と分母、ATGのNA、45 bp長、塩基頻度合計、背景からの候補除外、図ファイルの成立を検証した結果。
- `integration.tsv`：完全結果ディレクトリ内の相対パスを使用する連携情報。ここには全候補の図は再配布していません。再実行すると生成されます。

最終版では、相互検索・HSP連結・MAFFT・コドン投影・背景比較・RBS・作図を最初から実行しています。初期の単一HSP評価で落ちていたinfB（b3168）は、非重複・同順序HSPの被覆率計算で8オルソログが採用されました。被覆率80%などの閾値を緩めたものではありません。

単一のfamily部分集合による動作検証です。生物種を広げた精度ベンチマーク、系統樹を用いた独立性の補正、Synplot2の有意性検定、株固有変異の検証は含みません。

## 出典とライセンス

コードのMITライセンスは外部データに適用しません。GTDB由来の分類名・選択表は[GTDB R232](https://data.gtdb.ecogenomic.org/releases/release232/232.0/)に由来し、[GTDBのライセンス・引用条件](https://gtdb.ecogenomic.org/downloads)に従います（CC BY-SA 4.0）。Ribo-seq入力の出典はMeydan et al., Molecular Cell 74, 481–493.e6 (2019), [DOI:10.1016/j.molcel.2019.02.017](https://doi.org/10.1016/j.molcel.2019.02.017)です。
