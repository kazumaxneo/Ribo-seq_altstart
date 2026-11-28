# Inner Start Conservation

Call bacterial internal translation start candidates from Ribo-seq signal, plot the evidence, and compare in-frame start codons across a GTDB taxon.

## Install

Tested on Linux. The conservation workflow requires BLAST+, MAFFT, and Prodigal.

```bash
git clone https://github.com/kazumaxneo/inner-start-conservation.git
cd inner-start-conservation
mamba env create -f environment.yml
mamba activate innerstart
pip install --no-deps -e .
pytest -q
```

## Call and plot peaks

Supply a GenBank reference and processed signal for one or both strands. `call-peaks` uses the supplied values to find peaks near internal in-frame ATG, GTG, or TTG codons. Set the signal and prominence thresholds in your track's units. Adjust `--offset` for the expected signal position relative to the first codon base in the translation direction.

```bash
innerstart call-peaks --reference reference.gbff --plus corrected_plus.bedgraph.gz --minus corrected_minus.bedgraph.gz --min-signal 20 --min-prominence 10 --offset 0 --out peaks
innerstart plot-peaks --reference reference.gbff --candidates peaks/candidates.tsv --plus corrected_plus.bedgraph.gz --minus corrected_minus.bedgraph.gz --treated-plus treated_plus.wig.gz --treated-minus treated_minus.wig.gz --control-plus control_plus.wig.gz --control-minus control_minus.wig.gz --out peak_plots
```

Tracks can be WIG (1-based), bedGraph (0-based, end-exclusive), or TSV/CSV with `contig`, `position` (1-based), and `signal` columns. Gzip is supported. Contig names must match the GenBank reference. Bases omitted from a supplied contig are treated as zero. Use `--minus-is-negative` if reverse-strand peaks were exported as negative values. For the optional original treated and control tracks, the equivalent flag is `--raw-minus-is-negative`.

`call-peaks` writes `candidates.tsv`, the full set of tested positions, and a JSON record of track hashes and settings. Use `--processing-note` to record your smoothing or baseline correction. Use `--min-codon-position 9` to exclude the first eight CDS codons. The default summit tolerance is ±2 nt, and one summit can be near more than one start codon.

`plot-peaks` saves one PNG per candidate, with the full annotated CDS, six reading frames, and a sequence close-up. Magenta marks the candidate start and its ORF. Optional treated and control tracks appear in a separate panel and in the close-up. Flanks default to 5% of CDS length per side. Use `--flank-fraction 0.10` for 10%, `--peak-id` to select candidates, or `--format svg` for vector output.

![Example peak plot for E. coli infB](validation/example_infB_peak.png)

Example data are from [GSE122129](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE122129). The input signal is the authors’ P-site RPM, and the processed trace is Gaussian-smoothed treatment minus Gaussian-smoothed control minus 100.

## Compare codons across GTDB genomes

```bash
innerstart prepare --gtdb-root /path/to/release232 --release 232 --rank family --taxon Enterobacteriaceae --max-genomes 12 --download --out data/family
innerstart analyze --reference reference.gbff --candidates peaks/candidates.tsv --genomes data/family/genomes.tsv --out results/processed
```

`prepare` uses an exact GTDB taxon name and a rank from domain to species. It accepts the GTDB or GTDB-Tk directory layout, or an explicit `--taxonomy` TSV. `--max-genomes 0` selects all matching genomes subject to `--per-species` (default 1). A nonzero cap selects a deterministic genus-balanced subset. Use `--download` for versioned NCBI genomes or `--genome-manifest` with `accession` and `genome_path` columns for local FASTAs.

Existing candidate tables can go directly into `analyze` with `peak_id`, `locus_tag`, and `genome_position`. The coordinate is 1-based and refers to the first base of the codon in the translation direction. The tool checks any supplied `contig`, `strand`, `start_codon`, and `cds_codon_position` columns against the reference. Use `--exclude-species` to exclude the focal species. The reference alignment row is excluded from conservation denominators.

The analysis uses bacterial genetic code 11, Prodigal CDS predictions, full-length reciprocal BLASTp hits, and MAFFT protein alignments projected onto codons. Partial or ambiguous hits are filtered. The default thresholds are 35% amino acid identity and 80% coverage of both proteins. Non-overlapping, collinear BLAST segments contribute to coverage. A second hit scoring at least 90% of the top hit flags ambiguity.

The main measure is exact GTG or TTG conservation among sequences that retain the same amino acid. ATG is reported separately because methionine has a single codon. Both sequence and species counts are reported. Species weighting limits the influence of oversampled strains. Related species can still share variants through common ancestry.

Background comparisons include matched positions in the same CDS and in a reproducible sample of genomic CDSs. Matching uses the reference codon, amino acid conservation, average ortholog identity, and valid species overlap. Controls exclude sites in the supplied candidate list. Use `--background-genes 0` for all genes. Genome codon usage supplies a separate descriptive baseline. These comparisons and the 45 bp sequence and Shine–Dalgarno-like motif tracks provide indirect evidence for initiation. They do not establish translation or statistical significance.

| Output | Contents |
|---|---|
| `summary.tsv` | Per-candidate conservation, matched backgrounds, codon counts, exclusions, and RBS summaries |
| `candidates/<peak_id>/` | 45 bp window, per-position observations, matched controls, and PNG/SVG conservation plots |
| `integration.tsv` | Coordinates and relative image paths for integrating with other genome tracks |
| `genome_codon_usage.tsv`, `background_sites.tsv` | Codon usage and candidate background sites |
| `alignments/`, `orthologs/ortholog_audit.tsv`, `run.json` | Alignments, ortholog decisions, parameters, and input hashes |

Use `--reuse-searches` with a completed run to reuse gene predictions and BLAST hits after reference and genome hash checks. Write the new analysis to an empty directory.

## Public data example

`fetch-demo` downloads the published E. coli treatment and control P-site tracks and calls exploratory peaks. The authors aligned the BW25113-derived experimental strain to MG1655, which supplies the reference coordinates. The demo uses published processed tracks and a single treatment/control pair.

```bash
innerstart fetch-demo --out data/demo
innerstart analyze --reference data/demo/reference/GCF_000005845.2.gbff --candidates data/demo/candidates.tsv --genomes data/family/genomes.tsv --background-genes 30 --out results/family
```

See the [validation record](validation/README.md) for the 12-genome run and its limitations.

## Sources and license

- Meydan et al. (2019), *Retapamulin-Assisted Ribosome Profiling Reveals the Alternative Bacterial Proteome*. [Paper](https://doi.org/10.1016/j.molcel.2019.02.017) and [GEO data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE122129).
- [GTDB downloads](https://gtdb.ecogenomic.org/downloads) and [release R232](https://data.gtdb.ecogenomic.org/releases/release232/232.0/).
- [NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/), [MAFFT](https://mafft.cbrc.jp/alignment/software/), [Prodigal](https://github.com/hyattpd/Prodigal), and [BLAST](https://blast.ncbi.nlm.nih.gov/doc/blast-help/).

The code is MIT licensed. Input datasets and external tools retain their respective licenses.
