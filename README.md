# Ribo-seq_altstart

Find candidate internal translation starts in bacterial Ribo-seq data, inspect their peaks, and compare start codons across species.

The search covers all seven start codons in bacterial translation table 11: `ATG`, `GTG`, `TTG`, `CTG`, `ATT`, `ATC`, and `ATA`.

<a name="call-and-plot-peaks"></a>

## Case A — Find candidates from Ribo-seq tracks

Give `call-peaks` a reference and your processed signal tracks. In the *E. coli* example, six peaks passed the filters near in-frame start codons. The candidates are listed in `candidates.tsv`.

## Case B — Inspect one candidate

Use `plot-peaks` to view the signal above the annotated CDS and six reading frames. Magenta marks the candidate codon and its predicted ORF. In *infB*, the treated signal peaks at the internal `GTG`, as shown in the sequence close-up.

## Case C — Compare start codons across species

Use `analyze` to compare candidates across GTDB genomes. At the known *clpB* internal start, 7 of 10 species that retained valine also retained `GTG` (70%). The average for matched sites in the same CDS was 38.5%. The higher conservation provides sequence-level support for this site.

[Install and run](docs/usage.md) · [Validation data](validation/README.md) · [License](LICENSE)
