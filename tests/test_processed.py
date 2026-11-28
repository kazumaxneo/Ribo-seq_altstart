import json
import sys

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from innerstart.cli import main, validate_candidates
from innerstart.io import load_genbank, read_tsv
from innerstart.processed import read_signal


def test_processed_signal_cli_to_candidate_input(tmp_path, monkeypatch):
    nt = "ATGGTGTTGGCTTAA"
    contig = SeqRecord(Seq("C"*10 + nt + "C"*15 + str(Seq(nt).reverse_complement()) + "C"*10), id="chr", annotations={"molecule_type": "DNA"})
    for start, strand, locus in [(10, 1, "plus"), (40, -1, "minus")]:
        contig.features.append(SeqFeature(FeatureLocation(start, start + 15, strand), type="CDS", qualifiers={"locus_tag": [locus], "translation": ["MVLA"]}))
    reference = tmp_path / "reference.gbff"
    SeqIO.write(contig, reference, "genbank")
    plus = tmp_path / "plus.bedgraph"
    # With offset +1, the plus GTG's expected position is 15 and its summit is 16.
    # The TTG is at 17, and its only nearby signal falls below the height cutoff.
    plus.write_text("chr\t13\t14\t-120\nchr\t14\t15\t18\nchr\t15\t16\t30\nchr\t16\t17\t8\nchr\t17\t18\t-120\nchr\t18\t19\t12\n")
    minus = tmp_path / "minus.tsv"
    minus.write_text("contig\tposition\tsignal\nchr\t52\t-8\nchr\t51\t-16\nchr\t50\t-25\nchr\t49\t-5\nchr\t48\t100\n")
    out = tmp_path / "peaks"
    monkeypatch.setattr(sys, "argv", ["innerstart", "call-peaks", "--reference", str(reference), "--plus", str(plus), "--minus", str(minus), "--minus-is-negative", "--min-signal", "20", "--min-prominence", "10", "--offset", "1", "--peak-tolerance", "1", "--out", str(out)])
    main()
    called = read_tsv(out / "candidates.tsv")
    assert [(r["strand"], r["genome_position"], r["signal_position"], r["peak_position"], float(r["peak_signal"])) for r in called] == [("+", "14", "15", "16", 30), ("-", "52", "51", "50", 25)]
    evaluated = read_tsv(out / "all_internal_start_sites.tsv")
    assert evaluated[1]["signal_at_expected_position"] == "-120.0"
    assert evaluated[3]["signal_at_expected_position"] == "-100.0"
    assert evaluated[1]["called_peak"] == evaluated[3]["called_peak"] == "0"
    genes, _ = load_genbank(reference)
    assert [r["start_codon"] for r in validate_candidates(called, genes)] == ["GTG", "GTG"]
    provenance = json.loads((out / "peak_calling.json").read_text())
    assert provenance["n_candidates"] == 2
    assert provenance["sources"]["-"]["multiplier"] == -1

    figures = tmp_path / "figures"
    monkeypatch.setattr(sys, "argv", ["innerstart", "plot-peaks", "--reference", str(reference),
                                    "--candidates", str(out / "candidates.tsv"), "--minus", str(minus),
                                    "--minus-is-negative", "--treated-minus", str(minus),
                                    "--raw-minus-is-negative", "--peak-id", "minus_2", "--format", "svg",
                                    "--out", str(figures)])
    main()
    assert [p.name for p in figures.iterdir()] == ["minus_2.svg"]
    rendered = (figures / "minus_2.svg").read_text(encoding="utf-8")
    for label in ("Internal start candidate", "Drug treated", "Processed signal", "Six frames", "Coding (−) ←", "Internal ORF (3 aa)"):
        assert label in rendered


def test_processed_wig_signs_and_coordinate_system(tmp_path):
    wig = tmp_path / "track.wig"
    wig.write_text("fixedStep chrom=chr start=2 step=2\n-10\n42\nvariableStep chrom=chr span=2\n5 3\n")
    assert read_signal(wig, {"chr": 6})["chr"].tolist() == [0, -10, 0, 42, 3, 3]


def test_processed_csv_rejects_out_of_reference_position(tmp_path):
    csv = tmp_path / "track.csv"
    csv.write_text("contig,position,signal\nchr,7,30\n")
    with pytest.raises(ValueError, match="invalid interval"):
        read_signal(csv, {"chr": 6})
