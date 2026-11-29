from hashlib import md5
import sys

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from innerstart.cli import main
from innerstart.domains import read_interproscan_tsv
from innerstart.io import read_tsv


def test_reverse_strand_domains_in_plot_and_tsv(tmp_path, monkeypatch):
    nt = Seq("ATG" + "GCT" * 8 + "CTG" + "GCT" * 12 + "TAA")
    aa = "M" + "A" * 8 + "L" + "A" * 12
    reference = tmp_path / "reference.gbff"
    record = SeqRecord(nt.reverse_complement(), id="chr", annotations={"molecule_type": "DNA"})
    record.features = [SeqFeature(FeatureLocation(0, len(nt), -1), type="CDS", qualifiers={"locus_tag": ["rev"]})]
    SeqIO.write(record, reference, "genbank")
    start = len(nt) - 27
    peaks = tmp_path / "candidates.tsv"
    peaks.write_text(f"peak_id\tlocus_tag\tgenome_position\tpeak_position\nrev_10\trev\t{start}\t{start}\n")
    signal = tmp_path / "signals.bedgraph"
    signal.write_text(f"chr\t{start - 1}\t{start}\t5\n")
    matches = tmp_path / "interproscan.tsv"
    digest = md5(aa.encode("ascii"), usedforsecurity=False).hexdigest().upper()
    common = ["rev", digest, str(len(aa)), "Pfam"]
    lines = [common + ["PF00123", "Helix-turn-helix", "1", "9", "1e-5", "Pfam", "01-11-2026"],
             common + ["PF00456", "Test domain", "8", "13", "1e-8", "T", "01-11-2026", "IPR111111", "Test domain"],
             common + ["PF00789", "Second motif", "10", "12", "1e-4", "T", "01-11-2026"]]
    matches.write_text("\n".join("\t".join(line) for line in lines) + "\n")
    out = tmp_path / "figures"
    monkeypatch.setattr(sys, "argv", ["innerstart", "plot-peaks", "--reference", str(reference),
                                     "--candidates", str(peaks), "--minus", str(signal), "--format", "svg",
                                     "--interproscan-tsv", str(matches), "--out", str(out)])
    main()
    rows = read_tsv(out / "domain_effects.tsv")
    assert [(r["status"], r["candidate_start_aa"], r["candidate_end_aa"]) for r in rows] == [
        ("lost", "", ""), ("truncated", "1", "4"), ("retained", "1", "3"),
    ]
    assert rows[0]["dna_binding_annotation"] == "1"
    rendered = (out / "rev_10.svg").read_text(encoding="utf-8")
    assert rendered.index("Six frames") < rendered.index("Protein domains and motifs") < rendered.index("Peak and genomic sequence")
    for label in ("Helix-turn-helix", "Lost", "Truncated (4/6 aa retained)", "Retained"):
        assert label in rendered

    with pytest.raises(ValueError, match="sequence differs from the reference CDS"):
        read_interproscan_tsv(matches, {"rev": "V" + aa[1:]})
