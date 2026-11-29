"""Scientific invariants: coordinate direction, conditioning and valid denominators."""
import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation, CompoundLocation
from Bio import SeqIO
from innerstart.genetic_code import START_CODON_SYNONYMS
from innerstart.io import Gene, load_genbank
from innerstart.taxonomy import select
from innerstart.ortholog import project_alignment, unambiguous, read_blast
from innerstart.analysis import summarize, window_data, rbs, observe, match_background, usage_expectation
from innerstart.peaks import read_wig, track_for, call_peaks
from innerstart.cli import validate_candidates


def observations(counts, species=None):
    rows = []
    for codon, n in counts.items():
        for i in range(n):
            rows.append({"accession": str(len(rows)), "species": species or str(len(rows)), "codon": codon, "exclusion": ""})
    return rows


def test_requested_100_species_example():
    rows = observations({"GTG": 85, "GTC": 5, "GTA": 3, "GTT": 2, "GCG": 5})
    summary = summarize(rows, "GTG", "species")
    assert summary["amino_acid_conservation"] == pytest.approx(.95)
    assert summary["start_codon_conservation"] == pytest.approx(.85)
    assert summary["conditional_start_conservation"] == pytest.approx(85/95)
    assert summary["synonymous_alternative_fraction"] == pytest.approx(10/95)


def test_species_balance_and_missing_denominator():
    rows = observations({"GTG": 100}, "s__A") + observations({"GTC": 1}, "s__B")
    rows += [{"accession": "missing", "species": "s__C", "codon": "---", "exclusion": "gap"}]
    assert summarize(rows, "GTG", "sequence")["conditional_start_conservation"] == pytest.approx(100/101)
    result = summarize(rows, "GTG", "species")
    assert result["conditional_start_conservation"] == pytest.approx(.5)
    assert result["effective_denominator"] == pytest.approx(2)
    assert result["n_valid_sequences"] == 101
    assert result["n_orthologs"] == 102


def test_atg_not_independent_synonymous_evidence():
    result = summarize(observations({"ATG": 8, "GTG": 2}), "ATG")
    assert result["start_codon_conservation"] == .8
    assert result["conditional_start_conservation"] is None
    assert result["synonymous_alternative_fraction"] is None


def test_codon_usage_uses_same_amino_acid_panel():
    rows = [{"accession": a, "species": s, "codon": c, "exclusion": ""} for a, s, c in [("a", "A", "GTG"), ("b", "B", "GTC"), ("c", "C", "GCG")]]
    assert usage_expectation(rows, "GTG", {"a": .2, "b": .6, "c": .9}, "species") == pytest.approx(.4)
    assert usage_expectation(rows, "ATG", {}, "species") is None


def test_ttg_all_six_leucine_codons():
    result = summarize(observations({c: 1 for c in ["TTG", "TTA", "CTT", "CTC", "CTA", "CTG"]}), "TTG")
    assert result["conditional_start_conservation"] == pytest.approx(1/6)
    assert result["amino_acid_conservation"] == 1


def test_rare_bacterial_starts_in_conservation_and_codon_usage():
    rows = observations({"ATT": 2, "ATC": 1, "ATA": 1, "CTG": 1, "GTT": 1})
    result = summarize(rows, "ATT")
    assert result["conditional_start_conservation"] == .5
    assert result["start_compatible_fraction"] == pytest.approx(5/6)
    usage = {row["accession"]: .3 for row in rows}
    assert usage_expectation(rows, "ATA", usage, "species") == pytest.approx(.3)
    assert {codon for codon, aa in START_CODON_SYNONYMS if aa == "I"} == {"ATA", "ATC", "ATT"}


@pytest.mark.parametrize("strand", [1, -1])
def test_genbank_coordinates_and_internal_valine(tmp_path, strand):
    nt = "ATGGTGGCTTAA"
    genomic = nt if strand == 1 else str(Seq(nt).reverse_complement())
    record = SeqRecord(Seq("C"*10 + genomic + "G"*10), id="chr", annotations={"molecule_type": "DNA"})
    record.features = [SeqFeature(FeatureLocation(10, 22, strand=strand), type="CDS", qualifiers={"locus_tag": ["gene"], "translation": ["MVA"], "transl_table": ["11"]})]
    path = tmp_path / "ref.gb"
    SeqIO.write(record, path, "genbank")
    genes, excluded = load_genbank(path)
    gene = genes["gene"]
    assert not excluded
    assert gene.nt == "ATGGTGGCT"
    assert gene.aa == "MVA"  # internal GTG is valine, never initiator methionine
    assert gene.genome_position(1) == (14 if strand == 1 else 19)
    assert gene.codon_index(gene.genome_position(1)) == 1
    with pytest.raises(ValueError, match="out of frame"):
        gene.codon_index(gene.genome_position(1)+strand)


def test_circular_join_preserves_translation_order(tmp_path):
    record = SeqRecord(Seq("GTGGCTTAACCCATG"), id="circle", annotations={"molecule_type": "DNA"})
    loc = CompoundLocation([FeatureLocation(12, 15, 1), FeatureLocation(0, 9, 1)])
    record.features = [SeqFeature(loc, type="CDS", qualifiers={"locus_tag": ["joined"], "translation": ["MVA"]})]
    path = tmp_path / "ref.gb"
    SeqIO.write(record, path, "genbank")
    genes, _ = load_genbank(path)
    assert genes["joined"].genome_position(1) == 1
    assert genes["joined"].nt == "ATGGTGGCT"


def test_nested_isoform_retains_full_length(tmp_path):
    record = SeqRecord(Seq("ATGATGGCTTAA"), id="chr", annotations={"molecule_type": "DNA"})
    record.features = [SeqFeature(FeatureLocation(start, 12, 1), type="CDS", qualifiers={"locus_tag": ["gene"], "translation": [aa]}) for start, aa in [(0, "MMA"), (3, "MA")]]
    path = tmp_path / "ref.gb"
    SeqIO.write(record, path, "genbank")
    genes, excluded = load_genbank(path)
    assert genes["gene"].aa == "MMA"
    assert "retained_longest" in excluded[0]["reason"]


def test_projection_does_not_shift_codons_at_indel():
    result = project_alignment({"REF": "MV-A", "other": "MVGA"}, {"REF": "ATGGTGGCT", "other": "ATGGTTGGTGCT"})
    assert result["REF"] == "ATGGTG---GCT"
    assert result["other"] == "ATGGTTGGTGCT"
    with pytest.raises(ValueError):
        project_alignment({"x": "MM"}, {"x": "ATG"})


def test_gap_ambiguous_and_alignment_exclusions():
    aligned = {"REF": "AMVAA", "gap": "AM-AA", "n": "AMXAA", "bad": "--V--"}
    codons = {"REF": "GCTATGGTGGCTGCT", "gap": "GCTATG---GCTGCT", "n": "GCTATGGTNGCTGCT", "bad": "------GTG------"}
    peers = {x: {"species": x} for x in ["gap", "n", "bad"]}
    obs = observe(aligned, codons, 2, peers)
    assert [o["exclusion"] for o in obs] == ["gap", "ambiguous_bases", "poor_local_alignment"]
    assert summarize(obs, "GTG")["conditional_start_conservation"] is None


def test_native_rbs_spacing_and_window_reference_columns():
    # One codon insertion before start changes native spacer; reference logo stays 45 bp.
    refaa = "A"*8 + "V" + "A"*8
    aligned = {"REF": refaa[:7] + "-" + refaa[7:], "peer": "A"*9 + "V" + "A"*8}
    refnt = "GCT"*17
    refnt = refnt[:24] + "GTG" + refnt[27:]
    codons = project_alignment(aligned, {"REF": refnt, "peer": "GCT"*9 + "GTG" + "GCT"*8})
    gene = Gene("x", "chr", 1, list(range(51)), refnt, refaa)
    windows, bases, cs, rb = window_data(gene, 8, aligned, codons, [i for i, a in enumerate(aligned["REF"]) if a != "-"], {"peer": {"species": "sp"}})
    assert all(len(w) == 45 for w in windows.values())
    assert windows["REF"][21:24] == "GTG"
    assert windows["peer"][21:24] == "GTG"
    hit = rbs("CCCAGGAGG" + "T"*8)
    assert hit == (0, 8, "AGGAGG")
    assert rbs("AGGAGG" + "T"*3) is None


def test_window_overlapping_annotated_gtg_initiator():
    gene = Gene("x", "chr", 1, list(range(30)), "GTGGTG" + "GCT"*8, "MV" + "A"*8)
    aligned = {"REF": gene.aa, "other": gene.aa}
    codons = {"REF": gene.nt, "other": "ATG" + gene.nt[3:]}
    _, _, rows, _ = window_data(gene, 1, aligned, codons, list(range(10)), {"other": {"species": "sp"}})
    first = [r for r in rows if r["relative_codon"] == -1]
    assert all(r["reference_is_annotated_initiator"] == 1 and r["amino_acid_conservation"] is None for r in first)


def test_taxonomy_exact_rank_and_species_dedup(tmp_path):
    path = tmp_path / "tax.tsv"
    path.write_text("A\tf__F;g__G;s__S\nB\tf__F;g__G;s__S\nC\tf__Foo;g__Q;s__T\nD\tf__F;g__H;s__U\n")
    rows = select(path, "family", "F")
    assert {r["accession"] for r in rows} == {"A", "D"}
    assert len(select(path, "family", "f__F", per_species=2)) == 3
    with pytest.raises(ValueError):
        select(path, "family", "missing")


def test_paralog_ties_rejected():
    assert not unambiguous([{"score": 100}, {"score": 95}], .9)
    assert unambiguous([{"score": 100}, {"score": 85}], .9)


def test_fragmented_hsps_cover_full_length_without_double_counting(tmp_path):
    path = tmp_path / "hits.tsv"
    path.write_text("q\ts\t90\t75\t100\t100\t100\t1e-20\t26\t100\t26\t100\nq\ts\t80\t25\t100\t100\t30\t1e-8\t1\t25\t1\t25\nq\ts\t99\t50\t100\t100\t20\t1e-6\t40\t89\t40\t89\n")
    best = read_blast(path)["q"][0]
    assert best["qcov"] == 1 and best["scov"] == 1
    assert best["score"] == 130
    assert best["identity"] == pytest.approx(.875)


def test_rearranged_hsps_not_chained(tmp_path):
    path = tmp_path / "hits.tsv"
    path.write_text("q\ts\t90\t50\t100\t100\t100\t1e-20\t1\t50\t51\t100\nq\ts\t90\t50\t100\t100\t50\t1e-10\t51\t100\t1\t50\n")
    assert read_blast(path)["q"][0]["qcov"] == .5


def test_wig_modes_alias_and_reverse_peak(tmp_path):
    path = tmp_path / "x.wig"
    path.write_text("track type=wiggle_0\nvariableStep chrom=chr span=1\n19 -30\nfixedStep chrom=other start=2 step=2\n4\n5\n")
    tracks = read_wig(path)
    assert tracks["chr"][19] == 30
    assert tracks["other"] == {2: 4, 4: 5}
    with pytest.raises(ValueError):
        track_for(tracks, "unknown")
    gene = Gene("minus", "chr", -1, list(range(21, 9, -1)), "ATGGTGGCT", "MVA")
    candidates, _ = call_peaks({"minus": gene}, {-1: tracks, 1: tracks}, {-1: {"chr": {}}, 1: {"chr": {}}}, tmp_path, offset=0)
    assert candidates[0]["genome_position"] == 19
    assert candidates[0]["start_codon"] == "GTG"


def test_candidate_metadata_conflicts_rejected():
    gene = Gene("x", "chr", 1, list(range(9)), "ATGGTGGCT", "MVA")
    with pytest.raises(ValueError, match="conflicting"):
        validate_candidates([{"peak_id": "p", "locus_tag": "x", "genome_position": "4", "start_codon": "ATG"}], {"x": gene})


def test_background_requires_matching_amino_acid_and_species():
    target = {"reference_codon": "GTG", "unit": "species", "amino_acid_conservation": 1, "species_set": ["a", "b", "c"], "mean_ortholog_identity": .7}
    base = {**target, "n_valid_species": 3, "conditional_start_conservation": .2}
    controls = [base, {**base, "reference_codon": "TTG"}, {**base, "amino_acid_conservation": .5}, {**base, "species_set": ["x", "y", "z"]}]
    assert match_background(target, controls) == [base]
