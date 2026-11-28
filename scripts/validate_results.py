"""Validate completed real-data output invariants; no expected biological effect."""
import json
import math
import sys
from pathlib import Path
from Bio import SeqIO
from innerstart.io import read_tsv


def validate(folder):
    root = Path(folder)
    summary = read_tsv(root / "summary.tsv")
    run = json.loads((root / "run.json").read_text())
    ids = {r["peak_id"] for r in summary}
    if len(ids) != run["n_analyzed_candidates"]:
        raise AssertionError("Candidate count differs from run record")
    forbidden = {(r["locus_tag"], r["cds_codon_position"]) for r in summary}
    evaluated = set()
    for row in summary:
        if row["status"] != "evaluated":
            continue
        evaluated.add(row["peak_id"])
        for key in ["amino_acid_conservation", "start_codon_conservation", "conditional_start_conservation", "synonymous_alternative_fraction", "rbs_presence_fraction", "codon_usage_expected_conditional_fraction"]:
            if row.get(key):
                value = float(row[key])
                if not math.isfinite(value) or not -.0000001 <= value <= 1.0000001:
                    raise AssertionError(f"Invalid proportion {key}: {value}")
        if row["start_codon"] == "ATG" and row["conditional_start_conservation"]:
            raise AssertionError("ATG conditional comparison must be NA")
        counts = json.loads(row["codon_counts_json"])
        if not math.isclose(sum(counts.values()), float(row["effective_denominator"]), abs_tol=1e-7):
            raise AssertionError("Codon counts disagree with valid denominator")
        total = float(row["same_amino_acid_denominator"])
        if row["conditional_start_conservation"] and not math.isclose(float(row["conditional_start_conservation"]), counts.get(row["start_codon"], 0)/total):
            raise AssertionError("Conditional rate calculation mismatch")
    for identifier in evaluated:
        candidate = root / "candidates" / identifier
        records = list(SeqIO.parse(candidate / "window_45bp.fna", "fasta"))
        if not records or any(len(r) != 45 for r in records):
            raise AssertionError("Window must contain exactly 45 reference-anchored columns")
        for row in read_tsv(candidate / "base_conservation.tsv"):
            frequencies = [float(row[f"frequency_{b}"]) for b in "ACGT" if row[f"frequency_{b}"]]
            if frequencies and not math.isclose(sum(frequencies), 1, abs_tol=1e-7):
                raise AssertionError("Base frequencies do not sum to 1")
        for path in candidate.glob("matched_*.tsv"):
            for control in read_tsv(path):
                if (control["locus_tag"], control["cds_codon_position"]) in forbidden:
                    raise AssertionError("Candidate leaked into background")
        for name in ["comparison.svg", "comparison.png"]:
            if (candidate / name).stat().st_size < 1000:
                raise AssertionError("Missing or empty figure")
    return {"passed": True, "n_candidates": len(ids), "n_evaluated_candidates": len(evaluated), "n_summary_rows": len(summary), "n_genomes": len(read_tsv(root / "genomes_used.tsv")), "checks": ["candidate_counts", "proportion_ranges", "ATG_NA", "codon_denominators", "conditional_rates", "45bp_windows", "base_frequency_sums", "background_exclusion", "figure_files"]}


if __name__ == "__main__":
    result = validate(sys.argv[1])
    print(json.dumps(result, indent=2))
    (Path(sys.argv[1]) / "validation_checks.json").write_text(json.dumps(result, indent=2))
