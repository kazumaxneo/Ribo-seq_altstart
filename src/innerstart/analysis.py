"""Explicit denominators, species weights and matched descriptive controls."""
import json
from collections import Counter, defaultdict
import numpy as np
from Bio.Seq import Seq

BASES = set("ACGT")


def amino(codon):
    return str(Seq(codon).translate(table=11)) if len(codon) == 3 and not set(codon) - BASES else None


def ratio(numerator, denominator):
    return numerator / denominator if denominator else None


def rbs(upstream, motif="AGGAGG", max_mismatches=1, min_spacer=4, max_spacer=14):
    """Heuristic SD-like hexamer; spacer is bases between motif end and start."""
    hits = []
    for i in range(len(upstream) - len(motif) + 1):
        segment = upstream[i:i+len(motif)]
        spacer = len(upstream) - i - len(motif)
        if set(segment) - BASES or not min_spacer <= spacer <= max_spacer:
            continue
        mismatches = sum(a != b for a, b in zip(segment, motif))
        if mismatches <= max_mismatches:
            hits.append((mismatches, spacer, segment))
    return min(hits) if hits else None


def observe(aligned, codons, col, peers, local_radius=2, min_local_coverage=.6):
    observations = []
    width = len(aligned["REF"])
    for acc in peers:
        codon = codons[acc][col*3:col*3+3]
        reason = ""
        if "-" in codon:
            reason = "gap"
        elif amino(codon) is None:
            reason = "ambiguous_bases"
        elif amino(codon) == "*":
            reason = "stop_codon"
        else:
            left, right = max(0, col-local_radius), min(width, col+local_radius+1)
            local = aligned[acc][left:right]
            if sum(x != "-" for x in local)/len(local) < min_local_coverage:
                reason = "poor_local_alignment"
        observations.append({"accession": acc, "species": peers[acc]["species"], "codon": codon, "amino_acid": amino(codon), "exclusion": reason})
    return observations


def summarize(observations, reference_codon, unit="sequence"):
    valid = [o for o in observations if not o["exclusion"]]
    counts_by_species = Counter(o["species"] for o in valid)
    def weight(o):
        return 1/counts_by_species[o["species"]] if unit == "species" else 1
    counts = Counter()
    for o in valid:
        counts[o["codon"]] += weight(o)
    total = sum(counts.values())
    aa = amino(reference_codon)
    same = sum(n for c, n in counts.items() if amino(c) == aa)
    exact = counts[reference_codon]
    startable = sum(n for c, n in counts.items() if c in {"ATG", "GTG", "TTG"})
    out = {"n_orthologs": len(observations), "n_valid_sequences": len(valid), "n_valid_species": len(counts_by_species), "effective_denominator": total, "same_amino_acid_denominator": same, "amino_acid_conservation": ratio(same, total), "start_codon_conservation": ratio(exact, total), "start_compatible_fraction": ratio(startable, total), "conditional_start_conservation": ratio(exact, same) if reference_codon != "ATG" else None, "synonymous_alternative_fraction": ratio(same-exact, same) if reference_codon != "ATG" else None, "codon_counts_json": json.dumps(dict(sorted(counts.items())), sort_keys=True), "excluded_counts_json": json.dumps(dict(Counter(o["exclusion"] for o in observations if o["exclusion"])), sort_keys=True), "evaluation": "amino_acid_confounded_ATG" if reference_codon == "ATG" else "synonymous_codon_comparison"}
    return out


def window_data(gene, index, aligned, codons, columns, peers):
    """15 reference-anchored codons; native ungapped sequence used for RBS."""
    refcols = [columns[j] if 0 <= j < len(columns) else None for j in range(index-7, index+8)]
    windows, native, rbs_rows = {}, {}, []
    for acc in ["REF", *peers]:
        windows[acc] = "".join(codons[acc][c*3:c*3+3] if c is not None else "---" for c in refcols)
        center = columns[index]
        n_before = sum(x != "-" for x in aligned[acc][:center]) * 3
        ungapped = codons[acc].replace("-", "")
        upstream = ungapped[max(0, n_before-21):n_before]
        valid_center = amino(codons[acc][center*3:center*3+3]) is not None
        eligible = valid_center and len(upstream) == 21 and not set(upstream)-BASES
        hit = rbs(upstream) if eligible else None
        native[acc] = upstream
        rbs_rows.append({"accession": acc, "species": "reference" if acc == "REF" else peers[acc]["species"], "eligible": int(eligible), "upstream_21bp_native": upstream, "sd_like_present": int(bool(hit)) if eligible else None, "mismatches": hit[0] if hit else None, "spacer_nt": hit[1] if hit else None, "motif": hit[2] if hit else None})
    reference = windows["REF"]
    position_rows = []
    valid_peers = list(peers)
    # Each position re-normalizes species weights among sequences valid there.
    for unit in ["sequence", "species"]:
        for j in range(45):
            valid = [a for a in valid_peers if windows[a][j] in BASES]
            spn = Counter(peers[a]["species"] for a in valid)
            weights = {a: 1/spn[peers[a]["species"]] if unit == "species" else 1 for a in valid}
            total = sum(weights.values())
            counts = {b: sum(weights[a] for a in valid if windows[a][j] == b) for b in "ACGT"}
            position_rows.append({"unit": unit, "relative_nt": j-21, "reference_base": reference[j], "n_valid_sequences": len(valid), "n_valid_species": len(spn), "effective_denominator": total, "reference_base_conservation": ratio(counts.get(reference[j], 0), total) if reference[j] in BASES else None, **{f"frequency_{b}": ratio(counts[b], total) for b in "ACGT"}})
    codon_rows = []
    for unit in ["sequence", "species"]:
        for j in range(15):
            ref = reference[j*3:j*3+3]
            if amino(ref) is None:
                continue
            obs = [{"accession": a, "species": peers[a]["species"], "codon": windows[a][j*3:j*3+3], "exclusion": "invalid_codon" if amino(windows[a][j*3:j*3+3]) in {None, "*"} else ""} for a in peers]
            summary = summarize(obs, ref, unit)
            # This local metric applies to every codon, not only initiation-compatible ones.
            summary["same_amino_acid_different_codon_fraction"] = ratio(sum((1 / Counter(o["species"] for o in obs if not o["exclusion"])[o["species"]] if unit == "species" else 1) for o in obs if not o["exclusion"] and amino(o["codon"]) == amino(ref) and o["codon"] != ref), summary["same_amino_acid_denominator"])
            is_initiator = index - 7 + j == 0
            summary["reference_is_annotated_initiator"] = int(is_initiator)
            if is_initiator:
                # The annotated CDS initiator can decode as Met despite GTG/TTG.
                # Retain nucleotide/exact-codon metrics, omit synonymous context.
                for name in ["amino_acid_conservation", "same_amino_acid_denominator", "conditional_start_conservation", "synonymous_alternative_fraction", "same_amino_acid_different_codon_fraction"]:
                    summary[name] = None
            codon_rows.append({"unit": unit, "relative_codon": j-7, "reference_codon": ref, **summary})
    return windows, position_rows, codon_rows, rbs_rows


def rbs_summary(rows, unit):
    valid = [r for r in rows if r["accession"] != "REF" and r["eligible"]]
    spn = Counter(r["species"] for r in valid)
    weights = [1/spn[r["species"]] if unit == "species" else 1 for r in valid]
    reference = next(r for r in rows if r["accession"] == "REF")
    return {"rbs_valid_sequences": len(valid), "rbs_presence_fraction": ratio(sum(w*r["sd_like_present"] for w, r in zip(weights, valid)), sum(weights)), "reference_rbs_present": reference["sd_like_present"], "rbs_same_motif_and_spacer_fraction": ratio(sum(w for w, r in zip(weights, valid) if reference["motif"] is not None and r["motif"] == reference["motif"] and r["spacer_nt"] == reference["spacer_nt"]), sum(weights)) if reference["motif"] else None}


def match_background(target, controls, min_valid=3, aa_tolerance=.1, identity_tolerance=.1):
    if target["amino_acid_conservation"] is None:
        return []
    target_species = set(target["species_set"])
    matched = []
    for control in controls:
        if control["reference_codon"] != target["reference_codon"] or control["unit"] != target["unit"] or control["n_valid_species"] < min_valid or control["conditional_start_conservation"] is None:
            continue
        other = set(control["species_set"])
        overlap = len(target_species & other) / max(1, len(target_species | other))
        if overlap >= .8 and abs(control["amino_acid_conservation"]-target["amino_acid_conservation"]) <= aa_tolerance and abs(control["mean_ortholog_identity"]-target["mean_ortholog_identity"]) <= identity_tolerance:
            matched.append(control)
    return matched


def usage_expectation(observations, reference_codon, usage_by_accession, unit):
    """Codon-usage null for the exact same-AA panel; no independence test."""
    if reference_codon == "ATG":
        return None
    valid = [o for o in observations if not o["exclusion"]]
    spn = Counter(o["species"] for o in valid)
    eligible = [o for o in valid if amino(o["codon"]) == amino(reference_codon) and o["accession"] in usage_by_accession]
    weights = [1/spn[o["species"]] if unit == "species" else 1 for o in eligible]
    return ratio(sum(w*usage_by_accession[o["accession"]] for w, o in zip(weights, eligible)), sum(weights))
