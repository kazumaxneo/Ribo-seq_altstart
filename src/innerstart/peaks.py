"""Conservative exploratory candidates from strand-specific P-site RPM WIGs."""
from collections import defaultdict
import numpy as np
from .genetic_code import STARTS
from .io import opener, tsv


def read_wig(path):
    tracks = defaultdict(dict)
    for chrom, start, end, value in wig_intervals(path):
        for pos in range(start, end):
            tracks[chrom][pos + 1] = abs(value)
    return tracks


def wig_intervals(path):
    """Read WIG values with their sign and yield zero-based half-open intervals."""
    chrom, pos, step, span = None, 0, 1, 1
    fixed = False
    with opener(path) as handle:
        for line in handle:
            line = line.strip()
            if not line or line.startswith(("#", "track", "browser")):
                continue
            if line.startswith(("variableStep", "fixedStep")):
                fixed = line.startswith("fixedStep")
                params = dict(x.split("=", 1) for x in line.split()[1:])
                chrom = params["chrom"]
                span = int(params.get("span", 1))
                step = int(params.get("step", 1))
                pos = int(params.get("start", 1))
                continue
            if chrom is None:
                raise ValueError(f"Missing WIG header in {path}")
            if fixed:
                value = float(line)
            else:
                p, v = line.split()
                pos, value = int(p), float(v)
            yield chrom, pos - 1, pos - 1 + span, value
            if fixed:
                pos += step


def track_for(tracks, contig):
    if contig in tracks:
        return tracks[contig]
    # Only known accession formatting aliases; never silently remap chromosomes.
    aliases = [contig.replace(".", "_"), contig.split(".")[0]]
    matches = [tracks[x] for x in aliases if x in tracks]
    if len(matches) == 1:
        return matches[0]
    raise ValueError(f"Reference contig {contig} absent from WIG {list(tracks)}")


def signal(track, gene, offset, index):
    nucleotide = index * 3 + offset
    if not 0 <= nucleotide < len(gene.positions):
        return 0.0
    return track.get(gene.positions[nucleotide] + 1, 0.0)


def call_peaks(genes, treated, control, out, min_rpm=10, min_ratio=5, min_local=3, offset=None):
    if offset is None:
        scores = {off: sum(signal(track_for(treated[g.strand], g.contig), g, off, 0) for g in genes.values()) for off in range(4)}
        offset = max(range(0, 4), key=lambda x: scores[x])
    else:
        scores = {}
    candidates, evaluated = [], []
    for gene in genes.values():
        tr = track_for(treated[gene.strand], gene.contig)
        ct = track_for(control[gene.strand], gene.contig)
        for i in range(1, len(gene.aa)):
            codon = gene.nt[i*3:i*3+3]
            if codon not in STARTS:
                continue
            height = signal(tr, gene, offset, i)
            untreated = signal(ct, gene, offset, i)
            center = gene.genome_position(i) + gene.strand * offset
            neighbors = [tr.get(center + j, 0.0) for j in range(-15, 16) if abs(j) > 2]
            local = float(np.mean(neighbors))
            ratio = (height + 1) / (untreated + 1)
            enrichment = (height + 1) / (local + 1)
            accepted = height >= min_rpm and ratio >= min_ratio and enrichment >= min_local and height >= max(tr.get(center+j, 0) for j in [-1, 1])
            row = {"peak_id": f"{gene.id}_{i+1}", "locus_tag": gene.id, "contig": gene.contig, "strand": "+" if gene.strand == 1 else "-", "genome_position": gene.genome_position(i), "cds_codon_position": i+1, "start_codon": codon, "ret_rpm": height, "control_rpm": untreated, "ret_control_ratio": ratio, "local_enrichment": enrichment, "called_peak": int(accepted)}
            evaluated.append(row)
            if accepted:
                candidates.append(row)
    fields = ["peak_id", "locus_tag", "contig", "strand", "genome_position", "cds_codon_position", "start_codon", "ret_rpm", "control_rpm", "ret_control_ratio", "local_enrichment", "called_peak"]
    tsv(out / "candidates.tsv", candidates, fields)
    tsv(out / "all_internal_start_sites.tsv", evaluated, fields)
    return candidates, {"offset_nt_in_translation_direction": offset, "annotated_start_offset_scores": scores, "min_rpm": min_rpm, "min_ratio_pseudocount_1": min_ratio, "min_local_pseudocount_1": min_local, "note": "Exploratory calls from processed P-site RPM; not a replicated differential test. WIG absent positions assumed zero."}
