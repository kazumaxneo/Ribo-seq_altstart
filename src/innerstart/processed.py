"""Peak calling on a user-supplied signal in its original units."""

import csv
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks

from .io import opener, tsv
from .peaks import STARTS, wig_intervals


CANDIDATE_FIELDS = [
    "peak_id", "locus_tag", "contig", "strand", "genome_position",
    "cds_codon_position", "start_codon", "signal_position", "signal_at_expected_position",
    "peak_position", "peak_signal", "peak_prominence", "called_peak",
]


def track_format(path):
    suffixes = Path(path).suffixes
    if suffixes and suffixes[-1].lower() == ".gz":
        suffixes.pop()
    suffix = suffixes[-1].lower() if suffixes else ""
    if suffix not in {".wig", ".bedgraph", ".bg", ".tsv", ".csv"}:
        raise ValueError(f"Unsupported signal file {path}; use WIG, bedGraph, TSV or CSV (optionally .gz)")
    return suffix


def signal_intervals(path):
    suffix = track_format(path)
    if suffix == ".wig":
        yield from wig_intervals(path)
        return
    with opener(path) as source:
        if suffix in {".tsv", ".csv"}:
            reader = csv.DictReader((line.lstrip("\ufeff") for line in source), delimiter="\t" if suffix == ".tsv" else ",")
            if not {"contig", "position", "signal"}.issubset(reader.fieldnames or []):
                raise ValueError(f"{path}: expected columns contig, position, signal (position is 1-based)")
            for row in reader:
                position = int(row["position"])
                yield row["contig"], position - 1, position, float(row["signal"])
        else:
            for line in source:
                line = line.strip()
                if line and not line.startswith(("#", "track ", "browser ")):
                    chrom, start, end, value = line.split()
                    yield chrom, int(start), int(end), float(value)


def read_signal(path, contig_lengths, *, multiplier=1):
    """Expand intervals into arrays over the reference genome; uncovered bases are zero."""
    tracks, written = {}, {}
    try:
        for chrom, start, end, value in signal_intervals(path):
            if chrom not in contig_lengths:
                raise ValueError(f"contig {chrom!r} is absent from the reference GenBank")
            if not 0 <= start < end <= contig_lengths[chrom] or not np.isfinite(value):
                raise ValueError(f"invalid interval or signal for {chrom}:{start}-{end}: {value}")
            if chrom not in tracks:
                tracks[chrom] = np.zeros(contig_lengths[chrom])
                written[chrom] = np.zeros(contig_lengths[chrom], dtype=bool)
            if written[chrom][start:end].any():
                raise ValueError(f"overlapping signal intervals at {chrom}:{start}-{end}")
            tracks[chrom][start:end] = multiplier * value
            written[chrom][start:end] = True
    except (ValueError, TypeError, KeyError) as exc:
        raise ValueError(f"{path}: {exc}") from exc
    if not tracks:
        raise ValueError(f"{path}: signal file has no data records")
    return tracks


def call_processed_peaks(genes, tracks, out, *, min_signal, min_prominence,
                         prominence_window, offset, peak_tolerance, min_codon_position):
    """Match oriented internal start codons to summits from the processed tracks."""
    summits = {}
    for strand, contigs in tracks.items():
        for chrom, values in contigs.items():
            positions, properties = find_peaks(values, height=min_signal, prominence=min_prominence, wlen=prominence_window)
            summits[strand, chrom] = dict(zip(positions, properties["prominences"]))

    evaluated, candidates = [], []
    for gene in genes.values():
        if gene.strand not in tracks or gene.contig not in tracks[gene.strand]:
            continue
        values = tracks[gene.strand][gene.contig]
        peaks = summits[gene.strand, gene.contig]
        for index in range(min_codon_position - 1, len(gene.aa)):
            codon = gene.nt[index * 3:index * 3 + 3]
            if codon not in STARTS:
                continue
            position = gene.genome_position(index)
            expected = position - 1 + gene.strand * offset
            peak = None
            signal = None
            if 0 <= expected < len(values):
                signal = float(values[expected])
                matches = [p for p in range(expected - peak_tolerance, expected + peak_tolerance + 1) if p in peaks]
                if matches:
                    peak = min(matches, key=lambda p: (abs(p - expected), -values[p], -peaks[p], p))
            row = {
                "peak_id": f"{gene.id}_{index + 1}",
                "locus_tag": gene.id,
                "contig": gene.contig,
                "strand": "+" if gene.strand == 1 else "-",
                "genome_position": position,
                "cds_codon_position": index + 1,
                "start_codon": codon,
                "signal_position": expected + 1 if signal is not None else None,
                "signal_at_expected_position": signal,
                "peak_position": peak + 1 if peak is not None else None,
                "peak_signal": float(values[peak]) if peak is not None else None,
                "peak_prominence": float(peaks[peak]) if peak is not None else None,
                "called_peak": int(peak is not None),
            }
            evaluated.append(row)
            if peak is not None:
                candidates.append(row)

    tsv(out / "candidates.tsv", candidates, CANDIDATE_FIELDS)
    tsv(out / "all_internal_start_sites.tsv", evaluated, CANDIDATE_FIELDS)
    return candidates, len(evaluated)
