"""Peak calling on a user-supplied signal in its original units."""

import csv
from bisect import bisect_left, bisect_right
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks, peak_widths

from .genetic_code import STARTS
from .io import opener, tsv
from .peaks import wig_intervals


CANDIDATE_FIELDS = [
    "peak_id", "locus_tag", "contig", "strand", "genome_position",
    "cds_codon_position", "start_codon", "signal_position", "signal_at_expected_position",
    "peak_position", "peak_signal", "peak_prominence", "called_peak",
]
COVERAGE_FIELDS = ["signal_kind", "peak_left", "peak_right"]


def find_track_peaks(values, min_signal, min_prominence, window, coverage=False):
    positions, stats = find_peaks(values, height=min_signal, prominence=min_prominence, wlen=window)
    if not coverage:
        return positions, {p: (prom, p, p) for p, prom in zip(positions, stats["prominences"])}
    _, _, left, right = peak_widths(values, positions, rel_height=.5,
                                    prominence_data=(stats["prominences"], stats["left_bases"], stats["right_bases"]))
    # Integer genomic bases at or above the half-prominence contour.
    return positions, {p: (prom, int(np.ceil(lo)), int(np.floor(hi)))
                       for p, prom, lo, hi in zip(positions, stats["prominences"], left, right)}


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
                         prominence_window, offset, peak_tolerance, min_codon_position,
                         signal_kind="position"):
    """Match codons to a narrow summit or to a full-footprint coverage peak region."""
    coverage = signal_kind == "footprint-coverage"
    if coverage and offset:
        raise ValueError("Footprint coverage uses genomic peak regions without a fixed offset")
    summits = {}
    for strand, contigs in tracks.items():
        for chrom, values in contigs.items():
            summits[strand, chrom] = find_track_peaks(values, min_signal, min_prominence, prominence_window, coverage)

    evaluated, candidates = [], []
    for gene in genes.values():
        if gene.strand not in tracks or gene.contig not in tracks[gene.strand]:
            continue
        values = tracks[gene.strand][gene.contig]
        summits_sorted, peaks = summits[gene.strand, gene.contig]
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
                if coverage:
                    half_window = prominence_window // 2
                    first = bisect_left(summits_sorted, expected - half_window)
                    last = bisect_right(summits_sorted, expected + half_window)
                    matches = [p for p in summits_sorted[first:last] if peaks[p][1] <= expected <= peaks[p][2]]
                else:
                    matches = [p for p in range(expected - peak_tolerance, expected + peak_tolerance + 1) if p in peaks]
                if matches:
                    peak = min(matches, key=lambda p: (abs(p - expected), -values[p], -peaks[p][0], p))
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
                "peak_position": int(peak) + 1 if peak is not None else None,
                "peak_signal": float(values[peak]) if peak is not None else None,
                "peak_prominence": float(peaks[peak][0]) if peak is not None else None,
                "called_peak": int(peak is not None),
            }
            if coverage:
                row.update(signal_kind=signal_kind, peak_left=peaks[peak][1] + 1 if peak is not None else None,
                           peak_right=peaks[peak][2] + 1 if peak is not None else None)
            evaluated.append(row)
            if peak is not None:
                candidates.append(row)

    fields = CANDIDATE_FIELDS + (COVERAGE_FIELDS if coverage else [])
    tsv(out / "candidates.tsv", candidates, fields)
    tsv(out / "all_internal_start_sites.tsv", evaluated, fields)
    return candidates, len(evaluated)
