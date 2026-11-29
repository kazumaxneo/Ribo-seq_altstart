"""Ribo-seq signal, candidate ORF and sequence views along one genomic axis."""

from textwrap import shorten

import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.patches import FancyArrow
from matplotlib.ticker import FuncFormatter, MaxNLocator

from .genetic_code import BACTERIAL_CODE, STARTS


STOP_CODONS = frozenset(BACTERIAL_CODE.stop_codons)
BASES = set("ACGT")
COMPLEMENT = str.maketrans("ACGTRYMKBDHVN", "TGCAYRKMVHDBN")
TREATED = "#236a94"
CONTROL = "#8793a2"
PROCESSED = "#20837b"
ANNOTATED = "#516984"
CANDIDATE = "#981f54"
DOMAIN_COLORS = {"retained": "#216974", "truncated": "#99540b", "lost": "#596477"}


def frame_orfs(sequence, left, right, strand, contig_length, min_codons=20):
    """Yield the first start to the next stop in each complete frame segment."""
    oriented = sequence if strand == 1 else sequence.translate(COMPLEMENT)[::-1]
    origin = left - 1 if strand == 1 else contig_length - right
    for phase in range(3):
        start = None
        for i in range((phase - origin) % 3, len(oriented) - 2, 3):
            codon = oriented[i:i + 3]
            if codon in STOP_CODONS or set(codon) - BASES:
                if codon in STOP_CODONS and start is not None and (i - start) // 3 >= min_codons:
                    if strand == 1:
                        yield phase, left + start, left + i + 2
                    else:
                        yield phase, right - start, right - i - 2
                start = None
            elif start is None and codon in STARTS:
                start = i


def arrow(ax, start, end, lane, color, height=.43, zorder=3):
    length = end - start
    if length:
        ax.add_patch(FancyArrow(start, lane, length, 0, width=height,
                                head_width=height * 1.5, head_length=min(abs(length) * .28, 42),
                                length_includes_head=True, color=color, linewidth=0, zorder=zorder))


def start_line(ax, position):
    ax.axvline(position, color=CANDIDATE, linewidth=1.2, linestyle=(0, (3, 3)), zorder=5)


def style_signal(ax, ylabel):
    ax.set_ylabel(ylabel, fontsize=9, labelpad=10)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
    ax.grid(axis="y", color="#e5e8ed", linewidth=.7)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(axis="x", bottom=False, labelbottom=False)


def raw_signal(ax, positions, offsets, treated, control):
    for values, color, label in [(control, CONTROL, "Untreated"), (treated, TREATED, "Drug treated")]:
        if values is not None:
            ax.step(positions, values[offsets], where="mid", color=color, linewidth=.9, label=label)


def coding_segments(gene, first_aa, last_aa, along_cds):
    """Project inclusive protein coordinates onto contiguous coding segments."""
    positions = gene.positions[(first_aa - 1) * 3:last_aa * 3]
    if not positions:
        return
    first = previous = along_cds(positions[0] + 1)
    for base in positions[1:]:
        coordinate = along_cds(base + 1)
        if coordinate - previous != gene.strand:
            yield min(first, previous) - .5, max(first, previous) + .5
            first = coordinate
        previous = coordinate
    yield min(first, previous) - .5, max(first, previous) + .5


def plot_domains(ax, gene, projections, start, along_cds):
    ax.set_title("Protein domains and motifs", loc="left", fontsize=10, fontweight="bold", pad=5)
    ax.set_ylim(max(1, len(projections)) - .32, -.86)
    ax.set_yticks([])
    ax.spines[["top", "left", "right"]].set_visible(False)
    start_line(ax, start)
    if not projections:
        ax.text(.015, .42, "No matches in InterProScan results", transform=ax.transAxes,
                va="center", fontsize=9, color=CONTROL)
        return

    for lane, projection in enumerate(projections):
        hit, status = projection.hit, projection.status
        color = DOMAIN_COLORS[status]
        if lane % 2 == 0:
            ax.axhspan(lane - .68, lane + .32, color="#f7f8fa", zorder=0)
        for lo, hi in coding_segments(gene, 1, len(gene.aa), along_cds):
            ax.hlines(lane, lo, hi, color="#d2dae3", linewidth=1, zorder=1)
        for lo, hi in coding_segments(gene, hit.start, min(hit.end, projection.start_aa - 1), along_cds):
            ax.broken_barh([(lo, hi - lo)], (lane - .16, .32), facecolor="#e4e8ed",
                           edgecolor="#7b8594", linewidth=.65, hatch="///", zorder=3)
        if projection.retained_aa:
            for lo, hi in coding_segments(gene, projection.retained_start, hit.end, along_cds):
                ax.broken_barh([(lo, hi - lo)], (lane - .16, .32), facecolor=color, linewidth=0, zorder=3)
        name = shorten(hit.label, width=72, placeholder="…")
        label = f"{name}  ·  {hit.interpro or hit.accession}  ·  aa {hit.start}–{hit.end}"
        badge = status.capitalize()
        if status == "truncated":
            badge += f" ({projection.retained_aa}/{hit.end - hit.start + 1} aa retained)"
        coordinates = ax.get_yaxis_transform()
        ax.text(.008, lane - .29, label, transform=coordinates, va="bottom", fontsize=8.3,
                color="#242b37", zorder=7, backgroundcolor="white")
        ax.text(.992, lane - .29, badge, transform=coordinates, ha="right", va="bottom",
                fontsize=8.3, weight="bold", color=color, zorder=7, backgroundcolor="white")


def plot_peak(row, gene, record, processed, treated, control, outfile, flank_fraction, zoom_nt, domains=None):
    dna = str(record.seq).upper()
    circular = record.annotations.get("topology") == "circular"
    n = len(dna)
    strand = gene.strand
    annotated_start = gene.genome_position(0)
    stop_end = gene.positions[-1] + 1
    actual_start = int(row["genome_position"])
    actual_summit = int(row["peak_position"])

    def genome_coordinate(position):
        return (position - 1) % n + 1

    def along_cds(position):
        if circular and strand * (position - annotated_start) < 0:
            return position + strand * n
        return position

    start, stop_end = along_cds(actual_start), along_cds(stop_end)
    shift_to_summit = actual_summit - actual_start
    if circular:
        shift_to_summit = (shift_to_summit + n // 2) % n - n // 2
    summit = start + shift_to_summit
    coverage = row.get("signal_kind") == "footprint-coverage"
    if coverage:
        region_lo = summit + int(row["peak_left"]) - actual_summit
        region_hi = summit + int(row["peak_right"]) - actual_summit
    else:
        region_lo = region_hi = summit
    span = abs(stop_end - annotated_start) + 1
    flank = round(span * flank_fraction)
    if circular:
        flank = min(flank, (n - span) // 2)
    left, right = min(annotated_start, stop_end) - flank, max(annotated_start, stop_end) + flank
    if not circular:
        left, right = max(left, 1), min(right, n)
    # Keep the called summit in view even when a supplied offset reaches beyond the CDS.
    left, right = min(left, region_lo), max(right, region_hi)
    positions = np.arange(left, right + 1)
    offsets = (positions - 1) % n
    frame = (start - 1) % 3 if strand == 1 else (n - start) % 3
    selected_lane = frame if strand == 1 else frame + 3
    codon_positions = [along_cds(gene.positions[3 * row["index"] + base] + 1) for base in range(3)]
    candidate_length = len(gene.aa) - row["index"]
    locus_names = (f.qualifiers.get("gene", [gene.id])[0] for f in record.features
                   if f.type == "gene" and f.qualifiers.get("locus_tag") == [gene.id])
    name = next(locus_names, gene.id)
    with_raw = treated is not None or control is not None

    height = 9.4 if with_raw else 8.0
    tracks_height = 3 if with_raw else 2.5
    track_sizes = [1.22, 1, .62, 1.62] if with_raw else [1.19, .62, 1.62]
    if domains is not None:
        domain_height = .56 + .35 * max(1, len(domains))
        track_sizes.append(domain_height / 1.2)
        tracks_height += domain_height / 1.55
        height += domain_height
    fig = Figure(figsize=(12.7, height), facecolor="white")
    FigureCanvasAgg(fig)
    layout = fig.add_gridspec(2, 1, height_ratios=[tracks_height, 1],
                             left=.108, right=.962, top=.88, bottom=.111, hspace=.32)
    overview = layout[0].subgridspec(len(track_sizes), 1, height_ratios=track_sizes, hspace=.18)
    detail = layout[1].subgridspec(2, 1, height_ratios=[1, .88], hspace=.045)
    main = fig.add_subplot(overview[0])
    corrected = fig.add_subplot(overview[1], sharex=main) if with_raw else main
    cds = fig.add_subplot(overview[2 if with_raw else 1], sharex=main)
    frames = fig.add_subplot(overview[3 if with_raw else 2], sharex=main)
    axis_with_genome_labels = frames
    if domains is not None:
        axis_with_genome_labels = fig.add_subplot(overview[-1], sharex=main)
        plot_domains(axis_with_genome_labels, gene, domains, start, along_cds)
        frames.tick_params(axis="x", bottom=False, labelbottom=False)
        frames.spines["bottom"].set_visible(False)
    zoom = fig.add_subplot(detail[0])
    bases = fig.add_subplot(detail[1], sharex=zoom)

    fig.text(.108, .949, f"{name} | Internal start candidate", size=23, weight="bold", color="#242b37")
    fig.text(.109, .913, f"{row['peak_id']}  /  {gene.contig}  /  {'forward' if strand == 1 else 'reverse'} strand", size=10, color="#485466")
    fig.text(.962, .95, f"{row['start_codon']}  ·  {actual_start:,} bp", ha="right", size=13, weight="bold", color=CANDIDATE)

    raw_label = "Footprint\ncoverage" if coverage else "Input signal"
    processed_label = "Processed\ncoverage" if coverage else "Processed signal"
    if with_raw:
        raw_signal(main, positions, offsets, treated, control)
        main.legend(loc="upper left", frameon=False, ncol=2, handlelength=1.4)
        style_signal(main, raw_label)
    corrected.axhline(0, color=CONTROL, linewidth=.8, linestyle=(0, (2, 2)))
    corrected.plot(positions, processed[offsets], color=PROCESSED, linewidth=1)
    corrected.scatter([summit], [processed[actual_summit - 1]], color=CANDIDATE, s=17, zorder=6)
    style_signal(corrected, processed_label)
    if coverage:
        for ax in {main, corrected, zoom}:
            ax.axvspan(region_lo - .5, region_hi + .5, color="#d8eeeb", alpha=.65, linewidth=0, zorder=0)
    for ax in {main, corrected, cds, frames}:
        start_line(ax, start)
    for ax in {main, corrected}:
        ax.axvline(annotated_start, color=ANNOTATED, linewidth=1, linestyle=(0, (2, 3)), alpha=.7)

    arrow(cds, annotated_start, stop_end, 0, ANNOTATED)
    cds.set(ylim=(-.68, 1.03), yticks=[0], yticklabels=["Annotated CDS"])
    cds.text((annotated_start + stop_end) / 2, 0, f"Full length ({len(gene.aa)} aa)",
             ha="center", va="center", color="white", fontsize=9, weight="bold", zorder=6)
    cds.text(annotated_start, .48, "Annotated start", ha="center", va="bottom", fontsize=8, color=ANNOTATED)
    cds.spines[:].set_visible(False)
    cds.tick_params(axis="both", length=0, labelbottom=False)

    region = "".join(dna[i] for i in offsets)
    for direction in (1, -1):
        for phase, a, b in frame_orfs(region, left, right, direction, n):
            arrow(frames, a, b, phase if direction == 1 else phase + 3, "#bfcbd8", height=.34)
    for lane in range(0, 6, 2):
        frames.axhspan(lane - .5, lane + .5, color="#f7f8fa", zorder=0)
    arrow(frames, start, stop_end, selected_lane, CANDIDATE, height=.53, zorder=6)
    if abs(stop_end - start) / max(1, right - left) > .28:
        frames.text((start + stop_end) / 2, selected_lane, f"Internal ORF ({candidate_length} aa)",
                    ha="center", va="center", color="white", fontsize=8.5, weight="bold", zorder=7)
    else:
        fig.text(.962, .913, f"Candidate ORF: {candidate_length} aa", ha="right", size=9, color=CANDIDATE)
    frames.set(ylim=(5.55, -.55), yticks=range(6), yticklabels=["+1", "+2", "+3", "−1", "−2", "−3"])
    frames.set_ylabel("Six frames", fontsize=9)
    frames.tick_params(axis="y", length=0)
    frames.get_yticklabels()[selected_lane].set(color=CANDIDATE, weight="bold")
    axis_with_genome_labels.set_xlabel(f"Genome position (1-based)  /  CDS with {flank_fraction:.1%} flanks per side where available", fontsize=9)
    axis_with_genome_labels.xaxis.set_major_locator(MaxNLocator(nbins=7, integer=True))
    axis_with_genome_labels.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{genome_coordinate(round(x)):,}"))
    frames.spines[["top", "left", "right"]].set_visible(False)
    frames.set_xlim(left, right)

    zoom_left, zoom_right = min(start - zoom_nt, region_lo - 2), max(start + zoom_nt, region_hi + 2)
    if not circular:
        zoom_left, zoom_right = max(1, zoom_left), min(n, zoom_right)
    zoom_positions = np.arange(zoom_left, zoom_right + 1)
    zoom_offsets = (zoom_positions - 1) % n
    for ax in (zoom, bases):
        for pos in codon_positions:
            ax.axvspan(pos - .5, pos + .5, color="#f3dee7", linewidth=0, zorder=0)
        start_line(ax, start)
    if with_raw:
        raw_signal(zoom, zoom_positions, zoom_offsets, treated, control)
        style_signal(zoom, raw_label)
    else:
        zoom.axhline(0, color=CONTROL, linewidth=.8, linestyle=(0, (2, 2)))
        zoom.plot(zoom_positions, processed[zoom_offsets], color=PROCESSED, linewidth=1.2, marker=".", markersize=3)
        style_signal(zoom, processed_label)
    if not coverage or not with_raw:
        summit_track = treated if treated is not None else control if control is not None else processed
        zoom.scatter([summit], [summit_track[actual_summit - 1]], color=CANDIDATE, s=19, zorder=6)
    zoom.set_title("Peak and genomic sequence", loc="left", fontsize=10, weight="bold")
    zoom.set_xlim(zoom_left - .5, zoom_right + .5)
    bases.set(ylim=(-.45, 1.6), yticks=[1, 0], yticklabels=["Reference (+)", "Coding (−) ←" if strand == -1 else "Coding (+) →"])
    if len(zoom_positions) <= 81:
        text_size = min(9, 400 / len(zoom_positions))
        for pos, idx in zip(zoom_positions, zoom_offsets):
            base = dna[idx]
            coding_base = base if strand == 1 else base.translate(COMPLEMENT)
            bases.text(pos, 1, base, fontsize=text_size, ha="center", va="center", color="#485466")
            bases.text(pos, 0, coding_base, fontsize=text_size, ha="center", va="center", zorder=6,
                       weight="bold" if pos in codon_positions else "normal",
                       color=CANDIDATE if pos in codon_positions else "#242b37")
    else:
        for pos in codon_positions:
            base = dna[genome_coordinate(pos) - 1]
            bases.text(pos, 0, base if strand == 1 else base.translate(COMPLEMENT), fontsize=7,
                       ha="center", va="center", color=CANDIDATE, zorder=6)
    coordinates = sorted({zoom_left, start, zoom_right})
    bases.set_xticks(coordinates, [f"{genome_coordinate(p):,}" for p in coordinates])
    bases.spines[:].set_visible(False)
    bases.tick_params(axis="both", length=0, labelsize=8)
    caption = ("Teal shading shows the coverage peak region. The dashed line marks the candidate codon."
               if coverage else "Pale arrows show complete predicted ORFs of at least 20 aa. Arrows point in the translation direction.")
    if domains:
        caption += "\nHatched domain segments lie before the candidate start."
    fig.text(.108, .048, caption, size=8.5, color="#485466")
    fig.savefig(outfile, dpi=160, facecolor="white")
