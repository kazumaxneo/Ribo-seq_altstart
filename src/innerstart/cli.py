import argparse
import json
import logging
import platform
import random
import re
import shutil
import subprocess
from collections import Counter
from pathlib import Path
from datetime import datetime, timezone
import numpy as np
from . import __version__
from .genetic_code import STARTS, START_CODON_SYNONYMS
from .io import load_genbank, read_tsv, tsv, fasta, digest, download, fetch_assembly, opener
from .taxonomy import prepare
from .peaks import read_wig, call_peaks
from .processed import call_processed_peaks, read_signal
from .ortholog import collect, align
from .analysis import amino, observe, summarize, window_data, rbs_summary, match_background, usage_expectation

LOG = logging.getLogger("innerstart")


def json_file(path, value):
    Path(path).write_text(json.dumps(value, indent=2, ensure_ascii=False, default=str), encoding="utf-8")


def safe_id(value):
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", value) or value in {".", ".."}:
        raise ValueError(f"Unsafe identifier: {value!r}")
    return value


def check_tools():
    for tool in ["prodigal", "blastp", "makeblastdb", "mafft"]:
        if not shutil.which(tool):
            raise RuntimeError(f"Missing external tool {tool}; install environment.yml")


def demo(args):
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    assembly = fetch_assembly("GCF_000005845.2", out / "reference", genbank=True)
    soft_url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE122nnn/GSE122129/soft/GSE122129_family.soft.gz"
    sources = [{"role": "geo_metadata", "url": soft_url, "path": download(soft_url, out / "GSE122129_family.soft.gz")}]
    tracks = {}
    for role, gsm, title in [("ret", "GSM3455900", "RET_BWK"), ("control", "GSM3455899", "No_Drug_BWK")]:
        tracks[role] = {}
        for strand, label in [(1, "F"), (-1, "R")]:
            name = f"{gsm}_{title}_U00096_3_{label}.wig.gz"
            url = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3455nnn/{gsm}/suppl/{name}"
            path = download(url, out / "tracks" / name)
            tracks[role][strand] = read_wig(path)
            # Explicit accession equivalence for this demo reference assembly.
            if "U00096.3" in tracks[role][strand]:
                tracks[role][strand]["NC_000913.3"] = tracks[role][strand]["U00096.3"]
            sources.append({"role": f"{role}_{label}", "url": url, "path": path})
    genes, excluded = load_genbank(assembly[".gbff"])
    candidates, parameters = call_peaks(genes, tracks["ret"], tracks["control"], out, args.min_rpm, args.min_ratio, args.min_local, args.offset)
    tsv(out / "excluded_reference_CDS.tsv", excluded, ["locus_tag", "reason"])
    for source in sources:
        source["sha256"] = digest(source["path"])
    json_file(out / "demo_provenance.json", {"study": "GSE122129", "ret_sample": "GSM3455900", "control_sample": "GSM3455899", "reference": "GCF_000005845.2 / U00096.3", "input_level": "author_processed_P_site_RPM_not_raw_reads", "sources": sources, "peak_parameters": parameters, "n_candidates": len(candidates), "caveat": "Study BWK is BW25113 delta tolC, while authors mapped to U00096.3 (MG1655). Keep the author's coordinate reference; strain-specific alleles/deletions require separate checking. No biological replicates in this pair."})
    LOG.info("Fetched E. coli Ribo-RET: %d exploratory candidates, reference=%s", len(candidates), assembly[".gbff"])


def call_processed(args):
    out = Path(args.out)
    if out.exists() and any(out.iterdir()):
        raise FileExistsError(f"Output directory must be empty: {out}")
    contig_lengths = {}
    genes, excluded = load_genbank(args.reference, contig_lengths)
    if not genes:
        raise ValueError("No valid CDS in reference")
    tracks, sources = {}, {}
    for strand, label, path in [(1, "+", args.plus), (-1, "-", args.minus)]:
        if path:
            multiplier = -1 if strand == -1 and args.minus_is_negative else 1
            tracks[strand] = read_signal(path, contig_lengths, multiplier=multiplier)
            sources[label] = {"path": path, "sha256": digest(path), "contigs": sorted(tracks[strand]), "multiplier": multiplier}
    out.mkdir(parents=True, exist_ok=True)
    candidates, n_evaluated = call_processed_peaks(
        genes, tracks, out, min_signal=args.min_signal, min_prominence=args.min_prominence,
        prominence_window=args.prominence_window, offset=args.offset,
        peak_tolerance=args.peak_tolerance, min_codon_position=args.min_codon_position,
        signal_kind=args.signal_kind,
    )
    tsv(out / "excluded_reference_CDS.tsv", excluded, ["locus_tag", "reason"])
    json_file(out / "peak_calling.json", {
        "version": __version__, "input_level": "user_processed_signal", "sources": sources,
        "reference": {"path": args.reference, "sha256": digest(args.reference)},
        "peak_parameters": {name: getattr(args, name) for name in ["signal_kind", "min_signal", "min_prominence", "prominence_window", "offset", "peak_tolerance", "min_codon_position"]},
        "processing_note": args.processing_note,
        "uncovered_bases": "zero",
        "n_evaluated_sites": n_evaluated, "n_candidates": len(candidates),
    })
    LOG.info("Found %d candidate(s) among %d sites on supplied strands/contigs; see %s", len(candidates), n_evaluated, out / "candidates.tsv")


def plot_peaks(args):
    from Bio import SeqIO
    from .domains import DOMAIN_FIELDS, DomainProjection, read_interproscan_tsv, run_interproscan
    from .peak_plots import plot_peak

    out = Path(args.out)
    if out.exists() and any(out.iterdir()):
        raise FileExistsError(f"Output directory must be empty: {out}")
    lengths = {}
    genes, _ = load_genbank(args.reference, lengths)
    rows = read_tsv(args.candidates)
    if args.peak_id:
        wanted = set(args.peak_id)
        rows = [row for row in rows if row["peak_id"] in wanted]
        missing = wanted - {row["peak_id"] for row in rows}
        if missing:
            raise ValueError(f"Peak IDs absent from the candidate table: {', '.join(sorted(missing))}")
    if not rows:
        raise ValueError("No candidates to plot")
    validate_candidates(rows, genes)

    tracks = {}
    for strand, tag in [("+", "plus"), ("-", "minus")]:
        if not any(row["strand"] == strand for row in rows):
            continue
        path = getattr(args, tag)
        if not path:
            raise ValueError(f"Processed signal required for the {tag} strand; pass --{tag}")
        sign = -1 if tag == "minus" and args.minus_is_negative else 1
        tracks[strand] = {"processed": read_signal(path, lengths, multiplier=sign)}
        for kind in ["treated", "control"]:
            path = getattr(args, f"{kind}_{tag}")
            if path:
                sign = -1 if tag == "minus" and args.raw_minus_is_negative else 1
                tracks[strand][kind] = read_signal(path, lengths, multiplier=sign)

    contigs = {row["contig"] for row in rows}
    with opener(args.reference) as handle:
        records = {record.id: record for record in SeqIO.parse(handle, "genbank") if record.id in contigs}
    for row in rows:
        if not row.get("peak_position"):
            raise ValueError(f"{row['peak_id']}: peak_position is required in the candidate table from call-peaks")
        contig = row["contig"]
        if not 1 <= int(row["peak_position"]) <= lengths[contig]:
            raise ValueError(f"{row['peak_id']}: peak_position is outside reference contig {contig}")
        for kind, contig_tracks in tracks[row["strand"]].items():
            if contig not in contig_tracks:
                raise ValueError(f"{row['peak_id']}: contig {contig} is absent from the {kind} track")

    out.mkdir(parents=True, exist_ok=True)
    annotation = args.interproscan_tsv
    provenance = {}
    if args.run_interproscan:
        nextflow = shutil.which(args.nextflow)
        if not nextflow:
            raise RuntimeError("Nextflow executable not found. Install Nextflow or pass --nextflow.")
        selected = sorted({row["locus_tag"] for row in rows})
        annotation, command = run_interproscan(
            out / "interproscan", {locus: genes[locus].aa for locus in selected},
            nextflow=str(Path(nextflow).resolve()), profile=args.interproscan_profile,
            version=args.interproscan_version, data=args.interproscan_data,
            release=args.interpro_release, applications=args.interproscan_applications, cpus=args.interproscan_cpus,
        )
        provenance["command"] = command
    domain_hits = None
    if annotation:
        domain_hits = read_interproscan_tsv(annotation, {locus: gene.aa for locus, gene in genes.items()})
        provenance.update(interproscan_tsv=str(annotation), sha256=digest(annotation))
        json_file(out / "domain_annotation.json", provenance)
    summary = []
    for row in rows:
        contig = row["contig"]
        track = tracks[row["strand"]]
        domains = None
        if domain_hits is not None:
            domains = [DomainProjection(hit, row["cds_codon_position"]) for hit in domain_hits.get(row["locus_tag"], ())]
            site = dict(peak_id=row["peak_id"], locus_tag=row["locus_tag"], internal_start_aa=row["cds_codon_position"])
            if domains:
                summary.extend(dict(site, **domain.table_row()) for domain in domains)
            else:
                summary.append(dict(site, status="no_reported_match"))
        plot_peak(row, genes[row["locus_tag"]], records[contig], track["processed"][contig],
                  track.get("treated", {}).get(contig), track.get("control", {}).get(contig),
                  out / f"{row['peak_id']}.{args.format}", args.flank_fraction, args.zoom_nt, domains=domains)
    if domain_hits is not None:
        tsv(out / "domain_effects.tsv", summary, DOMAIN_FIELDS)
    LOG.info("Saved %d peak plot(s) to %s", len(rows), out)


def validate_candidates(rows, genes):
    identifiers = set()
    for row in rows:
        safe_id(row["peak_id"])
        if row["peak_id"] in identifiers:
            raise ValueError(f"Duplicate peak ID {row['peak_id']}")
        identifiers.add(row["peak_id"])
        gene = genes[row["locus_tag"]]
        index = gene.codon_index(int(row["genome_position"]))
        if index == 0 or index >= len(gene.aa):
            raise ValueError(f"Not an internal coding position: {row['peak_id']}")
        codon = gene.nt[index*3:index*3+3]
        if codon not in STARTS:
            raise ValueError(f"Not a bacterial code 11 start codon: {row['peak_id']}: {codon}")
        expected = {"start_codon": codon, "cds_codon_position": index+1, "contig": gene.contig, "strand": "+" if gene.strand == 1 else "-"}
        for key, value in expected.items():
            if row.get(key) not in {None, "", str(value), value}:
                raise ValueError(f"Candidate {row['peak_id']} has conflicting {key}")
        row.update(expected)
        row["distance_from_annotated_start_nt"] = index * 3
        row["near_annotated_start"] = int(index < 8)
        row["index"] = index
    return rows


def analyze(args):
    check_tools()
    out = Path(args.out)
    if out.exists() and any(out.iterdir()):
        raise FileExistsError(f"Output directory must be empty: {out}")
    out.mkdir(parents=True, exist_ok=True)
    genes, excluded = load_genbank(args.reference)
    if not genes:
        raise ValueError("No valid CDS in reference")
    for locus in genes:
        safe_id(locus)
    all_candidates = validate_candidates(read_tsv(args.candidates), genes)
    if not all_candidates:
        raise ValueError("No candidates supplied")
    peak_sites = {(r["locus_tag"], r["index"]) for r in all_candidates}
    candidates = all_candidates
    if args.top_per_codon:
        candidates = []
        for codon in sorted(STARTS):
            group = [r for r in all_candidates if r["start_codon"] == codon]
            candidates.extend(sorted(group, key=lambda row: -float(row.get("peak_signal") or row.get("ret_rpm") or 0))[:args.top_per_codon])
    manifest = read_tsv(args.genomes)
    if not manifest:
        raise ValueError("Empty genome manifest")
    seen = set()
    for row in manifest:
        safe_id(row["accession"])
        if row["accession"] in seen:
            raise ValueError(f"Duplicate genome {row['accession']}")
        seen.add(row["accession"])
        if row.get("gtdb_release") != args.release:
            raise ValueError("Manifest release mismatch; run prepare with the intended GTDB release")
    # Explicit species exclusion prevents reference strain/species inflating metrics.
    if args.exclude_species:
        manifest = [r for r in manifest if r["species"] not in args.exclude_species]
    if not manifest:
        raise ValueError("No genomes remain after species exclusion")
    tsv(out / "genomes_used.tsv", manifest)
    tsv(out / "reference_CDS_exclusions.tsv", excluded, ["locus_tag", "reason"])
    if args.reuse_searches:
        previous = json.loads((Path(args.reuse_searches) / "run.json").read_text())
        if previous["input_sha256"]["reference"] != digest(args.reference) or previous["genome_sha256"] != {r["accession"]: digest(r["genome_path"]) for r in manifest}:
            raise ValueError("Reuse rejected: reference/genome hashes differ from the completed run")
    LOG.info("Predicting genes and reciprocal full-length orthologs for %d genomes", len(manifest))
    orthologs = collect(genes, manifest, out / "orthologs", args.threads, args.min_identity, args.min_coverage, args.ambiguity_ratio, args.reuse_searches)
    candidate_loci = {r["locus_tag"] for r in candidates}
    background_loci = sorted(set(genes) - candidate_loci)
    if args.background_genes:
        background_loci = random.Random(args.seed).sample(background_loci, min(args.background_genes, len(background_loci)))
    selected_loci = sorted(candidate_loci | set(background_loci))
    all_backgrounds, targets, details = [], {}, {}
    for n, locus in enumerate(selected_loci):
        peers = orthologs.get(locus, {})
        if not peers:
            continue
        gene = genes[locus]
        LOG.info("Aligning %s (%d/%d; %d orthologs)", locus, n+1, len(selected_loci), len(peers))
        aligned, codons, columns = align(locus, gene, peers, out / "alignments" / locus, args.threads)
        mean_identity = float(np.mean([p["identity"] for p in peers.values()]))
        species_set = sorted({p["species"] for p in peers.values()})
        for index in range(1, len(gene.aa)):
            refcodon = gene.nt[index*3:index*3+3]
            if refcodon not in STARTS:
                continue
            obs = observe(aligned, codons, columns[index], peers)
            for unit in ["sequence", "species"]:
                site = {"locus_tag": locus, "cds_codon_position": index+1, "reference_codon": refcodon, "unit": unit, "mean_ortholog_identity": mean_identity, "species_set": species_set, **summarize(obs, refcodon, unit)}
                # Matching uses the species that contribute valid site observations.
                site["species_set"] = sorted({o["species"] for o in obs if not o["exclusion"]})
                if (locus, index) in peak_sites:
                    targets[(locus, index, unit)] = site
                else:
                    all_backgrounds.append(site)
            for candidate in [r for r in candidates if r["locus_tag"] == locus and r["index"] == index]:
                folder = out / "candidates" / candidate["peak_id"]
                folder.mkdir(parents=True, exist_ok=True)
                windows, bases, local_codons, rbs_rows = window_data(gene, index, aligned, codons, columns, peers)
                fasta(folder / "window_45bp.fna", windows)
                tsv(folder / "site_observations.tsv", obs, ["accession", "species", "codon", "amino_acid", "exclusion"])
                tsv(folder / "base_conservation.tsv", bases)
                tsv(folder / "codon_conservation.tsv", local_codons)
                tsv(folder / "rbs.tsv", rbs_rows)
                details[candidate["peak_id"]] = (bases, local_codons, rbs_rows)
    # Codon usage from all complete predicted CDS, once per genome.
    usage = []
    from Bio import SeqIO
    for genome in manifest:
        sequence_file = out / "orthologs" / genome["accession"] / "genes.fna"
        counts = Counter()
        # Use complete.faa IDs to enforce exactly the same CDS quality filters.
        complete = {r.id for r in SeqIO.parse(sequence_file.with_name("complete.faa"), "fasta")}
        for record in SeqIO.parse(sequence_file, "fasta"):
            if record.id in complete:
                seq = str(record.seq).upper()
                counts.update(seq[j:j+3] for j in range(3, len(seq)-3, 3))
        amino_acid_counts = Counter()
        for codon, count in counts.items():
            amino_acid_counts[amino(codon)] += count
        for codon, aa in START_CODON_SYNONYMS:
            total = amino_acid_counts[aa]
            usage.append({"accession": genome["accession"], "species": genome["species"], "codon": codon, "amino_acid": aa, "codon_count": counts[codon], "amino_acid_count": total, "within_amino_acid_frequency": counts[codon]/total if total else None})
    tsv(out / "genome_codon_usage.tsv", usage)
    tsv(out / "background_sites.tsv", [{**r, "species_set": json.dumps(r["species_set"])} for r in all_backgrounds])
    summaries, integration = [], []
    from .plots import panels
    for candidate in candidates:
        key = (candidate["locus_tag"], candidate["index"])
        for unit in ["sequence", "species"]:
            target = targets.get((*key, unit))
            metadata = {k: v for k, v in candidate.items() if k != "index"}
            if target is None:
                summaries.append({**metadata, "unit": unit, "status": "no_accepted_orthologs", "n_genomes_screened": len(manifest), "n_orthologs_excluded": len(manifest), **summarize([], candidate["start_codon"], unit)})
                continue
            same = match_background(target, [r for r in all_backgrounds if r["locus_tag"] == key[0]], args.min_background_species, args.aa_tolerance, args.identity_tolerance)
            genome = match_background(target, all_backgrounds, args.min_background_species, args.aa_tolerance, args.identity_tolerance)
            row = {**metadata, "unit": unit, "status": "evaluated", "n_genomes_screened": len(manifest), "n_orthologs_excluded": len(manifest)-target["n_orthologs"], **{k: v for k, v in target.items() if k not in {"species_set", "reference_codon"}}}
            for name, matched in [("same_CDS", same), ("genome_sample", genome)]:
                values = [r["conditional_start_conservation"] for r in matched]
                mean = float(np.mean(values)) if values else None
                row[f"background_{name}_n"] = len(values)
                row[f"background_{name}_conditional_mean"] = mean
                row[f"difference_from_{name}"] = target["conditional_start_conservation"]-mean if mean is not None and target["conditional_start_conservation"] is not None else None
                tsv(out / "candidates" / candidate["peak_id"] / f"matched_{name}_{unit}.tsv", [{**r, "species_set": json.dumps(r["species_set"])} for r in matched], list(all_backgrounds[0]) if all_backgrounds else [])
            bases, local_codons, rbs_rows = details[candidate["peak_id"]]
            row.update(rbs_summary(rbs_rows, unit))
            site_observations = read_tsv(out / "candidates" / candidate["peak_id"] / "site_observations.tsv")
            usage_values = {r["accession"]: r["within_amino_acid_frequency"] for r in usage if r["codon"] == candidate["start_codon"] and r["within_amino_acid_frequency"] is not None}
            expected = usage_expectation(site_observations, candidate["start_codon"], usage_values, unit)
            row["codon_usage_expected_conditional_fraction"] = expected
            row["difference_from_codon_usage_expectation"] = target["conditional_start_conservation"] - expected if expected is not None and target["conditional_start_conservation"] is not None else None
            summaries.append(row)
            if unit == "species":
                folder = out / "candidates" / candidate["peak_id"]
                panels(candidate, target, bases, local_codons, same, folder)
                integration.append({"peak_id": candidate["peak_id"], "contig": candidate["contig"], "genome_position_1based": candidate["genome_position"], "strand": candidate["strand"], "panel_svg": str((folder / "comparison.svg").relative_to(out)), "data_directory": str(folder.relative_to(out)), "species_conditional_conservation": target["conditional_start_conservation"], "difference_from_same_CDS": row["difference_from_same_CDS"]})
    fields = list(dict.fromkeys(k for row in summaries for k in row))
    tsv(out / "summary.tsv", summaries, fields)
    tsv(out / "integration.tsv", integration)
    versions = {}
    for tool, opt in [("blastp", "-version"), ("mafft", "--version"), ("prodigal", "-v")]:
        proc = subprocess.run([tool, opt], capture_output=True, text=True)
        versions[tool] = (proc.stdout + proc.stderr).strip()
    json_file(out / "run.json", {"version": __version__, "utc": datetime.now(timezone.utc).isoformat(), "python": platform.python_version(), "parameters": {k: v for k, v in vars(args).items() if k != "func"}, "input_sha256": {"reference": digest(args.reference), "candidates": digest(args.candidates), "genome_manifest": digest(args.genomes)}, "genome_sha256": {r["accession"]: digest(r["genome_path"]) for r in manifest}, "tools": versions, "n_input_candidates": len(all_candidates), "n_analyzed_candidates": len(candidates), "genome_background_loci": background_loci, "interpretation": "Descriptive, indirect evidence. Species weighting is not phylogenetic independence. Differences are not p-values. Synonymous fractions are observed alternatives, not substitution rates or Synplot2 tests."})
    LOG.info("Wrote %s (%d candidates)", out / "summary.tsv", len(candidates))


def main():
    parser = argparse.ArgumentParser(description="GTDB-scoped internal start-codon conservation (bacterial code 11)")
    parser.add_argument("--version", action="version", version=__version__)
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("prepare", help="Select taxonomy and resolve/download versioned genome FASTAs")
    p.add_argument("--gtdb-root", required=True)
    p.add_argument("--taxonomy", help="Explicit taxonomy TSV[.gz] override")
    p.add_argument("--release", default="232")
    p.add_argument("--rank", choices=["domain", "phylum", "class", "order", "family", "genus", "species"], required=True)
    p.add_argument("--taxon", required=True)
    p.add_argument("--max-genomes", type=int, default=0, help="0=all; deterministic genus-balanced subset otherwise")
    p.add_argument("--per-species", type=int, default=1)
    p.add_argument("--genome-manifest", help="TSV: accession,genome_path (absolute paths)")
    p.add_argument("--download", action="store_true")
    p.add_argument("--out", required=True)
    p.set_defaults(func=prepare)
    p = sub.add_parser("fetch-demo", help="Download published E. coli P-site WIGs and call exploratory inner peaks")
    p.add_argument("--out", required=True)
    p.add_argument("--min-rpm", type=float, default=10)
    p.add_argument("--min-ratio", type=float, default=5)
    p.add_argument("--min-local", type=float, default=3)
    p.add_argument("--offset", type=int, choices=range(4), help="P-site coordinate offset downstream of start, default: calibrate 0..3")
    p.set_defaults(func=demo)
    p = sub.add_parser("call-peaks", help="Call internal start candidates from user-processed, strand-specific signal")
    p.add_argument("--reference", required=True, help="GenBank reference used for the signal coordinates")
    p.add_argument("--plus", help="Processed positive-strand WIG, bedGraph, TSV or CSV (optionally .gz)")
    p.add_argument("--minus", help="Processed negative-strand WIG, bedGraph, TSV or CSV (optionally .gz)")
    p.add_argument("--minus-is-negative", action="store_true", help="Invert the entire minus track if minus-strand peaks were exported as negative values")
    p.add_argument("--min-signal", required=True, type=float, help="Positive summit height threshold in supplied signal units")
    p.add_argument("--min-prominence", type=float, default=0, help="Minimum summit prominence in supplied signal units")
    p.add_argument("--signal-kind", choices=["position", "footprint-coverage"], default="position",
                   help="Match read-end/P-site summits or regions of full-footprint coverage")
    p.add_argument("--prominence-window", type=int, help="Odd width in nt for local prominence (default: 31 for position, 101 for coverage)")
    p.add_argument("--offset", type=int, help="Position mode offset in the coding direction (default: 0)")
    p.add_argument("--peak-tolerance", type=int, help="Position mode summit tolerance in nt (default: 2)")
    p.add_argument("--min-codon-position", type=int, default=2, help="First 1-based CDS codon position to test (default: 2)")
    p.add_argument("--processing-note", help="Record pre-processing details, such as Gaussian sigma and baseline correction")
    p.add_argument("--out", required=True)
    p.set_defaults(func=call_processed)
    p = sub.add_parser("plot-peaks", help="Save Ribo-seq signal, six-frame ORFs, optional protein domains and a sequence close-up")
    p.add_argument("--reference", required=True, help="GenBank reference used for peak calling")
    p.add_argument("--candidates", required=True, help="candidates.tsv from call-peaks")
    for strand in ["plus", "minus"]:
        p.add_argument(f"--{strand}", help=f"Processed {strand}-strand signal used for call-peaks")
        p.add_argument(f"--treated-{strand}", help=f"Original drug-treated {strand}-strand signal (optional)")
        p.add_argument(f"--control-{strand}", help=f"Original untreated {strand}-strand signal (optional)")
    p.add_argument("--minus-is-negative", action="store_true", help="Invert the supplied processed minus-strand track")
    p.add_argument("--raw-minus-is-negative", action="store_true", help="Invert supplied treated and untreated minus-strand tracks")
    p.add_argument("--peak-id", action="append", help="Plot only this peak ID; repeat to select multiple candidates")
    p.add_argument("--flank-fraction", type=float, default=.05, help="Flanking sequence per side as a fraction of the CDS length (default: .05)")
    p.add_argument("--zoom-nt", type=int, default=15, help="Bases on either side of the start (default: 15)")
    p.add_argument("--format", choices=["png", "svg"], default="png")
    annotation = p.add_mutually_exclusive_group()
    annotation.add_argument("--interproscan-tsv", help="Protein InterProScan 5/6 TSV, using reference locus tags as FASTA IDs")
    annotation.add_argument("--run-interproscan", action="store_true", help="Run local InterProScan 6 before plotting")
    p.add_argument("--nextflow", default="nextflow", help="Nextflow executable for --run-interproscan")
    p.add_argument("--interproscan-profile", default="docker", help="Nextflow execution profile for InterProScan (default: docker)")
    p.add_argument("--interproscan-version", default="6.0.0", help="InterProScan 6 workflow revision (default: 6.0.0)")
    p.add_argument("--interpro-release", default="108.0", help="InterPro data release for the workflow (default: 108.0)")
    p.add_argument("--interproscan-data", help="InterProScan database directory (default: download under the output directory)")
    p.add_argument("--interproscan-applications", default="Pfam,PROSITE-profiles,PROSITE-patterns",
                   help="Comma-separated InterProScan applications (default: Pfam,PROSITE-profiles,PROSITE-patterns)")
    p.add_argument("--interproscan-cpus", type=int, default=2, help="Threads per InterProScan task (default: 2)")
    p.add_argument("--out", required=True)
    p.set_defaults(func=plot_peaks)
    p = sub.add_parser("analyze", help="Reciprocal orthologs, codon alignments, descriptive controls and figures")
    p.add_argument("--reference", required=True, help="Annotated complete reference GenBank[.gz], bacterial code 11")
    p.add_argument("--candidates", required=True)
    p.add_argument("--genomes", required=True, help="GTDB manifest from prepare")
    p.add_argument("--release", default="232")
    p.add_argument("--exclude-species", action="append", help="Exact GTDB species string; repeatable")
    p.add_argument("--out", required=True)
    p.add_argument("--threads", type=int, default=4, help="BLAST database search and MAFFT threads")
    p.add_argument("--reuse-searches", help="Reuse Prodigal/BLAST files from a completed result directory, after reference/genome SHA256 checks")
    p.add_argument("--min-identity", type=float, default=.35)
    p.add_argument("--min-coverage", type=float, default=.8)
    p.add_argument("--ambiguity-ratio", type=float, default=.9)
    p.add_argument("--background-genes", type=int, default=50, help="Additional random genes for genome controls; 0=all genes")
    p.add_argument("--seed", type=int, default=1729)
    p.add_argument("--top-per-codon", type=int, default=0, help="Optional smoke-test subset; 0=all input candidates. All input peak sites remain excluded from controls.")
    p.add_argument("--min-background-species", type=int, default=3)
    p.add_argument("--aa-tolerance", type=float, default=.1)
    p.add_argument("--identity-tolerance", type=float, default=.1)
    p.set_defaults(func=analyze)
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    if args.command == "call-peaks":
        if not (args.plus or args.minus) or (args.minus_is_negative and not args.minus):
            parser.error("call-peaks needs --plus or --minus; --minus-is-negative needs --minus")
        coverage = args.signal_kind == "footprint-coverage"
        if coverage and (args.offset is not None or args.peak_tolerance is not None):
            parser.error("--offset and --peak-tolerance apply only to position mode")
        if args.prominence_window is None:
            args.prominence_window = 101 if coverage else 31
        args.offset = 0 if args.offset is None else args.offset
        args.peak_tolerance = (0 if coverage else 2) if args.peak_tolerance is None else args.peak_tolerance
        if not np.isfinite(args.min_signal) or args.min_signal <= 0 or not np.isfinite(args.min_prominence) or args.min_prominence < 0:
            parser.error("--min-signal must be finite and positive; --min-prominence must be finite and non-negative")
        if args.prominence_window < 3 or args.prominence_window % 2 == 0:
            parser.error("--prominence-window must be an odd integer of at least 3")
        if args.peak_tolerance < 0 or args.min_codon_position < 2:
            parser.error("--peak-tolerance must be non-negative; --min-codon-position must be at least 2")
    if args.command == "plot-peaks":
        if not 0 <= args.flank_fraction <= 1 or not 2 <= args.zoom_nt <= 40:
            parser.error("--flank-fraction must be between 0 and 1; --zoom-nt must be between 2 and 40")
        if args.interproscan_cpus < 1:
            parser.error("--interproscan-cpus must be positive")
    if getattr(args, "threads", 1) < 1 or getattr(args, "background_genes", 0) < 0 or getattr(args, "top_per_codon", 0) < 0:
        parser.error("threads must be positive and subset sizes non-negative")
    for option in ["min_identity", "min_coverage", "ambiguity_ratio", "aa_tolerance", "identity_tolerance"]:
        if hasattr(args, option) and not 0 <= getattr(args, option) <= 1:
            parser.error(f"{option} must be between 0 and 1")
    args.func(args)


if __name__ == "__main__":
    main()
