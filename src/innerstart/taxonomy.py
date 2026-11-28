"""GTDB taxonomy selection. No silent fallback to NCBI taxonomy."""
from collections import defaultdict, deque
import json
from pathlib import Path
from .io import opener, tsv, read_tsv, fetch_assembly, digest

RANKS = dict(zip(["domain", "phylum", "class", "order", "family", "genus", "species"], "dpcofgs"))


def taxonomy_file(root, release="232"):
    root = Path(root)
    if root.is_file():
        return root
    matches = []
    for pattern in [f"bac120_taxonomy_r{release}*.tsv*", f"taxonomy/bac120_taxonomy_r{release}*.tsv*"]:
        matches.extend(root.glob(pattern))
    if not matches:
        raise FileNotFoundError(f"No GTDB R{release} bacterial taxonomy TSV under {root}; provide --taxonomy explicitly")
    return sorted(matches, key=lambda p: ("reps" not in p.name, len(p.name)))[0]


def select(taxonomy, rank, taxon, max_genomes=0, per_species=1):
    if max_genomes < 0 or per_species < 1:
        raise ValueError("max_genomes >= 0 and per_species >= 1 required")
    prefix = RANKS[rank] + "__"
    taxon = taxon if taxon.startswith(prefix) else prefix + taxon
    species = defaultdict(list)
    with opener(taxonomy) as handle:
        for line in handle:
            accession, lineage = line.rstrip().split("\t")[:2]
            ranks = lineage.split(";")
            if taxon in ranks:
                sp = next((x for x in ranks if x.startswith("s__") and len(x) > 3), accession)
                genus = next((x for x in ranks if x.startswith("g__")), "g__")
                species[sp].append({"accession": accession, "species": sp, "genus": genus, "taxonomy": lineage})
    if not species:
        raise ValueError(f"Taxon {taxon} absent from {taxonomy}")
    # Deterministic genus round-robin avoids taking only the first alphabetic genus.
    genera = defaultdict(list)
    for sp in sorted(species):
        for row in sorted(species[sp], key=lambda x: x["accession"])[:per_species]:
            genera[row["genus"]].append(row)
    queues = [deque(genera[g]) for g in sorted(genera)]
    selected = []
    while any(queues):
        for queue in queues:
            if queue:
                selected.append(queue.popleft())
                if max_genomes and len(selected) >= max_genomes:
                    return selected
    return selected


def prepare(args):
    root = Path(args.gtdb_root)
    tax = Path(args.taxonomy) if args.taxonomy else taxonomy_file(root, args.release)
    rows = select(tax, args.rank, args.taxon, args.max_genomes, args.per_species)
    # Optional accession->genome_path manifest avoids any network requirement.
    local = {r["accession"]: r["genome_path"] for r in read_tsv(args.genome_manifest)} if args.genome_manifest else {}
    for row in rows:
        accession = row["accession"]
        clean = accession.removeprefix("RS_").removeprefix("GB_")
        path = local.get(accession, local.get(clean))
        if not path and args.download:
            path = fetch_assembly(clean, Path(args.out) / "genomes")[".fna"]
        if not path:
            raise FileNotFoundError(f"No genome for {accession}; supply --genome-manifest or --download")
        if not Path(path).is_file():
            raise FileNotFoundError(path)
        row["genome_path"] = str(Path(path).resolve())
        row["gtdb_release"] = args.release
    tsv(Path(args.out) / "genomes.tsv", rows)
    (Path(args.out) / "selection.json").write_text(json.dumps({"gtdb_release": args.release, "taxonomy_path": str(tax.resolve()), "taxonomy_sha256": digest(tax), "rank": args.rank, "taxon": args.taxon, "max_genomes": args.max_genomes, "per_species": args.per_species, "selected_accessions": [r["accession"] for r in rows], "selection_method": "deterministic_genus_round_robin_sorted_names"}, indent=2))
    return rows
