"""Auditable inputs, downloads and coordinate-safe CDS extraction."""
import csv
import gzip
import hashlib
import json
import time
import urllib.request
import zipfile
from dataclasses import dataclass
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq


def opener(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def tsv(path, rows, fields=None):
    rows = list(rows)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = fields or (list(rows[0]) if rows else [])
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path):
    with open(path, encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def digest(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def download(url, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and path.stat().st_size:
        return path
    temp = path.with_suffix(path.suffix + ".part")
    for attempt in range(4):
        try:
            request = urllib.request.Request(url, headers={"User-Agent": "inner-start-conservation/0.1"})
            with urllib.request.urlopen(request, timeout=120) as response, temp.open("wb") as out:
                while block := response.read(1024 * 1024):
                    out.write(block)
            temp.replace(path)
            return path
        except Exception:
            if attempt == 3:
                raise
            time.sleep(2 ** attempt)


def fetch_assembly(accession, outdir, genbank=False):
    """Fetch a versioned NCBI assembly without extracting arbitrary ZIP paths."""
    outdir = Path(outdir)
    types = "GENOME_FASTA" + ("&include_annotation_type=GENOME_GBFF" if genbank else "")
    url = f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{accession}/download?include_annotation_type={types}"
    archive = download(url, outdir / f"{accession}.zip")
    found = {}
    with zipfile.ZipFile(archive) as bundle:
        for member in bundle.namelist():
            suffix = ".fna" if member.endswith("_genomic.fna") else ".gbff" if member.endswith("genomic.gbff") else None
            if suffix:
                target = outdir / f"{accession}{suffix}"
                target.write_bytes(bundle.read(member))
                found[suffix] = str(target.resolve())
    if ".fna" not in found or (genbank and ".gbff" not in found):
        raise ValueError(f"NCBI archive missing requested genome/annotation: {accession}")
    (outdir / f"{accession}.source.json").write_text(json.dumps({"url": url, "archive_sha256": digest(archive), "files": found}, indent=2))
    return found


@dataclass
class Gene:
    id: str
    contig: str
    strand: int
    positions: list
    nt: str
    aa: str

    def codon_index(self, genome_position):
        """Input 1-based genomic base at the translation-oriented codon start."""
        try:
            offset = self.positions.index(genome_position - 1)
        except ValueError:
            raise ValueError(f"Position {genome_position} outside {self.id}") from None
        if offset % 3:
            raise ValueError(f"Position {genome_position} is out of frame in {self.id}")
        return offset // 3

    def genome_position(self, codon_index):
        return self.positions[codon_index * 3] + 1


def load_genbank(path, contig_lengths=None):
    genes, excluded = {}, []
    with opener(path) as handle:
        for record in SeqIO.parse(handle, "genbank"):
            if contig_lengths is not None:
                contig_lengths[record.id] = len(record)
            for feature in record.features:
                if feature.type != "CDS":
                    continue
                q = feature.qualifiers
                locus = q.get("locus_tag", q.get("protein_id", [""]))[0]
                reason = None
                if not locus or "pseudo" in q or "pseudogene" in q:
                    reason = "missing_id_or_pseudogene"
                elif int(q.get("transl_table", [11])[0]) != 11:
                    reason = "unsupported_translation_table"
                elif int(q.get("codon_start", [1])[0]) != 1 or "transl_except" in q or "ribosomal_slippage" in q:
                    reason = "partial_or_recoded_CDS"
                elif any(type(p.start).__name__ != "ExactPosition" or type(p.end).__name__ != "ExactPosition" for p in feature.location.parts):
                    reason = "fuzzy_CDS_boundary"
                nt = str(feature.extract(record.seq)).upper()
                aa = str(Seq(nt).translate(table=11)).rstrip("*") if len(nt) % 3 == 0 else ""
                if not reason and (not aa or "*" in aa or set(nt) - set("ACGT") or nt[-3:] not in {"TAA", "TAG", "TGA"}):
                    reason = "invalid_or_incomplete_CDS"
                if reason:
                    excluded.append({"locus_tag": locus, "reason": reason})
                    continue
                # Initiator methionine normalization applies ONLY at annotated CDS start.
                aa = "M" + aa[1:]
                annotated = q.get("translation", [aa])[0].replace(" ", "")
                if annotated != aa:
                    excluded.append({"locus_tag": locus, "reason": "annotation_translation_mismatch"})
                    continue
                new = Gene(locus, record.id, feature.location.strand, list(feature.location), nt[:len(aa)*3], aa)
                if locus in genes:
                    old = genes[locus]
                    longer, shorter = sorted([old, new], key=lambda g: len(g.positions), reverse=True)
                    if longer.contig == shorter.contig and longer.strand == shorter.strand and longer.positions[-len(shorter.positions):] == shorter.positions and (len(longer.positions)-len(shorter.positions)) % 3 == 0:
                        genes[locus] = longer
                        excluded.append({"locus_tag": locus, "reason": "nested_annotated_isoform_retained_longest_CDS"})
                        continue
                    raise ValueError(f"Conflicting duplicate locus_tag {locus}")
                genes[locus] = new
    return genes, excluded


def fasta(path, sequences):
    with open(path, "w") as handle:
        for name, sequence in sequences.items():
            handle.write(f">{name}\n{sequence}\n")
