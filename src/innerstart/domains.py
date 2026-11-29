"""InterProScan matches and their coordinate overlap with an internal start."""

import csv
import hashlib
import os
import re
import subprocess
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

from .io import fasta, opener


DNA_BINDING = re.compile(r"\b(?:DNA[ -]binding|helix[ -]turn[ -]helix|winged[ -]helix|HTH)\b", re.I)
DOMAIN_FIELDS = ["peak_id", "locus_tag", "internal_start_aa", "analysis", "signature_accession",
                 "signature_description", "interpro_accession", "interpro_description", "score",
                 "reference_start_aa", "reference_end_aa", "candidate_start_aa", "candidate_end_aa",
                 "retained_aa", "retained_fraction", "status", "dna_binding_annotation"]


@dataclass(frozen=True)
class DomainHit:
    analysis: str
    accession: str
    description: str
    start: int
    end: int
    score: str
    interpro: str
    interpro_description: str

    @property
    def label(self):
        return self.interpro_description or self.description or self.accession

    @property
    def dna_binding(self):
        return bool(DNA_BINDING.search(f"{self.description} {self.interpro_description}"))


@dataclass(frozen=True)
class DomainProjection:
    hit: DomainHit
    start_aa: int

    @property
    def retained_start(self):
        return max(self.hit.start, self.start_aa)

    @property
    def retained_aa(self):
        return max(0, self.hit.end - self.retained_start + 1)

    @property
    def status(self):
        if not self.retained_aa:
            return "lost"
        return "retained" if self.hit.start >= self.start_aa else "truncated"

    def table_row(self):
        hit = self.hit
        return dict(analysis=hit.analysis, signature_accession=hit.accession,
                    signature_description=hit.description, interpro_accession=hit.interpro,
                    interpro_description=hit.interpro_description, score=hit.score,
                    reference_start_aa=hit.start, reference_end_aa=hit.end,
                    candidate_start_aa=self.retained_start - self.start_aa + 1 if self.retained_aa else None,
                    candidate_end_aa=hit.end - self.start_aa + 1 if self.retained_aa else None,
                    retained_aa=self.retained_aa, retained_fraction=self.retained_aa / (hit.end - hit.start + 1),
                    status=self.status, dna_binding_annotation=int(hit.dna_binding))


def read_interproscan_tsv(path, proteins):
    """Load protein TSV from InterProScan 5/6 and verify the full-length sequences."""
    checksums = {name: hashlib.md5(aa.encode("ascii"), usedforsecurity=False).hexdigest()
                 for name, aa in proteins.items()}
    hits = defaultdict(set)
    records = 0
    with opener(path) as source:
        for line, fields in enumerate(csv.reader(source, delimiter="\t"), 1):
            if not fields or fields[0].startswith("#"):
                continue
            if len(fields) < 11:
                raise ValueError(f"{path}:{line}: expected a protein InterProScan TSV record")
            records += 1
            locus, md5, length, analysis, accession, description, start, end, score = fields[:9]
            if locus not in proteins:
                continue
            if md5.lower() != checksums[locus] or int(length) != len(proteins[locus]):
                raise ValueError(f"{path}:{line}: InterProScan sequence differs from the reference CDS for {locus}")
            start, end = int(start), int(end)
            if not 1 <= start <= end <= len(proteins[locus]):
                raise ValueError(f"{path}:{line}: match is outside the protein sequence for {locus}")
            interpro, interpro_desc = (fields[11:13] + ["", ""])[:2]
            description, score, interpro, interpro_desc = ["" if value == "-" else value
                                                          for value in (description, score, interpro, interpro_desc)]
            hits[locus].add(DomainHit(analysis, accession, description, start, end, score, interpro, interpro_desc))
    if records and not hits:
        raise ValueError(f"{path}: no InterProScan sequence IDs match the candidate locus tags")
    return {locus: sorted(matches, key=lambda h: (h.start, h.end, h.interpro, h.analysis, h.accession, h.label, h.score))
            for locus, matches in hits.items()}


def run_interproscan(out, proteins, *, nextflow, profile, version, data, release, applications, cpus):
    """Run InterProScan 6 once over the distinct host CDS translations."""
    if any(any(char.isspace() for char in locus) for locus in proteins):
        raise ValueError("InterProScan FASTA requires locus tags without whitespace")
    directory = Path(out).resolve()
    directory.mkdir(parents=True, exist_ok=True)
    query = directory / "full_length_proteins.faa"
    fasta(query, proteins)
    database = Path(data).resolve() if data else directory / "data"
    command = [nextflow, "run", "ebi-pf-team/interproscan6", "-r", version, "-profile", profile,
               "-ansi-log", "false", "--input", str(query), "--outdir", str(directory),
               "--outprefix", "interproscan", "--formats", "tsv", "--datadir", str(database),
               "--interpro", release, "--applications", applications, "--cpus", str(cpus), "--no-matches-api"]
    log = directory / "interproscan.log"
    env = os.environ.copy()
    if version == "6.0.0":
        # The 6.0.0 config uses the legacy syntax that Nextflow 26.04 no longer selects by default.
        env.setdefault("NXF_SYNTAX_PARSER", "v1")
    with log.open("w", encoding="utf-8") as handle:
        result = subprocess.run(command, cwd=directory, env=env, stdout=handle, stderr=subprocess.STDOUT, check=False)
    output = directory / "interproscan.tsv"
    if result.returncode or not output.is_file():
        raise RuntimeError(f"InterProScan failed or did not write its TSV. See {log}")
    return output, command
