"""Full-length reciprocal best hits, ambiguity rejection and codon projection."""
import subprocess
import shutil
import logging
from collections import defaultdict
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq
from .io import fasta, opener, tsv


def run(command, log):
    with open(log, "w") as handle:
        subprocess.run([str(x) for x in command], stdout=handle, stderr=subprocess.STDOUT, check=True)


def predict(genome, out, table=11):
    out.mkdir(parents=True, exist_ok=True)
    source = out / "genome.fna"
    with opener(genome) as handle, source.open("w") as dest:
        for line in handle:
            dest.write(line)
    run(["prodigal", "-i", source, "-a", out / "genes.faa", "-d", out / "genes.fna", "-o", out / "genes.gff", "-f", "gff", "-g", table, "-p", "single", "-q"], out / "prodigal.log")
    nts = {r.id: str(r.seq).upper() for r in SeqIO.parse(out / "genes.fna", "fasta")}
    aa, clean_nt, exclusions = {}, {}, []
    for record in SeqIO.parse(out / "genes.faa", "fasta"):
        identifier = record.id
        nt = nts[identifier]
        peptide = str(record.seq).rstrip("*")
        reason = None
        if "partial=00" not in record.description:
            reason = "partial_prediction"
        elif len(nt) % 3 or nt[-3:] not in {"TAA", "TAG", "TGA"} or set(nt) - set("ACGT"):
            reason = "invalid_CDS"
        else:
            translated = str(Seq(nt).translate(table=table)).rstrip("*")
            if "*" in translated or "M" + translated[1:] != peptide:
                reason = "translation_mismatch"
        if reason:
            exclusions.append({"protein_id": identifier, "reason": reason})
        else:
            aa[identifier], clean_nt[identifier] = peptide, nt[:len(peptide)*3]
    fasta(out / "complete.faa", aa)
    tsv(out / "excluded_predictions.tsv", exclusions, ["protein_id", "reason"])
    return aa, clean_nt


def blast(query, subject, target, threads):
    database = str(subject) + ".blastdb"
    if not Path(database + ".pin").exists():
        run(["makeblastdb", "-in", subject, "-dbtype", "prot", "-parse_seqids", "-out", database], database + ".log")
    run(["blastp", "-query", query, "-db", database, "-evalue", "1e-5", "-seg", "yes", "-max_target_seqs", "5", "-num_threads", threads, "-mt_mode", "1", "-outfmt", "6 qseqid sseqid pident length qlen slen bitscore evalue qstart qend sstart send", "-out", target], str(target) + ".log")
    return read_blast(target)


def read_blast(target):
    hsps = defaultdict(list)
    with open(target) as handle:
        for line in handle:
            values = line.split()
            if len(values) != 12:
                raise ValueError("BLAST table must contain 12 columns from the current multi-HSP search; old single-HSP caches cannot be reused")
            q, s, identity, length, qlen, slen, score, ev, qs, qe, ss, se = values
            hsps[(q, s)].append({"identity": float(identity)/100, "length": int(length), "qlen": int(qlen), "slen": int(slen), "score": float(score), "qs": int(qs), "qe": int(qe), "ss": int(ss), "se": int(se)})
    hits = defaultdict(list)
    for (q, s), segments in hsps.items():
        # Greedy score-first chain: no overlap on either sequence, same order.
        chosen = []
        for segment in sorted(segments, key=lambda x: -x["score"]):
            if all((segment["qe"] < other["qs"] and segment["se"] < other["ss"]) or (segment["qs"] > other["qe"] and segment["ss"] > other["se"]) for other in chosen):
                chosen.append(segment)
        length = sum(h["length"] for h in chosen)
        hits[q].append({"subject": s, "identity": sum(h["identity"]*h["length"] for h in chosen)/length, "qcov": sum(h["qe"]-h["qs"]+1 for h in chosen)/chosen[0]["qlen"], "scov": sum(h["se"]-h["ss"]+1 for h in chosen)/chosen[0]["slen"], "score": sum(h["score"] for h in chosen)})
    return {q: sorted(v, key=lambda h: (-h["score"], h["subject"])) for q, v in hits.items()}


def unambiguous(hits, ambiguity_ratio):
    return bool(hits) and (len(hits) == 1 or hits[1]["score"] < hits[0]["score"] * ambiguity_ratio)


def project_alignment(aligned_aa, nts):
    aligned_nt = {}
    for identifier, peptide in aligned_aa.items():
        sequence = nts[identifier]
        if len(peptide.replace("-", "")) * 3 != len(sequence):
            raise ValueError(f"Codon projection length mismatch: {identifier}")
        offset, codons = 0, []
        for aa in peptide:
            if aa == "-":
                codons.append("---")
            else:
                codons.append(sequence[offset:offset+3])
                offset += 3
        aligned_nt[identifier] = "".join(codons)
    return aligned_nt


def collect(genes, manifest, work, threads=4, min_identity=.35, min_coverage=.8, ambiguity_ratio=.9, reuse=None):
    work.mkdir(parents=True, exist_ok=True)
    fasta(work / "reference.faa", {k: g.aa for k, g in genes.items()})
    orthologs = defaultdict(dict)
    audit = []
    for genome in manifest:
        acc = genome["accession"]
        logging.getLogger("innerstart").info("Full-length reciprocal search: %s", acc)
        folder = work / acc
        if reuse:
            shutil.copytree(Path(reuse) / "orthologs" / acc, folder)
            peptides = {r.id: str(r.seq) for r in SeqIO.parse(folder / "complete.faa", "fasta")}
            nts = {r.id: str(r.seq).upper()[:len(peptides[r.id])*3] for r in SeqIO.parse(folder / "genes.fna", "fasta") if r.id in peptides}
            forward, reverse = read_blast(folder / "forward.tsv"), read_blast(folder / "reverse.tsv")
        else:
            peptides, nts = predict(genome["genome_path"], folder)
            forward = blast(work / "reference.faa", folder / "complete.faa", folder / "forward.tsv", threads)
            reverse = blast(folder / "complete.faa", work / "reference.faa", folder / "reverse.tsv", threads)
        for locus in genes:
            hits = forward.get(locus, [])
            reason = "no_hit"
            best = hits[0] if hits else {}
            if hits:
                sid = best["subject"]
                rev = reverse.get(sid, [])
                if not unambiguous(hits, ambiguity_ratio):
                    reason = "ambiguous_forward_paralog"
                elif not unambiguous(rev, ambiguity_ratio):
                    reason = "ambiguous_reverse_paralog"
                elif rev[0]["subject"] != locus:
                    reason = "not_reciprocal_best_hit"
                elif min(best["qcov"], best["scov"]) < min_coverage or best["identity"] < min_identity:
                    reason = "coverage_or_identity"
                else:
                    reason = "accepted"
                    orthologs[locus][acc] = {"aa": peptides[sid], "nt": nts[sid], "identity": best["identity"], "species": genome["species"]}
            audit.append({"locus_tag": locus, "accession": acc, "status": reason, "subject": best.get("subject", ""), "identity": best.get("identity", ""), "qcov": best.get("qcov", ""), "scov": best.get("scov", "")})
    tsv(work / "ortholog_audit.tsv", audit)
    return orthologs


def align(locus, gene, peers, folder, threads):
    folder.mkdir(parents=True, exist_ok=True)
    peptides = {"REF": gene.aa, **{a: x["aa"] for a, x in peers.items()}}
    nts = {"REF": gene.nt, **{a: x["nt"] for a, x in peers.items()}}
    fasta(folder / "proteins.faa", peptides)
    with (folder / "aligned.faa").open("w") as output, (folder / "mafft.log").open("w") as log:
        subprocess.run(["mafft", "--auto", "--thread", str(threads), str(folder / "proteins.faa")], stdout=output, stderr=log, check=True)
    aligned = {r.id: str(r.seq) for r in SeqIO.parse(folder / "aligned.faa", "fasta")}
    codons = project_alignment(aligned, nts)
    fasta(folder / "aligned_codons.fna", codons)
    columns = [i for i, aa in enumerate(aligned["REF"]) if aa != "-"]
    return aligned, codons, columns
