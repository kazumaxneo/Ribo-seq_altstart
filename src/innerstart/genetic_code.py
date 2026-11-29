"""Start codons and internal translations from NCBI bacterial code 11."""

from Bio.Data.CodonTable import unambiguous_dna_by_id


BACTERIAL_CODE = unambiguous_dna_by_id[11]
STARTS = frozenset(BACTERIAL_CODE.start_codons)
CODON_AMINO_ACIDS = {**BACTERIAL_CODE.forward_table, **dict.fromkeys(BACTERIAL_CODE.stop_codons, "*")}

# Genome codon-usage controls include every synonym for each non-ATG start.
ALTERNATIVE_START_AMINO_ACIDS = {CODON_AMINO_ACIDS[codon] for codon in STARTS - {"ATG"}}
START_CODON_SYNONYMS = tuple((codon, aa) for codon, aa in sorted(BACTERIAL_CODE.forward_table.items())
                            if aa in ALTERNATIVE_START_AMINO_ACIDS)
