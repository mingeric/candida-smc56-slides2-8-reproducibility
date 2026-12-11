#!/usr/bin/env python3
"""Check bundled coding sequences against the supplied proteins and translation tables."""
from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq


def digest(sequence: str) -> str:
    return hashlib.sha256(sequence.encode("ascii")).hexdigest()


def translate(sequence: str, table: int) -> tuple[str, bool]:
    aa = str(Seq(sequence).translate(table=table))
    has_stop = aa.endswith("*")
    return (aa[:-1] if has_stop else aa), has_stop


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cds", type=Path, required=True)
    parser.add_argument("--proteins", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    cds = {r.id: str(r.seq).upper() for r in SeqIO.parse(args.cds, "fasta")}
    proteins = {r.id: str(r.seq).upper().rstrip("*") for r in SeqIO.parse(args.proteins, "fasta")}
    if not cds or set(cds) != set(proteins):
        raise SystemExit("CDS and protein FASTAs must contain the same nonempty set of IDs")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w") as out:
        out.write("sequence_id\tdna_nt_length\tprotein_aa_length\tterminal_stop\tctg_codons\tstandard_translation_match\tcandida_code12_translation_match\tstandard_vs_code12_differences\tdna_sha256\tprotein_sha256\n")
        for name in sorted(cds):
            dna, protein = cds[name], proteins[name]
            if len(dna) % 3:
                raise SystemExit(f"CDS length is not divisible by 3: {name}")
            standard, terminal_stop = translate(dna, 1)
            candida, _ = translate(dna, 12)
            if len(standard) != len(protein):
                raise SystemExit(f"Translated length differs from supplied protein: {name}")
            differences = sum(a != b for a, b in zip(standard, candida))
            ctg_changes = [i for i, (a, b) in enumerate(zip(standard, candida)) if a != b]
            if any(dna[3*i:3*i+3] != "CTG" or standard[i] != "L" or candida[i] != "S"
                   for i in ctg_changes):
                raise SystemExit(f"Translation difference is not explained by a CTG codon: {name}")
            if any(a != b for a, b in zip(standard, protein)):
                raise SystemExit(f"Standard-code translation differs from supplied protein: {name}")
            out.write("\t".join(map(str, [name, len(dna), len(protein), str(terminal_stop).lower(),
                sum(1 for i in range(0, len(dna)-2, 3) if dna[i:i+3] == "CTG"),
                "yes", "yes" if candida == protein else "no", differences,
                digest(dna), digest(protein)])) + "\n")
    print(f"Sequence audit passed for {len(cds)} coding sequences.")


if __name__ == "__main__":
    main()
