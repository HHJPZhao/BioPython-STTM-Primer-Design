#!/usr/bin/env python3

import sys
from Bio import SeqIO
from Bio.Seq import Seq

def rna_to_dna(infile, outfile):
    total = 0

    with open(outfile, "w") as fout:
        for record in SeqIO.parse(infile, "fasta"):

            # Convert RNA sequence to DNA
            dna_seq = str(record.seq).upper().replace("U", "T")

            # Preserve the original sequence ID
            record.seq = Seq(dna_seq)

            # Write DNA sequence to FASTA
            SeqIO.write(record, fout, "fasta")

            total += 1
            print(f"{record.id}: {dna_seq}")

    print(f"Total sequences converted: {total}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(
            "Usage: python RNA_to_DNA.py "
            "input.fasta output.fasta"
        )

    rna_to_dna(sys.argv[1], sys.argv[2])
