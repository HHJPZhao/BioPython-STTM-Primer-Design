#!/usr/bin/env python3
"""Convert the supplied BioPerl STTM primer design program to Biopython.

Usage:
    python STTM_primer_design.py input.fasta fasta sttm.fasta fasta primers.csv 100

The output FASTA is overwritten; the primer CSV is appended, matching the
original Perl script. The original sequence slicing (including overlap) is
preserved exactly. RNA U/u is converted to DNA T/t when reading sequences.
"""

import argparse
import csv
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

# Complete original triplet-to-four-base lookup table.
TN = {
    "aaa": "tcga", "aag": "tcca", "aac": "tcga", "aat": "tcga",
    "aga": "ttga", "agg": "ttga", "agc": "ttga", "agt": "ttga",
    "aca": "taga", "acg": "taga", "acc": "taga", "act": "taga",
    "ata": "tcga", "atg": "tcca", "atc": "taga", "att": "tcga",

    "gaa": "taga", "gag": "taga", "gac": "taga", "gat": "taaa",
    "gga": "taga", "ggg": "tagg", "ggc": "tagg", "ggt": "taga",
    "gca": "ttga", "gcg": "ttta", "gcc": "taga", "gct": "taga",
    "gta": "taga", "gtg": "ttta", "gtc": "taag", "gtt": "taaa",

    "caa": "tagc", "cag": "tagc", "cac": "tagc", "cat": "tagc",
    "cga": "tagc", "cgg": "tagc", "cgc": "taac", "cgt": "tagc",
    "cca": "ttta", "ccg": "taga", "ccc": "taga", "cct": "taga",
    "cta": "tagc", "ctg": "tagc", "ctc": "tagc", "ctt": "tagc",

    "taa": "actc", "tag": "actc", "tac": "agtc", "tat": "agtc",
    "tga": "gaac", "tgg": "actc", "tgc": "acta", "tgt": "gaac",
    "tca": "gggt", "tcg": "gggc", "tcc": "taga", "tct": "ggat",
    "tta": "aagt", "ttg": "aagt", "ttc": "aagc", "ttt": "aagc",
}

LIC1 = "CgACgACAAgACCgT"
LIC2 = "gAggAgAagAgCCgT"
SP1 = "gttgttgttgttatgg"
SP2 = "attcttcttctttagacca"


def design_sttm_primers(infile, infile_format, outfile, outfile_format,
                        primerfile, primer_number):
    count = 0

    # Preserve Perl behavior: overwrite STTM FASTA, append to primer list.
    with open(outfile, "w", encoding="utf-8") as fasta_out, \
         open(primerfile, "a", encoding="utf-8", newline="") as primer_out:
        writer = csv.writer(primer_out)

        for record in SeqIO.parse(infile, infile_format.lower()):
            seq = str(record.seq).replace("U", "T").replace("u", "t")
            if len(seq) < 13:
                raise ValueError(
                    f"{record.id}: sequence must be at least 13 bases; got {len(seq)}"
                )

            # Exact 1-based Perl-to-0-based Python conversion:
            # subseq(1,10)  -> seq[0:10]
            # subseq(11,13) -> seq[10:13]
            # subseq(12,22) -> seq[11:22] (truncated if shorter)
            p10 = seq[0:10]
            triplet = seq[10:13].lower()
            s12 = seq[11:22]

            if triplet not in TN:
                raise ValueError(
                    f"{record.id}: unexpected triplet {triplet!r} "
                    "at positions 11-13 (expected A/C/G/T)"
                )

            sttm = p10 + TN[triplet] + s12
            sttm_record = SeqRecord(Seq(sttm), id=record.id, description="")
            SeqIO.write(sttm_record, fasta_out, outfile_format.lower())

            reverse_complement_sttm = str(Seq(sttm).reverse_complement())
            forward_primer = LIC1 + reverse_complement_sttm + SP1
            reverse_primer = LIC2 + sttm + SP2

            count += 1
            forward_number = primer_number + 1 + 2 * (count - 1)
            reverse_number = forward_number + 1
            writer.writerow([
                forward_primer,
                f"lic1+ forward primer for {record.id}+ STTM 5' semi",
                f"ojp{forward_number}",
            ])
            writer.writerow([
                reverse_primer,
                f"lic2+ reverse primer for {record.id}+ STTM 3' semi",
                f"ojp{reverse_number}",
            ])
            # A blank line between pairs, as in the Perl script.
            primer_out.write("\n")
            print(f"{record.id}: {seq} ({len(seq)} nt) -> {sttm} ({len(sttm)} nt)")

    print(f"{count} STTMs designed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("infile", help="Input sequence file")
    parser.add_argument("infile_format", help="Biopython input format, e.g. fasta")
    parser.add_argument("outfile", help="Output STTM sequences")
    parser.add_argument("outfile_format", help="Biopython output format, e.g. fasta")
    parser.add_argument("primerfile", help="CSV file receiving primer designs (append mode)")
    parser.add_argument("primer_number", type=int, help="Starting primer index")
    args = parser.parse_args()

    if Path(args.outfile).resolve() == Path(args.primerfile).resolve():
        parser.error("outfile and primerfile must be different files")

    design_sttm_primers(
        args.infile, args.infile_format,
        args.outfile, args.outfile_format,
        args.primerfile, args.primer_number,
    )


if __name__ == "__main__":
    main()
