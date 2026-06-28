#!/usr/bin/env python3
# -*- coding: utf-8__

from pathlib import Path


VALID_AA = set("ACDEFGHIKLMNPQRSTVWY-")


def validate_fasta(path: Path):
    if not path.exists():
        raise FileNotFoundError(f"Missing file: {path}")

    with open(path) as f:
        seq = ""
        for line in f:
            if line.startswith(">"):
                continue
            seq += line.strip()

        bad = set(seq) - VALID_AA

        if bad:
            raise ValueError(
                f"Invalid amino acids found: {bad}"
            )


def validate_genome_dir(path: Path):
    if not path.exists():
        raise FileNotFoundError("Genome directory not found")

    files = list(path.glob("*.fna")) + list(path.glob("*.fa")) + list(path.glob("*.fasta"))

    if len(files) == 0:
        raise ValueError("No valid genome FASTA files found")

    return files