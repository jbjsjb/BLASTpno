#!/usr/bin/env python3
# -*- coding: utf-8 -*-

from pathlib import Path


def read_fasta(path: Path):

    seqs = {}
    current = None
    buf = []

    with open(path) as f:
        for line in f:
            line = line.strip()

            if line.startswith(">"):
                if current:
                    seqs[current] = "".join(buf)
                current = line[1:]
                buf = []
            else:
                buf.append(line)

        if current:
            seqs[current] = "".join(buf)

    return seqs