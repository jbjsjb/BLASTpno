#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import subprocess


def run_pangenome(cfg, logger, checkpoint):

    if checkpoint.done("pangenome"):
        logger.info("Pangenome skipped (checkpoint)")
        return

    ann = cfg.annotation_dir
    faa = cfg.merged_faa

    cmd_cat = f"cat {ann}/*/*.faa > {faa}"
    logger.info(cmd_cat)
    subprocess.run(cmd_cat, shell=True, check=True)

    db = cfg.workdir / "db"
    clu = cfg.workdir / "clu"

    cmds = [
        f"mmseqs createdb {faa} {db}",
        f"mmseqs cluster {db} {clu} tmp --min-seq-id {cfg.mmseq_identity} -c {cfg.mmseq_coverage} --threads {cfg.threads}",
        f"mmseqs createtsv {db} {db} {clu} {cfg.og_table}",
    ]

    for c in cmds:
        logger.info(c)
        subprocess.run(c, shell=True, check=True)

    checkpoint.mark("pangenome")