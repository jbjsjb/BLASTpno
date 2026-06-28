#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import pandas as pd


def run_enrichment(cfg, logger, checkpoint):

    if checkpoint.done("enrichment"):
        logger.info("Enrichment skipped (checkpoint)")
        return

    df = pd.read_csv(cfg.og_table, sep="\t", header=None)
    df.columns = ["cluster", "protein"]

    out = df.groupby("cluster").size().reset_index(name="count")

    out.to_csv(cfg.enrichment_table, sep="\t", index=False)

    checkpoint.mark("enrichment")