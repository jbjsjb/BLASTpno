#!/usr/bin/env python3
# -*- coding: utf-8 -*-

from tqdm import tqdm

from annotation import run_annotation
from pangenome import run_pangenome
from enrichment import run_enrichment
from subfamily import run_subfamily
from metadata import write_metadata


class Pipeline:

    def __init__(self, cfg, logger, checkpoint):
        self.cfg = cfg
        self.logger = logger
        self.checkpoint = checkpoint

    def run(self):

        self.cfg.init_dirs()
        write_metadata(self.cfg)

        steps = [
            ("annotation", run_annotation),
            ("pangenome", run_pangenome),
            ("enrichment", run_enrichment),
            ("subfamily", run_subfamily),
        ]

        self.logger.info("BLASTpno pipeline started")

        for name, func in tqdm(steps, desc="BLASTpno"):

            self.logger.info(f"START {name}")

            func(self.cfg, self.logger, self.checkpoint)

            self.logger.info(f"END {name}")

        self.logger.info("PIPELINE COMPLETED")