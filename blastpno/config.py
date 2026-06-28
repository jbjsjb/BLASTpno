#!/usr/bin/env python3
# -*- coding: utf-8 -*-

from dataclasses import dataclass
from pathlib import Path


@dataclass(slots=True)
class Config:
    genomes: Path
    workdir: Path
    threads: int = 8

    # 聚类与统计相关的基础参数
    mmseq_identity: float = 0.5
    mmseq_coverage: float = 0.8
    pvalue: float = 0.05

    version: str = "0.1.0"

    def __post_init__(self):
        self.genomes = self.genomes.expanduser().resolve()
        self.workdir = self.workdir.expanduser().resolve()

    # dirs
    @property
    def annotation_dir(self): return self.workdir / "01_annotation"

    @property
    def pangenome_dir(self): return self.workdir / "02_pangenome"

    @property
    def enrichment_dir(self): return self.workdir / "03_enrichment"

    @property
    def subfamily_dir(self): return self.workdir / "04_subfamily"

    @property
    def log_dir(self): return self.workdir / "logs"

    @property
    def checkpoint_dir(self): return self.workdir / ".checkpoint"

    @property
    def metadata_file(self): return self.workdir / "metadata.json"

    @property
    def merged_faa(self): return self.workdir / "all_proteins.faa"

    @property
    def og_table(self): return self.workdir / "og.tsv"

    @property
    def enrichment_table(self): return self.workdir / "enriched.tsv"

    @property
    def msa_file(self): return self.subfamily_dir / "alignment.faa"

    @property
    def matrix_file(self): return self.subfamily_dir / "subfamily_matrix.tsv"

    @property
    def annotation_db(self): 
        return Path.home() / "Databases" / "mmseqs" / "swissprot" / "sprot"

    @property
    def homology_db(self): 
        return Path.home() / "Databases" / "mmseqs" / "uniref90" / "uniref90DB"

    def init_dirs(self):
        for d in [
            self.workdir,
            self.annotation_dir,
            self.pangenome_dir,
            self.enrichment_dir,
            self.subfamily_dir,
            self.log_dir,
            self.checkpoint_dir,
        ]:
            d.mkdir(parents=True, exist_ok=True)