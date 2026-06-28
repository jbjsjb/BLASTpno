#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
import sys
from pathlib import Path

# 导入你原有的核心模块
from blastpno.config import Config
from blastpno.logger import get_logger
from blastpno.checkpoint import Checkpoint
from blastpno.validator import validate_genome_dir
from blastpno.run import Pipeline

VERSION = "0.1.0"

def main():
    parser = argparse.ArgumentParser(
        description="BLASTpno: Orthogroup Knowledge Extraction System v0.1"
    )
    
    parser.add_argument(
        "--genomes", 
        required=True, 
        help="Path to the directory containing input genomes (.fna, .fa, .fasta)"
    )
    parser.add_argument(
        "--workdir", 
        required=True, 
        help="Path to the output working directory"
    )
    parser.add_argument(
        "--threads", 
        type=int, 
        default=8, 
        help="Number of CPU threads to use (default: 8)"
    )

    args = parser.parse_args()

    # 初始化配置与验证
    try:
        genomes_path = Path(args.genomes)
        valid_genomes = validate_genome_dir(genomes_path)
        
        cfg = Config(
            genomes=valid_genomes[0].parent,
            workdir=Path(args.workdir),
            threads=args.threads,
        )
        
        cfg.init_dirs()
        logger = get_logger(cfg.workdir)
        checkpoint = Checkpoint(cfg)

        logger.info(f"🚀 BLASTpno CLI v{VERSION} starting...")
        
        # 启动核心流水线
        Pipeline(cfg, logger, checkpoint).run()
        
    except Exception as e:
        print(f"\n[ERROR] Pipeline failed to start: {e}", file=sys.stderr)
        sys.exit(1)

if __name__ == "__main__":
    main()