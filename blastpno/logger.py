#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import logging
from pathlib import Path


def get_logger(workdir: Path):

    log_dir = workdir / "logs"
    log_dir.mkdir(exist_ok=True)

    logger = logging.getLogger("blastpno")

    if logger.handlers:
        return logger

    logger.setLevel(logging.INFO)

    fmt = logging.Formatter("[%(asctime)s] %(message)s")

    fh = logging.FileHandler(log_dir / "run.log")
    fh.setFormatter(fmt)

    sh = logging.StreamHandler()
    sh.setFormatter(fmt)

    logger.addHandler(fh)
    logger.addHandler(sh)

    return logger