#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import json
import platform
from datetime import datetime


def write_metadata(cfg):

    meta = {
        "version": cfg.version,
        "threads": cfg.threads,
        "identity": cfg.mmseq_identity,
        "coverage": cfg.mmseq_coverage,
        "pvalue": cfg.pvalue,
        "python": platform.python_version(),
        "system": platform.system(),
        "time": datetime.now().isoformat(),
    }

    with open(cfg.metadata_file, "w") as f:
        json.dump(meta, f, indent=4)