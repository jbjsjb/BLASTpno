#!/usr/bin/env python3
# -*- coding: utf-8 -*-

from pathlib import Path


class Checkpoint:

    def __init__(self, cfg):
        self.dir = cfg.checkpoint_dir

    def done(self, step: str) -> bool:
        return (self.dir / f"{step}.done").exists()

    def mark(self, step: str):
        (self.dir / f"{step}.done").write_text("done")

    def reset(self, step: str):
        f = self.dir / f"{step}.done"
        if f.exists():
            f.unlink()