#!/usr/bin/env python3
"""
RECONSTRUCTED: 200-replicate block bootstrap cross-check on 2.296, L=32.

This script is a reconstruction of the inline Python bootstrap run on
2026-12-21; the original inline invocation was not saved.
"""

from __future__ import annotations

import numpy as np


def block_bootstrap_xil(blocks: list[np.ndarray], measure_fn, L: int, Lsub: int, n_boot: int = 200, seed: int = 42):
    rng = np.random.default_rng(seed)
    nbins = len(blocks)
    boot_xil = []
    for _ in range(n_boot):
        idx = rng.integers(0, nbins, size=nbins)
        sample = np.concatenate([blocks[i] for i in idx], axis=0)
        _, x = measure_fn(sample, L, Lsub)
        boot_xil.append(x / L)
    arr = np.array(boot_xil)
    return float(arr.mean()), float(arr.std(ddof=1))
