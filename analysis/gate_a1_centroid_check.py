#!/usr/bin/env python3
"""Gate A1 centroid unit check (Run 8, 2026-12-21)."""
import sys
import numpy as np

sys.path.insert(0, "analysis")
from stage_a_map import check_gate_a1

if __name__ == "__main__":
    print(check_gate_a1(np.linspace(0.1, 3.0, 120)))
