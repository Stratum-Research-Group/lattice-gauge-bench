"""Verify 4-level SU2MV002 loader shape and sidecar channel naming (originally run inline)."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from su2_spectroscopy import load_su2_meas_bin


def main() -> None:
    d4 = load_su2_meas_bin(Path("/tmp/test_4lvl.bin"))
    n_a1 = int(d4["a1_ops"].shape[1])
    print("4-lvl:", d4["n_smear_levels"], d4["a1_ops"].shape, d4["poly_odd"].shape, f"a1pp_{n_a1}op")


if __name__ == "__main__":
    main()
