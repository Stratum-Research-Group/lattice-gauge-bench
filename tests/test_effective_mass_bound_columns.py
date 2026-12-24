#!/usr/bin/env python3
"""The certified and illustrative eps columns must never be mistakable for each other.

`analysis/effective_mass_bound.py` reports the Hoeffding deviation of the trace correlator twice: from
the per-configuration bound `B` derived from the operator normalisation (`eps cert`, a number fixed by
B, N and delta) and from the range seen in the sample (`eps illus`, marked with `~` and labelled
illustrative). This test pins the separation down on the printed output, because the two are the same
kind of number and the only thing that tells a reader which one they are looking at is the column and
the marker.

It also checks the invariant the script relies on: the per-configuration trace averages to the trace of
the folded correlator that the bound is taken on.

numpy only; no data from `build/` and no Lean toolchain needed.
"""
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "analysis" / "effective_mass_bound.py"
sys.path.insert(0, str(ROOT / "analysis"))

from effective_mass_bound import (  # noqa: E402
    certified_width_for,
    cosh_ratio,
    eps_empirical_bernstein,
    invert_cosh_ratio,
    per_configuration_trace,
    trace_correlator,
)
from su2_spectroscopy import make_jackknife_blocks  # noqa: E402


def run(*args: str) -> str:
    out = subprocess.run([sys.executable, str(SCRIPT), *args], capture_output=True, text=True,
                         cwd=str(ROOT))
    if out.returncode != 0:
        raise SystemExit(f"script failed ({out.returncode}):\n{out.stdout}\n{out.stderr}")
    return out.stdout


def table_cells(stdout: str, column: str) -> list[str]:
    """Every cell under a named column of the printed table."""
    lines = stdout.splitlines()
    header = next((ln for ln in lines if column in ln and ln.lstrip().startswith("t ")), None)
    if header is None:
        return []
    start = header.index(column)
    cells = []
    for ln in lines[lines.index(header) + 1:]:
        if not ln.strip() or not ln.lstrip()[0].isdigit():
            break
        cells.append(ln[start:start + len(column)].strip())
    return cells


def fixture(directory: Path) -> Path:
    """A sidecar of 15 bounded a1 operators with a two-state correlator in each."""
    rng = np.random.default_rng(3)
    n, k, lt = 800, 15, 32
    t = np.arange(lt, dtype=float)
    a = 0.30 * rng.standard_normal((n, k))
    b = 0.20 * rng.standard_normal((n, k))
    ops = a[:, :, None] * np.exp(-0.25 * t)[None, None, :] + b[:, :, None] * np.exp(-0.75 * t)[None, None, :]
    meta = {"Lt": lt, "L": 20, "n_meas": n, "meas_stride": 5, "beta": 2.6, "channel": "a1pp_15op"}
    path = directory / "fixture__a1pp_15op_per_config.npz"
    np.savez(path, a1_ops=ops, meta_json=np.array(json.dumps(meta)))
    return path


def test_columns_are_distinct():
    with tempfile.TemporaryDirectory() as tmp:
        path = fixture(Path(tmp))
        cert = run("--npz", str(path), "--windows", "1-4")
    cert_cells = table_cells(cert, "eps cert")
    illus_cells = table_cells(cert, "eps illus")
    assert cert_cells, "the certified column is missing on an input whose operators have a known bound"
    assert illus_cells, "the illustrative column is missing"
    for cell in cert_cells:
        assert not cell.startswith("~"), f"a certified cell carries the illustrative marker: {cell!r}"
        assert cell == "—" or cell.rstrip("*").replace(".", "").isdigit(), cell
    for cell in illus_cells:
        assert cell.startswith("~"), f"an illustrative cell is missing its marker: {cell!r}"
    assert "[CERTIFIED]" in cert and "[ILLUSTRATIVE, NOT CERTIFIED]" in cert
    # the illustrative column must never be reachable under the certified label
    for line in cert.splitlines():
        if "[CERTIFIED]" in line:
            assert "ILLUSTRATIVE" not in line, line


def test_no_certified_column_without_a_bound():
    """The synthetic ensemble has no a-priori range, so nothing in that run may look certified."""
    out = run("--synthetic")
    assert table_cells(out, "eps cert") == [], "a certified column appeared without a certified B"
    illus_cells = table_cells(out, "eps illus")
    assert illus_cells and all(c.startswith("~") for c in illus_cells), illus_cells
    assert "not available for this input" in out
    assert "[CERTIFIED]" not in out


def test_per_configuration_trace_averages_to_the_trace_correlator():
    rng = np.random.default_rng(5)
    n, k, lt = 200, 4, 24
    ops = 0.4 * rng.standard_normal((n, k, lt))
    blocks = make_jackknife_blocks(n, n_blocks=10)
    C_full, _ = trace_correlator(ops, blocks, subtract_vac=True)
    for dt in range(len(C_full)):
        x = per_configuration_trace(ops, dt, subtract_vac=True)
        assert abs(float(np.mean(x)) - float(C_full[dt])) <= 1e-9 * max(1.0, abs(float(C_full[dt]))), (
            dt, float(np.mean(x)), float(C_full[dt]))


def test_exact_inversion_identity():
    """eps_empirical_bernstein must invert 3 exp(-N eps^2 / (2 V + (2/3) B eps)) = delta / m exactly."""
    import math
    for V, B, N, delta, m in (
        (0.0, 30.0, 32000, 0.05, 1),
        (0.01, 30.0, 32000, 0.05, 1),
        (0.01, 84.0, 13000, 0.05, 6),
        (0.0002, 1.5, 400, 0.01, 4),
    ):
        eps = eps_empirical_bernstein(V, B, N, delta, n_slices=m)
        L = math.log(3.0 * m / delta)
        lhs = N * eps * eps / (2.0 * V + (2.0 / 3.0) * B * eps)
        assert abs(lhs - L) <= 1e-11 * max(1.0, L), (V, B, N, delta, m, lhs, L)
    # Tightness vs loose closed form: 4.5x at V=0, ~3.94x at N=32000, B=30, V=0.01.
    def loose(V, B, N, delta=0.05, m=1):
        L = math.log(3.0 * m / delta)
        return math.sqrt(2.0 * V * L / N) + 3.0 * B * L / N
    r0 = loose(0.0, 30.0, 32000) / eps_empirical_bernstein(0.0, 30.0, 32000, 0.05, 1)
    r32 = loose(0.01, 30.0, 32000) / eps_empirical_bernstein(0.01, 30.0, 32000, 0.05, 1)
    assert abs(r0 - 4.5) < 1e-12, r0
    assert 3.9 < r32 < 4.0, r32


def test_tightened_certified_bounds():
    """Exact pointwise widths: a1pp_15op = 27, e2pp = 48, torelon = 18."""
    import itertools
    import math
    w_a1, m_a1, _ = certified_width_for(["a1_ops"], [15])
    w_e2, m_e2, _ = certified_width_for(["e1_ops", "e2_ops"], [9, 9])
    w_tor, m_tor, _ = certified_width_for(["poly_odd"], [9])
    assert abs(w_a1 - 27.0) < 1e-12 and abs(m_a1 - 13.5) < 1e-12, (w_a1, m_a1)
    assert abs(w_e2 - 48.0) < 1e-12 and abs(m_e2 - 24.0) < 1e-12, (w_e2, m_e2)
    assert abs(w_tor - 18.0) < 1e-12 and abs(m_tor - 9.0) < 1e-12, (w_tor, m_tor)
    # Verify e1^2 + e2^2 <= 8/3 on all 8 corners of [-1, 1]^3.
    mx = max(
        ((x - y) / math.sqrt(2.0)) ** 2 + ((2.0 * z - x - y) / math.sqrt(6.0)) ** 2
        for x, y, z in itertools.product((-1.0, 1.0), repeat=3)
    )
    assert abs(mx - 8.0 / 3.0) < 1e-12, mx


def test_multistate_cosh_upper_bound():
    """Exact bisection inverse of cosh ratio must upper-bound m_min on multi-state symmetric C(t)."""
    import math
    Lt = 20
    m1, m2 = 0.5, 1.5
    w1, w2 = 1.0, 0.4
    C = [w1 * (math.exp(-m1 * t) + math.exp(-m1 * (Lt - t))) +
         w2 * (math.exp(-m2 * t) + math.exp(-m2 * (Lt - t))) for t in range(Lt)]
    for t in range(0, Lt // 2):
        d = 0.5 * Lt - t
        m_c = invert_cosh_ratio(C[t] / C[t + 1], d)
        assert abs(cosh_ratio(m_c, d) - C[t] / C[t + 1]) < 1e-12, (t, m_c)
        assert m_c >= m1 - 1e-12, (t, m_c, m1)
        # Upper bound with perturbation eps must stay strictly above m_c >= m1.
        eps = 1e-4
        m_hi = invert_cosh_ratio((C[t] + eps) / (C[t + 1] - eps), d)
        assert m_hi > m_c >= m1 - 1e-12, (t, m_hi, m_c)


def main() -> int:
    test_columns_are_distinct()
    test_no_certified_column_without_a_bound()
    test_per_configuration_trace_averages_to_the_trace_correlator()
    test_exact_inversion_identity()
    test_tightened_certified_bounds()
    test_multistate_cosh_upper_bound()
    print("effective_mass_bound columns: PASS (cert and illus separated, per-config trace averages to "
          "the trace correlator, exact inversion identity holds, tightened B = 27/48/18, cosh bound exact)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
