# Pre-Registration: `2.600_30^4` Span-2 Fallback Full-Statistics Test

**Date:** 2026-12-24 (written and committed **before** launching the CUDA full-statistics run)
**Target ensemble:** `β = 2.600`, `Lt = 30`, `L = 30` (`30^4`, `L % 4 != 0` → span-2 Teper fallback active)
**Reference baseline:** `docs/a1pp-cross-ensemble-diagnostic.md` (`gate06` flags `2.600_30^4` on $a\sqrt{\sigma}$ at **`3.51σ`** and $a m_0$ at `1.96σ`; `30x36^3`, whose `L` is divisible by 4, passes both at `2.06σ` and `0.33σ`).

## Hypothesis and Falsifiable Prediction

With the span-2 path still active on `30^4`:

- **Systematic hypothesis (fallback is the cause):** Full statistics from a clean `HEAD` CUDA run (`build/su2_cuda_run`, `backend=cuda`, `git_dirty=false`, `.meta` sidecar) should come back at **roughly the same `3.51σ`** discrepancy on $a\sqrt{\sigma}$. In that case, the span-2 fallback is the explanation and the number is a systematic.
- **Statistical hypothesis (fallback is innocent):** Full statistics landing **inside `1σ`** means the span-2 fallback is innocent and the original `3.51σ` was a statistical fluctuation (or a dirty-tree artefact from the Dec 13–14 build).
- **Intermediate outcome (`1σ`–`3σ`):** Inconclusive without comparing against the span-4-clean `30x36^3` box at matched statistics.

## Planned Run Parameters
- Backend: CUDA (`build/su2_cuda_run`, `SU2MV002` + `.meta`)
- Lattice: `Lt = 30`, `L = 30`, `β = 2.600`, `n_or = 4`, `stride = 3`, `n_meas = 13,000` (matching `gate06` `26 × 500 = 13,000`)
- Commit lock: this file is committed **prior to** executing the run.
