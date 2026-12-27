# Erdős problem 1045: an independent computer-assisted proof for n = 6 and n = 7

> **Correction, 27 December 2026: these results are not new.** Dylan Z. Liu proved the exact values and uniqueness for n = 6, 7, 8 and 9 in October 2026 ([doi:10.5281/zenodo.23288140](https://doi.org/10.5281/zenodo.23288140)).
> Eren Efe proved the case of odd n ≤ 15 ([doi:10.5281/zenodo.23730135](https://doi.org/10.5281/zenodo.23730135), October 2026) and Jon Radoff published another proof for n = 7 ([doi:10.5281/zenodo.24693811](https://doi.org/10.5281/zenodo.24693811), November 2026).
> The first version of this page, published the same day, said that the proof of optimality was new. That was wrong: our search had missed these records. What is here is an independent
> verification by a similar route (diameter graph, angles, interval branch and bound, augmented Lagrangian). We have read only the abstracts of those works.

Finite cases of [Erdős problem 1045](https://www.erdosproblems.com/1045): among n points in the plane with all distances ≤ 2, what is the maximum of Δ = ∏_{i≠j}|z_i − z_j|?

| n | maximum of Δ | maximiser (unique up to congruence) |
|---|---|---|
| 6 | 2^24 (√3−1)^18 ≈ 61159.2188 | two concentric opposite equilateral triangles, circumradii 2/√3 and 2−2/√3 (not the regular hexagon) |
| 7 | 7^7 / cos(π/14)^42 ≈ 2392440.2184 | regular heptagon |

Both values were found numerically by Cambie, Decadt, Dong, Hu and Tang ([arXiv:2603.07088](https://arxiv.org/abs/2603.07088)), who proved n ≤ 5, and first proved by Liu (see above).
The general problem stays open.

- `PROOF.md`: the proof (computer-assisted).
- `run_all.sh`: reproduces every computation. `bnb.cpp` is the interval branch and bound, `local_cert.py` the certificate near the maximiser.
- `independent/`: a second check written separately.
- `logs/`: output of the runs.

**Use of AI.** The proof, the code and the text were produced by Claude Opus 5.6 (Claude Code) at the request of Daniel Seijo. Two further Claude agents reviewed it: one attacked the
proof and the code, the other rewrote the computation from scratch. The first found a bug (a false `PROVED` for some parameters, not reached by the runs used), now fixed and covered by a control.
No human mathematician has checked the proof, and it is not formalised in Lean.
