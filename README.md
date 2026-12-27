# Erdős problem 1045: the exact maximum for n = 6 and n = 7

Partial result on [Erdős problem 1045](https://www.erdosproblems.com/1045): among n points in the plane with all distances ≤ 2, what is the maximum of Δ = ∏_{i≠j}|z_i − z_j|?

| n | maximum of Δ | maximiser (unique up to congruence) |
|---|---|---|
| 6 | 2^24 (√3−1)^18 ≈ 61159.2188 | two concentric opposite equilateral triangles, circumradii 2/√3 and 2−2/√3 (not the regular hexagon) |
| 7 | 7^7 / cos(π/14)^42 ≈ 2392440.2184 | regular heptagon |

Both values were found numerically by Cambie, Decadt, Dong, Hu and Tang ([arXiv:2603.07088](https://arxiv.org/abs/2603.07088)), who proved n ≤ 5. What is new here is the
proof of optimality and uniqueness. The general problem stays open.

- `PROOF.md`: the proof (computer-assisted).
- `run_all.sh`: reproduces every computation. `bnb.cpp` is the interval branch and bound, `local_cert.py` the certificate near the maximiser.
- `independent/`: a second check written separately.
- `logs/`: output of the runs.

**Use of AI.** The proof, the code and the text were produced by Claude Opus 5.6 (Claude Code) at the request of Daniel Seijo. Two further Claude agents reviewed it: one attacked the
proof and the code, the other rewrote the computation from scratch. The first found a bug (a false `PROVED` for some parameters, not reached by the runs used), now fixed and covered by a control.
No human mathematician has checked the proof, and it is not formalised in Lean.
