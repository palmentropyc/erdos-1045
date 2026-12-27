# Erdős problem 1045 for n = 6 and n = 7

**Problem.** For z_1,…,z_n ∈ ℂ with |z_i − z_j| ≤ 2 for all i, j, put Δ = ∏_{i≠j}|z_i − z_j| = ∏_{i<j}|z_i − z_j|². What is the
maximum M(n) of Δ, and is it attained by the regular n-gon?

**Theorem.**
1. M(6) = 2^24 (√3−1)^18 = 6^6·(2√3−2)^18/3^6 ≈ 61159.21875. The maximiser is unique up to congruence and relabelling: with
   ω = e^{2πi/3}, r₁ = 2/√3, r₂ = 2 − 2/√3, it is A_k = r₁ω^k, B_k = −r₂ω^k (k = 0,1,2).
2. M(7) = 7^7 / cos(π/14)^42 ≈ 2392440.21844. The regular heptagon of diameter 2 is the unique maximiser up to congruence and relabelling.

This is a finite case, not the whole problem. The proof is computer-assisted: Sections 1–2 are by hand, Section 3 is by hand plus an
interval computation, Section 4 is an exhaustive interval branch and bound.

**Priority (added 27 December 2026).** The theorem is not new. D. Z. Liu, "Exact values and uniqueness for the Erdős–Herzog–Piranian distance product at n = 6, 7, 8 and 9", [doi:10.5281/zenodo.23288140](https://doi.org/10.5281/zenodo.23288140) (10 October 2026), proves it and more;
E. Efe, [doi:10.5281/zenodo.23730135](https://doi.org/10.5281/zenodo.23730135) (October 2026), proves that the regular n-gon is the unique maximiser for odd n ≤ 15; J. Radoff, [doi:10.5281/zenodo.24693811](https://doi.org/10.5281/zenodo.24693811) (November 2026), gives another proof for n = 7. We found these records only after writing this text and have read only their abstracts.
What follows is an independent proof by a route similar to Liu's.

**Other earlier work.** n ≤ 5 is proved in Cambie–Decadt–Dong–Hu–Tang, arXiv:2603.07088 ([CDDHT]). They found the n = 6 value and the regular
heptagon numerically and say they cannot rule out further local maxima. A post of 13 Aug 2026 in the erdosproblems.com thread
(user mzn) announces the bracket 1.310854… ≤ M(6)/6^6 ≤ 1.441937. B. Hu's Lean project (github.com/Rogerhu12/Erdos1045) treats odd
n ≥ 2^100000000 and even n ≥ 2^(10^120). The even-n configuration for n = 6 is due to Q. Tang. The connectedness lemma and the
use of thrackle-type arguments are from [CDDHT]; short proofs are included to make this self-contained.

## 1. Structure of a maximiser

A maximiser Z exists by compactness, and Δ(Z) > 0, so its points are distinct. Call a segment between two points of Z at distance 2 a
*diameter*, and let G be the graph of diameters.

**Lemma 1 ([CDDHT]).** G is connected.
*Proof.* Otherwise Z = S₁ ⊔ S₂ with all cross distances < 2. Translate S₁ by w ∈ ℂ. For small w all constraints still hold, and log Δ changes only
through 2∑_{a∈S₁,b∈S₂} log|a + w − b| = 2 log|P(w)|, with P a nonconstant polynomial, P(0) ≠ 0. log|P| is harmonic and nonconstant
near 0, so it has no local maximum at 0. Contradiction. ∎

**Lemma 2.** Any two diameters have a common point.
*Proof.* Let ab and cd be disjoint diameters. If a,b,c,d are in strictly convex position, ab and cd are opposite sides of the quadrilateral (they
are not its crossing diagonals), and the two diagonals have total length > |ab| + |cd| = 4, so one is > 2. Otherwise one of the points, say d, lies
in conv{a,b,c}. Let e ∈ ab be the point where the ray from c through d leaves the triangle (if a,b,c are collinear, d lies on a segment between
two of the points a,b,c; d ∉ ab, so d lies strictly between c and an end point of ab, and |cd| < 2). As d ∉ ab, |cd| < |ce| ≤ max(|ca|,|cb|) ≤ 2.
Contradiction. ∎

**Lemma 3.** Let va, vb, vc be diameters with b strictly inside the angle avc. Then vb is the only diameter at b.
*Proof.* Distances ≤ 2 force the angles between diameters at v to be ≤ π/3, so the three rays lie in a sector of angle ≤ π/3 and a, c are strictly on
opposite sides of the line ℓ = vb. Let bw be a diameter, w ≠ v. If w ∈ ℓ then w = 2b − v and |vw| = 4, impossible. So w is strictly on one
side of ℓ, say that of a. Then bw meets the closed half-plane containing c only in b, and vc meets the closed half-plane containing a only in v ≠ b.
So bw and vc are disjoint, contradicting Lemma 2. ∎

**Configurations Z(W,α).** For a word W = W_1…W_{n−2} in {B,T} and α ∈ ℝ^{n−2} let θ_0 = 0, θ_j = α_1+…+α_j. Start with b = 0, t = 2.
For j = 1,…,n−2: if W_j = B, replace t by the new point b + 2e^{iθ_j}; if W_j = T, replace b by the new point t − 2e^{iθ_j}. Z(W,α) is
the set of all n points obtained.

**Proposition 4.** Every maximiser is congruent to some Z(W,α) with α ∈ (0,π/3]^{n−2}.
*Proof.* Let 𝒯 be a spanning tree of G. By Lemma 3 (applied to edges of 𝒯), at a vertex v a neighbour strictly inside the angle spanned by the edges
of 𝒯 at v is a leaf. So v has at most two non-leaf neighbours, and those are angularly extreme at v. Since n ≥ 3 the non-leaf vertices of 𝒯 form a
nonempty subtree with maximum degree ≤ 2, i.e. a path v_1,…,v_s. At v_i list the edges of 𝒯 in angular order from v_{i−1} to v_{i+1}
(for i = 1 end with v_2, for i = s begin with v_{s−1}; for s = 1 use either angular order). Concatenating, and writing the shared edges v_iv_{i+1}
once, gives an order e_0,…,e_{n−2} of all edges of 𝒯 in which e_{j−1} and e_j share a vertex v(j) and e_j is obtained from e_{j−1}
by a rotation about v(j) by an angle in (0,π/3], in a sense that is constant for each v_i. *The sense is the same for v_i and v_{i+1}:* let
f = v_iv_{i+1}, let v_ia and v_{i+1}c be other edges of 𝒯. Neither a nor c lies on the line of f (as in Lemma 3), and by Lemma 2 v_ia and v_{i+1}c
meet, so a and c are on the same side of that line. If this is the right side of the direction v_i→v_{i+1}, the rotation at v_i that ends in f is
counterclockwise, and the rotation at v_{i+1} that starts from f is counterclockwise as well; for the left side both are clockwise.
After a reflection all rotations are counterclockwise. 𝒯 is bipartite; call the classes bottom and top, and let θ_j be the direction of e_j from its
bottom to its top end point. A rotation about either end point by α adds α to θ. After a rigid motion, e_0 is the segment from 0 to 2 (bottom end 0), and with
W_j = B or T according to the class of v(j) the configuration is Z(W,α). ∎

**Symmetries.** Exchanging B and T in W gives a congruent configuration (rotation by π), and so does reversing both W and α (list the edges
backwards and reflect). So one word from each class suffices: 3 classes for n = 5, 6 for n = 6, 10 for n = 7.

We therefore have to maximise F(α) = log Δ(Z(W,α)) over α ∈ [0,π/3]^{n−2} subject to all distances ≤ 2, for each class.

## 2. The candidates

* n = 7: α* = (π/7,…,π/7), W = BTBTB gives the regular heptagon of diameter 2 (six of its seven diameters are the tree edges).
  Its circumradius is R = 1/cos(π/14), so Δ = 7^7R^42.
* n = 6: α* = (π/6,…,π/6), W = BTTB gives the configuration {A_k,B_k}. Here |A_jA_k| = 2 (3 pairs), |A_kB_k| = r₁+r₂ = 2 (3 pairs), for j ≠ k
  |A_jB_k|² = (r₁+r₂)² − 3r₁r₂ = 2(√3−1)² (6 pairs), |B_jB_k| = √3·r₂ = 2(√3−1) (3 pairs), so Δ = 2^12·2^6(√3−1)^12·2^6(√3−1)^6 = 2^24(√3−1)^18.

In both cases exactly one diameter pq of the candidate is not a tree edge. Put g(α) = |z_p − z_q|², u = 4 − g.

**Lemma 5.** ∇F(α*) = λ∇g(α*), where λ = (n−1)/8 for the regular n-gon, n odd (3/4 for n = 7), and for n = 6
λ = (G_A − G_B)/(4√3), G_A = 2/r₁ + 6r₁²/(r₁³+r₂³), G_B = 2/r₂ + 6r₂²/(r₁³+r₂³); λ ≈ 0.158494 > 0.
*Proof.* Regard log Δ and the squared diameters as functions of the points. Their gradients at z_k are ∑_{j≠k} 2(z_k−z_j)/|z_k−z_j|² = 2·conj ∑_{j≠k} 1/(z_k−z_j), and
2(z_k − z_j) for a diameter z_kz_j.
*Regular n-gon:* the first is (n−1)z_k/R²; the sum of the second over the two diameters at z_k is 4(1+cos(π/n))z_k = 8cos²(π/2n)z_k = 8z_k/R². So
∇ log Δ = ((n−1)/8)·∑_{diameters} ∇|e|².
*n = 6:* by symmetry all gradients are radial. With ∑_j 1/(z−B_j) = 3z²/(z³+r₂³) and the analogous formula for A_j, log Δ has outward gradient G_A at A_k and
G_B at B_k. The diameter A_kB_k contributes 4 outward at both ends, and the two diameters A_kA_j together 4√3 at A_k. So
∇ log Δ = (G_B/4)∑∇|A_kB_k|² + λ∑∇|A_jA_k|².
Now compose with α ↦ Z(W,α). Tree edges have constant length 2, so only the term of pq remains. ∎

## 3. Near the candidate

Let N = {α : |α_k − α*_k| ≤ (π/3)/3200 for all k} and M = F + λu − κu² with κ = 1/20 (n = 6), κ = 1/50 (n = 5, 7).

**Proposition 6.** If α ∈ N is feasible, then F(α) ≤ F(α*), with equality only for α = α*.
*Proof.* `local_cert.py` proves, in interval arithmetic (mpmath `iv`, 30 digits), that on N the Hessian of M is negative definite (interval LDLᵀ on a
finite cover of N) and κu ≤ λ. Since u(α*) = 0, Lemma 5 gives ∇M(α*) = 0, so α* is the unique maximiser of M on the convex set N. For feasible α ∈ N we have
u ≥ 0 and u(λ−κu) ≥ 0, so F(α) ≤ M(α) ≤ M(α*) = F(α*). ∎

(The quadratic term is needed for n = 6, where F + λu alone is not concave.)

## 4. Away from the candidate

**Proposition 7.** Let T = 61159.2187 (n = 6), T = 2392440.218 (n = 7); T is smaller than the value of Δ at the candidate (checked in interval arithmetic by `local_cert.py`). For each class of words W and each feasible α ∈ [0,π/3]^{n−2} with
(W,α) ∉ {candidate word} × N, Δ(Z(W,α)) < T.
*Proof.* `bnb.cpp` subdivides [0,π/3]^{n−2} into boxes. For a box with centre c and half-widths r_k it encloses each d² = |z_a−z_b|² on the box in two ways, by direct interval evaluation and by
the mean value form d²(c) ± ∑_k sup|∂d²/∂α_k|·r_k (valid everywhere, d² is a smooth function of α), and intersects them. The derivatives are: if z_b is moved by α_k, z_a is not, and p is the pivot of the rotation, then ∂d²/∂α_k = 2·(z_a−p)×(z_b−p). A box is discarded when one of these is verified:
 1. some d² > 4 on the whole box (infeasible);
 2. ∏ min(sup d², 4) < T;
 3. for some multipliers λ_e ≥ 0, Δ(c)·exp(−∑λ_e(d_e²(c)−4) + ∑_k sup|∂_k(F − ∑λ_e d_e²)|·r_k) < T. This is valid because on the feasible set F ≤ F − ∑λ_e(d_e²−4), and the mean value
    theorem applies on the box. It is applied only if every d² has a lower bound > 10⁻⁹ on the box, so that F is smooth there; boxes containing
    degenerate points (such as α_k = 0) can only be discarded by rules 1 and 2. The multipliers are chosen heuristically; any λ_e ≥ 0 gives a correct bound (λ = 0 is reported as "gradient");
 4. the box is contained in N (candidate word only).
Otherwise the box is halved. The program ends with no box left for all 6 + 10 words (logs/bnb_n6.txt, logs/bnb_n7.txt). ∎

Arithmetic: IEEE doubles, every interval operation widened by at least one ulp after rounding to nearest; angles are exact integer multiples of (π/3)/2^20; sines and cosines come from
Taylor polynomials evaluated in the same interval arithmetic, not from the system library.

**Proof of the theorem.** Let Z be a maximiser. By Proposition 4 and the symmetries it is Z(W,α) with W one of the listed words, α feasible. Δ(Z) ≥ Δ(candidate) > T, so by Proposition 7
W is the candidate word and α ∈ N, and by Proposition 6 α = α*. ∎

## 5. Reproducing and checks

`./run_all.sh` (needs clang++ or g++, Python 3 with mpmath; about 30 s on 11 threads) runs n = 5 (known, as a test), n = 6, n = 7, the local certificates, and three
negative controls that must fail. Tested on macOS/arm64 with Apple clang only.

`independent/run.sh` is a second verification of Propositions 6 and 7 written from the statement alone, without access to `bnb.cpp` or `local_cert.py`. It uses another bound
(log x ≤ log m − 1 + x/m, which turns the objective into a trigonometric polynomial, then a second-order Taylor bound), treats all 2^{n−2} words without the symmetry
reduction, and re-verifies every discarded box with separate interval code. It assumes that libm's sin, cos, log are accurate to 4 ulp; `bnb.cpp` does not need that assumption.
It does not cover Proposition 4, which rests on the proof in Section 1.

Neither program nor the proof is formalised, and no human referee has read them.
