# The second and fourth Payne comparisons on planar convex domains

**Peiwei Wu and Qian Peng** · [Correspondence](mailto:qianpeng@student.unimelb.edu.au) · December 17, 2026 · `v1.0.0`

[Manuscript source](main.tex) · [Verification programs](verify/) · [Citation metadata](CITATION.cff) · [Repository](https://github.com/zxcipo753/payne-eigenvalue-comparison-planar-convex-domains)

For a bounded nonempty open set, write $\lambda_j$ for the Dirichlet eigenvalues of the Laplacian and $\Lambda_j$ for the clamped buckling eigenvalues. Both sequences start at one and include multiplicities. The buckling quotient is $\|\Delta u\|_2^2/\|\nabla u\|_2^2$ on $H^2_0$, not the clamped plate quotient with $L^2$ mass.

## Results

On **every bounded nonempty planar convex open set** $\Omega$,

$$
\lambda_3(\Omega)<\Lambda_2(\Omega),\qquad
\lambda_5(\Omega)<\Lambda_4(\Omega).
$$

Both ratios $\Lambda_2/\lambda_3$ and $\Lambda_4/\lambda_5$ are uniformly separated from one on this class. The proof gives no numerical value for the margins. There is no symmetry, boundary regularity, polygonal or aspect-ratio hypothesis.

- Together with the [planar odd-index theorem of Levitin and Polterovich](https://arxiv.org/abs/2609.12235v2), these two comparisons give $\lambda_{k+1}\le\Lambda_k$ for every $1\le k\le5$ on planar convex domains. At every odd index the comparison is strict on connected planar domains with a radially accessible nonstraight tangent sector as specified in the paper.
- The weak comparison holds at **all indices** on every planar ellipse and on every concentric shell $B_b\setminus\overline{B_a}$, $0<a<b$, in every dimension $d\ge2$. The ellipse proof includes finite integer checks. The shell proof uses a radial first-order factorization.
- For planar convex domains with John aspect at least $5/2$, $\lambda_7<\Lambda_6$. The aspect is the semiaxis ratio of the maximum-area inscribed ellipse, not the diameter-to-width ratio.
- For arbitrary open subsets of a bounded planar convex set, small relative excess of the first Dirichlet **or** first buckling value suffices at indices two and four. Small second buckling excess alone also suffices at index two. The paper gives separate local convexity and inward-curvature criteria for connected domains.
- In units $\Lambda_2(U)=1$, a connected planar open set $U$ satisfies $\lambda_3(U)<1$ if its zero-extended Dirichlet resolvent at $-1$ is sufficiently close in operator norm to that of an open set whose components with $\lambda_2<1$ are convex. This includes the thin cuts described in Theorem 4(iii).

The unrestricted even comparisons for general nonconvex planar domains and the full convex problem at even indices $k\ge6$ remain open. These results are not an all-domain proof. The manuscript distinguishes Payne's 1955 problem and Friedlander's 2004 first-index result from the [withdrawn 2021 claim](https://arxiv.org/abs/2109.02561), [Friedlander's comment](https://arxiv.org/abs/2109.08821), and the [manifold counterexamples of Buoso and Lotoreichik](https://arxiv.org/abs/2610.20097).

## What is certified

The convex proofs at indices two, four and six are **computer-assisted**. Each finite block covers a closed interval of aspects and a family of shapes, not a sample of polygons. Contact and membership constraints produce an inner polygon and an outer section profile. At a rational threshold $t$, an upper matrix for the membrane must have at least $k+1$ strictly negative directions. A lower matrix for the clamped form must have fewer than $k$, or an enclosing strip must certify the bound directly. Thus $\lambda_{k+1}<t\le\Lambda_k$. The aspect correction is applied over the entire block. An unsuccessful trial cannot certify a node.

The computations combine integer geometry, rational inertia bounds and binary64 intervals with explicit one-sided rounding charges in quadratic-form order. The independent rational audits are cross-checks, not the full shape proof or a formal verification of the analysis. The recorded completed groups give the following totals. The final column lists the beginning of the analytic half-line in each case.

| Index | Finite range | Blocks | Roots | Nodes | Spectral leaves | Geometric exclusions | Tail from |
| ---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | [1, 15] | 70 | 140,885 | 17,508,061 | 8,824,473 | 0 | 15 |
| 4 | [1, 26] | 91 | 133,371 | 5,815,431 | 2,974,401 | 0 | 26 |
| 6 | [2.5, 40] | 49 | 7,448 | 1,872,640 | 940,043 | 1 | 40 |

Each tail uses an integer polynomial test at its initial aspect and the strip bound $W^2\Lambda_1>37.08$ for strip width $W$. The finite runs were completed in groups; the totals are not a claim of one uninterrupted verification run.

## Reproduction

Build the self-contained manuscript from the repository root with `tectonic main.tex`. No external bibliography, graphics or generated tables are needed.

For the checks below use Python 3.12 with the standard library and assertions enabled. The compiled checks require `c++` on the search path with C++17, signed `__int128`, and IEEE binary64 round-to-nearest with gradual underflow. The drivers build temporary executables using `-O3 -fno-fast-math -ffp-contract=off`. Do not use Python optimization, `NDEBUG`, fast math, reassociation or fused contraction. No numerical eigensolver, experimental data directory or search program is needed for the commands below.

Run the following blocks in order in the same shell, starting in the repository root. Each driver must finish successfully with its `PASS` reports. A stopped run or a partial list of blocks is not a certificate.

### Independent checks

```sh
set -e
cd verify
export OMP_NUM_THREADS=1
for check in slab strip ellipse_forms fan moments assembly contacts compact; do
  python3.12 -B "verify_${check}.py"
done
```

The contact audit enumerates 1,058,376 occupations on the three grids. The assembly audit checks 55,340 transverse entries and 48 independent matrix counts. `verify_compact.py` checks 87,176 reduced sectors against rational lower bounds and compares 48 further assembled counts. It can also be run alone from the repository root with `OMP_NUM_THREADS=1 python3.12 -B verify/verify_compact.py`.

### All-index ellipse checks

```sh
python3.12 -B verify_ellipses.py
python3.12 -B verify_ellipse_asymptotic.py
python3.12 -B verify_ellipse_radial.py
```

These use the supplied `ellipse_cert.json` for 481 finite aspect intervals and 18 tails, then check the angular gaps, phase bounds, disk zeros and a radial cover of 635 closed focal intervals. The latter uses 7,318 pairs of polynomial integrations including coarser attempts.

### Complete convex covers

These traversals are substantially longer than the audits. The second comparison requires **both** commands in the first block: `verify_second.py` alone covers only [1.5, 2.1]. The separate `middle()` routine in `verify_aspects.py` proves a weaker bound and is not used here.

```sh
python3.12 -B -c 'from verify_aspects import round_end, long_end; round_end(); long_end()'
python3.12 -B verify_second.py
```

```sh
python3.12 -B verify_fourth.py
python3.12 -B verify_sixth.py
```

The drivers specify all closed block endpoints, check the rational left-end thresholds and verify the terminal tests. The forests visit both children at every split and check `nodes = 2 * (leaves + discarded) - roots`. The manuscript gives the group-level counts and the error analysis. Other exploratory programs in `verify/` are not inputs to this replay.

## Citation and license

Please cite Peiwei Wu and Qian Peng, *The second and fourth Payne comparisons on planar convex domains* (2026), release `v1.0.0`. See [CITATION.cff](CITATION.cff) and the [MIT license](LICENSE).

## Author contributions and disclosure

Peiwei Wu and Qian Peng conceived the research program, shaped the mathematical framework and proof strategy, and take responsibility for the content of the paper. An AI assistant (Antigravity) contributed to proof exploration, verification scripting, and manuscript drafting.

## Proof-Only Verification Runner

Run the canonical proof-only verification suite (or quick manifest & rational check mode):

```bash
python3 -B verify/verify_proof.py --quick
python3 -B verify/verify_proof.py
```
