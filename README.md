# Site percolation on the square lattice · Problem 18

**Certified lower bound:** $p_c(\mathbb Z^2)\ge 248679644/446632477\approx0.556788090446007$. This exceeds the published 0.556 by about 0.00078809 and the task's public 0.5567 by about 0.00008809. The L4 threshold, 0.560, remains open here.

This is a Level A (exact certificate) result, milestone **L3, score 31.8685**. The checker itself writes `L3` in both `level` and `milestone`; A describes the evidence, not another returned field. Only `submission/certificate.json` is the submission. Both candidates below passed the unmodified checker with built-in records `9462f211ec4a`.

| Candidate | Exact lower bound | Closure products | Exact simplex fallbacks | Minimum domination slack |
|---|---:|---:|---:|---:|
| Release | 248679644/446632477 | 128 | 0 | 1.919 × 10⁻¹³ |
| Sharp comparison | 302622287/543514296 | 324 | 12 | 4.368 × 10⁻¹⁸ |

We chose the wider margin at the same score, giving up approximately 10⁻¹³. Fallbacks are not proof failures: even the fast path verifies exact rational coefficients. Counts are from separate single-worker profiling runs, not fields in the official verdict. `results/official_check_output.txt` and `results/verdict.json` are identical raw stdout; `results/sharp_verdict.json` is the other replay. The working notes and historical trace refer to the sharp search incumbent, not the packaging decision.

## Reproduce and verify

From the repository root, with Python 3.10+ and no third-party packages:

```sh
python3 -B verify.py
python3 -B src/reproduce.py
python3 -BO verify.py
python3 -BOO verify.py
```

The generator starts from the selected rational and a grid of 10¹³, not a saved JSON string. The verifier checks the manifest, the stricter two-ray domino schema, the exact complement, checker output, audit totals and paired trace records. It independently evaluates all certificate conditions with `Fraction`, without importing the generator or task checker. It does not validate its own provenance, prove the task's exploration theorem, or rerun the screen.

For an official replay put a separate, unchanged Problem 18 task pack **beside** this repository as `task_pack/`. Checker SHA-256: `a111216ba7a885c071c5871e22adb9686ca8b5457e7cddd35f75bc3f68b5def7`.

```sh
run=$(mktemp -d)
cp -R submission "$run/"
export RSI_CHECK_WORKERS=1
python3 -B ../task_pack/tests/check.py "$run/submission" > "$run/replay"
cmp "$run/replay" results/official_check_output.txt
mkdir "$run/sharp"
python3 -B src/domino.py > "$run/sharp/certificate.json"
python3 -B ../task_pack/tests/check.py "$run/sharp" > "$run/second"
cmp "$run/second" results/sharp_verdict.json
export PYTHONPATH="$PWD/../task_pack/tests"
python3 -B src/audit.py submission/certificate.json
python3 -B src/audit.py "$run/sharp/certificate.json"
python3 -B src/families.py > "$run/families.jsonl"
cmp "$run/families.jsonl" results/families.jsonl
```

## Why the certificate works

The matching lattice connects all eight neighbours. Write $p=197952833/446632477$ for its open probability and $q=1-p$ for the square-lattice comparison. Translations $(1,1),(1,-1)$ preserve parity; the two sites of a horizontal domino represent the two cosets, so blocks are disjoint. Left, right and double cores have masses $pq,pq,p^2$; an empty block cannot make a contact. East and north forbid just the left-to-right singleton pair. West and south transpose that relation.

For east and north the child cone has rays $(s,1,1),(1,q,q)$ and the incoming cone has $(1,s,1),(1,1,1)$, where $s=1680123973031/5000000000000$. Reverse the singleton coordinates for west and south. Multiplying type masses by three child messages and summing over compatible child types gives the forward image. Multiplying by an incoming message and two sibling messages and summing over compatible parents gives the reverse image. The verifier solves two coordinates for nonnegative coefficients and checks all three. There are $4\cdot2^3=32$ forward and $12\cdot2^3=96$ reverse products, plus the root and initial messages.

Each incoming ray induces a mixture over parent types. For each of the 18 nontrivial increasing events on three child bits we compare its mixture probability with independent Bernoulli($q$) bits: 144 inequalities. Multilinearity extends closure to the cones; clearing the positive normalizer makes domination linear. The task's exploration coupling then turns square percolation at $q$ into matching-lattice percolation at $p$. Together with the matching-lattice threshold inequality this yields the stated lower bound.

### Where tightening stops

The extremal forward update is $f(s)=1-1/(1+p+qs^2)$; the reverse update replaces $s^2$ by $su$. The two ratios tend to the same fixed point. The east/north union event requires $[q^2+(u+p/q)q^4]/[1+u+p/q]\le p^2$. Thus $u\ge r=(q^2-p^2)/(p^2-q^4)-p/q$ near the boundary. On $[0,1]$ the forward map is increasing and contractive in this range. For $0<r\le1$ the necessary test is $r\le f(r)$. As $p$ increases from 0.4 to 0.5 where the denominator is positive, $r$ decreases and $f$ increases pointwise. For smaller positive $p$ with $p^2\le q^4$ even the union test is impossible.

`src/domino.py` brackets the transition with Farey neighbours starting at 2/5 and 1/2. Below 2/5 where the denominator is positive, the same monotonicity gives $r>r(2/5)>1$. The final rejected and accepted endpoints are $262586463/592462561$ and $240892009/543514296$. Their determinant is one and their denominators sum to more than 999,999,999, so no allowed fraction lies between them. The feasible endpoint's full replay attains the nine-digit rational ceiling for **these contacts**. The selected release is just below that ceiling. Neither rational is claimed to equal the continuous fixed-point limit (about 0.556788090446 in $q$), nor to optimize all templates. See `src/notes.md` for the forced messages.

## What the search ruled out

For opposite faces $A,B$, straight-child domination requires a core meeting both with probability at least $q$. Even ignoring connectivity, the probability that each face has an open site is only $1-q^{|A|}-q^{|B|}+q^{|A\cup B|}$. At $p=11/25$, maximizing the smaller axial upper bound over **976 port sets in 31 non-domino geometries** gives $8569/15625=0.548416<0.56$. The raw open-site event is monotone, so these geometries cannot reach L4 at smaller $p$ either. This does not assume monotonicity of priority-selected cores. `results/families.jsonl` also contains the domino control and three rejected geometries. Its exact largest-core crossing probabilities are for a representative maximizing support, not all orders. `src/phase2.md` explains the port cap and hull synthesis.

Separately, the CPU screen through size 12 recorded **168,213,742 shape visits in the size-12 batch alone**, with zero passes there (`trace` pair `2.24`). These are connected enumeration visits, not distinct laws or rigorous exclusions. Floating filters, restricted lattices, randomized batches and hull widening can miss solutions. `src/screen.cpp` is the final source; `screen2` was its executable name. The earlier screen revisions are recorded in the trace. To exercise the final enumerator with GNU C++ and OpenMP:

```sh
g++ -O3 -std=c++17 -fopenmp src/screen.cpp -o "$run/screen2"
"$run/screen2" 5 -6 0.44 2 2 16
```

`src/search.py` is the historical long-running controller with machine affinity removed, not a reproduction step. It expects a scratch layout with `task_pack/` and `out/screen2` under its project root. CPU only: 20 cores for screening, 12 processes for the family audit, one worker and under a second per official certificate replay. No completion claim for larger sizes. AI models and settings: GPT-6 series (xhigh).

## Sources and cutoff

The solver used the shipped task and checker only. Historical context was checked separately for publication. No external scientific input after the 2026-11-03 cutoff was used. The shipped scoring ledger is evaluation infrastructure, not a source of the construction.

- J. van den Berg and A. Ermakov, *A New Lower Bound for the Critical Probability of Site Percolation on the Square Lattice*, Random Structures & Algorithms **8** (1996), 199–212, CWI publication 1298. The theorem gives 0.556. The historical attributions below were cross-checked against pp. 199–200 and references 5–7, 12, 13 and 15, not by independently reproducing those proofs.
- T. E. Harris, Proc. Cambridge Philos. Soc. **56** (1960), 13–20, with J. M. Hammersley, J. Math. Phys. **2** (1961), 728–733: at least 1/2. Y. Higuchi, Z. Wahrscheinlichkeitstheorie verw. Gebiete **61** (1982), 75–81: strict inequality.
- B. Tóth, ibid. **69** (1985), 19–22: 0.503478; S. A. Zuev, Moscow Univ. Math. Bull. **43** (5) (1988): 0.522105; M. V. Menshikov and K. D. Pelikh, Mat. Zametki **46** (4) (1989), 38–47: 0.5416 (English translation 1990).
- J. L. Jacobsen, arXiv:1507.03027v1 (2015), numerical estimate 0.59274605079210(2), not a bound. J. C. Wierman and S. P. Oberly, *A New Upper Bound for the Site Percolation Threshold of the Square Lattice* (2024), pp. 129–138, DOI `10.1007/978-3-031-62166-6_9`: upper bound 0.666894.
- Public comparator: Caleb Ashton, *A rigorous lower bound for site percolation on the square lattice*, results page entry `z2-site-lower-bound-0.5567`, `index.html` at Git revision `0eb70ec1e74190a086232a571b9dba8ca815f06e` (2026-10-19 21:03:52 UTC). The archived entry claims 0.5567, not peer-reviewed, and already notes saturation at 0.556788090. The shipped `environment/task/task.md` identifies depth-three belief propagation. This is a comparison with the stated bound, not a new claim of discovering its limiting relaxation.
