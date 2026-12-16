# P18 phase 2 — December 16, 2026

The unchanged checker still certifies 302622287/543514296. The separate
`out/margin` construction uses `domino.certificate(197952833/446632477, 10**13)`
with the first two rays reversed in each cone and the optional third ray removed.
It scores 31.8685 with 128 closure instances and zero exact simplex fallbacks.
It is weaker by about 1e-13 and has not replaced the incumbent.

## Reconstructing the screen

The saved PASS counts in long/order8/exact8/pilot are 5482/4/4/54 respectively.
All use lattice columns (1,1),(-1,1), both sites on all four faces, and a
horizontal or vertical domino. RANK is diagnostic output, not accepted output.
The original seed-11 batch retained counters, not its stdout. Its dynamic OpenMP
schedule assigned random streams by worker. Replaying the original binary gave
1284 passes (`out/replay`), all dominoes; this is not the actual 1288-row stream.
The old evaluator ran both rules again at each priority leaf. Counts included
duplicates, not distinct probability laws. The controller discarded 15-field
domino lines before synthesis. The old lattice cap was 16, not a full-tiling
restriction. Signed symmetries and column swaps account for negative determinants.
The priority recursion considers first and largest including ties, branching on
sites in ambiguous components. Edge subsets are handled by port masks, then face
supports, then actual covers in Python. Positive-event screening uses maximal
edges for fixed ports to upper-bound what a smaller edge list could achieve.

## Exact L4 exclusions

For a connected template, the root hits every port. Write A for the incoming
face and B for the opposite outgoing face. U0 conditions on hitting A, and the
straight child's hit probability is bounded above by Z_A times the indicator
of hitting B, since the next block has the same law. Cancelling Z_A gives the
necessary condition q <= P(core hits both). In particular this is at most
1-q^|A|-q^|B|+q^|A union B|, the probability that both faces contain open sites.
This last event is increasing in p, independent of priority, and enlarging edge
lists within a fixed port set cannot shrink it. The argument does not assume
that a core chosen by priority is monotone.

`src/families.py` writes `out/families.jsonl`. For each valid connected geometry
it enumerates all endpoint sets up to six ports and keeps K <= 24. The set of
possible traces is independent of rule and order: open precisely a connected
witness. Seven ports already give at least 28 traces by paths in a spanning tree
of the projected port graph. Among the 31 legal non-domino examples (976 port
sets, including K=21 and 24), the maximum of the smaller of the two raw face
bounds at p=11/25 is 8569/15625 < 14/25. Thus **none of these geometries can
reach L4 at any p <= 11/25**, for any ordering, edges or cones. Three further
matrix/template pairs are invalid. The JSON gives exact largest-rule crossings
for a representative support maximizing the raw bound, not the infinite-depth
BP threshold. These examples do not cover all templates or disconnected blocks.

For the domino both crossings equal 429/625 at p=11/25. The first G update
already forces (1754,779,1754) in U_E for the orientation in the JSON. At
p=87/200 it forces (487,287,487). Both violate D; at p=43/100 U0 itself fails.
See `notes.md` for the limiting ratio equation. A larger hull cannot remove a
forced message.

## Running search

`src/hull.py` starts with eta0, h and U0. It runs synchronous F/G products,
using exact integer forms of all 18 D inequalities and the shipped rational
phase-I simplex for extremality. For growth control it rounds a normalized ray
outward to a chain of grid corners: thresholding the fractional remainders at
a uniform common cutoff has the original point as its mean. To merge a pair
a,b it solves c + V lambda = a, c + V mu = t b, with V the other rays and
all variables nonnegative, then checks containment and strict D. A merge need
not exist. Grid widening, iteration/digit limits and failed merges can cause
false negatives; failure after widening is not a mathematical exclusion.
Only the unmodified checker authorizes promotion. A test at p=111/250 closed
with zero fallbacks (`out/hulltrial.json`).

The phase-1 size-12 job completed with 168213742 screened shapes and no passes.
The replacement controller uses `out/screen2`, `out/search2.log`, `out/search.pid`
on CPUs 96-115. It repeats size 13 from scratch. Determinants 17–64 were searched
through size 8; larger templates include compact random domains through determinant
48 and connected enumeration through determinant 16. This is not exhaustive over
the checker domain. No external sources or checker edits were used.
