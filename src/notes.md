# Square-site lower bound: construction and limitations

I used only the shipped statement, instruction and checker, and derived the search and certificate from those rules. No outside results or code were retrieved.

## Domino

Take the horizontal pair (0,0),(1,0) with translations (1,1),(1,-1). Write q=1-p. The nonempty types in order are left, right and both, with masses pq,pq,p². E and N have the same relation: a left singleton needs the next left site, while a right singleton or both accepts every nonempty type. W and S exchange left and right. Hence the failure ray for E,N is (1,q,q). In the positive part of S use (s,1,1) and (1,1,1), and in U use (1,s,1) and (1,1,1). Swap the singleton entries for the other two directions.

To see the binding recursion, use two positive rays of ratio s and one reversed failure ray in F. After cancelling the common factor pq the child masses are q s²,1,p. The outgoing weak/strong ratio is f(s)=1-1/(1+p+q s²). The G update with parent ratio u, a failure in N and a positive message in S similarly gives 1-1/(1+p+q s u). Starting from h and the root message thus forces the limiting ratio in any closed cones for these contacts. Both sequences converge to the same fixed point (the maps are contractions here). The construction iterates the first map from zero, rounding down on an integer grid. The official checker verifies all combinations, not just these extremizers.

For the E,N union event following entry from E, the conditional probability of two failures is

    [q² + (u+p/q) q⁴] / [1+u+p/q].

It must be at most p². At p=11/25, taking u=1 initially and s=1/(1+q) from h, just one required G update gives u=0.444127708095781... and exceeds the allowed failure probability by 0.00127872364672. Enlarging the cones cannot fix that inequality. This is an obstruction for this particular domino, not a global impossibility result. `domino.py` compares the required ratio with f at that ratio by rational arithmetic, and uses Farey mediants to respect the denominator cap.

## Other blocks

`screen.cpp` enumerates lattice directions modulo signed axis exchanges, grows connected sets without repeated residues, and also samples perturbed compact fundamental domains. The port projection graph joins two ports if they have a path with nonport interior. Its connected nonempty subsets are exactly the realizable nonempty traces: open just a witnessing connected set for sufficiency. A connected graph with m vertices has at least m(m+1)/2 connected subsets (take paths of a spanning tree indexed by their endpoints, including singletons). Thus at most six ports need be considered for a connected template.

For an incoming face A let Z be its core-hit probability. By R, Z >= q. For the straight outgoing direction, h is at most Z and vanishes unless the opposite face is hit. U0 and the single-child D inequality therefore require that the core hit both faces with probability at least q. More tightly, the normalized contribution of a possible component is at most min(1,(1-q^j)/q), where j is the number of accessible target sites, and zero if it misses A. The search first gives all interior sites for free, then examines actual configurations. It branches on priority only where competing components remain; optimistic probabilities across those choices prune whole families. At fixed port masks and face supports the maximal edge lists bound the increasing events from above. The Python stage enumerates edge covers of surviving supports.

`cones.py` uses the checker's exact configuration counts, grouping identical nonzero relation columns. Normalized image coefficients lie in a simplex. Per-coordinate lower bounds cut this down to a translated simplex, with one vertex per distinct column and a separate exceptional ray (failure or root). The engine widens it by lowering violated bounds with integer division over all generator products. This family is not complete. Only a valid verdict from the unchanged checker can promote a candidate. Floating-point screening, discrete parameter probes, and restricted shape families do not establish a universal upper bound.
