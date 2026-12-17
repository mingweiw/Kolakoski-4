# Counting all optimal word vectors across a range of lengths

17 December 2026 · Proposed proof and exact computations

At order 279 there are precisely **347,892,350,976** different word-count vectors of shortest locally smooth circles. Exactly \(11/27\) of these vectors have as many ones as twos. At 280 the period is unchanged, and all \(2^{28}\) vectors are balanced. What changes between the two problems?

## 1. Which vectors survive?

Use the [weighted graph](cover_plateau.md) at the first order \(r\) requiring \(D_h=2\cdot3^h\) sites, in the range ending at \(b_h+1\). Throughout this note an optimum is counted by the multiplicities of the length-\(n\) words. **Different cyclic spellings with the same multiplicities count once.** Use the reference circulation of that graph as the origin.

At order \(r\) every vertex has a change edge and a stay edge, the latter already combined with a forced change if its target is protected. For a vertex \(v\) unprotected at \(r\), let \(a_v\) be the variation in the multiplicity of the change edge out of \(v\), and \(b_v\) the variation on the stay entering \(v\). This stay has not been combined with a change. The letter \(b\) with a vertex subscript in this paragraph and below denotes this variation.

**Survival rule.** At each order \(n\) in the range \(r\le n\le b_h+1\), the surviving vectors are exactly those satisfying
\[
             a_v\ge b_v \qquad(r<\ell(v)\le n).
\]
There is a bijection to the optimal vectors at \(n\). The digit excess is preserved.

To see this, expand every contracted edge at its intermediate vertex. This gives multiplicities for ordinary stays and changes. At any newly protected vertex, each entering stay requires a separate outgoing change. At least one further change must remain for the change-change transition. The reference gives two changes and one incoming stay, so this condition is precisely the displayed inequality. When satisfied, combine each such stay with its following change in the multiplicities. Conservation and total cost persist, all the lower bounds hold, and the graph theorem realizes the new multiplicities. Undoing these combinations is unique. In particular the test does not require that a **given spelling** at \(r\) still works at \(n\).

For each assignment with digit excess \(e\), put
\[
           t=\min\big(\{b_h+2\}\cup
           \{\ell(v):\ell(v)>r,\ a_v<b_v\}\big).
\]
It contributes exactly once for every order from \(r\) through \(t-1\).

## 2. Reducing the enumeration

Take tight original edges inside strong components of the tight residual graph at \(r\). All omitted edges are fixed at their reference values. Conservation of variations holds separately in each component. The new constraints are also separate. Indeed both edges tested at \(v\) are incident to \(v\), so any varying edges used there belong to the same component.

If the component dimension equals its number of independent swaps from the preceding paper, the choices form a cube. A chosen swap reduces the two original changes and increases the two cross stays. It therefore stops being allowed as soon as one of its four vertices becomes protected. This remains true with several simultaneous swaps. At a tested vertex the changes can only decrease and the incoming stays can only increase, so one choice cannot compensate for another. Thus \(f\) surviving swaps in such components contribute a factor \(2^f\) at excess zero.

In each remaining component direct the retained **original** edges forward. Positive costs and tightness imply strict increase of potential, hence a topological ordering. Process vertices in this order. For each unprocessed vertex retain the net variation already entering it, and the part due to an incoming stay when its center was unprotected. When processing a vertex, the two outgoing variations must sum to the net variation. Enumerate their splits. Each has lower bound zero, except for the change at a vertex unprotected at \(r\), whose lower bound is \(-1\). A fixed outgoing edge has variation zero. Reject impossible splits and record new failures using §1. Accumulate the digit excess by multiplying each variation by the signed excess of its emitted digits.

For each pending state keep counts by \((t,e)\). When two partial histories have the same pending data, subsequent splits use the same rules. Their counts can be added at each \((t,e)\). At the end no vertex is pending. Every feasible integral circulation is read once by its outgoing choices. For each \(n\), retain only terms with \(t>n\), convolve the excess distributions from the separate components and apply the power of two above. It suffices to recompute this product when a term or swap expires.

## 3. Numerical examples

For \(h=11\) at \(r=279\), 32 independent choices lie in components whose dimension equals their number of swaps. Four other components each have 30 vertices, dimension two and one swap. Two have options of excess \(0,0,2\), and two have options of excess \(0,0,-2\). Thus the generating polynomial at 279 is
\[
 2^{32}(2+z^2)^2(2+z^{-2})^2
   =2^{32}\big(4z^{-4}+20z^{-2}+33+20z^2+4z^4\big).
\]
All four exceptional options expire at 280. The next table gives total counts at the constant cost of 354,294. A [second computation](verify_tour_balance.py) on the original graph at 279 uses all 223,242 required words and agrees with the five coefficients.

| Order | Vectors | Fraction balanced |
|---:|---:|---:|
| 279 | \(81\cdot2^{32}\) | \(11/27\) |
| 280 | \(2^{28}\) | 1 |
| 281 | \(2^{12}\) | 1 |
| 282–284 | 16 | 1 |
| 285–301 | 1 | 1 |

At \(h=20,21,22,23,24\) each exceptional component has 50 vertices, dimension six and five swaps. Each gives 48 choices at the first full-cost order, with 16 choices outside the swap family. They all have zero excess. In particular there are balanced vectors that cannot be obtained by swapping.

| First full-cost order | Exceptional components | All vectors |
|---:|---:|---:|
| 10,847 | 4 | \(81\cdot2^{14924}\) |
| 16,273 | 4 | \(81\cdot2^{29608}\) |
| 24,412 | 8 | \(6561\cdot2^{58864}\) |
| 36,626 | 24 | \(3^{24}\cdot2^{115216}\) |
| 54,946 | 36 | \(3^{36}\cdot2^{227524}\) |

At height 25 two types of exceptional component occur together. Of the 96 exceptional components, 88 have the preceding form and eight have 32 vertices, dimension two and one swap. Each of the latter gives four choices, all balanced. At order 82,420 the resulting number of optimal vectors is
\[
              2^{454920}\,48^{88}\,4^8=3^{88}\,2^{455288}.
\]
The period is 1,694,577,218,886. In this case all vectors already balance when the full cost is first required. Only swaps remain from 82,536. Just one count vector remains from 84,561 through 87,990. The computation divides the full-cost range into 2,092 constant intervals.

The [table](data/cover_faces.csv) lists one row per constant interval and excess. Its last two columns give the exponent \(p\) and odd part \(m\) of the count \(m2^p\). Endpoints are inclusive. The [raw data](data/cover_faces.txt.gz) from the [compiled graph](cover_plateau.cpp) give each height, the exceptional components, retained edges, grouped swap expiries in the other components and the totals. The [checker](count_faces.py) runs the enumeration, verifies all three thresholds at and beyond the first full cost, and compares the distributions to direct word-graph counts whenever available. It can also regenerate all the compressed graphs.

## 4. Constructing the extreme example

The [354,294 digits](data/unbalanced279.txt.gz) at order 279 have 177,149 twos. The [constructor](extreme_local.py) starts at the reference and allows both directions of each tight edge, restricting decreases to edges above their lower bound. A directed cycle of positive signed excess improves the count of twos at fixed total cost. Apply one copy at a time. The process terminates since the excess increases at fixed length. When no improving cycle remains, no better feasible point exists by cycle decomposition. A longest-path relaxation with a free starting vertex and sign reversed on reverse arcs detects an improving cycle or constructs the potential that excludes it.

The two changes used at 279 each add two to the excess. After taking an Euler circuit, expand its contracted moves and integrate. The literal check compares the set of all 354,294 cyclic windows against the language constructed by independently forbidding minimal nonsmooth factors.
