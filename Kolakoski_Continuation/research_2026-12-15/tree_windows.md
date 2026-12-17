# From a tree of orientations to ordinary word counts

16 December 2026 · Proposed proof for review

Here the [aggregate expansion](tree_averages.md) starts with a nonempty word \(U\). A binary label tree chooses \(2^j\) lists of \(2j\) run colors, using one free bit and one prescribed bit per pair. All lists are used once. For a smooth word \(v\) of height \(h\) and terminal length \(e\), the canonical probability is \(\rho[v]=3^{-h}2^{-e}\). The height stops when the trimmed derivative first has length 0 or 1.

Let \(F_j(v)\) count occurrences **entirely within** the \(2^j\) output words, including overlaps, and let \(N_j\) be their combined length. Let \(E_{j,H}\) be the maximum relative error of the whole-tile counts at a single height \(H\),
\[
 E_{j,H}=\max_{a,\omega}\left|
             2\cdot3^H C_{j,H}(a,\omega)/N_j-1\right|.
\]
Each tile count includes its seed \(a\) and all its entering colors \(\omega\).

**Theorem 1.** For \(H\le j\) and every tree of labels,
\[
 \max_{\substack{v\ne\varnothing\ \mathrm{smooth}\\H(v)\le H}}
             \left|\frac{F_j(v)}{N_j\rho[v]}-1\right|
 \ \le\ E_{j,H}+C(j+1)
                  \left(\frac{3}{\sqrt2\, A_-^2}\right)^j ,          \tag{1}
\]
where \(A_-=1.499984389662743\) is a [checked uniform length bound](growth.md). In particular with independent fair labels the left side is \(O(e^{-\delta j})\) almost surely for \(H=2\lfloor0.49998 j\rfloor\), by [the aggregate theorem](tree_averages.md#4-counting-every-key-at-once). It remains true with any fixed finite number of consistently prescribed rays.

**Theorem 2.** For the actual [odd circles](odd_circles.md), take \(U=1\) and the maximal tree of the generator \(g_1\). Count occurrences cyclically in \(w_j\), once per starting site modulo \(n_j\). Then the left side of (1) for these cyclic counts is **exactly** \(E_{j,H}\) for every \(H\le 2j\). For \(H=2r\) there is a formula on the shorter circle,
\[
   C_{j,2r}(a,\omega)=
     \#\{p<n_{j-r}:(w_{j-r})_p=a,\
                \omega\in T_r(w_{j-r}^{(p)})\}.                    \tag{2}
\]
Thus the check for all these words requires only incidences of single lists with the [rotation trees](rotation_trees.md) and the corresponding seed. Counting how many different trees occur, without their labels at the marks, is insufficient.

## 1. The anchor of a word

Take a complete hierarchy of \(h\) integrations. An observed word \(v\) of height \(h\) designates one cut on the top row, a prescribed list of \(h\) entering colors there, and possibly a prescribed digit there. For one derivative remove an exposed singleton run at either end. The first retained run starts at offset zero or one. A double at the left starts at zero. For a deleted singleton start one position later. When both runs of an unequal pair disappear the relevant cut is between them, with entering color the second digit. These are all the possibilities for an empty terminal at one step.

Repeat up to the terminal word or gap. The color at each stage is known from the observed word. Moving each such color to the site descending from the final top cut uses only the intervening observed runs. Conversely, given the top cut and these entering colors, the shorter word lifts uniquely including its required guards. At a deleted singleton one needs just one site of the adjacent run, automatically of the opposite color. The color to use at the left of the retained portion is obtained by reversing the known parity of the number of intervening runs. This inverts the construction inductively. See also [the trimmed derivative](returns.md#two-probability-spaces). For a nonempty terminal impose the specified digit at the top cut. For an empty terminal allow either digit immediately to the right.

In a finite hierarchy the converse can fail at an endpoint. A margin of \(h+1\) top sites on either side suffices. A step produces at least one descendant per outside site and steals at most one such site at each end to supply guards. An actual internal occurrence always produces its cut by the forward procedure, including when the occurrence touches the end. Two occurrences with the same cut and indicated data would have identical positions by the inversion. Thus all discrepancies between the anchor count and \(F_j(v)\) come from top cuts within \(h+1\) of an endpoint.

## 2. A boundary bound across the whole collection

The key point in (1) is to count the boundary cuts **for the prescribed colors**. A charge per final output word would lose too much. For \(h=2r\), fix one of the \(2^{j-r}\) earlier branches. All remaining choices expand the same top word at this stage. At a given position of it the prescribed \(h\) colors have at most one possible starting list, since transport from the initial cut is a permutation. Thus each boundary position in this word is charged at most once. For \(h=2r+1\) first specify \(j-r-1\) complete pairs and one more free bit. There are \(2^{j-r}\) possibilities and the same argument applies.

The entire endpoint cost is therefore \(O((h+1)2^{j-\lfloor h/2\rfloor})\). Dividing by \(N_j\rho[v]\) and using \(N_j\ge c\,2^j A_-^{2j}\) gives at most
\[
                     C(h+1)(3/\sqrt2)^h A_-^{-2j}.
\]
For \(h\le H\le j\) this gives the term in (1). It decays exponentially since \(A_-^4>9/2\). All comparisons at height \(H\) project with no increase of relative error to smaller heights, by the complete-key projection. For the empty terminal add the two seed counts, which doubles the target as required. This proves (1).

The elementary constants alone also give a positive range. With \(A_-=4/3\) take any fixed \(0<\alpha<\log(32/25)/\log(64/25)\) and \(H=2\lfloor\alpha j\rfloor\). Then \((3/\sqrt2)^{2\alpha}<(4/3)^2\), so the endpoint cost still decays exponentially.

## 3. The cyclic formula and the reverse inequality

In the odd circle the marked pieces are consecutive in orbit order. Their joins are complete run joins at the prescribed cuts, and the final join restores all \(2j\) colors. Top rows may be used periodically with no endpoints. The anchor argument now has no loss. For the reverse inequality, every key \((a,\omega)\) at height \(H\) is measured by an actual smooth test word. Start with \(a\), integrate with the indicated entering color and at either end add a single opposite guard if that end run is a singleton. For a singleton run alone this means a guard on **both** sides. Continue for \(H\) steps, transporting each prescribed color back from the marked cut to the beginning of the interval before integrating. Each trimmed derivative recovers the exact preceding word, and the final test word has height \(H\) with terminal digit \(a\). Its anchor counts precisely that one key. This proves the equality.

To see (2), the row \(2r\) levels above \(w_j\) is \(2^r\) copies of \(w_{j-r}\). The entering lists at their beginnings run once through the maximal set at depth \(2r\), starting at the constant 1 colors. Transport to position \(p\) gives exactly the projected set of the rotation by \(p\). This proves the formula.

## 4. How uniform the random result is

The same random labeling works almost surely for **all** binary starting words \(U\) of length at most \(\exp(cj)\) at generation \(j\), with some \(c>0\). For smooth starting words the length range can be increased to \(\exp(\exp(cj))\). The constants in (1) are uniform. In the [probability estimates](tree_averages.md#4-counting-every-key-at-once), the chance of failure for one \(U\) is bounded by \(\exp(-\exp(c'j))\) for some \(c'>0\) independent of its length. Indeed the factor \(|U|\) cancels in the ratio of the maximum branch length to the total. Choose \(c<c'\) and sum over the indicated words. For the second assertion use the polynomial upper bound on the number of [smooth words of each length](complexity.md). No independence between different starting words is required.

For example one can start at the digit 2 and prescribe the ray of all color 2. The successive words on that ray are nested prefixes of \(W\). The aggregate theorem still holds almost surely for the other labels. The contribution of the specified ray tends exponentially to zero by (4) of [the length calculation](tree_averages.md). Frequencies on that single ray would require additional information.
