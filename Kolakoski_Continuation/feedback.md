# A fixed number of passes with dependent state updates

**14 December 2026.** The [entropy proof for two independent readers](entropy_machines.md) extends to any fixed number of passes, including a backward pass whose updates use the first pass's state at every site. The key is to condition on the outgoing state of an interior piece. Its distribution can be compared with a distribution using only data already known at the marked tile.

## Statement

Fix an integer $r\ge1$. Use the same lower labels, scores, ordered products, trit characters, heights and intervals as in the [two-reader estimate](entropy_machines.md). Each pass $j=1,\ldots,r$ goes in a chosen direction. At site $i$ it updates its own incoming state $s_i^j$ by a deterministic function of
$$
 (a_i,s_i^1,\ldots,s_i^j).
$$
The first $j-1$ streams have already been computed. Each initial state may be chosen arbitrarily. Both the vector and the unitary at a site may depend jointly on all incoming states and the label. Thus at fixed initial states of all passes on a tile, its type determines all its internal data.

There exist $\kappa_r,c_r,C_r>0$ for which (1) of the two-reader estimate holds when the product of the state counts is at most $\exp(\kappa_r h)$ on a binary-rooted tile or $\exp(\kappa_r h/2)$ on an interval. In particular any fixed number of such passes with $N^{o(1)}$ states in each pass has vanishing advantage for predicting singleton parity. This says nothing about predicting the unweighted digit mean.

Here and below, the comparison and numerical bounds are inherited from the [single-reader proof](irreversible_machines.md). We give the additional argument needed for the dependency between passes.

## A decoder for each pass

Use a contradicting sequence with total log state count $o(h)$ and root cost $o(h\Delta^2)$ as in the two-reader proof. For a tile $t$ let $O^j(t)$ denote the outgoing state of pass $j$, and $A^j(t)$ its incoming state from the appropriate end. Define the augmented type
$$
 T^j(t)=(\tau(t), A^1(t),\ldots,A^{j-1}(t)).
$$
If $t$ is a sampled descendant of a window root $b$ and $I$ its index, the augmented root type $R^j=T^j(b)$ and $I$ determine $T^j(t)$ and all earlier-pass streams throughout the root. They also give a deterministic suffix map from $O^j(t)$ to $O^j(b)$ in the reading order of pass $j$. This is why the augmentation uses incoming states.

Equation (2) of the two-reader proof applies separately at each pass, with conditional entropy $H_P(O^j(t)\mid T^j(t))$. The physical position law still depends only on the ordinary root type, a function of $R^j$, and the full history determines the augmented variables of the root. The entropy endpoint cost at any fixed descent depth is bounded by that depth times the log number of states of the pass. Two conclusions follow, averaged over window locations, at every fixed depth $d$ below a root.

1. The state decoder ordered by $p_j(\cdot\mid T^j(t))=P(O^j(t)\in\cdot\mid T^j(t))$ succeeds at every subtree above any fixed positive physical share, outside a set of roots of vanishing probability. These distributions use the absolute height of $t$ in the given experiment. As before, success with the full suffix implies success with every shorter suffix in that same reading direction, once the output there, the intervening labels and earlier streams, and the augmented type at $t$ are known.
2. By the mutual information term of that identity and Pinsker's inequality, for $X=O^j(t)$,
$$
 \left\|\mathcal L_P(R^j,I,X)-
       \mathcal L_P(R^j,I)p_j(\cdot\mid T^j(t))\right\|_{\rm TV}=o(1). \tag{1}
$$
The notation means the average of these distances over window locations. Use an arbitrary fixed state distribution for any null conditioning type. Extending the conditioning type by the previous incoming states imposes no claim about decoding those states from that type's ordinary part.

## Visible pieces

Keep the original $n=10000$ upward window, with marked tile $a$ and root $b$ of height $n$ larger. In each visible tile in the comparisons we need $2r+1$ ordered, pairwise disjoint pieces of a common deeper generation. Write them $P_1,\ldots,P_{2r+1}$ from left to right and call the central piece $c=P_{r+1}$. Use a deterministic type-based choice, taking two heaviest descendants with fixed ties at each of $s$ successive splits where $2^s\ge2r+1$, and then the first $2r+1$ in physical order.

For clarity, repeat the two-reader splitting argument with the same bad event A throughout. For a fixed large $p$ let $K_0=n+9$, $\xi_0=p^{-2}$ and $\delta=p^{-2}$. For each split choose $B_l\ge p$ so large that
$$
 K_{l-1}/(B_l\xi_{l-1}(1-\delta))\le 1/p,
 \qquad K_l=K_{l-1}+B_l,\quad
 \xi_l=\xi_{l-1}\delta/2^{B_l}.
$$
The last-failure bound in the two-reader proof costs at most $1/p+o(1)$ outside A at each split. At fixed $p,r$ all widths and thresholds are fixed. Use $D=\sum_l B_l$, $W=K_s$ and $\xi=\xi_s$. Except at the stated losses each piece has root share at least $\xi$, and the pieces in matching copies coincide. In particular its relative share inside its own tile is at least $\xi$. Use the decoder and direction tests on all visible nodes through $W$, and take the same slow diagonal limit. The only nonvanishing rejection cost is the original bound $0.00027$ on A.

## Which states to record

Condition first on $Z=(\tau(a),O^1(a))$. As in the single-reader entropy calculation, $Z$ and the upward trits $V$ in the window determine the position, root type and root output for pass one. This holds for either direction. The lower limit of the average of $H(V\mid Z)/n$ exceeds $0.4046$.

On retained paths the additional records we want are $O^j(c)$ for $2\le j\le r$, where $c$ is the central piece of $a$. We first describe an algorithm that uses the earlier records to estimate the earlier-pass inputs at $c$. Begin with the entire marked tile. At step $j$ the earlier streams are available in the segment from $P_j$ through $P_{2r+2-j}$ inclusive. For a rightward reader decode the outgoing state of $P_j$ using the recorded output at the end of $a$ for $j=1$, or at the end of $c$ for $j>1$. The earlier streams on this segment specify the augmented type and suffix rule. Then compute forward through the smaller segment from $P_{j+1}$ through $P_{2r+1-j}$, starting immediately after $P_j$ and using all intervening labels. For a leftward reader use the rightmost piece $P_{2r+2-j}$ and the analogous output on the left edge. If a fiber is empty or a requested piece is absent, assign arbitrary fixed defaults. On retained paths, with correct earlier records, every step is correct by the intermediate-cut decoder. In particular $A^i(c)$ for $i<j$ can be obtained from $Z$ and the records before $j$. This algorithm was designed to keep both edges of the central piece inside every segment.

For two passes with the second reading backward, one first recovers the forward stream through the middle of $a$. The second record gives the backward state at the **left** edge of $c$. A piece farther to the right can be decoded against that state since the required forward stream is now known. Attempting to use the backward output at the left edge of the whole marked tile would require a forward stream extending to its unprotected boundary.

## Why the additional records cost vanishing trit entropy

This issue must be handled before rejecting any windows. The following auxiliary randomization affects only the proof's records, never the machines.

At pass $j\ge2$ compute the estimated augmented type $\widehat T^j(c)$ by the algorithm just described on $Z$ and the previous records. If $c$ is present, its relative physical share in $a$ is at least $\xi$, and the estimated type equals the actual augmented type there, let the new record $L_j$ be $O^j(c)$. Otherwise draw $L_j$ independently from $p_j(\cdot\mid \widehat T^j(c))$ given the estimate, using a fixed default kernel if $c$ is absent. The actual type check is allowed in this auxiliary experiment. On retained paths all records equal their desired values by induction.

For fixed widths replace descent below $b$ by physical sampling $Q$, leaving the law $P$ of the preceding history untouched. Call this hybrid experiment $P'$. It changes the joint laws through width $W$ by $o(1)$ in mean total variation by the conditional path divergence estimate. Thus (1) holds with $P'$ and the **same** kernel $p_j$, using the triangle inequality twice.

Under $P'$ consider first an ordinary random descendant at depth $n+D$ with index $I$. Conditional on $R^j$, this index is independent of the earlier history, since the physical shares are determined by the root type. If instead one samples just the index $I_a$ at depth $n$ and chooses the specified central descendant, the conditional distribution of the earlier history given $R^j,I_a$ is therefore the same as given $R^j,I$ at that descendant. Whenever the central descendant passes its share cutoff, its sampling probability inside $a$ is at least $\xi$. The conditional total variation defect for that chosen descendant, averaged with its cutoff indicator over $R^j,I_a$, is bounded by $1/\xi$ times the defect in (1) at depth $n+D$. This still tends to zero at fixed $p$.

The upward word $V$, $Z$, and all previous records are functions of $R^j,I_a$ and independent auxiliary coins. Indeed all earlier computations are specified by the augmented root type. Whether this step uses the true state is also determined by those data and coins. On the true branch the kernel at the estimate is the kernel at the actual type, so the preceding defect bound applies. On the simulated branch that kernel is used exactly. Consequently the joint law of $(V,Z,L_2,\ldots,L_j)$ is within $o(1)$ in mean total variation of its marginal through $j-1$ extended by a kernel depending only on $Z,L_2,\ldots,L_{j-1}$. Iterate this replacement from the last record backward using contraction of total variation, then return to $P$. The whole joint law is within $o(1)$ of one where the records after $Z$ are generated from $Z$ alone.

The entropy error depends only on the size of the upward alphabet. Indeed two joint laws at total variation distance $t$ on $(V,Y)$ have conditional entropies $H(V\mid Y)$ differing by at most $t\log|\mathcal V|+H_2(t)$, where $H_2$ is binary entropy. Decompose them into their common mass and two remainders and use the entropy chain rule with the mixture indicator. Here $|\mathcal V|\le3^n$ is fixed. Thus after recording all these states the same limiting lower entropy bound holds. Only now introduce the rejection bit and the original position records.

## Matched segments and conclusion

For a retained comparison let $y$ be a visible witness on either side of $a$. Consider the smallest segment containing both lists of inner pieces, using all $2r+1$ pieces in each tile at the start. The entire segment between $a$ and $y$ is common by the scalar geometry. At step $j$ the segment from the left tile's $P_j$ to the right tile's $P_{2r+2-j}$ is available with all earlier-pass streams. For a rightward reader decode the outgoing state of that leftmost piece against the recorded output in $a$. The stopping cut is after the piece being decoded, whether the left tile is $a$ or $y$. Advance through the next smaller segment. For a leftward reader decode from the rightmost piece against the analogous output and advance toward the left. At the first step the stopping point may be the outer edge of $a$, where only the common labels are needed. At later steps it is at the central piece of $a$. Every decoder input and the selected ordering coincide in the two realizations. After $r$ steps all streams agree from the beginning of the left central piece through the end of the right one.

Thus the relative ordered unitary product between the two central pieces agrees, as do the internal normalized directions. The additional trit factors cancel across the two copies. Every individual and paired comparison in the earlier argument follows. The joint and singleton pressure estimates give the same upper limiting entropy below $0.397$, a contradiction. The interval reduction uses the actual entering state of each pass and the same endpoint and unary-delay bounds as before. This proves the claim.

The argument permits an arbitrary fixed number of passes. Uniform constants as that number grows have not been established. The estimate still excludes the constant trit character required for an ordinary digit mean.
