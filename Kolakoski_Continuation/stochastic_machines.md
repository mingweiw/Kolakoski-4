# Finite-dimensional affine contractions as horizontal weights

A further consequence of the deterministic machine proof is cancellation for **probabilistic machines with a fixed number of states**. The proof below uses the two-subtile retention argument from [the rank proof](irreversible_machines.md). The cardinality of the state space is replaced by a packing number at a scale chosen using the putative counterexample.

## Statement

Fix a dimension $m$. Allow a compact convex state space $K$ inside the unit ball of any real normed space of dimension $m$. Each lower label $a_i$ acts by an affine map $T_{a_i}:K\to K$ of Lipschitz constant at most one. The state evolves by $s_{i+1}=T_{a_i}s_i$ from an arbitrary initial value. The output $F(s_i,a_i)$ is a vector of norm at most one, uniformly 1-Lipschitz in the state. Optionally include the product $D_i$ of unitaries chosen by the lower labels alone, independent of the state.

Then the binary tile and interval estimates of the rank proof apply,

$$
 \left\|N^{-1}\sum_{i<N} b_h(i)D_i F(s_i,a_i)\right\|
        \le C_m\exp(-c_m h\Delta^2),\qquad
 \Delta=\max(|1-z|,|1-w|),
$$

with the same restrictions on lower labels. There is no claim uniform in the dimension. The probability simplex with $\ell^1$ norm and stochastic updates gives the expected score of a finite probabilistic machine. Density matrices with trace norm and fixed-dimensional quantum channels give another application, since a trace-preserving positive map contracts the trace norm on Hermitian inputs by separating positive and negative parts.

## Geometric substitute for rank

Use $P_\delta(A)$ for the largest cardinality of a set of points of $A$ at pairwise distances greater than $\delta$. If $A$ is the image of $K$ under the maps in a physical word, then $\log P_\delta(A)$ is nonincreasing when the word is enlarged at either end. This follows by inclusion at the input end and contraction at the output end. Its range is at most $m\log(1+2/\delta)$ by the volume comparison for disjoint balls of radius $\delta/2$.

Suppose $p,q$ belong to a convex image $A$, and $B$ is a further affine contraction with $\|Bp-Bq\|\le 2\delta$. We claim that

$$
 P_\delta(A)\le 2P_\delta(BA)\quad\Longrightarrow\quad
 \|p-q\|\le C_m'\delta. \tag{1}
$$

Lift a maximal $6\delta$-separated set of $BA$ to points $x_j$ of $A$. For each $j$ use the segment $(x_j+[p,q])/2$. Points from different segments have images separated by more than $(6\delta-2\delta)/2>\delta$, by affinity. Each segment supports at least $\|p-q\|/(4\delta)$ points separated by more than $\delta$. Meanwhile $P_\delta(BA)\le13^m P_{6\delta}(BA)$ by covering with balls of radius $6\delta$ and using disjoint balls of radius $\delta/2$. These estimates prove (1) with $C_m'=8\cdot13^m$.

## Precision on the tilted paths

Suppose the asserted bound fails and take a sequence of counterexamples with root cost $A=-\log(\|S(\mathrm{root})\|/N)=o(h\Delta^2)$ and $h\Delta^2\to\infty$. Use the actual-state tilt of the rank proof. For each fixed depth of a node $x$ on the sampled path, the likelihood argument stopped there gives

$$
 E_P[-\log(\|S(x)\|/|x|)]\le A,
$$

where $|x|$ is the physical length. This also holds for depths depending deterministically on $h$. Choose $L=\sqrt{h(1+A)}$ and $\delta=e^{-2L}$. Then $L=o(h)$, $A/L=o(1)$, and $e^{-L}=o(\Delta)$ since $L\ge\sqrt h$ and $h\Delta^2\to\infty$.

For each fixed window width and visibility threshold, all visible descendants of almost every window root satisfy $\|S(x)\|/|x|\ge e^{-L}$ by Markov, conditional closeness to $Q$, and a finite union over depths. Also their logarithmic packing numbers differ from the window root's by at most $\log 2$. Indeed the total variation of this monotone quantity along a path is $O_m(L)=o(h)$, so its expected drop over a uniformly placed fixed width tends to zero. Passing to every visible descendant uses the same argument as in the rank proof. These conclusions still hold upon taking the slow diagonal for the two-piece visibility test.

## The entropy cost of quantization

Choose a maximal $\delta$-separated net of $K$ and record a nearest net point to the outgoing state of each tile, using fixed tie choices. The type plus this point is the variable $Z$ of the rank proof. Given the marked $Z$ and $n$ upward trits, the root type and index are still known. Contraction determines the actual outgoing root state within $\delta$, by advancing the marked approximation through the suffix. Its own recorded point is therefore in a ball of radius $2\delta$ and has at most $5^m$ possible values by volume comparison. Consequently the upward entropy lower bound per trit is reduced by at most $m\log5/n$. The endpoint entropy cost of the net is $O_m(L)/h=o(1)$.

Take $n\ge10000$ a sufficiently large **fixed** integer depending on $m$ so $m\log5/n<0.002$. In the joint comparison replace the near-resonance threshold $10^{-8}$ by $10^{-4}/(n+9)$, or the smaller of these two numbers. Then the unknown singleton contribution $4(n+9)|1-z|$ remains below $0.001|1-w|$ in the relevant region, and similarly under reversal. The complementary singleton separation remains comparable to $\Delta$ with a constant depending only on $m$. No other numerical test depends on $n$. The record cost decreases, and the limiting bad-root estimate in the two-piece argument is unchanged.

## Comparing the transported vectors

Use the same two subtiles in each anchor and witness as in the rank proof. Consider the segment from the beginning of a preceding visible piece to the beginning of the chosen visible comparison piece, followed by the segment to the end of the marked tile. Write $A$ for the first image of $K$ and $B$ for the subsequent action. Both logarithmic packing numbers $\log P_\delta(A),\log P_\delta(BA)$ are between those of the preceding piece and the window root, so (1) applies. The two outgoing marked states differ by at most $2\delta$. Hence the two actual states at the beginning of the comparison piece differ by at most $C_m'\delta$. For a right witness use ordinary forward contraction from the marked output instead.

The two normalized sums on identical comparison pieces differ by at most $C_m'\delta$ **before** division by their norms. In fact all later state differences stay within that bound, the scores are 1-Lipschitz and the internal unitaries coincide. Their unit directions thus differ by at most $2 C_m'e^L\delta=o(\Delta)$. The ordered unitary products between endpoints coincide exactly. This proves the required scalar phase agreement to $o(\Delta)$. The same upper entropy bound $<0.397$ contradicts the adjusted lower bound $>0.4046-0.002$. The interval argument is unchanged.

The state-independent unitary restriction in this formulation is intentional. A small state error in each of an exponentially long sequence of state-dependent unitaries need not produce a small product error.
