# Which phase information survives a long walk?

17 December 2026 · Proposed proof for review

Consider the [random walk on smooth rays](walk_law.md). Starting with a doubly infinite sequence of independent fair pairs \(\xi_t=(c_t,b_t)\) of a run color \(1,2\) and a side \(0,1\), form
\[
                   R_{t+1}=(3-c_t)^{b_t} I_{c_t} R_t .
\]
Here \(I_c\) integrates the ray with first run color \(c\). The past pairs before \(t\) determine \(R_t\), with law \(\nu\). Write \(T\) for **horizontal** translation by one site on its almost surely unique bilateral extension. We use the [positive translation ratios](walk_shift.md), so this is an invertible nonsingular transformation. Ergodicity means that invariant events have probability zero or one.

A second process runs on phase lists, one color per future integration at the successive ordinary cuts. Let \(\lambda\) be independent fair colors on these lists. Reading digit \(a\) advances a list by the permutation \(g_a\) given recursively by
\[
                g_a(i v)=(3-i)\, g_i^a v .
\]
The permutations preserve every finite level, hence also \(\lambda\). Define a Markov operator
\[
                Q f(c v)=\tfrac12\{f(v)+f(g_{3-c}^{-1}v)\}.
\]
A move to the beginning of the marked run drops the first color. A move to the letter immediately before that beginning must also undo one letter of color \(3-c\). Both choices separately preserve \(\lambda\). This is a process on a **single** list. There are no independent color choices added at the far end of a finite list.

**Theorem 1.** Horizontal ergodicity of \(\nu\) is equivalent to
\[
                     \|Q^n f\|_{L^2(\lambda)}\longrightarrow0       \tag{1}
\]
for every mean-zero function of finitely many colors. Equivalently, test every nonconstant product of the signs of distinct color coordinates. The [first seven products](data/walk_phases.csv) have been tested to finite depths. The assertion at infinite depth is open. The [spectral consequences](walk_energy.md) include a summability criterion on the same permutations.

There is also a quantitative obstruction. Take a uniform list of \(n+m\) colors, run \(n\) steps, and record the \(m\) colors left. Let \(I_{n,m}\) be the mutual information in nats between the starting list and this output. Let \(R_{n,m}\) be the probability of equal outputs of **two** independent side sequences with the same starting list. The indices distinguish this number from the ray \(R_t\).

**Theorem 2.** There is a number \(p\), either zero or at least \(3/5\), such that
\[
             \lim_{m\to\infty}\frac{\inf_{n\ge0} I_{n,m}}{m\log 2}=p .
                                                                         \tag{2}
\]
The case zero is equivalent to (1). In the other case
\[
             \liminf_{m\to\infty}\inf_{n\ge0} R_{n,m}^{1/m}
                 \ \ge\ 2^{-(1-p)}\ \ge\ 2^{-2/5}.                 \tag{3}
\]
In particular a sequence of experiments with even one subsequential exponential factor below \(0.75785\) would prove horizontal ergodicity of this law. These implications concern the random walk law. The [test for the canonical law](walk_matches.md) uses related counts and a different argument.

## 1. A decreasing family of observations

Use the same pairs to define infinite lists by
\[
          Y_t=c_t\,g_{3-c_t}^{b_t}Y_{t+1}.
\]
The first \(k\) colors, denoted \(Y_t[k]\), are fixed by the next \(k\) pairs by recursion. For fixed \(k\) sides the correspondence between these \(k\) colors and the \(k\) actual colors \(c_t,\ldots,c_{t+k-1}\) is bijective. Thus \(Y_t\) has law \(\lambda\) and is independent of the entire side sequence. It is independent of the earlier pairs as well, jointly with the current and future sides. In forward order the conditional transition is \(Q\).

On the space of pairs at times \(t<0\), put
\[
           {\cal G}_n=\sigma(\xi_t:t<-n)\vee\sigma(Y_{-n}[n]).
\]
These fields decrease. Given the earlier pairs and the color list one can move the mark one step and obtain the remaining list using the side of that step. Thus \({\cal G}_n\) knows \({\cal G}_{n+1}\). Given \({\cal G}_n\), the last \(n\) sides are uniform. The initial marked row is known and the list determines its entire integration column. For each side sequence \(R_0\) is the resulting endpoint ray. All statements about fields are modulo null sets.

**Tail identity.** The intersection \({\cal G}_\infty\) equals the pullback by \(R_0\) of the horizontal invariant field.

In one direction every invariant event is determined by \({\cal G}_n\). Conditional on this field all possible endpoint rays come from translates of one row. Each of finitely many possible side sequences has positive probability, so a null exceptional set of rays affects none of them almost surely.

For the reverse direction first show that the intersection is measurable from \(R_0\). Fix any bounded function \(u\) of the last \(k\) pairs. We claim
\[
      E[u\mid R_0,{\cal G}_n]-E[u\mid R_0]\ \longrightarrow\ 0
                   \quad\text{in }L^1 .                             \tag{4}
\]
Read the [greedy trits](walk_fixed.md) of \(R_0\) nearest first. If a string \(0202\) is seen entirely in places \(k+1,\ldots,n\), take its first such ending depth \(h\). The path identity forces every path to that endpoint through its greedy ancestor at depth \(h\). The remaining \(h\) integrations, down to this particular offset, can be read from the digit and the first \(h\) trits. They specify its shifted tile and all its precursor tiles. A path from that ancestor reaching the offset never leaves these tiles. Its intermediate positions are bounded below by the left shifted cuts and above by the respective greedy ancestors of the endpoint.

For any given endpoint and column, count the last \(h\) side choices taking that ancestor to the offset, with the actual colors read along each route. Their conditional weights are equal. Every earlier path reaching the ancestor allows this same list of choices. Thus the expectation of \(u\) is a function of the terminal address alone, even when several endpoints are compatible with the reported ray. Taking a conditional expectation once more gives the same value without \({\cal G}_n\). The missing-reset probability tends to zero by [the finite-state model](walk_law.md), proving (4).

Approximate the indicator of a tail event in \(L^1\) by such a function \(u\). Conditioning the indicator on \(R_0,{\cal G}_n\) leaves it unchanged. By (4) and contraction of conditional expectation, it equals its conditional expectation given \(R_0\).

Finally let the indicator be \(F(R_0)\). Given \({\cal G}_n\), all reachable endpoints give the same value almost surely. They fill an interval, since neighboring run starts have distance one or two. Unless the current endpoint is the last one, the ray \(T R_0\) occurs too. The probability of this exception is at most \(F_{n+1}/2^n\), with \(F_j\) here the [Fibonacci numbers](walk_words.md). The bound tends to zero, so \(F(R_0)=F(T R_0)\) almost surely. This proves the identity.

## 2. From the tail to the operator

For a function \(u\) of the last \(k\) pairs let \(f\) be its conditional expectation given \(Y_{-k}[k]\), obtained by averaging the \(k\) sides. For \(n\ge k\),
\[
           E[u\mid{\cal G}_n]=(Q^{n-k}f)(Y_{-n}).
\]
Every function \(f\) of \(k\) colors occurs by taking \(u=f(Y_{-k}[k])\). Reverse martingale convergence, density of finite-pair functions and the tail identity prove Theorem 1. Products of the signs are an orthogonal basis at each finite level.

Write \(E_t\) for the horizontal component of the marked row \(R_t\), in the sense of its invariant field. Apply the same convergence to the conditional probabilities of the finite list \(F=Y_{-m}[m]\). Given \({\cal G}_{n+m}\) these depend only on \(Y_{-m-n}[n+m]\) and are exactly the output probabilities in the experiment. Entropy is continuous on each fixed finite simplex. Consequently
\[
                \inf_n I_{n,m}=\lim_n I_{n,m}=I(F;E_0).              \tag{5}
\]
The sequence decreases because the fields do.

## 3. Horizontal components with nonsingular translations

We give details because uniform sampling of physical sites would put different weights on the components. Work with the conditional probabilities given the invariant field. These are almost surely ergodic nonsingular probabilities. One way to see this here uses the positive ratios \(D_j\) satisfying \(\nu(T^j A)=\int_A D_j\,d\nu\). The kernel moving to \(T^j x\) with probability \(\min(1,D_j(x))/4\) for \(j=\pm1\) and otherwise staying put is reversible. Its fixed functions are precisely the invariant ones by its squared-difference form. The same reversibility holds on almost all conditional probabilities by restricting the identities to invariant events, using a countable generating algebra. Positivity gives nonsingularity there. Apply the mean ergodic theorem to this kernel on a countable dense algebra of bounded cylinder functions and take one subsequence of the Cesàro means converging in conditional squared norm almost everywhere, by summable integrated errors and diagonal selection. The limits on each such fiber are constants, the conditional integrals. The same mean ergodic theorem on the fiber therefore shows that its fixed functions are constants. We use a standard Borel realization of the invariant field, for example these conditional integrals. Countable generation modulo null sets follows from separability.

Over a parent component let \(y\) be the parent row and \(c\) the fair color at its marked run start. The return to the next run start acts by
\[
                      (y,c)\longmapsto (Ty,3-c).
\]
The child measure class is the tower on these starts of roof \(y_0\). Indeed side zero visits all starts with their stated law. Side one visits the last position of the preceding run, giving an equivalent law on last positions since the displayed map is nonsingular. These two sets cover every possible position. The row with a marked run start recovers the lengths and color uniquely. The parent component is determined by the child by differentiation, since moving the mark to any other run only translates the derivative.

The two-sheet map is ergodic unless the parent admits a measurable function of period two, that is a bit that flips at every translation. To check this, count the sheets in an invariant subset above each parent point. The count is constant by ergodicity and a count of one gives exactly such a function. If there is a split there are two complementary ergodic graphs, each with probability \(1/2\) since the color is fair. The roof and the choice of side do not change graph membership. Thus each parent has one child or two equiprobable children, and an ergodic child determines its parent. These statements also give a measurable description of the split event via the conditional distribution of \(E_{t+1}\) given \(E_t\). Order the two children by the first differing conditional cylinder integral.

Let \(p\) be the probability of a split under this stationary component process. If the horizontal field is trivial then \(p=0\). If \(p=0\), the fields of \(E_t\) and \(E_{t+1}\) agree for every \(t\). Their common field lies in the independent past tail, so is trivial.

## 4. Why positive splitting has frequency at least three fifths

The [parity argument](../background/650.md) and [sibling constraint](../background/15.md) use only ergodicity, equivalence of null sets, and addition of bit-valued functions for their local conclusions. Here is the application, including the issue of a component on which none of the parity tests succeeds.

Call an increment trivial if it is \(H\circ T+H\) for a measurable bit \(H\), using addition modulo two. Consider \(1,u,v\) with \(u=\mathbf1_{y_0=1}\) and \(v=1+u\). These tests are measurable on the component space. For any one increment, triviality is equivalent to nonergodicity of its two-sheet extension by the same sheet-count proof. This can be tested by the preceding reversible averaging argument on the extension with a countable algebra. In particular the test involves no selection from an uncountable set of transfers.

A trivial increment on the child is equivalent to a trivial sum through one run at starts, by telescoping and extending a transfer using partial sums. On a full two-sheet extension a pulled-back increment is trivial just when its class on the parent is zero or the class of 1. The two values of a transfer differ by an invariant bit, which can be removed by adding that bit times the sheet coordinate. On a graph just use the parent. Thus the child has trivial 1 exactly when the parent has trivial \(u\) or \(v\). If none of the three is trivial, the unique child also has none trivial. Indeed it is complement symmetric in measure class, so triviality of either digit indicator would give both and hence triviality of 1. This forward persistence and stationarity imply that the event of no trivial increment is constant along time. The time process is a factor of independent pairs, hence ergodic. Positive splitting rules out this event almost surely, also at every finite descendant since every child has positive probability.

There remain types \(P,U,V,D\) with just \(1,u,v\) trivial respectively, or all three. The local class computations in the [sibling proof](../background/15.md) now apply to every such descendant tree. More explicitly a \(P\) parent gives complementary \(U,V\) children, a \(D\) parent has two \(P\) or two \(D\) children, and a nonsplit gives a \(P\) or \(D\) child. A \(V\) must give \(P\), and its complementary \(U\) sibling must give \(D\). For the last two implications the proof there sums the two sheet equations for a transfer and compares the periods on the two complementary children. Every identity is at run starts or within a run. Those sets have the same null sets here as in the two-sheet tower construction above, with no use of an invariant probability on individual components.

Consequently the mass of \(P\) is \(1-p\), since exactly \(P\) produces nonsplits. The mass of \(D\) is \(2p-1\), and the mass of \(U\) is exactly \((1-p)/2\) by the fair split. Every \(U\) produces \(D\), so \(2p-1\ge(1-p)/2\), as claimed.

## 5. How many bits must pass through the lists?

Label each child with 0 for a single child or with \(+1,-1\) according to the ordering at a split. Let \(L\) consist of the \(m\) labels from \(E_{-m}\) down to \(E_0\). The endpoint component determines the parent chain and its labels. Conversely \(E_{-m}\) and \(L\) determine \(E_0\). Each transition given the preceding chain uses a fresh fair color. The earlier components are determined by the immediate parent. It follows that
\[
              H(L\mid E_{-m})=mp\log2 .
\]
The list \(F\) is independent of \(E_{-m}\). Hence
\[
               I(F;E_0)=mp\log2-H(L\mid F,E_{-m}).
\]

We show the subtracted entropy is \(o(m)\). The \(j\)-th label is determined by the row at time \(-m\) and the first \(j\) entries of \(F\). Indeed these fix the whole child column up to that time, and **every** sequence of \(j\) sides gives a translate, hence the same component. The sides are independent of the initial row jointly with the list. Therefore the conditional entropy of this label given the first \(j\) list entries is unchanged on also giving the \(j\) sides. Together those data are equivalent to the \(j\) innovation pairs immediately before the label. By stationarity the resulting entropy tends to zero as \(j\to\infty\), since the label at time zero is measurable from its infinite past. Sum these bounds over \(j\le m\) and take Cesàro means. This proves (2) by (5).

For an output distribution \(a\), \(\sum a_i^2\ge \exp(-H(a))\) by Jensen. Average over the starting lists and apply Jensen once more. The unconditional output is uniform, so
\[
                      R_{n,m}\ge\exp(I_{n,m}-m\log2).
\]
This proves (3). No rate of prediction of a component from finitely many pairs was assumed.
