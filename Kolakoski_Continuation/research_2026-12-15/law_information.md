# A finite information balance for a distribution of row laws

17 December 2026 · Proposed proof for review

Let \(X\) be the full bilateral smooth shift or the bilateral hull of the classical word. Use the [pressure of row laws](law_pressure.md). Write \(\mathcal M\) for the compact space of horizontally stationary probabilities on \(X\), \(D\) for the normalized run derivative, \(J\) for complement and \(\lambda(e)=\int x_0\,de\). Choose **any** \(D\)-invariant probability \(\pi\) on \(\mathcal M\). It need not be concentrated on horizontally ergodic probabilities. Put
\[
       \mu=\int e\,d\pi(e),\quad \chi=\int\log\lambda\,d\pi,\qquad
       h=h_\pm(\pi)=\int-\log p(e)\,d\pi(e),\qquad
       p=\frac{d\pi}{d(\pi+J_*\pi)} .
\]
Thus \(p(e)\) is the conditional weight inside an unordered complementary pair, with value \(1/2\) for a self-complementary law. Use the ambient full shift for this definition. Conditional on a self-complementary law there are still two colors.

At a bottom site of \(\mu\), \(U_n\) specifies the key \(K_n\) of its \(n\)-tile and its offset in that tile. The key has a seed and all \(n\) entering colors. Let \(L=L_n(K_n)\) be its length. With both seeds counted let
\[
       Z_n(t)=\sum_k L_n(k)^t,\qquad
       B_{n,t}(k,o)=L_n(k)^{t-1}/Z_n(t),\quad 0\le o<L_n(k).
\]
For the hull use the keys actually seen in \(W\). A finite context around a cut in a bilateral row recovers its key, so this set contains all keys used by the stationary laws. In the full space use all keys. Write \(P_n\) for the law of \(U_n\) under \(\mu\) and \(D_{\rm KL}\) for relative entropy. All logarithms are natural.

**Site identity.** There are nonnegative quantities \(a_n,b_n\), independent of \(t\), such that
\[
 \begin{aligned}
 H_\mu(U_n)&=n(h+\chi)+a_n,\\
 E_\mu\log L&=n\chi+b_n,\\
 \log Z_n(t)-n(h+t\chi)
   &=D_{\rm KL}(P_n\Vert B_{n,t})+a_n+(t-1)b_n .                    \tag{1}
 \end{aligned}
\]
In particular, for \(t\ge1\) all terms in the last line have the same sign. For ergodic \(\pi\), at \(\mu\)-almost every site we have
\[
      \liminf_n\frac{-\log\mu(U_n)}n\ge h+\chi,\qquad
      \liminf_n\frac{\log L}n\ge\chi .                               \tag{2}
\]
There is no stationarity assumption on the map that takes a marked site to its parent. No empirical approximation of intermediate tiles is needed here. An analogue for cuts reverses the direction of the length bound. Applications give [stationary probabilities on the fast levels of ordinary words](law_sites.md) and [measures of exact dimension on the slow levels of integration histories](law_cuts.md).

## 1. The auxiliary experiment

Use the [simultaneous tree of integrations](law_pressure.md#4-realizing-an-entire-tree-of-choices-at-a-single-site). The random auxiliary data \(A\), of law \(\alpha\), include the following.

* The root law \(e_0\sim\pi\) and one top row sampled from it.
* At a node \(e_j\), the unordered pair of child laws sampled conditionally on \(D e_{j+1}=e_j\). Give the two branches probabilities \(p(e_{j+1})\) within this pair. Delete zero branches.
* For one child, the starting color from its conditional kernel given the parent row. Give the complementary child the opposite color. At a self-complementary law the kernel is fair by symmetry, and one takes the two colors with equal weights.

The tree of laws and weights can be generated before all row choices. Choose all row marks by integration at the common left boundary. This construction works at every depth at once by consistent restriction. Given \(A\), independently follow the branch probabilities along the tree. Write \(z\) for the conditional probability of a specific path to depth \(n\) and \(G\) for its mean tile length prior to the row choices. Thus
\[
 z=\prod_{j=1}^n p(e_j),\qquad G=\prod_{j=0}^{n-1}\lambda(e_j).
\]
Every path gives a different key for this fixed \(A\), since the two outgoing edges at a split have opposite colors. Consequently for a given \(A\) and key \(k\) the path and its \(z,G\) are determined whenever it occurs. We take zero path weight for absent keys.

Under this cut experiment the itinerary of row laws has the distribution of
\((D^n e,D^{n-1}e,\ldots,e)\) with \(e\sim\pi\). Conditional on the chain, the row at the bottom has law \(e_n\) conditioned to start an \(n\)-tile. Indeed every additional cut imposed above a run start is a condition purely on the parent. The intensity of these cuts in \(e_n\) is \(G^{-1}\). Counting each physical site in its unique tile proves
\[
                              E[L\mid e_0,\ldots,e_n]=G .           \tag{3}
\]
None of these facts requires distinct children at different vertices to have independent rows. At a double representation of the same child law, the fair branch still gives its correct conditional kernel.

## 2. Switching to the physical site

Let \(P\) denote the joint probability of \(A,k\) in the cut experiment. Its density with respect to \(\alpha\) times counting measure is \(z\). Form another probability \(Q\) on \(A,k,o\) with density
\[
                   z/G\qquad (0\le o<L)
\]
against \(\alpha\) times counting measure on addresses. This is a probability by (3). The marginal on \(A,k\) has derivative \(L/G\) with respect to \(P\). The itinerary of laws has the same distribution in the two experiments. Conditional on that itinerary, marking the site at the chosen offset now gives precisely the law \(e_n\), by the partition of a row into complete tiles. Thus the address marginal of \(Q\) is \(P_n\).

The two quantities in (1) are exactly
\[
   a_n=D_{\rm KL}(Q\Vert\alpha\otimes P_n),\qquad
   b_n=D_{\rm KL}(Q_{A,k}\Vert P).
\]
For the first, average \(\log(z/G)-\log P_n(k,o)\) under \(Q\). For the second, average \(\log(L/G)\). The expectations of \(-\log z\) and \(\log G\) under \(Q\) are \(nh,n\chi\) by the itinerary observation. This proves the first two equalities. Substituting the probability \(B_{n,t}\) in the definition of relative entropy gives the third. The actual entropies in the first two lines uniquely specify \(a_n,b_n\) without the auxiliary data.

## 3. Almost sure lower bounds

For any \(u>0\), the joint density just computed gives
\[
 \begin{split}
 Q\{P_n(k,o)>e^u z/G\}&\le e^{-u},\\
 Q\{L<e^{-u}G\}&\le e^{-u}.                                       \tag{4}
 \end{split}
\]
The first inequality integrates the comparison probability \(\alpha\otimes P_n\) on the indicated event. The second integrates \(P\) after forgetting the offset.

It matters that one can apply (4) simultaneously over all depths without a stationary measure on the auxiliary trees under the site tilt. Draw a single \(e\sim\pi\) and a row \(x\sim e\). In the law at depth \(n\), \(e_n=e\) and
\[
              z=\prod_{i=0}^{n-1} p(D^i e),\qquad
              G=\prod_{i=1}^n \lambda(D^i e).
\]
Every variable in the two events is a function of \(e,x\). Thus (4) holds on the **one common space of bottom observations**. Apply Borel–Cantelli with \(u=n\epsilon\). Birkhoff for ergodic \(\pi\) proves (2), first jointly and then for the \(\mu\)-marginal. The integrability of \(-\log p\) follows from the bound \(\log2\) for the mean binary entropy. For a nonergodic \(\pi\) the argument gives the same inequalities jointly with the two limits replaced by the corresponding conditional averages on the invariant field.

## 4. Reading from a seed 2 at a cut

For the other pressure range use \(Z_n^2(t)=\sum_{k:\,\mathrm{seed}=2} L_n(k)^t\), with the superscript indicating the seed. Draw the same cut tree as before, except that its top digit is sampled at a 2 within each root law, preserving the distribution of root laws. This has probability at least \(1/3\) before conditioning in each one. Let \(P^2\) be the resulting probability on auxiliary data and key, \(\alpha^2\) its auxiliary marginal, \(\gamma_n\) the key marginal. The conditional key probability given the auxiliary data is still \(z\). The itinerary of laws is unchanged. In particular
\[
 E_{P^2}(L/G)\le3,\qquad
 H(\gamma_n)=nh+D_{\rm KL}(P^2\Vert\alpha^2\otimes\gamma_n).
\]
By Jensen, \(c_n=n\chi+\log3-E_{P^2}\log L\ge0\). For \(C_{n,t}(k)=L_n(k)^t/Z_n^2(t)\) the cut identity is
\[
 \begin{aligned}
    \log Z_n^2(t)-t\log3-n(h+t\chi)
       ={}&D_{\rm KL}(\gamma_n\Vert C_{n,t})\\
          &+D_{\rm KL}(P^2\Vert\alpha^2\otimes\gamma_n)-t c_n .
 \end{aligned}                                                     \tag{5}
\]
All terms on the right are nonnegative for \(t\le0\).

For ergodic \(\pi\), along a typical infinite cut history of this process,
\[
      \liminf_n\frac{-\log\gamma_n(K_n)}n\ge h,\qquad
      \limsup_n\frac{\log L}n\le\chi .                               \tag{6}
\]
Indeed the probability of \(\gamma_n(K_n)>e^u z\) is at most \(e^{-u}\), and that of \(L>e^uG\) is at most \(3 e^{-u}\). The forward itinerary is the stationary time reversal of the \(D\)-process and is ergodic. For example it is a factor of the natural extension with time reversed. Birkhoff and Borel–Cantelli again apply.

Equations (2) and (6) concern different samplings. In particular (6) alone gives no upper bound for the lengths of the tiles containing typical physical sites.
