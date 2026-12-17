# Concentration on rare actual cuts at the linear repetition threshold

This strengthens the [linear-cap obstruction](https://chatgpt.com/space/page_2839ebd946f88191ad612034918fecd3). A loss of density at the linear threshold would force polynomially large normalized lengths on a positive fraction of **actual physical sites**, at many heights. The exceptional tiles would occupy a polynomially small share of the actual cuts. The previous obstruction forced polynomial growth under a random expansion law. A domination argument transfers that growth to the very tiles with biased final words.

## Setup and conclusion

Use the two-start word W and the run hierarchy in the [sublinear-cap test](https://chatgpt.com/space/page_ca5c1cee3504819196a9f03d5aaa4f23). Let \(q=3/2\), \(D_h=2\cdot3^h\), \(I_N=[0,D_N)\), \(n=\lfloor\log_2(N/2)\rfloor\), \(h_j=2^j\). At a uniformly sampled site of \(I_N\), compute the credited fraction in its aligned \(D_{h_j}\)-block by allowing at most \(R_{h_j}\le C_0h_j\) copies of each digit-and-trits address. Assume for every \(\eta>0\) there is a \(\delta>0\) such that the average of those fractions over \(10\le j\le n\) exceeds \(\delta\) with limiting lower probability at least \(1-\eta\).

For an actual oriented \(H\)-tile let \(L_s\) be its length after the first \(s\) expansions from its top, \(M_s=L_s/q^s\), and \(B_s\) the mean of \((2W-3)/3\) there. Thus \(M_{s+1}/M_s=1+B_s\). Write \(t_H\) for the number of complete \(H\)-tiles in \(I_N\).

**Theorem.** If ordinary half-density fails under the stated credit assumption, some constants \(c,\epsilon,\beta>0\) and \(K<\infty\) work for arbitrarily large \(N\) as follows. There are at least \(c n\) distinct indices \(cn\le j\le n\). At least a fraction \(c\) of all the integer heights

\[
 2^{j-4}\le H<2^{j-3}
\]

at each such index have both properties below.

1. The count of complete tiles satisfies \(q^H t_H/D_N\ge c\).
2. A fraction at least \(c\) of \(I_N\) lies in complete \(H\)-tiles satisfying simultaneously
\[
 |B_H|\ge\epsilon,\qquad M_H\ge N^\beta,\qquad
 \sum_{r=1}^{\lfloor cH\rfloor}B_{H-r}^2\le K,\qquad
 K^{-1}\le M_H/M_{H-k}\le K\quad(0\le k\le cH).
\]

Thus at those heights at most \(c^{-1}N^{-\beta}\) of all actual cuts supply the indicated fraction of physical length. Indeed, the number of tiles with \(M_H\ge N^\beta\) is at most \(D_N/(q^HN^\beta)\). In particular this is also concentration relative to the actual mean complete-tile length, which is at most \(q^H/c\).

## The part inherited from the chain estimate

Use the extraction of pairs and the signed partial sum argument in the [linear-cap obstruction](https://chatgpt.com/space/page_2839ebd946f88191ad612034918fecd3). Their joint output, before picking a particular chunk, is as follows. Along the offending subsequence of \(N\), there is a set \(J\) of at least \(c_0 n\) indices \(j\). For each one there is an \(i\) with \(10\le j-i\le D\) for fixed \(D\). Choose \(H\) uniformly in the displayed range for \(j\), independently of a uniform site of \(I_N\). With probability at least \(c_1>0\) the site is selected by the cap at \(h_j\) and its \(H\)-tile has
\[
 |B_H|\ge\epsilon,\quad
 \sum_{r=1}^{m} B_{H-r}^2\le K_0,\quad
 K_0^{-1}\le M_H/M_{H-k}\le K_0\quad (0\le k\le m),\qquad
 m=d_i+(H\bmod d_i),\quad d_i=2^i/128 .
 \tag{1}
\]
Here constants may be increased uniformly in the signed partial sum step because \(h_j/h_i\le 2^D\). There are at most \(D\) candidate predecessors for each \(j\), so passing from pairs to distinct later indices only costs a constant. We can require the tile complete as well, since the two endpoints cost at most \(2^{H+1}/D_N=o(1)\) uniformly. Write \(E_j\) for this selected event. In particular \(m\ge c_2 H\) for fixed \(c_2>0\).

## One probability law for all top prefixes

Under independent fair choices of the seed and successive colors, weight the first \(u\) bits by \(M_u\), counting the seed as one bit. This gives consistent probabilities \(Q\) since \(L_u\) ignores the final color and the two next choices give opposite biases. At height \(H\), the uniform address law assigns probability \(L_H/D_H\) to each oriented tile. Its marginal through the first \(H\) bits is therefore exactly \(Q\). The event \(|B_H|\ge\epsilon\) ignores the final color, as do all length tests through time \(H\).

On one infinite list write \(F_j\) for the occurrence of at least one \(|B_s|\ge\epsilon\) at \(2^{j-4}\le s<2^{j-3}\). To use these events on actual tiles only earlier ranges will be needed. For any nonnegative bounded function \(g\) of the first \(2^{j-4}\) top bits,
\[
 \mathbb E_{x,H}[1_{E_j}g]\le C\,\mathbb E_Q[1_{F_j}g] . \tag{2}
\]
Indeed, for each fixed \(H\) discard all restrictions except selection and (1), and replace selection by its address bound \(R_{h_j}\) against the uniform law, projecting to \(H\) trits. Use the common top-list law \(Q\) for the resulting estimates. In a chunk \(H=L-r\) with \(1\le r\le d_i\) the sum in (1) covers all times from \(L-2d_i\) through \(H-1\). On a given list at most \(1+K_0/\epsilon^2\) choices of \(H\) per chunk qualify, by taking the largest eligible \(H\) and counting the earlier ones. None qualify off \(F_j\). Dividing by the number of times and using \(R_{h_j}/d_i\le128C_0 2^D\) proves (2). The estimate also holds, with the right side replaced by \(C Q(A)\), if the left counts the additional requirement that the observed list prefix through \(H\) belong to a cylinder event \(A_H\) with \(A_H\subset A\) for every possible \(H\). This follows by the same counting on complete lists after taking out the cap.

## Earlier large biases on the same actual tiles

For \(j\in J\) let \(N_j=\sum_{u\in J, u<j}1_{F_u}\), measurable in the indicated earlier top bits. On any one list at most \(b\) successful indices in \(J\) have \(N_j<b\), for an integer \(b\ge1\). Therefore
\[
 \sum_{j\in J}\Pr(E_j,\ N_j<b)\le Cb . \tag{3}
\]
Choose \(b=\lfloor c_3 n\rfloor\) with \(c_3>0\) sufficiently small. For all but at most \(|J|/4\) of the indices the probability of \(E_j\) together with \(N_j\ge b\) is at least \(c_1/2\). On these events the actual tile has \(\sum_{s<H}B_s^2\ge b\epsilon^2\) since the earlier ranges are disjoint.

Under \(Q\) the process
\[
 Z_v=M_v^{-1/2}\exp\left(\tfrac18\sum_{s<v} B_s^2\right)
\]
is a nonnegative supermartingale with \(Z_0=1\). Conditional on the earlier bits, \(B_s=\pm z\) with probabilities \((1\pm z)/2\). The one-step claim follows from \((\sqrt{1+z}+\sqrt{1-z})/2\le e^{-z^2/8}\). Whenever \(N_j\ge b\) and \(\log M_H<b\epsilon^2/8\) we have \(Z_H\ge\exp(b\epsilon^2/16)\). The probability under \(Q\) of ever reaching that level is at most \(\exp(-b\epsilon^2/16)\) by the maximal inequality. The cylinder version of (2) bounds the corresponding actual selected probability by \(C\exp(-b\epsilon^2/16)\), uniformly in \(j\). We obtain a positive joint probability for (1) and \(M_H\ge N^\beta\), with any sufficiently small fixed \(\beta>0\), at a positive fraction of the indices. Such indices satisfy \(j\ge b\). Averaging over the integer choices of \(H\) supplies the positive fraction of heights with the claimed physical mass.

## Counting all cuts

Finally take \(j_* = \max J\), and choose one fixed height \(H_*\) in its range with (1) on complete tiles of physical mass at least \(c_1\). For every \(k\le c_2H_*\), an indicated \(H_*\)-tile supplies \(L_{H_*-k}\) complete \(k\)-tiles. The last inequality in (1) gives
\[
 q^k L_{H_*-k}/L_{H_*}=M_{H_*-k}/M_{H_*}\ge 1/K_0.
\]
Summing over these tiles gives \(q^k t_k/D_N\ge c_1/K_0\) simultaneously on this whole range. Dropping a bounded number of the largest dyadic indices puts every remaining tested \(H\) in the range. Reducing \(c\) and enlarging \(K\) finishes the proof.

## A sufficient extra condition on the word

For example, under the linear credit hypothesis, half-density follows if for every \(\gamma>0\), the physical mass of complete \(H\)-tiles whose length exceeds \(H^\gamma\) times the actual mean complete-tile length tends to zero in average over the dyadic ranges above, taking uniform heights within each range. In the theorem the ratio is at least \(cN^\beta\), exceeding \(H^{\beta/2}\) for large \(N\). It would also suffice that the relative entropy of physical sampling of the complete tiles against uniform sampling of their cuts be \(o(\log N)\) in the same average. This follows by the binary relative entropy lower bound at the displayed event. These are genuine extra hypotheses. Neither the linear credit lower bound nor this exclusion of length concentration is proved here.

## Simultaneous repetition on the concentrated tiles

The same positive fraction can be required to have repeated addresses at the linear scale. More precisely, write \(n_r(B,x)\) for the number of sites in \(B\) matching the site's \(r\)-address. Denote the aligned \(D_b\)-block containing the site by \(J_b(x)\). On a subset of the sites in conclusion 2 still accounting for at least a constant fraction of the prefix, one has
\[
 \begin{aligned}
 cH &\le \frac{D_r}{D_{h_j}}n_r(J_{h_j}(x),x)\le CH
                          && (H\le r\le h_j),\\
 cH &\le \frac{D_H}{D_b}n_H(J_b(x),x)
                          && (H\le b\le h_j).
 \end{aligned} \tag{4}
\]
The same constants can be used after discarding a bounded fraction of the successful heights. In particular the multiplicity on the native \(D_H\)-block is at least linear and the multiplicity on the longer \(D_{h_j}\)-block at its own depth is comparable to linear.

To prove this let \(A_H\) denote the set of addresses satisfying (1) without the selection and completeness requirements. The chunk count used for (2) gives \(\mathbb E_H[H U_H(A_H)]\le C_4\), since \(H/d_i\) is bounded. Work in a fixed \(D_{h_j}\)-block with its actual empirical address law \(P\). The normalized counts in the first line of (4) are the successive likelihood ratios \(w_r=dP_r/dU_r\) of the address projections. For the first drop below \(aH\) after or at \(H\), the stopped address cylinders inside \(A_H\) are disjoint. Their combined actual probability is at most \(aH U_H(A_H)\). For the first excess over \(AH\) the union of stopped cylinders has uniform probability at most \(1/(AH)\) since their combined actual probability is at most one. Its selected mass is at most \(C_0 h_j/(AH)\) by the cap.

For the second line fix one \(H\)-address in \(A_H\). In the given large block the maximal aligned subblocks violating the lower bound for this address are disjoint by nesting. The total number of occurrences in them is at most \((aH/D_H)D_{h_j}\). Summing over the addresses in \(A_H\) costs another \(aH U_H(A_H)\) in probability. Thus the joint selected mass lost on averaging over \(H\) is at most \(2aC_4+16C_0/A\). Take \(a\) small and \(A\) large before extracting the positive fraction of heights from the joint probability. This proves (4), with constants adjusted once.

## A stronger count test with a cap chosen separately for each address

This consequence does not need a separate hypothesis about average tile lengths. Fix any positive sequence \(\gamma_h\to0\). At a site with \(h\)-address \(z\), define
\[
 s_h(z)=\frac{16}{h}\#\left\{H\in[h/16,h/8)\cap\mathbb Z:\ 
     L_H(z)/q^H\le H^{\gamma_h}\right\}.
\]
Here \(L_H(z)\) is the length of the containing \(H\)-tile, read from the shorter address. In particular the top is reset for each \(H\). Use dyadic \(h\ge 2^{10}\).

**Corollary.** Let \(R_h(z)\le C_0 h\) be nonnegative integer caps with
\[
 \lim_{u\downarrow0}\limsup_{h\to\infty}
 \sup_{z:\,s_h(z)\le u} R_h(z)/h=0, \tag{5}
\]
using zero for an empty supremum. In each aligned block credit \(\min\{n_z,R_h(z)\}\) occurrences of address \(z\). The positive-average hypothesis in the setup with this change implies ordinary half-density.

For example choose any positive integer \(r_h=o(h)\) and any fixed \(a>0\). One can use \(R_h(z)=h\) whenever \(s_h(z)\ge a\) and \(R_h(z)=r_h\) otherwise. Only a positive fraction of intermediate heights must pass for the larger cap. Another choice is \(R_h(z)=r_h+\lfloor h\sqrt{s_h(z)}\rfloor\). This permits the entire sublinear allowance everywhere.

**Proof.** Suppose instead density fails. Use the selected eligible indices and the chains in the [sublinear-cap proof](https://chatgpt.com/space/page_ca5c1cee3504819196a9f03d5aaa4f23). All estimates through its equation (8) still apply with constants depending on \(C_0\), since the bound against uniform addresses is at most \(C_0h\). Specifically the total expected number of selected eligible indices is at least \(c_0n\) along the offending sequence. With auxiliary heights chosen independently of the chains, the expected sum of the energies \(S_i=\sum_{r=1}^{m} B_{H-r}^2\) over adjacent pairs \(i,j\) in the chains is at most \(C n\) after removing the first three positions per chain. There are ten chains and each gap sum is at most \(n\). For such pairs the terminal absolute bias test is automatic throughout the entire height range for \(j\).

Fix \(u>0\). We claim the expected number of selected eligible indices \(j\) with \(s_{h_j}\ge u\) is \(o(n)\). Otherwise, on a further subsequence there are at least \(c_u n\) such indices in expectation. Retain their incoming pairs, discarding the initial positions and taking a fixed large gap cutoff \(D\) so that at least half that expectation remains. For each of these pairs, the independent choice of \(H\) satisfies \(M_H\le H^{\gamma_{h_j}}\) with probability at least \(u\) conditionally on the site and chain. Discarding pairs with \(S_i>K\) costs at most \(Cn/K\) in expectation. Choose \(K\) sufficiently large in terms of \(u,c_u\). A positive multiple of \(n\) pairs remains in expectation.

There are at most \(Dn\) deterministic candidate pairs and at most \(D\) predecessors per later index. Consequently at least a positive multiple of \(n\) distinct later indices admit one fixed incoming pair with positive joint probability bounded below independently of \(N\) for selection, terminal bias, energy at most \(K\) and \(M_H\le H^{\gamma_{h_j}}\). We may drop the membership restriction when upper bounding these probabilities. Estimates (2) and (3) apply without the signed partial sum bound or completeness, since only the energy and terminal bias enter the chunk count. They force \(M_H\ge N^\beta\) on positive joint mass of these same events for some fixed \(\beta>0\) and indices \(j\) tending to infinity. This contradicts \(H\le N\) and \(\gamma_{h_j}\to0\), proving the claim.

Finally fix a large gap cutoff \(D\) and a large energy cutoff \(K\), independent of \(u\), so discarding long gaps and high energies loses less than \(c_0 n/2\) in expectation. The claim permits us to retain only later indices with \(s_{h_j}<u\), losing \(o(n)\) for any fixed \(u>0\). For each possible pair the restricted selection is dominated by \(\sup_{s_{h_j}\le u} R_{h_j}(z)\) times the uniform address law. The chunk bound for bias and energy is at most \(C_{D,K,\epsilon}/h_j\). Summing over the at most \(Dn\) pairs and using (5), first sending \(N\) to infinity and then \(u\) to zero, contradicts the remaining positive share. This proves the corollary.

The new allowance depends only on finite addresses. A lower bound for the resulting average credit on the classical word remains unproved.
