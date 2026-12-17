# Measuring the final expansion once per tile

17 December 2026 · Proposed proof for review

Consider \(W=221121\ldots\), the classical sequence \(K=1W\) after removing its first digit. Write \(S(t)\) for the sum of the first \(t\) digits of \(W\). Use iterates \(S^N\), and set
\[
 q=3/2,\qquad D_j=2\cdot3^j,\qquad k=\lfloor N/3\rfloor .
\]
Choose a site \(x\) uniformly among the first \(D_N\) starts of \(W\). The following are two alternative experiments. Each uses two counts, both including \(x\). Only starting positions are restricted. Use the first \(D_N\) starts for the global count \(M\), and just the block of \(D_k\) starts containing \(x\) for the local count \(J\). Blocks start at multiples of \(D_k\).

1. **Ordinary digits.** Compare a fixed number of digits from each start. Locally use \(\lfloor q^k\rfloor\) digits. Globally take
   \[
      T_N=\min\{t:S^N(t)\ge D_N\},\qquad
      l=\min\{\lfloor q^N\rfloor,\lceil D_N/T_N\rceil\}.
   \]
   The [ordinary substring test](plain_substrings.md) explains how to find this length from prefix sums.
2. **Stopped strings.** Use the [two stopped counts](two_blocks.md). At height \(h=N\) globally and \(h=k\) locally, read up to \(\lfloor6q^h\rfloor\) digits, stopping earlier at the first singleton after \(h\) trimmed derivatives. Compare the strings including their lengths. The global cap may be omitted.

**Theorem.** Take either experiment. If \(B=B_N,\ A=A_N\ge1\) and nonnegative integers \(m=m_N\) satisfy
\[
        \Pr(M>B\ \text{or}\ J>A)\to0,\qquad
        \boxed{\quad B(m+1)(1+\log B+\log A)=o(N),\quad}           \tag{1}
\]
then at every word length \(w=o(q^m)\) the empirical distribution converges in total variation to the canonical distribution. This holds uniformly for prefixes of \(n\) starts with \(D_N/3\le n\le D_N\), in \(W\) and \(K\). At \(m=0\) one can take the one-digit conclusion directly from the slot estimate below.

The hypotheses are open for the classical sequence. Here are two consequences of the criterion.

* Tightness of both counts gives **all** \(w=n^{o(1)}\). Tightness means the fraction above a constant can be made arbitrarily small uniformly for large samples by choosing the constant sufficiently large.
* If both counts divided by \(\sqrt N\) are tight, we get
  \[
                    \log(w+1)=o(\sqrt N/\log N).
  \]
  More generally replace \(\sqrt N\) in the count hypothesis by \(N^\alpha\), \(0<\alpha<1\), and in the conclusion by \(N^{1-\alpha}\). Take \(m\) on an intermediate scale and the cutoffs just large enough for the probability estimate.

The [random-height method](marked_letter.md) gave (1) when averaging over a band of local heights. The [earlier fixed-height estimate](fixed_letters.md) used an extra high quantile for the lengths of abstract tiles at depth \(m\). Here the local height is fixed, and we need no separate length assumption. The key is to make the comparisons of conditional probabilities **before** expanding the final \(m\) times. We then have just one length ratio to check for the entire outer tile.

## 1. A comparison before the last integrations

Use ordinary tiles for experiment 1 and [shifted tiles](single_count.md) for experiment 2. In ordinary integration, a letter \(v\) becomes \(v\) copies of the current color \(c\). In shifted integration it becomes \(3-c\) followed by \(v-1\) copies of \(c\). In either case alternate the color on successive letters. The depth-\(a\) type consists of \(a+1\) bits, a seed and the \(a\) entering colors. Let \(T_i\) be its word after the first \(i\) integrations. Write \(T=T_a\), \(X_i=|T_i|/q^i\), and
\[
                     Z_j(T)=\frac{X_a}{X_{a-j}}\qquad(0\le j\le a).
\]
Under independent fair bits, \(X_i\) is a martingale with respect to the first \(i\) bits. The next bit gives the orientation of \(T_i\), which can be complemented without changing its length. At \(i=0\) it gives the seed. The lengths of the two choices at the following step sum to \(3|T_i|\).

A slot specifies the type and one output offset. Write \(Q_a\) for the uniform distribution on all \(D_a\) slots. The type law has density \(X_a\) relative to fair bits, with uniform offset given the type. Equivalently, the digit at the mark is fair and the successive choices going up are independent uniform trits. The trits indicate only child of 1, first child of 2 or second child of 2. For each parent choice the color at that parent is fixed by the marked digit. The effect of any preceding word on the list of entering colors can be inverted in order. This gives three unique lifts per slot in either convention.

Fix \(0<\eta\le1/4\) and \(d=m+1\). In a complete \(T\), take any list of resolutions \(i\) with \(m\le i\le a\). Every letter of \(T_{a-i}\) generates a depth-\(i\) type in \(T\). For the **uniform letter** of that row, split the type into its first \(i-m\) bits \(u\) and final \(d\) bits \(z\). Denote the conditional probability of \(z\) given \(u\) by \(p_i(z\mid u)\). Call the comparison at the letter successful if
\[
                          2^d p_i(z\mid u)\le1+\eta .              \tag{2}
\]
The letter passes its result to every output site descended from it.

We first count the letters of \(T_{a-m}\) without their final length weights. For each target depth-\(m\) type \(y\), at most
\[
                            (1+\eta)2^{-d}|T_{a-m}|                \tag{3}
\]
of these letters have type \(y\) and succeed at any listed resolution. To see this, group the letters at resolution \(i\) by \(u\) and their offset in the corresponding image after \(i-m\) integrations. This is the position partition of [the earlier proof](fixed_letters.md), §2. The following facts also verify it for ordinary integration.

* The length of that image is fixed by \(u\). Each depth-\(i\) ancestor in the group supplies exactly one letter at the specified offset. The conditional probabilities of \(z\) in the group are precisely \(p_i(z\mid u)\).
* At a given offset \(z\mapsto y\) is a bijection. The first of the \(d\) bits orients the whole intermediate word and hence chooses the digit at that offset. The remaining colors are transported past the preceding letters by a permutation. For \(i=m\) the map is the identity.
* Increasing \(i\) refines the partition. The longer history and offset locate the child and its relative offset in the shorter history. The final orientation is unnecessary to locate the boundaries, and the shorter history is recovered using the known preceding integrations.

For the one fixed \(y\), go through the resolutions in increasing order. Stop a group at the first success for the unique preimage of \(y\) there, using probability zero for missing types. The stopped groups for this target are disjoint and each has the required upper fraction. This proves (3).

Each specific offset of \(y\) is supplied exactly once by each such letter. Divide (3) by \(|T|=q^m Z_m(T)|T_{a-m}|\). Thus for \(Z_m(T)\ge1-\eta\) the probability at any one successful depth-\(m\) slot is at most \((1+\eta)/(1-\eta)\) times \(1/D_m\). Taking the positive excess over any set of slots proves
\[
 \boxed{\quad
 \delta_m(T)\le3\eta+\Pr_{\text{site in }T}
       \{Z_m(T)<1-\eta\ \text{or all comparisons fail}\}.
 \quad}                                                          \tag{4}
\]
Here \(\delta_m\) denotes total variation from the uniform slot law. The first event in braces is constant over \(T\). We do not require a lower bound inside any subgroup of letters.

## 2. Two bounds on a single ancestral path

Take a local depth \(b\le a\). Write \(T^{(i)}=T_{a-b+i}\), for \(0\le i\le b\), so \(T^{(b)}=T\). A mark in \(T\) moves to its ancestor in each earlier word. Use the indices
\[
                   i=b,b-d,b-2d,\ldots,\qquad i\ge m .
\]
At index \(i\) make the test (2) in the word \(T^{(i)}\), at its own resolution \(i\). It therefore uses the same upper letters of \(T_{a-b}\) and the same selected letter at all these tests. Write \(C_1\) for the number of failures. Separately count in \(C_2\) the indices with
\[
          Z_m(T^{(i)})=\frac{X_{a-b+i}}{X_{a-b+i-m}}<1-\eta .
\]
These counts use the precursors of \(T\). They differ from the simultaneous tests at several resolutions in \(T\) in (4).

Under the uniform letter law of \(T_{a-b}\) let \(p\) be the distribution of the full type \(v\) of depth \(b\), and write \(r=2^{b+1}p(v)\). For this letter's output put \(Y(v)=|\text{output}|/q^b\). With \(Z=Z_b(T)=E_pY\), the uniform-site law of \(v\) inside \(T\) is \(pY/Z\).

For \(c=\eta^2/64,\ R,U,F\ge1\) and \(L>0\), we claim
\[
 \begin{aligned}
 Q_a\{r/Z\le R,\ Y\le U,\ C_1>L\}&\le U\sqrt R\,e^{-cL},\\
 Q_a\{Z\le F,\ C_2>L\}&\le \sqrt F\,e^{-cL}.                       \tag{5}
 \end{aligned}
\]
In these probabilities \(T\) itself varies over the abstract types.

Use the following elementary inequality for any nonnegative \(W_*\) of mean one, also conditionally,
\[
       E\left[\sqrt{W_*}\exp\big(c\,\mathbf1_{\{|W_*-1|>\eta\}}\big)\right]\le1 .
\]
Indeed \((1+w)/2-\sqrt w=(1-\sqrt w)^2/2\), at least \(\eta^2\sqrt w/18\) when \(|w-1|>\eta\). The latter follows from the monotonicity of \(\sqrt w+1/\sqrt w-2\) away from 1 and evaluation at \(1\pm\eta\). Also \(e^c-1\le2c\).

For \(C_1\) take fair bits of \(v\), with \(T\) fixed. Apply the inequality conditionally on all earlier bits to the successive blocks of \(d\) bits, using \(W_*=2^d p_i(z\mid u)\). At null histories one can use the fair conditional. Include any initial unused bits as one further likelihood ratio without penalty. Each block ending at \(i\) uses the prefix marginal of \(p\), since its letters are exactly the ones just specified in \(T_{a-b}\). Consequently
\[
                       E_p[e^{c C_1}/\sqrt r]\le1 .
\]
On the indicated event change from the letter law to the site law. Since \(Y\le U,\ r\le RZ\), the tail inside \(T\) is at most \(U\sqrt{R/Z}\,e^{-cL}\). Averaging uses
\(E_{Q_a}1/Z=E_{\rm fair} X_{a-b}=1\). This proves the first bound.

For \(C_2\), use fair bits of **the entire tile**. Each ratio \(X_{a-b+i}/X_{a-b+i-m}\) has conditional mean one given the bits through the lower index. The intervals of increments have length \(m\) and are disjoint, with a gap of one increment between them. Include all unused increments from \(a-b\) through \(a\) without a penalty. Successive conditioning now gives
\[
       E_{Q_a}\frac{e^{c C_2}}{\sqrt Z}
         =E_{\rm fair}\!\left[X_{a-b}\sqrt Z\,e^{c C_2}\right]\le1.
\]
At \(m=0\) the ratios are identically one. This proves the second bound in (5). The two changes of measure use different sets of bits.

## 3. Common trits and a sample estimate

Set \(S_*=\lfloor k/4\rfloor\). Use \(s=0,\ldots,S_*\), and at \(s\) take \(a=N-s\). Assume
\[
            m\le b-S_*,\qquad k\le b\le N-S_* .
\]
In (4) use \(b,b-d,\ldots\) through the last term at least \(b-S_*\). Let \(E_s\) be the event in braces in (4), intersected with \(C_1,C_2\le L\). This is an event on abstract depth-\(a\) slots. All tests are unchanged when the marked digit is flipped at fixed trits. This complements the last output, permutes the labels of final bits in the letter tests, and leaves all lengths unchanged.

Take one string of \(N\) independent uniform trits and use its suffix of length \(N-s\) at \(s\). In each residue class of \(s\) modulo \(d\) take the first \(s\) for which \(E_s\) holds. At every later such \(t\) in the class, including \(s\), the tile is \(T^{(i)}\) up to orientation, with \(i=b-(t-s)\), and the mark is its ancestor. The list at \(t\) includes \(i\). Thus \(E_t\) uses either a failure in \(C_1\) or a small ratio in \(C_2\) of the first mark. Distinct \(t\)'s use distinct indices. There are at most \(2L\) such occurrences in the class. Taking expectations gives
\[
                       \frac1{S_*+1}\sum_s Q_{N-s}(E_s)
                                     \le\frac{2dL}{S_*+1}.         \tag{6}
\]

Here is a useful version for any sample on the chosen hierarchy. Allow an exceptional set of sample fraction \(\epsilon\). Suppose the remaining sample mass in any depth-\(a\) slot event is bounded by \(B_*\) times its uniform probability, for every \(a=N-s\). Work on the complete depth-\(a\) tiles. Suppose for each \(s\) the extra fraction to omit to ensure \(r/Z\le R,\ Y\le U\) is at most \(\beta\). These fractions use the original denominator. We can also omit \(Z>F\) at additional cost at most \(U/F\), since the site fraction of \(Y\le U\) in such a tile is at most \(U/Z\).

Write \(\Delta_{N,m}\) for the largest absolute count error from the uniform slot law, over all depth-\(m\) slot events and all prefixes through \(D_N\), divided by \(D_N\). Give the extra initial position in the shifted convention any slot. We obtain
\[
 \begin{aligned}
 \Delta_{N,m}\le{}&
       \frac{1+2^N}{D_N}+3\eta+\epsilon+\beta+\frac UF\\
     &+B_*\left(\frac{2dL}{S_*+1}
                  +(U\sqrt R+\sqrt F)e^{-cL}\right).
 \end{aligned}                                                     \tag{7}
\]
Indeed in any prefix the last partial tile costs at most \(2^N\) starts. On each complete tile apply (4), bounding its exceptional sites by the counts in the entire sample. For the remaining exceptions apply (5) and (6) with the stated domination, then average over \(s\). We need no relation between the placements of the exceptional sites for different \(s\).

## 4. The two observed counts

Suppose (1) holds. Fix \(\eta\). Choose an integer \(t\to\infty\) so slowly that
\[
                   3^t B d(1+\log B+\log A+t)=o(N).               \tag{8}
\]
In both experiments first exclude \(M>B\) or \(J>A\).

**Ordinary digits.** At depth \(N+t\) the number of tiles intersecting the sample is at most \((3/4)^t T_N+O(1)\), by the inverse-prefix estimate in [the ordinary test](plain_substrings.md), §1. Omit the last \(l\) sites of each. This costs \(O((3/4)^t)+o(1)\), since \(l T_N\le2D_N\). Each retained slot fixes the entire global string. There are at most \(B\) remaining occurrences of that slot. Lifting events to this depth gives \(B_*=3^t B\).

Take \(b=k+j\), where
\[
                  j=\left\lceil\frac{\log B_*+t}{\log q}\right\rceil .
\]
This satisfies the restrictions of §3 eventually. Discard the last \(\lfloor q^k\rfloor\) offsets in each depth-\(b\) tile. By domination this costs at most \(B_* q^{-j}\). Each remaining offset fixes the local word.

**Stopped strings.** Take \(B_*=B,\ b=k,\ j=0\). The depth-\(N\) slot fixes the global string, even with no cap, and every depth-\(b\) slot fixes the local string. Omit site zero. This gives the domination and local identification directly.

**Both experiments.** Tiles with \(|T|<D_k\) cost at most \(B_*D_k/q^{N-S_*}=o(1)\), since \(q^{11/4}>3\). Inside a longer tile a type with \(c_v\) copies has \(r/Z=D_b c_v/|T|\). The copies of any retained offset meet at most \(2+|T|/D_k\) blocks, with at most \(A\) qualifying sites in each. Excluding \(r/Z>R\) therefore costs at most \(3A3^j/R\).

To exclude \(Y>U\), subdivide such a depth-\(b\) tile into at most \(2^{j+z}\) tiles of depth \(k-z\), where
\[
                       z=\lceil(\log A+t)/\log3\rceil .
\]
The last \(\lfloor6q^k\rfloor\) sites in these pieces cost at most \(6\cdot2^{j+z}/U\) of the large tile. Elsewhere the depth-\((k-z)\) slot fixes the whole local observation, since it specifies at least the cap or all the requested digits. Thus in each block no more than \(A D_{k-z}\) sites there have \(J\le A\). This costs at most \(A3^{-z}\) in the sample.

Use
\[
 \begin{split}
 R&=3^j A e^t,\qquad U=2^{j+z} e^t,\qquad F=U e^t,\\
 L&=c^{-1}\big(\log(B_*(U\sqrt R+\sqrt F))+t\big).
 \end{split}
\]
All exceptional costs tend to zero. Also \(L=O_\eta(1+\log B+\log A+t)\), so (8) makes the first term inside the parentheses of (7) vanish after multiplication by \(B_*\). This gives upper limit \(3\eta\). Decrease \(\eta\) to zero.

Finally a uniform slot can fail to supply \(w\) digits inside its tile on a set of probability at most \((w-1)/q^m\). Couple a uniformly sampled start to the canonical slot, at cost at most \(3\Delta_{N,m}\) on the indicated prefix range. The two digit windows agree whenever the slots agree and the window fits. This proves the result, also for words wholly contained in the prefix since \(w/n\to0\). Adding the initial digit of \(K\) changes the start distribution by at most \(1/n\).

## 5. The global ordinary count alone for digits

For experiment 1 one can dispense with \(J\) for the digit conclusion:
\[
                 M=o_{\rm p}\big(N/\log(N+1)\big)
                 \quad\Longrightarrow\quad
                 \frac{\#_2(K[0:n])}{n}\longrightarrow\frac12 .    \tag{9}
\]
This permits growth in the raw count beyond the tightness condition in [the first version](plain_substrings.md). For the stopped count this conclusion is already in [the nested-tile proof](persistent_marks.md).

For completeness, take \(B\) with \(\Pr(M>B)\to0\) and \(B\log(N+1)=o(N)\). Use the ordinary global exclusions in §4 with \(t\to\infty\) so slow that \(B_*=3^t B\) still has \(B_*\log(N+1)=o(N)\). No local exclusions are made. Fix \(\lambda>0\). In a complete ordinary \(N\)-tile stop if its absolute digit-sign mean is at most \(\lambda\), otherwise subdivide. The sign of \(v\) is \(2v-3\). Sites left uncovered after all subdivisions have absolute mean greater than \(\lambda\) on every containing tile, from depth 0 to \(N\).

As in (3) of the ordinary test, the fraction in \(N\)-tiles with \(X_N>F\) and \(M\le B\), apart from the final incomplete tile, is at most \(B3^{-z}+2^z/F\). Use \(z=\lceil\log_3(N+1)\rceil,\ F=(N+1)2^z\). On an abstract tile with fair bits write \(V_0\) for the sum of the squared digit-sign means of its \(N\) precursors, from the seed through depth \(N-1\). The square-root estimate in §3 of the nested-tile proof applies verbatim to the ordinary convention. Indeed the multiplier of the length martingale is \(1+U/3\) for the current signed mean \(U\), with its sign fair conditional on the past and its magnitude. Thus
\[
                  Q_N\{X_N\le F,\ V_0>u\}\le\sqrt F\,e^{-u/72}.
\]
On a string of \(2N\) uniform trits consider the \(N+1\) windows of length \(N\). Count the windows with every containing tile above threshold and \(V_0\le u\). After the first such window each later one forces a different summand in its \(V_0\) to exceed \(\lambda^2\), using the overlap as a nested tile of the later mark and as a precursor of the earlier one. The last possible empty overlap gives the seed. Hence there are at most \(1+u/\lambda^2\) such windows. Both tests ignore the final orientation.

Transfer these two uniform bounds using \(B_*\). With \(u=72\log((N+1)\sqrt F)\) the remaining cost is
\[
          B_*\left(\sqrt F\,e^{-u/72}+\frac{1+u/\lambda^2}{N+1}\right)
                     \longrightarrow0.
\]
Stopped tiles contribute at most \(\lambda D_N\) in absolute discrepancy on any tested prefix, except for at most \(2^N\) sites in its incomplete tile. Let \(\lambda\downarrow0\). This proves (9).

More generally the proof of (9) and the ordinary version of (1) apply to **any** global length \(1\le l\le Cq^N\) satisfying \(lT_N=O(D_N)\). Only constant factors in the two discarded fractions change. In particular the unadjusted length \(\lfloor q^N\rfloor\) is allowed under \(T_N=O(2^N)\).

## 6. Choices of the local interval and checks

In (1) the local experiment may minimize separately at each site over all intervals \(I\) of starts containing \(x\) in the sample, with \(|I|\le D_k\). Use as \(J\) the minimum of \(D_k/|I|\) times the number of matches in \(I\). For each string take a minimal cover of its qualifying starts by their witnessing intervals. This has multiplicity at most two, by deleting a redundant interval from any triple with a common point. Thus within \(|T|\) consecutive starts at most \(2A(|T|+2D_k)/D_k\) qualify for that string, and in the whole sample at most \(2A D_N/D_k\). These bounds in §4 cost only a factor two.

The same pre-expansion comparison removes \(V\) in the growing-word version of [the interval choice test](interval_choice.md), §5. Keep its modified score with \(\log(1+\log\ell)\), and require \(B(m+1)\) times that score to vanish in probability. In §4 there replace the two resolution estimates by (4) and (5) here, with \(b=k(h)\), and choose \(F_h=U_h h^3\). The new exclusion at each height costs at most \(h^{-3}\). Use
\[
            L_h=c^{-1}\log\!\big(Bh^3(U_h\sqrt{R_h}+\sqrt{F_h})\big).
\]
For each starting resolution there are at most \(2L_h\) charged occurrences in its interval, from the two tests in §3. The greedy proof still applies because \(B(m+1)\sup_h L_h/k(h)\to0\) by the modified score. All other exclusions are unchanged.

The [direct checker](verify_before_expansion.py) uses actual expansions and exact rational comparisons, with upward dyadic bounds for square roots. At depths through nine it checks (3), (4), both exponential moments behind (5), and the charge in (6) at every integer cutoff for the tested lists. In each convention it checks 108,048 target tests, 347,238 output slots and 14,632 inner probability trees. Both conventions produce small length ratios as well as failures of the letter test. These checks concern finite identities and inequalities. They do not establish (1) or its count hypothesis for \(W\).
