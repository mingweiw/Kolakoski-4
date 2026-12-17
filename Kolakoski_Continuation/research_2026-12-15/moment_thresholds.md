# Two entropy thresholds for the moment sums of the classical language

16 December 2026 · Proposed proof for review

Use \(W=221121\ldots\), let \(\mathcal L_n\) be its distinct length-\(n\) factors, and put
\[
 M_s(n)=\sum_{w\in\mathcal L_n}\rho[w]^s,\qquad
 \beta=\frac{b(0)}{\log3},\qquad \alpha=\frac{a(1)}{\log3}.
\]
Here \(\rho\) is canonical on the full smooth space. The [pressures](classical_complexity.md) \(b(t)\) for \(t\le0\) and \(a(t)\) for \(t\ge1\) count actual tile keys with weights \(L^t\). They use only seed 2 on the left and both seeds on the right. The two numerators \(b(0),a(1)\) are the entropies of the shift spaces of actual keys and of actual position strings, respectively. We have \(0\le\beta<\alpha\le1\), with \(\alpha-\beta\ge\log(4/3)/\log3\) by uniform seed-2 growth.

**Theorem 1.** For
\[
 \begin{array}{lll}
     s\le\beta,& t\le0,& b(t)=s\log3,\\
     s\ge\alpha,& t\ge1,& a(t)=s\log3
 \end{array}
 \qquad\text{one has}\qquad
           \lim_n\frac{\log M_s(n)}{\log n}=1-t.                   \tag{1}
\]
At every such \(s\) other than possibly \(s=\beta>0\),
\[
                       M_s(n)\ge c_s n^{1-t}\quad(n\ge1).          \tag{2}
\]
At \(s=\beta>0\) the proof gives \(M_\beta(n)\ge c n/(1+\log n)^A\) for a fixed finite \(A\). At the other endpoint there is even a probability on the raw suffix closure assigning every cylinder \([w]\) mass at most \(C\rho[w]^\alpha\).

These estimates include a range of positive orders below \(\beta\) when the keys have positive entropy. They supplement the [unweighted count](counting_restart.md) and the [high-speed variational argument](orbit_spectrum.md). They do not address all the intervening \(s\) for a proper language. In the full case see [the full moment identity](renyi.md) for every order including that range.

## 1. The cost of a height error can be made arbitrarily small

Use the [restart construction](counting_restart.md#2-the-stopping-time-and-its-two-errors) from a horizontal law in a distribution optimizing \(b(-d)=s\log3\), where \(d=-t\ge0\). A stopped path of length \(T\) has actual tile length in \([n/4,n/2)\), and \(w\) is the containing word of length \(n\) at a random offset. Write \(H=H(w)\) for trimmed derivative height and
\[
             \Delta=\log(G_T/n),\qquad
             G_j=\prod_{i=0}^{j-1}\lambda(\eta_i)
\]
for the mean growth along the path of row laws, before conditioning on seed 2. For **any** fixed \(B>0\) one has
\[
                   E(H-T)^+\le B^{-1}E\Delta^++C_B.               \tag{3}
\]
Indeed split at \(\Delta^+\le Bu\) in the tail estimate there. Conditional on the laws there are at most \(1+(B+1)u/\log(4/3)\) heights with \(-u\le\log(G_j/n)\le Bu\). At each one the cut-count estimate bounds the joint probability of \(T=j,\ H-j\ge u\) by \(C(3/4)^u\). The earlier heights cost at most \(C e^{-u}\) together. Sum over integer \(u\ge1\), including the tail \(\Pr(\Delta^+>Bu)\). This gives (3). The bound \(E\Delta^-\le C\) is unchanged.

For \(0<s<\beta\) we have \(d>0\). The orientation information \(I_i\) and growth costs \(g_i=\log\lambda(\eta_i)\) satisfy \(E(I_i-s\log3)=d E g_i\). By (4)–(5) of the [restart argument](counting_restart.md#3-recovering-the-stopped-path), coding \(H-T\) at cost at most \((H-T)^++C\) and using \(\rho[w]\ge 3^{-H}/2\) gives
\[
 \log M_s(n)\ge \log n+E\sum_{i<T}(I_i-s\log3)
              -(1+s\log3)E(H-T)^+-C_s.
\]
Take \(B>2(1+s\log3)/d\) in (3). Summing over many successive blocks exactly as in [the stationary averaging step](counting_restart.md#4-restarting-on-the-same-stationary-sequence-of-laws) proves (2). In particular we need no independence of the past at the successive stopping times.

At \(s=\beta>0\), \(d=0\), so no positive excess growth is available to absorb the error. The time bound is \(T\le C(1+\log n)\), and the union bound over these heights gives \(\Pr(H-T\ge u)\le C(1+\log n)(3/4)^u\). Bound also by one and sum. This gives \(E(H-T)^+\le C'(1+\log(1+\log n))\), proving the stated estimate. The case \(\beta=0=s\) is the linear lower bound.

For the upper limit with \(s\le\beta\), use the [small key](classical_complexity.md#2-two-ways-to-read-the-height-of-a-factor) of height \(j=H-3\) from seed 2 with \(L\le n\). At this height there are at most \(Cn\) words per key, and each contributes at most \(C_s3^{-js}\) at any fixed \(s\). Thus for every \(\epsilon>0\)
\[
 M_s(n)\le C_s n^{1-t+\epsilon}
       \sum_{j\ge0}3^{-js}\sum_{v\in\mathcal B_j}L(v)^{t-\epsilon}.
\]
The series converges since \(b(t-\epsilon)<s\log3\). This completes the left range.

## 2. What a word fixes about its ancestral positions

A trit tells whether a site is the only child of digit 1, the first child of digit 2 or its second child. Let \(\Xi\) be the [closed set of actual trit paths](orbit_spectrum.md#2-the-exact-trit-language) in the direction of expansion. Let \(N_k\) count its length-\(k\) blocks. Its entropy is \(a(1)\). All such finite paths occur inside actual tile expansions.

We use the following bounded ambiguity statement. Fix a window \(w\) of height \(H\ge3\) and set \(j=H-3\). Across all its occurrences the marked site at the **first** digit of \(w\) has at most an absolute constant of possible \(j\)-addresses. This includes its first \(j\) ancestral trits, the digit, and the location within its \(j\)-tile.

Indeed the nonempty derivative \(D^j w\) locates a complete \(j\)-tile at its first letter. The colors there and the position of its left cut relative to \(w\) are determined by the inverse derivative steps, just as in [fixed-height recovery](classical_complexity.md#5-a-bounded-number-of-reconstructions-at-one-height). The original window begins within the expansion of at most three preceding letters or at this very cut. To see the bound, three letters give at least four sites on integration, allowing one exposed site per step. At the one-sided origin the margin is clipped and can never extend past that origin. For each possible preceding string of at most three letters, run the decoder permutation backwards across it, recovering its orientations and all lengths. This determines the trits at the window start. Fewer than sixteen choices of the preceding string suffice. For \(H<3\) use \(j=0\).

Consequently at any \(h\ge j\) there are at most \(C N_{h-j}\) actual \(h\)-addresses giving such a window entirely inside their tile. Indeed each possible \(j\)-address and the extra \(h-j\) trits specify the full address. Those extra trits must themselves occur, by restricting the height-\(h\) expansion to its first \(h-j\) steps. This count makes no assumption about uniform distribution of the actual addresses.

## 3. Interior windows above the position entropy

For every \(s>\alpha\) the comparison (8) of [the counting proof](counting_restart.md#6-interior-windows-and-positive-orders) holds, even if \(s<1\):
\[
 M_s(n)\asymp_s n \sum_{h\ge0} 3^{-hs}
                    \#\{v\in\mathcal A_h:L(v)\ge2n\} .             \tag{4}
\]
The upper estimate there uses no convexity. For the lower estimate each listed key gives at least \(n\) interior \(n\)-windows at distinct offsets. Any such window has \(H\le h\), by monotonicity of the trimmed derivative under factors and the fact that a literal \(h\)-tile trims to at most one letter after \(h\) steps. For a given \(w\) at most
\[
     C\sum_{h\ge j}3^{-hs}N_{h-j}
         = C3^{-js}\sum_{k\ge0}3^{-ks}N_k
         \le C_s\rho[w]^s
\]
is charged, by §2 and \(s\log3>a(1)\). This proves (4). Using the stopped probability with cylinder bound \(C3^{-hs}L^t\) from the [key count](classical_complexity.md#4-many-keys-at-one-scale) gives (2) just as for \(s\ge1\). The bound is available because \(t>1\). The upper exponent follows from (4) by using \(t-\epsilon>1\) and the definition of \(a\).

## 4. A probability at the threshold \(s=\alpha\)

Use the space of infinite pasts of the trit shift \(\Xi\), written from the mark toward its ancestors. This is a compact one-sided shift space with entropy \(a(1)\). To check the entropy equality one may take a measure of maximum entropy on \(\Xi\), pass to its stationary two-sided extension, and project onto the past written in reverse order. This preserves block entropy rates. The opposite bound follows from the counts \(N_k\).

There is a probability \(m\) on these pasts giving each prefix of length \(j\) mass at most \(\exp(-j a(1))\). Here is the finite-cover argument. For any finite cylinder cover with lengths \(j_i\ge1\), parse any sequence successively from its beginning using cylinders from the cover. This is possible by shift invariance. If \(\sum_i e^{-j_i a(1)}<1\), the same inequality would hold at some \(a'<a(1)\). The sum of \(e^{-a' l}\) over all finite concatenations of total length \(l\), summed over all \(l\), would be finite by the geometric series. Each length-\(k\) block extends to such a concatenation of length between \(k\) and \(k+\max j_i\), contradicting the entropy. Thus every cut of the finite prefix tree has capacity at least one with the stated cylinder capacities. A unit flow exists to every finite depth by the finite flow theorem. A diagonal limit gives \(m\).

Each such past can be realized with a right-infinite raw ray whose prefixes all occur in \(W\). Indeed realize longer and longer finite paths inside actual expansions and take a limit of the raw rays starting at the indicated site. To make this a probability construction, take the closure of the pairs of actual ancestral strings and raw rays in the product of the two sequence spaces. Each actual site has ancestors at all heights by the run identity. The projection of this compact relation contains all the chosen pasts. Lift \(m\) to the relation, for example by approximating it by finitely supported probabilities and taking a weak limit of arbitrary lifts. Project to the raw ray to obtain \(\nu\). By §2,
\[
             \boxed{\qquad \nu[w]\le C e^{-j a(1)}
                          \le C'\rho[w]^\alpha .\qquad}             \tag{5}
\]
The finite list restriction passes to the closure since the two specified prefixes are finite. Summing over any cylinder cover gives a positive lower bound on the sum of \(\rho[w]^\alpha\). In particular \(M_\alpha(n)\ge c\).

The exponent \(1-t=0\) at \(s=\alpha\) also follows by approaching from \(s>\alpha\): all length-\(n\) words have \(H=O(\log(n+1))\), so \(\log M_s(n)/\log n\) is uniformly Lipschitz on \(n\ge2\). The same observation allows inclusion of \(1W\) in (1). For a new prefix, its suffix of length \(n-1\) occurs in \(W\) and has at least its canonical probability when \(s\ge0\). For \(s<0\) the short-key proof remains applicable with at most the singleton key added. All lower bounds pass by inclusion.

The [finite checks](verify_moment_thresholds.py) exercise the local ambiguity bound and the weighted charge over positions. A finite experiment does not ascertain the two entropies of the unrestricted classical language.
