# The growth exponent of the full smooth language

15 December 2026

Let \(P(n)\) count the length-\(n\) binary smooth words on the digits 1 and 2. Smoothness here means that there is never a triple of equal digits when iterating the trimmed run derivative. We count the **full** language. Whether the prescribed Kolakoski word contains every such word is a separate question.

**Theorem.** Choose \(h\) independent fair entering colors and integrate the single digit 2 successively with those colors. Write \(L_h\) for the length and define
\[
       \Psi(t)=\lim_{h\to\infty}\frac1h\log E L_h^t.
\]
This limit exists for every real \(t\). It is strictly increasing. There is a unique \(d>0\) with \(\Psi(-d)=-\log 2\), and
\[
       \boxed{\quad P(n)=n^{1+d+o(1)},\qquad
                  P(n)\ge c n^{1+d}\quad(n\ge1)\quad}                 \tag{1}
\]
for a positive constant \(c\). In particular the logarithmic exponent exists. There is no assumption about canonical ergodicity or the density of the prescribed word.

Put \(q=3/2\), \(d_0=\log 2/\log q\). Then \(d\ge d_0\). We give an upper bound with an error of **second order** in a uniform smooth discrepancy bound. A precise numerical interval is given below. Equality \(d=d_0\), a matching constant-factor upper estimate, and a limiting leading coefficient are all left open here.

The starting point is the [archive's complexity test](../background/942.md), which uses the tree of strong bispecial words. The additional steps are a composition inequality for ordinary tiles, a two-sided comparison of their negative moments with the tree, and an estimate across a cut of variable depth. We include the counting argument to specify precisely which language is involved.

## 1. The counting identity

For a nonempty word without triples, write the successive run lengths and remove a 1 at either **exposed end** if present, referring to the ends of the original list. A lone 1 is removed just once. Denote this derivative by \(D\). It decreases the length strictly. The empty word is smooth. A nonempty word is smooth if it has no triple and its derivative is smooth.

Factors of smooth words are smooth. The retained runs of a factor are consecutive complete runs with their lengths retained in the longer derivative. A run of length two cannot be extended in a word without triples. Iterate this observation. Every smooth word can also be extended by at least one letter at each end, one end at a time. To see this on the right, a final double permits the other digit with unchanged derivative. For a final singleton in a word of length at least two, the two possible extensions append 1 or 2 to the derivative. Apply induction to that derivative. A single digit and the empty word admit both right extensions, and reversal proves the assertion on the left. This also realizes every such word in a two-sided smooth row by extending alternately at both ends. All its run rows are smooth since their finite factors are seen among derivatives of larger windows.

Let \(l(w),r(w)\) count the possible single letters on the two sides, and \(e(w)\) the legal pairs of letters enclosing \(w\). Then
\[
 P(n+2)-2P(n+1)+P(n)
  =\sum_{|w|=n}\big(e(w)-l(w)-r(w)+1\big).                      \tag{2}
\]
If either side has a unique letter, the summand is zero by extendability. A word of length at least two with two choices on each side must have a singleton at each end. In that case \(D(awb)=sD(w)t\), with the independent choices of \(a,b\) corresponding bijectively to \(s,t\in\{1,2\}\). Indeed extending a singleton by a different digit makes the old singleton internal, and extending it by the same digit makes a retained double. This gives the same summand at \(w\) as at \(D(w)\). A single digit has three enclosing pairs, giving zero. The empty word contributes one.

Thus the only positive terms, each equal to one, are the strong bispecial words, meaning all four enclosing pairs are legal. There are no negative terms. Starting from the empty word, the first two children are \(12,21\). A nonempty strong word \(w\) has two children. Integrate with first color 1 or 2, then adjoin one site at each end of the opposite color to the adjacent run. These are all the children because both exposed runs must be singletons. The derivative recovers the parent uniquely. In what follows let \(\mathcal B_0=\{12,21\}\) and number the subsequent generations from there. Then \(\#\mathcal B_j=2^{j+1}\). Since \(P(0)=1\) and \(P(1)=2\), (2) gives
\[
       P(n)=1+n+\sum_{w\ {\rm strong}}(n-|w|-1)_+,                \tag{3}
\]
including the empty word. The flanks are essential to this identity.

## 2. The moment limit for the literal seed 2

Write \(G_h(t)=E L_h^t\), with \(L_0=1\). The output of a seed 1 is a prefix of that of a seed 2 for the same colors, since the statement is true after one integration and integration preserves prefixes. Every run integration with input in \(\{1,2\}\) produces a word without triples. We have \(L_1=2,\ L_2\ge2,\ L_3\ge3,\ L_4\ge4\). For example the second word has two runs and contains a 2. Thereafter
\[
        (4/3)L_j-1\le L_{j+1}\le(5/3)L_j+1.
\]
Group the digits into triples and a remainder. In particular \(L_j\ge3+(4/3)^{j-4}\) for \(j\ge4\). There are at least \(L_j/5\) occurrences of 2 for \(j\ge3\), since \(\lfloor l/3\rfloor\ge l/5\) at integer \(l\ge3\).

After \(j\) steps, fix the whole word of length \(l\) and use \(k\) fresh fair colors. Each occurrence of 2 has an expansion length distributed as \(L_k\), conditional on that word. The colors entering this letter are obtained by reading the preceding part with the new decoder, a permutation on the \(2^k\) choices. To see bijectivity, the first exit color determines the first entering color given the input length, which recovers the next input word. Continue one color at a time. Expansions of different letters may be dependent.

For \(t<0\) keep only the expansions of the \(m\ge l/5\) occurrences of 2. By monotonicity and convexity, their total gives
\[
 E[L_{j+k}^t\mid\text{word at }j]\le
   m^t E\left[\frac1m\sum_{i=1}^m L_{k,i}^t\ \middle|\ \text{word at }j\right]
   \le 5^{-t} l^t G_k(t).
\]
Consequently, for \(j\ge3\) and any \(k\ge0\),
\[
 \begin{array}{ll}
 G_{j+k}(t)\le 5^{-t}G_j(t)G_k(t) & (t<0),\\
 G_{j+k}(t)\ge 5^{-t}G_j(t)G_k(t) & (0<t<1),\\
 G_{j+k}(t)\le G_j(t)G_k(t) & (t\ge1).
 \end{array}                                                       \tag{4}
\]
The middle line uses the same subset and concavity. The last uses all letters and the prefix comparison for seed 1. At zero the moments are one.

These inequalities imply existence of the limit defining \(\Psi\). For instance in the first line fix \(j\ge3\), write \(n=bj+r,\ 0\le r<j\), and iterate to bound \(\limsup n^{-1}\log G_n\) by \((\log G_j-t\log5)/j\). Now let \(j\) tend to infinity on a sequence attaining the lower limit. Use the reverse argument in the middle case. The growth estimates on \(L_j\) ensure finiteness and give
\[
   \log(4/3)\le\frac{\Psi(v)-\Psi(u)}{v-u}\le\log(5/3)
                    \qquad(u<v).                                 \tag{5}
\]
Indeed compare the integrands at the same word before taking limits. In particular \(\Psi(0)=0\), and the stated root exists and is unique. Convexity follows from Hölder's inequality. Since \(E L_j=2q^{j-1}\) for \(j\ge1\) by the two last-color choices at the preceding step, Jensen gives \(\Psi(-u)\ge-u\log q\) for \(u>0\). Hence \(d\ge d_0\).

## 3. Comparing with the padded words

Let \(B_j\) be the length of a uniformly chosen member of \(\mathcal B_j\). Equivalently choose a fair initial pair, then use fair colors for the successive padded integrations. For \(u>0\),
\[
       G_{j+13}(-u)\le E B_j^{-u}\le G_j(-u).                    \tag{6}
\]

For the right inequality follow the letter 2 in the initial pair through the padded integrations. The entering color at that subword is fair conditionally on the history, because its position before each new integration is known. The descendant literal word is contained in the padded one.

For the left inequality make 13 initial integrations from 2. The length lower bound above is greater than 15. In the interior after leaving six sites on either side there is a transition, since no triple is allowed. Select one such \(12\) or \(21\) using only this initial word. At each subsequent integration keep the expansion of that pair or of its padded descendant, with one extra site on either side. The two margins each had digit sum at least 8 before integration, so both still contain at least six sites afterward. The added sites have the correct opposite colors. The new first color of the expansion of the selected word is again conditionally fair. Starting at \(12\) and at \(21\) gives identical length distributions by reversal, since reversing an integral starts it at its last run color, a permutation of the two choices. This proves the comparison regardless of the selected pair.

Thus for \(Z_j(u)=\sum_{w\in\mathcal B_j}|w|^{-u}\),
\[
        \lim_{j\to\infty}j^{-1}\log Z_j(u)=\log2+\Psi(-u).        \tag{7}
\]
For \(u>d\) the sum over \(j\) converges. Every nonempty strong word of length at most \(n\) contributes at least \(n^{-u}\) to it. By (3), \(P(n)=O_u(n^{1+u})\).

## 4. A lower bound at the critical exponent itself

For an integer \(m>2\), stop both trees at the first length at least \(m\). This gives a finite cut \(\mathcal C_m\), since each step adds at least two letters. Every stopped length is at most \(2m\), and every stopped depth is positive. Let \(b\) be the greatest of those depths.

Write \(Z_j=Z_j(d)\). A strong nonempty word \(w\) has at least \(|w|/5\) letters 2, including the case of the initial pairs. Each such letter still has the literal expansion law after \(k\) further padded integrations. The convexity argument of (4) applies also here, with all added flanks omitted in the lower bound on the length. Thus
\[
 \begin{split}
 \sum_{v\text{ descendant of }w\text{ after }k\text{ steps}} |v|^{-d}
  &\le 5^d |w|^{-d} 2^k G_k(-d)\\
  &\le C_d |w|^{-d} Z_k,\qquad C_d=5^d 2^{13d}/2.               \tag{8}
 \end{split}
\]
For the second line use \(G_k(-d)\le 2^{13d}G_{k+13}(-d)\), since lengths at most double each step, and then (6). For any \(j\ge b\) every word in generation \(j\) descends from a unique cut member. With \(\ell(w)\) its generation,
\[
     Z_j\le C_d\sum_{w\in\mathcal C_m}|w|^{-d}Z_{j-\ell(w)}.
\]
If \(C_d\sum_{\mathcal C_m}|w|^{-d}=\theta<1\), this bounds \(Z_j\) by \(\theta\) times the largest of the previous \(b\) values. Every consecutive block of \(b\) terms then has maximum at most \(\theta\) times the preceding block maximum, starting after the first block. This contradicts (7), whose right side is zero at \(d\).

It follows that \(\#\mathcal C_m\ge m^d/C_d\). In (3) take \(m=\lfloor n/6\rfloor\) for large \(n\). Each stopped word contributes at least \(n/2\), giving the lower bound of (1). Reduce the positive constant for the finitely many small \(n\). Together with the upper estimates for every \(u>d\), this proves (1).

In particular the defining Dirichlet series on nonempty strong words converges precisely for positive real orders \(u>d\). At \(d\) take disjoint cuts \(m=3^i\), each supplying at least \(1/C_d\) in the series.

## 5. An interval for the exponent

Suppose a uniform smooth interval estimate with some finite \(C\) is available,
\[
              |\Delta(I)|\le |I|/Q+C,\qquad
                   \Delta=\#_2-\#_1.
\]
The estimate is needed also for the literal seed-2 outputs after sufficiently many integrations. For the searches in this folder this holds directly, by putting the seed at the start of the fixed smooth word and integrating it with the prescribed colors. Equivalently, use enough prior integrations to pass every derivative test. See [the interval search](smooth_bound.md) and [its fixed-cost version](fixed_cost.md). A bound just for prefixes of the fixed word cannot be used in this step.

Put \(r=1/(3Q)\), and let \(z_j=|\Delta_j|/(3L_j)\) for the seed-2 word. For \(j\ge1\), its length and absolute discrepancy are known before choosing its last color. The new length is \(qL_j(1\pm z_j)\) with fair signs. We have \(z_j\le 1/3\) and eventually \(z_j\le r+O((3/4)^j)\) uniformly. Thus for \(u>0\),
\[
 \Psi(-u)\le -u\log q+\log M_u(r),\qquad
 M_u(z)=\tfrac12((1-z)^{-u}+(1+z)^{-u}).                         \tag{9}
\]
Indeed the conditional mean of the reciprocal power multiplier after removing \(q^{-u}\) is \(M_u(z_j)\). This function increases with \(z\ge0\) on our range. Iterate using the deterministic bounds, for which the summable errors in the log have zero limiting average.

For \(0<u\le2\), the even binomial powers give the convenient rational estimate
\[
       \log M_u(r)\le M_u(r)-1\le
       \frac{u(u+1)}2 r^2+\frac{r^4(5-3r^2)}{(1-r^2)^2}
            =:B_u(r).                                            \tag{10}
\]
The coefficient at degree \(2j\), \(j\ge2\), is at most its value \(2j+1\) for \(u=2\). Consequently
\[
 \boxed{\qquad u\log q-\log2\ge B_u(r),\quad 0<u\le2
                   \quad\Longrightarrow\quad d_0\le d\le u.\qquad} \tag{11}
\]
The lower endpoint uses Jensen as in section 2. In particular a discrepancy of order \(1/Q\) costs only order \(1/Q^2\) in this estimate for \(d\). A growth estimate on the shortest tile alone would generally lose a first-order term.

## 6. What the exponent measures for a random tile

Use the **fair seed** experiment of [the length pressure note](length_pressure.md), now writing \(L_h^\circ\) to distinguish it from the fixed seed 2 used above. Put
\[
        \Phi(t)=\lim_h h^{-1}\log E (L_h^\circ/q^h)^t .
\]
Then
\[
  \boxed{\qquad \Phi(t)+t\log q=\max\{-\log2,\Psi(t)\}.\qquad}     \tag{12}
\]
In fact a singleton seed 1 stays a single letter until the first 2. The initial seed and subsequent freshly chosen singleton colors are fair. Partition by the first time with letter 2, treating a singleton throughout the \(h\) inputs separately. For all real \(t\),
\[
 E (L_h^\circ)^t=2^{-h}+\sum_{k=1}^h 2^{-(h-k+1)}G_k(t).           \tag{13}
\]
In the term \(2^{-h}\) the letter after the last integration is unrestricted. The two endpoint terms give the lower exponential rates. Bound every \(G_k(t)\) above by a constant times \(\exp(k(\Psi(t)+\epsilon))\) and let \(\epsilon\downarrow0\) to get the upper rate. This proves (12).

The function \(\Phi\) therefore has a corner at \(-d\). Its derivative jumps by at least \(\log(4/3)\) by (5), even if \(\Psi\) itself also has a corner there. The fixed seed 2 comparison is important. Direct substitution of the fair seed into (7) would leave the right side zero on an entire half-line.

There is also a lower deviation law. Write \(v_*=\Psi'_+(-d)>0\), using the right derivative, and let \(0\le s\le v_*\). Denote by \(P_h\) fair sampling and by \(Q_h\) the canonical physical sampling with density \(L_h^\circ/q^h\) relative to \(P_h\). Then
\[
 \begin{split}
 \lim_{h\to\infty}h^{-1}\log P_h\{L_h^\circ\le e^{sh}\}
       &=-\log2+d\,s,\\
 \lim_{h\to\infty}h^{-1}\log Q_h\{L_h^\circ\le e^{sh}\}
       &=-\log3+(1+d)s .
 \end{split}                                                      \tag{14}
\]
This concerns the **shortest exponential scales**. It does not give the entire deviation law near the typical length. For example, (5) allows every \(s\le\log(4/3)\). The slope bound improves to \(\log(q(1-r))\) by iterating the lower length estimate of section 5 once the length exceeds a fixed threshold. The [consecutive-row estimate](growth.md) can improve it further.

For the upper bounds apply Markov to \((L_h^\circ)^{-d}\) and (12), then use \(L_h^\circ\le e^{sh}\) in the change of measure. At \(s=0\) the length-one event has probabilities \(2^{-h}\) and \(3^{-h}\) for \(h\ge1\).

For \(s>0\) fix \(0<s'<s\). Take any differentiability point \(t>-d\) of \(\Psi\) and put \(v=\Psi'(t)\ge v_*\). Weight the seed-2 experiment at depth \(k\) by \(L_k^t/G_k(t)\). Under this tilted probability, \(k^{-1}\log L_k\to v\) in probability. For example the probability of exceeding \(v+\epsilon\) is at most
\[
        \frac{G_k(t+a)}{G_k(t)}e^{-ka(v+\epsilon)}
\]
with exponential decay for sufficiently small \(a>0\) by differentiability. The other tail uses \(t-a\). Undoing the tilt, the fair seed-2 probability of the band \(v\pm\epsilon\) has lower log rate at least \(\Psi(t)-tv-|t|\epsilon\) per step.

In (13) take the event that the first 2 occurs with \(k=\lfloor hs'/v\rfloor\) steps remaining, and restrict the resulting length to that band. For sufficiently small \(\epsilon\) the event implies the desired upper bound on length, and its normalized log length is at least \(s'-(s'/v)\epsilon-o(1)\). Thus after sending \(\epsilon\) to zero the fair lower rate is at least
\[
             -\log2+(s'/v)(\log2+\Psi(t))-ts'.
\]
For the physical lower rate add \(s'-\log q\). Choose differentiability points decreasing to \(-d\), possible by convexity. Use (7) at the root, the positive lower bound on \(v\), and let \(s'\uparrow s\). This proves both limits, including at \(v_*\).

## 7. Computation of the counts

[complexity.cpp](complexity.cpp) computes each generation as a length histogram. A phase vector \(p=(p_1,\ldots,p_j)\) specifies the entering colors for the literal descendants of a **central** word \(w\). The map from the actual successive choices for padded integration to these colors is triangular and bijective. Indeed the number of letters preceding the central part at each step is already known, so passing them changes the current color by a known flip.

Write \(g_w(p)\) for the outgoing phase vector, and \(\bar p\) for the bitwise complement. Let \(R_j(p)\) be the total number of sites added at the right in \(j\) padded integrations when the successive phases immediately after the central part are \(p\). With \(p'=(p_2,\ldots,p_j)\), the recurrence is
\[
 R_0=0,\qquad
 R_j(p)= L_{j-1}(p_1,p')+ R_{j-1}(g_{p_1}(p')) .
\]
The new right flank at the first step has digit \(p_1\), and its descendants precede all further right flanks. Both terms together are independent of the final color. At the left end the order reverses. Reading to the left from a run boundary starts with the opposite color at each level. The total padded length is therefore
\[
                   R_j(\bar p)+ L_j(w,p)+R_j(g_w(p)) .
\]
This explains the two table lookups and the literal central decoding in the program. When \(j>28\), the first \(j-28\) padded steps are constructed directly and their full words serve as \(w\) for the remaining 28. Starting from \(12\) suffices by reversal. Only one representative of the terminal flip is needed. Thus each retained choice has multiplicity four for \(j\ge1\).

The [generation table](data/strong_levels.csv) and [compressed histograms](data/strong_hist.csv.gz) include all \(4\,294\,967\,294\) nonempty strong bispecial words through generation 30. The mass at generation \(j\) is \(12\cdot 3^j-4\cdot 2^{j+1}\) by the two complementary orientations. The last minimum and maximum are \(1\,001\,870\) and \(1\,272\,567\). The elementary lower bound on the next length is \(\lfloor 4\cdot1\,001\,870/3\rfloor+2\). Hence the counts are exact through \(1\,335\,827\) without any large interval calculation. Applying \(8192|\Delta|\le L+25\,151\,710\) from the [height-28 search](smooth_bound.md) to the whole parent pushes the next minimum to at least \(1\,501\,211\).

[verify_complexity.py](verify_complexity.py) checks the histograms and the [sampled counts](data/complexity.csv). Independently it can grow all legal words by testing trimmed derivatives, count the four two-sided extensions and check (2). We ran that comparison through length 42 and literal padded trees through generation 12.

| Length \(n\) | Smooth words \(P(n)\) | Right-special words \(P(n+1)-P(n)\) |
|---:|---:|---:|
| 100 | 13,810 | 396 |
| 1,000 | 6,867,214 | 16,384 |
| 10,000 | 3,515,336,926 | 1,048,576 |
| 100,000 | 1,713,660,526,850 | 47,158,796 |
| 1,000,000 | 912,143,297,883,050 | 2,147,483,648 |
| 1,501,210 | 2,741,620,361,626,366 | 4,294,967,296 |

In [the rational exponent table](data/complexity_bounds.csv) the same height-28 inequality yields
\[
                 2.709511291351454\le1+d\le2.709511300808535 .
\]
For (11) the script bounds \(\log q,\log 2\) via the series for \(2\operatorname{atanh}((x-1)/(x+1))\), bounding the omitted terms by a geometric progression. Further improvements using more than one consecutive row are treated in [the potential method](bellman.md). The proof of existence in (1) requires no enumeration.

The [height-33 stack and mesh calculation](mesh.md), combined with the [height-35 interval estimate](fixed_cost.md), gives the sharper enclosure
\[
                 2.709511291351454\le 1+d\le 2.709511292145371 .
\]
This bound requires no condition on the prescribed sequence.

See [the dilation identity](dilation.md) for sharp lower constants that hold at every later length and [the short-length criterion](weak_tails.md) for another characterization of the count.

## Other alphabets

The [odd-alphabet theorem](odd_complexity.md) gives a different answer to the proposed power law when both digits are odd. Its persistent fluctuation calculation uses the parity of every run and does not apply to the mixed alphabet treated here.
