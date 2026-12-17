# From forward matches to the entire address distribution

15 December 2026

A forward substring comparison can control collisions for **all** addresses in a shorter range of depths. This includes sites lying inside very short tiles, repeated single-child steps and offsets close to a tile end. We give a quantitative projection theorem, a new proof of the quadratic digit test and a [word-frequency application](physical_windows.md).

## 1. One list of matches, many distributions

In a length-\(m\) interval with \(m=2\cdot3^N\) use the [forward score](raw_matches.md)
\[
  B=\frac1{m^2}\sum_{x\ne y}\sqrt{|w(x,y)|\,6^{\min(H(w(x,y)),N)}}.
\]
Here \(w\) is the common prefix of the two suffixes truncated at \(\lfloor(3/2)^N\rfloor\), and \(H\) counts trimmed derivatives to length at most one. We use ordered pairs. The interval can be in \(W=221121\ldots\) or any smooth row with its hierarchy. Write \(q=3/2,\ D_k=2\cdot3^k\).

A \(k\)-address specifies the digit and the first \(k\) trits, a singleton or the first or second site of a double at each ascent. Equivalently it specifies an oriented \(k\)-tile and an offset. Let \(Q_k\) give weight \(1/D_k\) to each address. When passing from depth \(k\) to \(h>k\) the extra trits are independent uniform under this law. Let \(r_k\) be the empirical density of the address relative to \(Q_k\) at a uniform site of the interval. Thus \(r_k=D_k\) times count divided by \(m\). Put
\[
     M_k(z)=L_k(z)/q^k,\qquad Y_k=E_{Q_k}\,r_k^2\sqrt{M_k},
\]
where \(L_k(z)\) is the full length of the containing tile. In this note \(Q_k\) is on physical addresses. On forgetting the offset and the last orientation its image is the tilted measure on fair keys used in [the digit test](observed_moments.md).

**Projection theorem.** Put \(b=\lfloor N/2\rfloor,\ a=\lfloor b/16\rfloor\). With an absolute constant \(C\),
\[
 \boxed{\qquad
     \sum_{k=1}^a Y_k\le C(B+1),\qquad
     \|r_k\|_{L^{4/3}(Q_k)}^2\le C(B+1)/N
                   \quad(1\le k\le a/2).
       \qquad}                                                    \tag{1}
\]
The constants in this proof are large. The point is the uniformity in the interval, the depth and the repeated pattern. In particular, a linear upper bound on forward scores would give a bounded moment for the actual addresses at a positive fraction of the tested depths. An observation on the right and another on the left are unnecessary.

## 2. A sufficient event using just the trits above a fixed depth

Keep first the complete \(b\)-tiles in the interval. We use densities relative to the **original** denominator \(m\) throughout. For a fixed \(k\le a\), restrict attention to the first \(\lceil L_k/2\rceil\) offsets of each \(k\)-tile. Call the corresponding address set \(F_k\). For the retained sites the density is constant over all offsets of a given oriented type. Hence the integral of its square times \(\sqrt{M_k}\) on \(F_k\) controls at least half the total integral.

Set \(s=128\). Starting just above depth \(k\), take successive disjoint blocks of \(s\) trits, stopping before a block would exceed \(b\). A block succeeds if at least seven of its trits are **first sites of doubles**. If the block ending at \(h\) succeeds, then the arm from the mark to the right end of its \(h\)-tile touches at least eight different \((h-s)\)-tiles. Indeed each of the seven ascents adds at least one disjoint sibling on the right, in addition to the tile at the mark. By the [seven-tile endpoint bound](word_entropy.md) the height of the arm is greater than \(h-s\). For a mark in \(F_k\) the length of the arm is at least \(L_k/2\).

If two retained sites in \(F_k\) have equal \(h\)-addresses and this block succeeds, their forward strings agree through the entire arm. The cap permits this since \(2^h\le q^N\), and height cannot decrease on extension. Thus their score, allowing also the diagonal for now, is at least
\[
                       \sqrt{(L_k/2)6^{h-s}}.                      \tag{2}
\]
This argument uses only the first half of the **shorter-depth** tile. The mark can be very near the right end of the larger tile as a fraction of its length.

## 3. Project first success back to depth \(k\)

Let \(r_h^*\) denote the density for sites of the complete \(b\)-tiles. For \(u\ge1\) set \(h=k+us\) and let \(E_{k,u}\) denote first success in block \(u\), with zero contribution if \(h>b\). Write \(z_k\) for projection of an address to depth \(k\). The density contributed at depth \(k\) is
\[
      v_{k,u}=E_{Q_h}[r_h^*\mathbf1_{E_{k,u}}\mid z_k].
\]
Conditional on \(z_k\), the \(Q_h\)-probability of this event is at most \(p^{u-1}\), where
\[
               p=3^{-s}\sum_{j=0}^6\binom{s}{j}2^{s-j}.
\]
Cauchy–Schwarz and projection give
\[
 E_{Q_k}\mathbf1_{F_k}\sqrt{M_k}\,v_{k,u}^2
    \le p^{u-1} E_{Q_h}
               \mathbf1_{F_k}\mathbf1_{E_{k,u}}\sqrt{M_k}(r_h^*)^2. \tag{3}
\]
The last expectation is the sum over ordered pairs of retained sites with equal \(h\)-address and the indicated properties, each charged
\[
            \frac{D_h\sqrt{M_k}}{m^2}
              =\frac{2q^{us/2}}{m^2}\sqrt{6^h L_k}.
\]

Fix \(u\) and sum over \(k\). For a given pair the charges increase by at least \(\sqrt6\) between consecutive charges because \(h=k+us\) and the enclosing lengths at the first mark are nondecreasing. Therefore the sum costs at most \(1/(1-1/\sqrt6)\) times the last charge. Use (2) there. A diagonal score costs at most \(3^N=m/2\) before division by \(m^2\), so all diagonal scores add at most \(1/2\). We obtain
\[
  \sum_{k=1}^a E_{Q_k}\mathbf1_{F_k}\sqrt{M_k}\,v_{k,u}^2
        \le \frac{2\sqrt2\,6^{s/2}}{1-1/\sqrt6}
                       p^{u-1}q^{us/2}(B+1/2).                    \tag{4}
\]
Now \(p q^{s/2}<0.001\), verified simply by squaring. Apply the triangle inequality in the sum of the weighted \(L^2\) spaces, summing the square roots of (4) over \(u\). This bounds the squared norm of the density for all successful sites by \(C(B+1)\).

## 4. Missing blocks and endpoints

Suppose no full block succeeds. In descending from a given complete \(b\)-tile to the \(k\)-tile, prescribe the only child or the right child by default. At most \(6b/s+s\) steps choose the other child, including the unfinished block. These depths specify the path uniquely. Hence the number of such \(k\)-tiles per root is at most
\[
               32^s \big(32^{6/s}(33/32)\big)^b,
\]
by summing the binomial coefficients with weights \(32^{-j}\). The number of roots is at most \(m(3/4)^b+3\), by the length bound for the consecutive top letters, and each \(k\)-tile has at most \(2^k\) sites. The mass of this exceptional collection at depth \(k\) is therefore at most
\[
     2^k 32^s \big(32^{6/s}(33/32)\big)^b
                        \big((3/4)^b+3/m\big).
\]
For any subcollection of mass \(\delta\) the weighted \(L^2\) norm of its address density is at most \(\delta D_k^{1/2}(4/3)^{k/4}\). This follows by putting all mass in one cell and bounding \(\sqrt{M_k}\) by its maximum possible value. For \(k\le b/16\) the last norm bound for the exceptional sites decays exponentially with \(b\), since
\[
       \tfrac34\,32^{6/s}\tfrac{33}{32}
            \big(2\sqrt3(4/3)^{1/4}\big)^{1/16}<0.99 .
\]
The inequality can be checked by raising to power 128. The originally discarded ends have total mass at most \(2^{b+1}/m\), giving an exponentially small norm by the same calculation. Summing squares over \(k\), and using the factor two for removing \(F_k\) on the complete tiles, proves the first part of (1).

Finally \(E_{Q_k}M_k^{-1}=1\), by counting all offsets in every tile. Hölder gives
\[
                 \|r_k\|_{4/3}^2\le Y_k .
\]
These unweighted norms are nondecreasing in \(k\) by projection and conditional Jensen. Average the bound over the last half of the depth range to prove the second part of (1).

## 5. Summability over growing intervals

For each \(N\) let the tested interval be \(I_N\). The choices may be unrelated. Use \(B_N^+\) for its forward score, and set
\[
     \xi_N=\max_{J\subseteq I_N}
                 |\#_2(J)-\#_1(J)|/D_N
\]
where \(J\) ranges over subintervals. Then
\[
 \boxed{\qquad
      \sum_N\frac{N\,\xi_N^2}{B_N^++1}<\infty,\qquad
      \xi_N=o\left(\frac{\sqrt{B_N^++1}}{N}\right).
       \qquad}                                                    \tag{5}
\]
Indeed, let \(U_k\) be the absolute mean sign of the enclosing tile. On fair keys put \(K_k=E_P\sqrt{M_k}\,U_k^2\). The [square-root potential](observed_moments.md) gives \(\sum K_k<\infty\). For every \(k\le a\), discard the two partial tiles of \(J\) and sum the absolute contributions on complete ones. This gives
\[
   \xi_N\le 2^{a+1}/D_N+E_{Q_k} r_k U_k
        \le 2^{a+1}/D_N+\sqrt{Y_k K_k}.
\]
Here \(E_{Q_k}U_k^2/\sqrt{M_k}=K_k\). Average over \(a/2\le k\le a\), using (1) and Cauchy–Schwarz. After squaring, the last term is bounded by
\[
               C (B_N^++1)N^{-2}\sum_{a/2\le k\le a} K_k .
\]
That sum tends to zero. For the series in (5) interchange the nonnegative sums. Each \(k\) is used only at \(N\) comparable to \(k\), with bounded total weight \(\sum 1/N\).

Thus \(B_N^+=O(N^2)\) suffices for ordinary half-density in the classical prefix experiment. A linear bound gives square summability and discrepancy \(o(n/\sqrt{\log n})\). More generally, even growth a little below quadratic gives [logarithmic word frequencies](physical_windows.md).

There is also a direct lower bound. Cauchy–Schwarz gives
\[
       1\le Y_k E_{Q_k}M_k^{-1/2}=Y_k E_P\sqrt{M_k}.
\]
Since the fair expectation decreases, (1) implies
\[
          B_N^++1\ \ge\ cN/\big(E_P\sqrt{M_{\lfloor a/2\rfloor}}\big)
\]
for all large \(N\). In particular \(B_N^+\) grows at least linearly. This proof of the order bound uses no counting theorem for the smooth language. The sharper depth in [the earlier bound](raw_matches.md) uses the canonical mass spectrum.

## 6. Finite checks

[verify_projection.py](verify_projection.py) checks both numerical constants by rational integer powers. It constructs the address of **every offset of every oriented tile** through height 11 in its extended mode. Only short blocks are available there. In 16,370 cases the top part of the trit list contains seven first sites of doubles. The checker verifies the asserted height bound by differentiating the forward arm as a raw word, using the shortest such top block. It also checks the number of successful extensions of each shorter address, conditional Cauchy–Schwarz for the actual complete-tile counts and the finite change of sampling in (9) of [the word proof](physical_windows.md). The test of the 128-trit constants uses the binomial formula, without enumerating trit strings of that length.
