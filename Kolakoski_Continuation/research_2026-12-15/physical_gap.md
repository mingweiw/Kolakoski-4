# A phase Poincaré inequality with physical lengths

17 December 2026 · Proposed proof for review, using the integer phase certificate

In a list of entering colors, the first color acts first. A uniform list gives the natural phase graph measure. A uniform physical site instead weights a list by its expansion length. We show that the proved Poincaré bound on the graph holds with **the same exponential factor** after this change of measure on the left side. On the right side the edge costs still use the ordinary uniform graph.

This gives a direct way to convert a [prediction estimate at one cut](skew_local.md) into an address estimate at an expanded prefix. It also improves the exponential base in the [three-step loss test](phase_rate.md).

## 1. A weighted bound

Let \(P\) denote uniform probability on lists of \(h\) colors. Write \(g_1,g_2\) for the two phase permutations, and
\[
       E_h(v)=\tfrac14\sum_{a=1}^2 E_P(v-v\circ g_a)^2,\quad
       R=7/5,\quad q=3/2 .
\]
Write \(L_h(a,\phi)\) for the length obtained from digit \(a\) and colors \(\phi\). If \(\tau\) is any permutation of the lists preserving all prefix partitions in both directions, use either weight
\[
                  W(\phi)=L_h(a,\tau\phi)/q^h,\qquad a=1,2 .
\]
In particular \(\tau\) can be any product of the phase permutations and their inverses.

**Theorem.** For every real \(v\),
\[
         \boxed{\displaystyle E_P W(v-E_Pv)^2
                          \ \le\ 240000\,R^h E_h(v).}             \tag{1}
\]
The same is true for the constant weight 1. The centering is by the uniform mean. Centering by the weighted mean can only decrease the left side.

More generally, suppose a nonnegative weight \(w\) has conditional mean at most \(B_j\) on every fixed **suffix** of length \(j\). Then
\[
   \|v-E_Pv\|_{L^2(wP)}
        \le \sqrt{104 R^h E_h(v)}
                         \sum_{j=1}^h\sqrt{B_j/R^j}.               \tag{2}
\]
Thus any common envelope with a finite sum suffices, even without a height-independent pointwise bound.

## 2. Dropping colors from the correct end

Use the maps \(T_i\) from the [recursive energy comparison](phase_transfer.md). At level \(i\), write \(P_0\) for projection onto functions of just the last \(i-1\) colors, and \(J_i\) for pulling functions of those colors back to the whole list. The operator \(J_i T_i\) first applies \(P_0\), then \((I+2C_{i-1})/3\) on the suffix, where \(C\) is symmetric graph averaging. Its spectrum lies in \([-1/3,1]\), including zero on the orthogonal complement. Hence
\[
 \begin{aligned}
   \|u-J_i T_i u\|_2^2
      &\le2(\|u\|_2^2-\|T_i u\|_2^2)\\
      &\le (62/3)\, E_i(u).
 \end{aligned}                                                     \tag{3}
\]
The first inequality uses \((1-x)^2\le2(1-x^2)\) on that interval. The second is (5) of the recursive comparison. All norms in (3) use uniform probability at the indicated level.

Start with \(v_h=v\), set \(v_{i-1}=T_i v_i\) down to \(v_0=E_Pv\), and lift each function to the full list by keeping its suffix. The [integer certificate](verify_transfer.py) gives the simultaneous estimates
\[
                     E_j(v_j)\le 5.006 R^{h-j} E_h(v).
\]
In \(v-v_0\) the term \(v_j-J_j v_{j-1}\) uses only the last \(j\) colors. Its squared norm under \(wP\) is therefore at most \(B_j\) times the unweighted squared norm. Sum the norms, using (3) and \((62/3)5.006<104\), to prove (2).

Now fix the suffix of \(j\) colors. Even after applying \(\tau\), the initial \(h-j\) colors are still uniform. The expected length at that stage is \(a q^{h-j-1}\) for \(h-j\ge1\), by averaging the choices of complement. At zero steps the length is one. The remaining steps each increase length by at most a factor of two. Hence one can use
\[
                        B_j=(4/3)(4/3)^j .
\]
As \(\sqrt{20/21}<41/42\), the sum in (2) is at most \(\sqrt{4/3}\,41\). This proves (1). The constant has been rounded up. Only the strict inequality \(4/3<R\) is needed here.

## 3. A prediction estimate in physical units

In the first \(t\) digits of \(W=221121\ldots\), take the joint count of digit and \(h\) parities beginning at \(i,S(i),\ldots\) with \(S\) the prefix-sum map. Write \(f\) for its empirical density relative to the fair key law \(P_*\) on \(2^{h+1}\) keys. Put \(dQ=(L_h/q^h)\,dP_*\). If \(I_h(t)\) is the sum of squared differences of the two digit counts in each phase divided by their combined count, then
\[
           \boxed{\displaystyle
              E_Q(\sqrt f-1)^2
                    \le C R^h\,\frac{1+I_h(t)}t .}                \tag{4}
\]
One may use instead the fitted log loss saved by predicting equality at the output cut \(S(t)\) at list length \(h-1\), for \(h\ge1\).

To prove (4), write \(M=2^h\), \(x,y\) for the two vectors of digit counts, \(z=x+y\), \(v=\sqrt{M z/t}\). The [single-cut estimates](skew_local.md), in particular (4) and (6) there at \(p=1\), give
\[
     E_h(v)\le C(1+I_h(t))/t,\qquad
     E_{P_*}(\sqrt f-v)^2\le C I_h(t)/t .
\]
For the second inequality use that the square root of the mean lies between the two roots. Both weights are bounded pointwise by \((4/3)^h\), so changing to \(Q\) in the second estimate costs at most \(R^h\). By (1), the first estimate controls the remaining difference to \(E_Pv\) under both \(Q\) and \(P_*\). Finally \(\|v\|_{L^2(P)}=1\), so \(|E_Pv-1|\le\|v-E_Pv\|_{L^2(P)}\). This proves (4), also immediate at zero.

There is no separate tail term for the longest keys. In fact the physical expansion length satisfies
\[
       \left|\sqrt{S^h(t)/(q^h t)}-1\right|
                       \le\|\sqrt f-1\|_{L^2(Q)}
\]
by the reverse triangle inequality. At the actual endpoint \(S^h(t)\), the empirical full-address density relative to uniform equals \(f/E_Q f\), with offsets uniform within each key. Its total variation distance is at most \(2\|\sqrt f-1\|_{L^2(Q)}\), by normalization and Cauchy–Schwarz.

## 4. An application to three integrations

Use \(A_h\) for the physical mean square of the tile digit bias, \(c_h=\min_\phi L_h(2,\phi)/q^h\), \(M_h=\max_\phi L_h(2,\phi)/q^h\). For any tile function \(f\) odd in its terminal color let \(D\) denote the decrease of its physical squared norm upon averaging in a containing tile three levels up. Write \(U,V\) for its values at seeds 1, 2. By the [three disjoint pairs](phase_rate.md#1-a-finite-inequality-on-the-whole-odd-space),
\[
     E_h(V)\le 81D/c_h,\qquad
     z=E_P[(L_h(1,\cdot)/q^h)(U-V\circ g_1)^2]\le108 M_h D/c_h .
\]
Here \(V\) has zero uniform mean. Apply (1) at seed 2 with \(\tau\) the identity, and at seed 1 with \(\tau=g_1^{-1}\) after the change of variable \(\phi\mapsto g_1\phi\). Thus
\[
   \|f\|_{\rm phys}^2
    \le z+\tfrac32\,240000\,R^h E_h(V)
    \le 30000000\,R^h D/c_h .
\]
Use \(M_h\le(4/3)^h\). In particular for \(f\) the digit bias, \(D=A_h-A_{h+3}\). The [growth bound](growth.md) at height 33 yields
\[
  A_h-A_{h+3}\ \ge\
    \frac{0.492049}{30000000}
     \left(\frac57\frac{1499984389662743}{1500000000000000}\right)^h A_h .
\]
Thus one may use \(0.71427828\) in place of \(0.71427\) throughout the [loss test](phase_rate.md). The argument gives a slightly larger exponential base because the largest length has disappeared from the main term. The observed finite losses do not establish its asymptotic hypothesis.

The [finite checks](verify_physical_gap.py) use exact arithmetic on suffixes, projections and sums of squares. The proof for arbitrary heights uses the earlier matrix certificate.
