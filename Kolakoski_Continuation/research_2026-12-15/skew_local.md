# Prediction at a single cut and the number of exceptional cells

17 December 2026 · Proposed proof for review, using an integer spectral certificate

At each of the first \(t\) positions in \(W=221121\ldots\), record the \(m\) parities of \(i,S(i),\ldots,S^{m-1}(i)\), where \(S(i)=\sum_{j<i}W_j\). There are \(M=2^m\) possible lists. Consider the following two gains in fitted log loss.

* Guess the digit at each position using only the list, starting from probability \(1/2\) for each digit.
* In the expanded prefix of length \(S(t)\), guess equality with the next digit using the digit and the shorter list of \(m-1\) parities, starting from probability \(1/3\) for equality.

Use separate empirical proportions in each class, and sum the improvement in nats. Add **one** to each total. The resulting two numbers are within absolute constant factors of one another, for **every single pair** \(m\ge1,t\ge1\). This includes \(2^m\gg t\). The claim requires no estimate at earlier heights or at other prefix lengths.

There is a second conclusion. Let \(c_i\) count the positions in each of the \(2M\) classes specified by digit and full list in the first experiment. If either adjusted gain is \(H\), the sum of the \(s\) largest numbers
\[
                        (\sqrt{c_i}-\sqrt{t/(2M)})^2
\]
is at most \(C s^\gamma H\), with \(\gamma=\log_2(7/5)=0.48542\ldots\). The improvement over the individual bound matters when only a small set of classes carries most physical sites after expansion.

These comparisons are unconditional. Their application to [one moving height](moving_prediction.md) requires an upper bound on the observed gain that remains open.

## 1. A graph estimate

Write \(g_1,g_2\) for the two permutations of phase lists on reading a digit. Use counting measure. Define
\[
   \mathcal E(v)=\sum_{a=1,2}\sum_k |v_k-v_{g_a k}|^2,\qquad
   r=\frac{2}{1-\gamma}.
\]
The [recursive graph inequality](phase_transfer.md) gives, for \(1\le j\le m\),
\[
                    \|v\|_2^2\le 2^{-j}\|v\|_1^2+C(7/5)^j\mathcal E(v).
\]
The factor from the choice of energy is absorbed by the constant. If the support size is \(1\le s\le M/2\), choose \(j=\lceil\log_2(2s)\rceil\). By Cauchy–Schwarz,
\[
                   \|v\|_2^2\le C s^\gamma\mathcal E(v).
\]
Consequently, for a median \(d\) of any real \(v\),
\[
                    \boxed{\|v-d\|_r^2\le C\mathcal E(v).}              \tag{1}
\]

Here are details to make the independence of \(m\) clear. Use first \(u=(v-d)_+\), with \(s_j=\#\{u>2^j\}\le M/2\), now allowing all integer \(j\). For \(u_j=\min(2^j,(u-2^j)_+)\),
\[
                 2^{2j}s_{j+1}\le C s_j^\gamma\mathcal E(u_j).
\]
For each edge the increments of the truncated functions have a common sign and sum to the original increment. Hence \(\sum_j\mathcal E(u_j)\le\mathcal E(u)\). Multiply the display by \(2^{(r-2)j}\) and sum. Since \(r-2=r\gamma\), we get
\[
     A=\sum_j2^{rj}s_j\le C A^\gamma\mathcal E(u),
                      \qquad A\asymp\|u\|_r^r .
\]
This proves (1) on the positive part. Apply the same argument to the negative part and combine. In particular the square of **any** difference of two values is bounded by \(C\mathcal E(v)\).

## 2. Counts before and after expansion

We prove a more general assertion with \(1\le p\le2\). Write \(\nu=p/2\). For the full lists \(k\) let \(x_k,y_k\) be counts of digit 2 and digit 1 respectively in the driver. Put \(z=x+y\). Use the permutation \(B\) which keeps the first color and advances the remaining list by that color. Thus \(g_2=g_1 B\). Permutations of vectors act by pushforward. Put \(z'=Bx+y\) and let \(u,w\) denote the lists at \(0,t\). The [phase flow](skew_balance.md) gives
\[
     g_1 z'=z-\mathbf e_u+\mathbf e_w,\qquad
             c^{\rm out}=x+y+Bx,\qquad A^{\rm out}=x.              \tag{2}
\]
The last two vectors count all output sites by digit and shorter list, and those with equality to the next digit. The first color in \(k\) is the output digit. These identities use complete runs including the last one.

Use the [Jensen distance](skew_relative.md#2-a-distance-between-two-count-vectors) \(d_p\) and write
\[
          a=d_p(x,y),\quad a'=d_p(Bx,y),\quad
          b=d_p(x,z'/2),\qquad D=1+a^2+{a'}^2.
\]
The squares \(a^2,b^2\) are comparable respectively to
\[
 I_m(t)=\sum_k\frac{(x_k-y_k)^2}{(x_k+y_k)^{2-p}},\qquad
 K_{m-1}(S(t))=\sum_i\frac{(3A^{\rm out}_i-c^{\rm out}_i)^2}
                                       {(c^{\rm out}_i)^{2-p}},      \tag{3}
\]
omitting empty entries. At \(p=1\) these are comparable to the gains in the introduction, by the fixed binary relative entropy comparison. Constants from here on may depend on \(p\).

We claim
\[
                           \mathcal E(z^\nu)\le C D.                \tag{4}
\]
Powers are coordinatewise. By the distance comparison, \(x^\nu,y^\nu,(Bx)^\nu\) are pairwise within \(C\sqrt D\) in Euclidean norm. Since the power of an average is between the two powers, the same holds on including \((z/2)^\nu,(z'/2)^\nu\). Thus \(z^\nu\) is within \(C\sqrt D\) of \(B z^\nu\), using \(x^\nu\) and \((Bx)^\nu\) as intermediates after rescaling. By (2), \(z^\nu\) is within \(\sqrt2\) of \(g_1(z')^\nu\), because changing an integer by one changes its power by at most one. This bounds the differences for \(g_1\) and \(g_1 B\), proving (4).

## 3. Removing the endpoint loss

As in the [distance proof](skew_relative.md), the exact cancellation in the Jensen sums gives
\[
 E=|{a'}^2-a^2|
        =2\left|\sum_i \phi_p(z_i/2)-\sum_i\phi_p(z'_i/2)\right|,
               \qquad |a-b|\le a'/\sqrt2 .                         \tag{5}
\]
Here \(\phi_1(s)=s\log s\) and \(\phi_p(s)=(s^p-s)/(p-1)\) otherwise. We show \(E=o(D)\) as \(D\to\infty\), uniformly in height and sample size.

If \(u=w\) the difference vanishes. Otherwise set \(l=z_u\ge1,\ j=z_w+1\ge1\). By (1) and (4),
\[
                        |l^\nu-j^\nu|\le 1+C\sqrt D .
\]
At \(p=1\), comparing the two increments in (5) gives \(E\le1+|\log(l/j)|=O(1+\log D)\), using \(\min(l,j)\ge1\). For \(p>1\), each increment of \(s^p\) up to an integer \(i\) differs from \(p i^{p-1}\) by at most \(p\). Thus
\[
 E\le C_p(1+|l^{p-1}-j^{p-1}|)
     \le C_p(1+|l^\nu-j^\nu|^{(p-1)/\nu})
     \le C_p(1+D^{1-1/p}).
\]
This proves the claim. For \(D\) large both \(a/\sqrt D,a'/\sqrt D\) are uniformly close to \(1/\sqrt2\). By (5), \(b/\sqrt D\) is bounded above and bounded away from zero. Bounded \(D\) is covered by adding one. We have proved
\[
       \boxed{\displaystyle D\asymp1+I_m(t)\asymp1+K_{m-1}(S(t)).}     \tag{6}
\]
The comparison persists at \(S(t)+1\), since admitting that one site changes \(d_p(A,(c-A)/2)\) by a bounded amount.

## 4. Concentration and a necessary cost

By (1), (4) and the comparisons in §2, the vector of the \(2M\) driver counts raised to the power \(\nu\) is within \(C\sqrt D\) in \(\ell^r\) of a constant vector. Use the median of \((z/2)^\nu\) in each half and \(\|\cdot\|_r\le\|\cdot\|_2\). The constant can be replaced by \((t/(2M))^\nu\) for at most a factor of two. Indeed under **uniform probability** this number is the norm of the powered vector in \(L^{1/\nu}\), with \(1/\nu\le r\). Use the reverse triangle inequality there and convert back to counting measure. We obtain
\[
      \left(\sum_i|c_i^\nu-(t/(2M))^\nu|^r\right)^{2/r}\le C D.     \tag{7}
\]
Hölder gives the asserted bound on any \(s\) coordinates since \(1-2/r=\gamma\).

At \(M\ge t\) this forces both adjusted scores in (6) to be at least \(c_p\,t^{1-\gamma}\). In fact on each of the \(s\le t\) occupied classes the powered error is at least \((1-2^{-\nu})c_i^\nu\). The sum of the squares there is at least \(c_p t^p/s^{p-1}\). Therefore
\[
                   D\ge c_p t^p/s^{p-1+\gamma}
                       \ge c_p t^{1-\gamma}.                     \tag{8}
\]
In particular, even the best possible cancellation cannot make the total fitted gain bounded on the binary scale. This argument does not assume that distinct positions eventually acquire different lists.

The graph input to the proof is checked by [integer arithmetic](verify_transfer.py). The [finite examples](verify_relative.py) illustrate the flow and endpoint identities. The [single-height application](moving_prediction.md) uses (6) and (7) with \(p=1\).
