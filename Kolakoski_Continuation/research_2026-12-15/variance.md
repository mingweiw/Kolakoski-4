# Canonical variance from a finite number of observed bands

15 December 2026

This is a self-contained version and extension of the rate argument in [the earlier project paper](../background/689.md). It allows every site to choose its own height **within** each band and its own testing interval. It gives a useful estimate even when only a vanishing fraction of bands have good counts. The main technical point is a lower-tail estimate proved below by a second-moment recursion and a contraction of the *lower* deviation of a square root.

Let \(H\ge32\), \(n=\lfloor\log_2 H\rfloor\), \(R\ge1\), and \(I\) be any interval of length \(D_H=2\cdot3^H\) in any smooth hierarchy. For \(x\in I\) write
\[
 m_k(x)=\min_{\substack{x\in J\subset I\\ |J|\le D_k}}
 \frac{D_k}{|J|}\#\{y\in J:z_k(y)=z_k(x)\}.
\]
Let \(L\) be the expected number of bands \([2^i,2^{i+1})\), \(0\le i<n\), in which a uniform site \(x\) has **at least one** \(k\) with \(m_k(x)\le R\). More generally, allow any prescribed subset of heights in each band, and count just hits at allowed heights. Denote the total number of allowed heights by \(M\), so \(M<H\) with all choices available and \(M=n\) with one per band. Logs without a base are natural.

Take any function \(f\in[-1,1]\) of a digit and \(\ell\) trits, odd under flipping the digit. Write \(A_d\) for its average on the containing \(d\)-tile at a canonical mark and \(a_d=E_\rho A_d^2\), for \(d\ge\ell\). Under \(\rho\), a marked tile at height \(d\) is uniform over its \(D_d\) addresses. In particular, conditional on the unmarked oriented type, the offset is uniform. Thus for \(s\ge d\ge\ell\),
\[
 a_s\le a_d,\qquad E_\rho(A_s-A_d)^2=a_d-a_s . \tag{1}
\]
Indeed the mean over a large tile is the length-weighted mean over its smaller tiles. No ergodicity assumption is made.

## Finite estimate

There are absolute constants \(C_0,C_1\) such that if \(a_H\ge\tau\), \(0<\tau\le1\), then for every positive integer \(t\),
\[
 \boxed{\displaystyle
 L\le C_0+\log_2(1+\ell)+\log_2(1/\tau)+\log_2\log(4nR/\tau)
       +8t+2MR\frac{[C_1\log(2/\tau)]^t}{t!}.} \tag{2}
\]
For a test only on a prescribed height in each band the argument simplifies slightly. In particular a cap \(R_0\) and average credit \(c=\sum_z\min(n_z,R_0)/D_k\) at that height can be converted to the site test. For each \(D_k\)-block, the fraction with \(n_k(x)\le R\) is at least \(c-R_0/R\), by averaging \(\min(1,R_0/n_k(x))\). This holds at all the dyadic heights of the [covering argument](covering.md), losing at most the two extreme bands.

Here are two consequences of (2).

1. If \(L\ge\delta n\) and \(R\le H^A\) for fixed positive \(\delta,A\), some \(\xi>0\) depending only on these constants gives \(a_H\le H^{-\xi}\) for all \(\ell\le H^\xi\), uniformly over the tests, at every sufficiently large successful \(H\).
2. If \(M,R\le(\log H)^A\) and \(L/\log\log H\to\infty\), then for every fixed \(B>0\), eventually \(a_H\le(\log H)^{-B}\) for all \(\ell\le(\log H)^B\). The same statement along a subsequence uses just those successful heights.

For the first, take \(\tau=H^{-\xi}\) and \(t=\lfloor\delta n/32\rfloor\). Decreasing \(\xi\) makes the two variable logarithmic terms involving \(\ell,\tau\) cost less than \(\delta n/4\). Using \(t!\ge(t/e)^t\), the factorial term can be made \(o(1)\) by taking \(\xi\) still smaller, since \(t\) is a fixed positive multiple of \(\log H\) up to rounding. For the second use \(\tau=(\log H)^{-B}\), \(t=\lfloor L/32\rfloor\). Now \(t/\log\log H\to\infty\), which absorbs even the prefactor \(2MR\). Both choices contradict (2) if \(a_H\ge\tau\).

## A trit-window lower-tail estimate

Use dyadic \(m\ge\max(1,\ell)\). At ancestor \(j\), write \(x_j=\Phi^j x\) for the marked derivative and \(K_j\) for its digit. The row \(x_j\) for \(j\ge1\) has canonical law tilted by its digit divided by \(3/2\). Its digit is 1 or 2 with probabilities \(1/3,2/3\), determined by trit \(j\). The trits above it are independent uniform. Changing this digit at fixed higher trits complements the last expansion of a tile and negates its \(f\)-average. Thus \(A_d^2(x_j)\) uses only trits \(j+1,\ldots,j+d\). Products of two such signed averages on the same row also ignore the tilt.

Set
\[
 X_j=A_{8m-j}^2(x_j),\quad
 Z_m=\frac1m\sum_{m<j\le2m} X_j,\quad u_m=a_{6m}.
\]
We prove that for absolute constants \(\gamma,c_2>0\),
\[
 \sum_{m:\,u_m\ge\tau}\Pr_\rho\{Z_m<\gamma^2 u_m/4\}
       \le c_2\log(2/\tau). \tag{3}
\]
Here and below the sums in \(m\) use powers of two.

### First recursion

Fix \(b=2^{14}\), \(m'=m/b\), assuming \(m'\ge\max(1,\ell)\). Split \(m<j\le2m\) into \(b\) successive groups of length \(m'\), numbered \(v=0,\ldots,b-1\). In group \(v\) put \(d_v=m+(v-1)m'\) so that \(m'<j-d_v\le2m'\). Define
\[
 Y_j=A_{d_v+8m'-j}^2(x_j),\quad
 Y_v^*=\frac1{m'}\sum_{j\text{ in }v}Y_j,\qquad
 X_v^*=\frac1{m'}\sum_{j\text{ in }v}X_j .
\]
Each \(Y_v^*\) has law \(Z_{m'}\). The trit windows for two such variables are disjoint when their group indices differ by at least eight.

For \(j'\ge j\) the following one-sided comparison is useful:
\[
 E X_j X_{j'}\le E Y_j X_{j'}. \tag{4}
\]
Indeed on row \(j\) work with the untilted canonical law, as the products are independent of the digit on that row. The unmarked large tile of depth \(8m-j\) determines both \(X_j\) and \(X_{j'}\), the latter by undoing \(j'-j\) expansions. The conditional expectation of \(Y_j\) given that tile is at least \(X_j\) by the uniform offset and Jensen. This proves (4), including the diagonal.

Expand \(E Z_m^2\) using twice the upper triangular sum, an upper bound since the diagonal is nonnegative. When \(j'\) belongs to group \(w\ge v+8\), \(Y_j\) and \(X_{j'}\) in (4) use disjoint trits, giving a bound \(u_{m'}^2\) per term. For nearer pairs include the whole pairs of groups by nonnegativity. With \(F_m=\|Z_m\|_2\) this gives
\[
 F_m^2\le 2u_{m'}^2+
   \frac{2}{b^2}\sum_{v\le w<v+8} E[Y_v^* X_w^*]
 \le 2u_{m'}^2+\frac{16}{\sqrt b}F_{m'} F_m .
\]
Here \(0\le v,w<b\), and \(\sum_w\|X_w^*\|_2^2\le b^2 F_m^2\) since \(X_w^*\ge0\). Hence
\[
 F_m\le\sqrt2\,u_{m'}+\tfrac18 F_{m'}. \tag{5}
\]

For \(u_m\ge\tau\) let \(D(m)=\max(4,F_m/u_m)\). If \(D(m')>8\), then (5) gives \(D(m)\le(u_{m'}/u_m)D(m')/2\). Otherwise \(D(m)\le4(u_{m'}/u_m)\). On each chain with successive ratio \(b\), the initial value is at most \(\max(4,1/\tau)\) and the logarithms of the ratios \(u_{m'}/u_m\) telescope. It follows that the number of scales with \(D(m)>8\) is \(O(\log(2/\tau))\), summing over the 14 chains and allowing the final index on each.

### Second recursion

Take \(\gamma^2=1/(4b)\) and write
\[
 W_m=E(\gamma\sqrt{u_m}-\sqrt{Z_m})_+^2,\qquad
 \bar Y=b^{-1}\sum_v Y_v^* .
\]
Ignore the initial group of scales with no eligible \(m'\), the cases \(D(m')>8\), and the cases \(u_{m'}>2a_{8m}\). There are \(O(\log(2/\tau))\) such scales. More generally
\[
 \sum_{m:\,u_m\ge\tau}
       \frac{u_{m'}-a_{128m}}{u_{m'}}=O(\log(2/\tau)) \tag{6}
\]
when \(m'\) is eligible. Split into a bounded number of classes on which the ranges \([6m',128m]\) are disjoint. In each class \(1-y/x\le\log(x/y)\) telescopes until the first crossing below \(\tau\), allowing cost one at the crossing.

At a remaining scale, \(E Y_v^*\ge a_{8m'}\ge a_{8m}\ge u_{m'}/2\), and \(E(Y_v^*)^2\le64u_{m'}^2\). Cauchy–Schwarz therefore gives
\[
 \Pr\{Y_v^*\ge u_{m'}/4\}\ge1/1024 .
\]
If any one of these events occurs, \(\bar Y\ge\gamma^2 u_{m'}\). Otherwise bound \((\gamma\sqrt{u_{m'}}-\sqrt{\bar Y})_+^2\) by the average of the corresponding costs of \(Y_v^*\), by convexity. For each term \(v\) use the failures in a collection of mutually independent groups at distance at least eight from \(v\). There are at least \(\lfloor b/8\rfloor-2=2046\) such groups, by taking the class of \(v\) modulo eight and omitting \(v\) itself. They are jointly independent of \(Y_v^*\). Thus
\[
 E(\gamma\sqrt{u_{m'}}-\sqrt{\bar Y})_+^2
 \le (1-1/1024)^{2046} W_{m'}\le W_{m'}/6.
\]
By (1) and the reverse triangle inequality for the two vectors of tile means,
\(E|\sqrt{Z_m}-\sqrt{\bar Y}|^2\le u_{m'}-a_{8m}\).
Using \(u_m\le u_{m'}\) now gives
\[
 W_m/u_m\le 4(u_{m'}-a_{8m})/u_{m'}+\tfrac23 W_{m'}/u_{m'} .
\]
At omitted scales use \(W_m/u_m\le1\). Sum, apply (6), and absorb the last term. On \(Z_m<\gamma^2u_m/4\) the cost is at least \(\gamma^2u_m/4\). This proves (3).

## Independent events and the physical count

For \(m<j\le2m\) set
\[
 P_j=A_{8m-j}(x_j)/\sqrt m,\qquad
 Q_j=A_{128m-j}(x_j)/\sqrt m,\qquad
 Y'_j=P_j/K_j.
\]
Introduce the event
\[
 B_m=\{\|P\|^2<\gamma^2 u_m/4\}
       \ \cup\ \{\|P-Q\|^2>\gamma^2u_m/256\}.
\]
It uses just trits \(m+1,\ldots,128m\). By (1), the second squared norm has expectation at most \(u_m-a_{128m}\), giving
\(\sum_{m:\,u_m\ge\tau}\rho(B_m)\le C_1\log(2/\tau)\)
by (3) and the same telescoping as (6). Within each residue class of \(\log_2 m\) modulo eight the events are independent.

Off \(B_m\), \(\|P-Q\|\le\|P\|/8\). Consequently \(Q\ne0\) and
\[
 \langle Y', Q/\|Q\|\rangle\ge \|P\|/3\ge\gamma\sqrt{u_m}/6 .
\]
For any fixed unit vector \(v\), the \(Y'_j\) are martingale differences in decreasing trit order, with absolute value at most \(1/\sqrt m\). Indeed the two possible signs of \(P_j\) are opposite, and division by \(K_j\) balances their probabilities. Conditional Hoeffding gives
\[
 U_{8m}\{\langle Y',v\rangle\ge\gamma\sqrt{u_m}/6\}
        \le e^{-\gamma^2 m u_m/72}. \tag{7}
\]

Apply this to the band \(8m\le k<16m\). On the physical interval, \(Q\) is fixed throughout any one \(128m\)-tile. Marks less than \(D_{16m}\) from either end of their tile cost \(O(D_{16m}[(3/4)^{128m}+1/D_H])\) in fraction. Indeed a segment of \(s\) consecutive top sites has at least \(2+(4/3)^{128m}(s-2)\) descendants, by absence of triples. The number of complete tiles and the two end fragments is therefore bounded by \(4+D_H(3/4)^{128m}\). Use only bands with \(128m\le H\), so these costs sum to an absolute constant.

On remaining sites each witness interval fits inside one such tile. On the intersection of that tile with \(I\), (7) is a fixed event of the \(k\)-address because \(k\ge8m\). For a fixed address set of uniform mass \(p\), the fraction with a witnessing interval and address in that set is at most \(2Rp\). For each address separately choose witnessing intervals and take a minimal subfamily covering their union. Their overlap is at most two, giving the bound by adding their counts. Applying this inside each tile, then summing over the fewer than \(16m\) possible heights, bounds the fraction of hits outside \(B_m\) by the seam cost plus \(32mR e^{-\gamma^2 m u_m/72}\).

If \(a_H\ge\tau\), restrict to
\[
 128m\le H,\qquad m\ge\max(1,\ell,\ C\tau^{-1}\log(4nR/\tau)).
\]
For large absolute \(C\) the exponential errors sum to \(O(1)\). The count of discarded bands is at most
\(C'+\log_2(1+\ell)+\log_2(1/\tau)+\log_2\log(4nR/\tau)\).

Finally work in each of the eight residue classes. At most \(t\) hit bands at the site can also satisfy \(B_m\) while fewer than \(t\) earlier \(B\)'s in the class have occurred. The event of at least \(t\) earlier \(B\)'s is readable at **every** allowed \(k\) of the current band. It has canonical probability at most
\[
 \frac1{t!}\left(\sum_{m'}\Pr_\rho(B_{m'})\right)^t
   \le \frac{[C_1\log(2/\tau)]^t}{t!},
\]
where the sum uses just earlier retained bands of this class. This follows from independence by taking the expected number of \(t\)-subsets of occurring events. The interval covering bound at each allowed last height transfers this probability with factor \(2R\). Summing over all \(M\) such heights accounts for the last term in (2). This counts the freedom of choice even if a different horizon is useful at every site. Adding the already bounded errors proves (2).

## From odd tests to address laws

For completeness, a uniform bound \(a_s\le\tau\) at depth \(s\), for every odd test using at most \(l\) trits, gives
\[
 v_{h,l}=E_\rho\|p_{T_h,l}-U_l\|_{\rm TV}
 \le 4\cdot4^l\sqrt{\tau},\qquad h\ge s+l . \tag{8}
\]
For each centered address indicator, split into odd and even parts under digit flip. The odd part costs at most \(\sqrt{\tau}\) in expected absolute tile mean by (1). The even part ignores the digit. Sum it over the children of each marked parent letter and divide by \(q=3/2\). The resulting test uses one fewer trit, remains centered by the uniform three-position law, and has sup norm at most \(4/3\) times the former bound. Its expected absolute mean in the parent tile equals that of the even part in the original tile. Indeed the length weights cancel the averaging denominators and every parent type has two final colors with the same even contribution. The length normalization ratio is \(D_h/D_{h-1}=3=2q\). Iterate until only an odd test remains at depth zero. Each indicator costs at most \(\sqrt\tau\sum_{j=0}^l(4/3)^j\), so summing and dividing by two gives (8). In applications requiring the estimate at the same horizon as the measurements, one can use the variance at \(\lfloor H/2\rfloor\) in (2) by retaining \(128m\le H/2\) instead. This loses only a bounded number of bands and leaves both rate conclusions unchanged.

No data at bounded height establish the required lower bound on \(L\). All constants in this argument refer to the stated implications.
