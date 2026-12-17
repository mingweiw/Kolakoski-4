# The last exceptional prefix

15–16 December 2026

Write \(W=221121\ldots\), \(K=1W=122112\ldots\). For the word \(V\) let \(p_V(n)\) denote the fraction of twos in its first \(n\) digits. For \(\epsilon>0\), define
\[
  H_V(\epsilon)=\min\{m\ge1:\ |p_V(n)-1/2|\le\epsilon
                                      \ \text{for every } n\ge m\}.
\]
The endpoint inequality is inclusive. Lengths in this note start at **one**.

## An example with a shorter proof

For the classical sequence \(K\), the exact answer at \(\epsilon=1/10000\) is **214,108**. At length \(214107\) the signed excess of twos over ones is \(-43\), which fails the lower bound since \(43\cdot5000>214107\). The last failure on the high side is much earlier, at length \(139914\).

Here is a calculation that needs only the [height-28 interval search](smooth_bound.md) and a finite prefix scan. Set \(A_i=2\cdot3^i\), \(S(m)=\sum_{j<m}W_j\) with zero-based sites and \(D(m)=2S(m)-3m\). The discrepancy for \(K\) at length \(m+1\) is \(D(m)-1\). For all \(m\ge A_{24}\),
\[
 |D(m)|+1\le(m+25151710)/8192+1\le m/8191.
\]
The second inequality follows at \(A_{24}\) by multiplication and at larger \(m\) by the slopes. On \(A_{15}\le m\le A_{24}\) use the [measured extrema](data/prefix.csv) of \(D(m)/m\) in each band \([A_{i-1},A_i]\), allowing an extra \(1/A_{i-1}\) for the initial 1 of \(K\). This gives the same conclusion. Thus one may check the remaining \(A_{15}=28,697,814\) sites directly. This argument works for **every radius at least \(1/16382\)**.

~~~sh
python3 -B departures.py --elementary --literal --radius 1/10000
~~~

## A tighter band

The following table uses the height-33 whole-stack calculation for the smaller radii. The proof below requires its exhaustion over **all** entering phases. The signed records on the initial segment alone do not certify these cutoffs.

| Radius \(\epsilon\) | \(H_W(\epsilon)\) | \(H_K(\epsilon)\) |
|---:|---:|---:|
| \(1/1000\) | 3,705 | 4,118 |
| \(1/10000\) | 214,098 | 214,108 |
| \(1/16382\) | 350,608 | 350,714 |
| \(1/20000\) | 524,030 | 524,094 |
| \(1/32000\) | 2,367,681 | 2,367,649 |
| \(1/40000\) | 2,434,411 | 2,434,385 |
| \(1/50000\) | 22,421,144 | 22,421,166 |
| \(1/60000\) | 23,940,986 | 24,113,561 |
| \(1/64058\) | 24,247,171 | 24,287,984 |

For the last line the low-side witnesses are \(-758\) at length \(24247170\) for \(W\) and \(-759\) at \(24287983\) for \(K\). Both high-side witnesses have excess \(82\), at \(2625198\) and \(2624928\), respectively. In [the table of last violations](data/last_exceptions.csv), zero means there is no failure on that side. The column \(q\) denotes the reciprocal **discrepancy** tolerance, so the corresponding frequency radius is \(1/(2q)\).

## A finite induction on all later lengths

Take \(X=1/32029\). We prove
\[
                |D(m)|+1\le X m\qquad (m\ge A_{15}).                 \tag{1}
\]
Use \(f(m)=\max\{t:S(t)\le m\}\). Both \(D\) and \(f\) have increments of magnitude at most one, and \(f(S(t))=t\). Define
\[
 G(m)=|D(m)-D(f(m))|+|D(f(m))-D(f^2(m))|+|D(f^2(m))|.
\]
The stronger inductive assertion is
\[
                   G(m)+1\le Xm\qquad(m\ge A_{19}).                  \tag{2}
\]
In particular \(G(m)\ge |D(m)|\).

**Base.** Check (1) through \(A_{33}\) from the two signed ratio extrema per band as before. For \(20\le i\le33\) use \(B_i=\max_{0\le n\le A_i}|D(n)|\). All three arguments of \(D\) lie in this range for \(m\le A_i\). The [integer checks](data/tail_base.csv) give \(5B_i+1\le X A_{i-1}\), proving (2) on the base. For instance \(5B_{20}+1=50841\), whereas \(\lfloor X A_{19}\rfloor=72575\).

**Choose a cut.** Let \(m>A_{33}\), assuming (2) for all smaller lengths in its domain. Set \(h=33,\ p=h+1,\ t=f^p(m)\) and \(n_i=S^i(t),\ d_i=D(n_i)\). The base inequality implies
\[
 S^p(A_{19})\le ((3+X)/2)^p A_{19}< A_{33}.
\]
Indeed each intermediate argument is already in the base range by induction. Thus \(t\ge A_{19}\), and \(n_0<n_1<\cdots<n_p\le m<S^p(t+1)\). For strict increase use the first digit 2 of \(W\).

The gap \(S^p(t+1)-S^p(t)\) is a single height-\(p\) tile of \(W\). It contains at most \(2^{p-30}\) height-30 tiles, each of length at most [393053](data/tile_bounds.csv), so \(m-n_p<L=6288848\). By the 1-Lipschitz bound for \(f\), each pair \(f^j(m),n_{p-j}\) for \(j=0,1,2\) is separated by less than \(L\). Apply the [height-28 bound](data/slope_summary.csv) to the intervening **intervals**. Each discrepancy error is at most \(E=(L+25151710)/8192\), hence
\[
                              G(m)\le G(n_p)+5E.                       \tag{3}
\]

**Pay for the aligned part.** Write \(Q=32000,\ T=1939030,\ b=T/Q\), and \(M\) for the greatest positive charge in the [fixed-cost whole-stack search](fixed_cost.md). Its direct deletion inequality is
\[
 \left|\sum_{i=0}^h \Delta_i(v)\right|\le b|v|+M/Q
\]
for every smooth driver segment \(v\) with any entering colors, with \(\Delta_i\) the discrepancy after \(i\) integrations. Take \(v=W[t:S(t)]\). Its integrations are consecutive intervals \([n_i,n_{i+1})\), with discrepancies \(d_{i+1}-d_i\).

Choose the penultimate color to make \(\Delta_{h-1}\) have the same sign as the sum of the first \(h-1\) terms. This complements the penultimate row if necessary. Complementing changes the alternating sum of its digits from \(z\) to \(3e-z\), with \(e=0\) or 1 according to length parity. Thus the absolute last discrepancy falls by at most three. Choose the last color to align it with the rest. All these choices were tested. Telescoping the earlier terms gives
\[
   |d_p-d_{p-1}|+|d_{p-1}-d_{p-2}|+|d_{p-2}-d_0|
                         \le b(n_1-t)+M/Q+3.
\]
Since \(f^j(n_p)=n_{p-j}\), we have
\[
                G(n_p)\le b(n_1-t)+|d_0|+M/Q+3.                       \tag{4}
\]

**Recover the loss in the first two steps.** Put \(a=(3-X)/2,\ d=d_0/t\). For \(i<p\) the induction hypothesis gives \(n_{i+1}\ge a n_i\). More precisely
\[
   2d_0-d_1\le |d_1-d_0|+|d_0|\le G(n_1),\qquad
   2d_0-d_2\le G(n_2).
\]
Both right sides are at most \(X n_i\) at the corresponding indices. Therefore \(n_2\ge a n_1+(d_0)_+\) and \(n_3\ge a n_2+(d_0)_+\), where \(z_+=\max(z,0)\). Propagation and \(2n_1=(3+d)t\) give
\[
 \frac{b(n_1-t)+|d_0|}{n_p}
 \le \frac{b(1+d)+2|d|}{(3+d)a^h+2(a+1)a^{h-2}d_+}
 \le c=\frac{b}{3a^h}.
\]
The middle expression is fractional linear on each side of zero. Of \(-X,0,X\) the middle point gives the largest value, by rational comparison.

**Close the induction.** Combining (3) and (4), using \(n_p\le m\), gives
\[
                G(m)+1\le c m+ M/Q+3+5E+1 .
\]
The [final rational check](data/tail_proof.csv) compares the ceiling of this additive error with the floor of \((X-c)A_{33}\), which is \(4,571,659\). The error is strictly smaller. This proves (2), hence also (1). In contrast with a limsup estimate the argument includes a finite starting point for the band.

## Exact queries

[departures.cpp](departures.cpp) scans backwards from \(A_{15}\) for \(W\) and \(A_{15}+1\) for \(K\). It keeps a new record of \(|D|/n\) for either sign only if the signed magnitude exceeds both \(X\) and all later values of that sign. A tie retains its greatest length. Thus for any \(\epsilon\ge X/2\) the last failure on a given side is the first record there strictly exceeding \(2\epsilon\). If the list contains no such record, that side never fails. This argument also covers radii exactly equal to record values.

[departures.py](departures.py) uses exact fractions. The literal option rebuilds the word without tile dictionaries and checks the full list of [9,023 records](data/prefix_records.csv). The large phase searches and large prefix extrema have their own reproduction commands. The short script checks their numerical consequences.

~~~sh
python3 -B departures.py --literal
python3 -B departures.py --radius 1/50000
python3 -B departures.py --radius 0.0001
~~~

These are fixed positive radii. Proving the existence of \(H_K(\epsilon)\) for **every** positive \(\epsilon\) would be the ordinary half-density conjecture.
