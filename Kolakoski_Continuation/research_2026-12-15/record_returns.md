# Exact minima for the shift relative to the endpoint or block length

15–16 December 2026

Use \(W=221121\ldots\), \(S(x)=\sum_{i<x}W_i\), and consider all repetitions
\[
        W[a:y]=W[a+z:y+z],\qquad 0\le a<y,\quad y\ge S^d(a),\quad z>0. \tag{1}
\]
For a positive integer \(d\) define two functions on positive thresholds,
\[
  F_d(Y)=\inf_{\substack{(1)\\y\ge Y}}\frac{z}{y},\qquad
  G_d(N)=\inf_{\substack{(1)\\y-a\ge N}}\frac{z}{y-a}.
\]
An empty infimum is \(+\infty\). The [endpoint table](data/return_records.csv) and [length table](data/return_by_length.csv) give rigorous lower bounds, for \(d=1,2,3,4\). The column **exact** indicates when an exhibited pair attains the stated bound across the entire infinite range. A zero in the **through** column means no upper threshold. Rows for \(d=4\) are lower bounds for every \(d\ge4\), since (1) then becomes more restrictive. An attaining example need not carry over to larger \(d\).

Some consequences for \(d=1\) are
\[
 \begin{aligned}
 F_1(1)&=1/3, & F_1(10)&=27/71, & F_1(72)&=123/98,\\
 G_1(1)&=3/5, & G_1(6)&=9/8, & G_1(25)&=3.
 \end{aligned}
\]
For example the return of \(W[47:71]\) at shift 27 attains both \(F_1(10)\) and \(G_1(6)\). Thus no instance of (1) with length at least six can overlap or even touch its later copy. The length threshold cannot be reduced, since \(W[4:9]\) recurs at shift 3. The condition involving \(S^d(a)\) is essential throughout. These are not prohibitions of squares far from the origin.

## The maximal representative

Write \(P(x)=\max(0,S(x)-1)\), \(R(x)=S(x)+1\). By [the terminal reduction](return_rigidity.md), the trimmed derivative of a block in (1) stops at a member of the finite list \([t,t+l)\) with \(l\in\{0,1\}\) given there. The list for \(d=1\) has only 19 entries, including the singleton at 0.

Fix such a pair \(t,l\). At height \(h\) put
\[
          A_h=P^h(t),\qquad T_h=R^h(t+l).
\]
Skip heights with \(A_h=T_h\) or \(S^d(A_h)>T_h\). Neither can arise from (1). Once the eligibility inequalities hold, they persist. Among \(p>t\) matching the first \(h\) parities at \(t\), with matching digit if \(l=1\), let \(p_h\) be the least, whenever there is one. Define
\[
                        z_h=S^h(p_h)-S^h(t).
\]
By the [return formula](nearby.md), every repetition from this terminal case has \(z\ge z_h,\ a\ge A_h,\ y\le T_h\). Moreover the entire interval \([A_h,T_h)\) repeats at shift \(z_h\), by choosing both flanks at every step. The only origin case is \(t=0,l=1\), where no left flank is used in either copy.

Thus one representative per case and height suffices. Its value \(z_h/T_h\) competes in \(F_d(Y)\) for **all** \(Y\le T_h\), and \(z_h/(T_h-A_h)\) competes in \(G_d(N)\) for **all** \(N\le T_h-A_h\). This is exact even though the two denominators can be very different.

## Closing the infinite tail

At a matched \(p\) the right endpoints obey the useful identity
\[
        R^h(p+l)=R^h(t+l)+S^h(p)-S^h(t).                            \tag{2}
\]
At each step the run colors match, the digit sums in the two right portions are equal, and both receive the same one-letter flank. The next shift is therefore the difference of the two iterated cuts. Starting with the common digit or empty word proves (2) by induction.

In particular \(T_h+z_h=R^h(p_h+l)\). The candidate sets for \(p_h\) decrease with \(h\), so \(p_h\) is nondecreasing until it becomes undefined. If
\[
                      T_h+z_h\ge R^k(T_h),                          \tag{3}
\]
then (3) holds at all later heights in this terminal case. This follows by applying \(R\) and using (2). A verified lower bound for \(z_h\) works just as well to establish (3). In the absence of any matching \(p\) the assertion about repetitions is vacuous, and no later match is possible.

Let \(H\) be the last height of our consecutive tests. For each terminal case retain the largest certified \(k\) at any eligible height through \(H\), then take the minimum over the cases. If \(h>H\), we have \(T_h\ge R^{H+1}(1)\). Choose a common \(\lambda>1\) with \(R(x)\ge\lambda x\) at all integers from that point on. We may take 1.4999 from \(354294\) on by the [prefix estimate](prefix_repeats.md), decreasing it if necessary using all earlier required literal sums. Now
\[
            \frac{z}{y-a}\ \ge\ \frac{z}{y}\ \ge\ \frac{z_h}{T_h}
                                  \ \ge\ \lambda^k-1 .
\]
The applicability to small \(y\) in a high generation comes from using the **maximal** endpoint \(T_h\) in the denominator. We do not assume that \(y\) itself is at least \(R^{H+1}(1)\).

## Reading the calculation

[The case table](data/return_cases.csv) gives \(d,h,t,l,A_h,T_h\), the first driver match \(p_h\) if known, a lower bound on \(z_h\), its exactness indicator and the retained \(k\). A zero in the driver column means only exclusion to a known cutoff. [The calculation](record_returns.py) uses the [return lookup](data/near_returns.csv.gz) and any consecutive higher levels of the [initial cut scans](data/early_hits.csv). For (3) the required iterate is bounded above by literal sums followed by \(R(x)\le\lfloor1.5001x\rfloor+1\) in the large range.

Take the minimum of the applicable finite fractions and the integer part of the proved infinite bound. When an exact finite fraction realizes this minimum, it settles the infimum and supplies the displayed witness. Otherwise the result is a lower bound only. The program checks both sets of short thresholds by searching literal digits. It also compares every applicable maximal interval with the query for a specified block.
