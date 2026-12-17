# Recurrences of blocks near the beginning of the classical word

15 December 2026

Write \(W=221121\ldots,\ K=1W,\ V=W[1:]=211212\ldots\). Positions start at zero. The [first-return calculation](prefix_repeats.md) for \(W\) and \(K\) has a different counterpart for \(V\). It handles a linearly growing number of starting points at once.

**Theorem 1.** For every positive shift \(z\), integer \(a\ge1\), and \(n\ge5a\),
\[
  \boxed{\quad W[a:a+n]=W[a+z:a+z+n]
         \ \Longleftrightarrow\
         W[1:a+n]=W[1+z:a+z+n].\quad}                           \tag{1}
\]
Consequently for \(n\ge5a\) the positive return distances of the block at \(a\) coincide, as a set, with those of the prefix of \(V\) of length \(n+a-1\). Every tail of \(W\) starting at a positive index is recurrent if one such tail is recurrent. The word at index zero calls for a separate test.

All results below are deterministic. No stationarity assumption on \(W\) is used.

For instance [the last bound](data/suffix_bounds.csv), using (6) below, gives \(R_V(l)\ge2\,136\,817\,889\,l\) for **every** \(l\ge8\,622\,645\). Thus if \(1\le a\le n/5\) and \(a+n-1\ge8\,622\,645\), each repeat in (1) satisfies \(z\ge2\,136\,817\,889\,(n+a-1)\). A [different argument](near_origin.md) treats a larger range of starts.

## 1. Where a trimmed derivative starts

Write \(S(t)=\sum_{i<t}W_i\). As in [the prefix proof](prefix_repeats.md), let \(b_0=1\) and \(b_{h+1}=S(b_h-1)+2\). Introduce a left threshold as well:
\[
             A_0=1,\qquad A_{h+1}=S(A_h+1)-2.
\]
For positive \(a\), the first parent index retained by the trimmed derivative from the left is \(f(a)\ge1\). Keep a full double at the left end, but drop an exposed singleton. The right endpoint of the retained parent interval is denoted \(g(y)\), exclusive. For the required indices
\[
 \begin{aligned}
  f(a)\le t&\quad\Longleftrightarrow\quad a\le S(t+1)-2,\\
  g(y)\ge t&\quad\Longleftrightarrow\quad y\ge S(t-1)+2 .
 \end{aligned}                                                     \tag{2}
\]
Indeed a double at index \(t\) must be seen from its first site to retain it as the first parent. A singleton there needs one preceding site. The two cases have the same expression in (2). At the right use index \(t-1\) and reverse the test. Only intervals with a nonempty retained portion are used.

We first show that for \(1\le a\le A_h\) and \(y\ge b_{h+1}\), every copy of \(W[a:y]\) at a positive shift \(z\) forces the same shift of \(W[1:y]\). The case \(h=0\) is immediate. For \(h>0\), (2) gives
\[
                1\le f(a)\le A_{h-1},\qquad g(y)\ge b_h .
\]
These bounds give at least one retained parent since \(A_{h-1}< b_h\), by induction in the two recursions. In the copy all retained runs must be complete and in the same relative positions. Their first index is \(f(a)+z'\), with \(z'>0\) even, since the first retained run has the same color. We have
\[
               z=S(f(a)+z')-S(f(a)).
\]
Thus the parent word \(W[f(a):g(y)]\) occurs at shift \(z'\). Apply induction to extend the parent agreement to index 1. Integrating the extra parent letters gives the same letters at the same shift \(z\) down to \(S(1)=2\), since their lengths agree and the colors alternate. There is also a forced common letter immediately before that cut, of the opposite color. This proves agreement back to position 1.

### A uniform ratio of the endpoints

Put \(a_h=b_{h+1}-1\), so \(a_0=1\) and \(a_{h+1}=S(a_h)+1\). Write \(F(x)=S(x+1)-2\), the partial-sum map of \(V\). Then \(A_{j+1}=F(A_j)\). We use
\[
                         a_{h+1}\le6 A_h .                        \tag{3}
\]
Here are details proving this for the unbounded tail. Let \(C_j=A_j+1\). Then \(C_{j+1}=S(C_j)-1\). We have \(C_{10}=70=a_7+6\). Any interval of length six has sum at least eight, so \(C_{h+3}\ge a_h+6\) propagates from \(h=7\) onwards. Hence \(a_{h+1}\le A_{h+4}\) there. For \(x\ge1000\),
\[
           F(x)\le (31/20)x,\qquad (31/20)^4<6.
\]
The first inequality uses a direct check up to \(D_{11}\) and [the prefix estimate](prefix_repeats.md) thereafter. The [integer verifier](suffix_repeats.py) checks the few earlier instances of (3) before \(A_h\) reaches 1000. This proves (3). Given \(y=a+n\ge6a\), choose \(h\) with \(b_{h+1}\le y<b_{h+2}\). Then \(6a\le y\le a_{h+1}\le6A_h\). The preceding extension argument proves (1). The converse just drops the extra letters.

## 2. An exact calculation for the remaining tail

The preceding argument even forces the same extension in **any bilateral smooth row** containing \(W[a:y]\). For the induction take its parent at the first retained run. Extend that copy of \(W[f(a):g(y)]\) to the left by \(W[1:f(a)]\), then lift with the color of the retained run. The colors of all earlier runs follow by alternation. One preceding digit is again guaranteed. No common choice of absolute origin for the two rows is needed. Thus for every stationary law \(\nu\) supported on smooth rows,
\[
                     \nu[W[a:y]]=\nu[W[1:y]]\qquad(1\le a\le y/6).
\]
This asserts equality of ordinary cylinder probabilities including when both vanish.

The identity \(V=2\,I_1(V)\) means an initial 2 followed by run integration of \(V\) beginning with color 1. Let \(c(y)\) be the number of common initial digits of \(V\) and its shift by \(y>0\), and \(G(c)=F(c)+2=S(c+1)\). Then
\[
       c(z)\ge2\quad\Longleftrightarrow\quad
            z=F(y)\ \text{for some positive even }y,\qquad
                 c(F(y))=G(c(y))\quad(y\text{ even}).              \tag{4}
\]
Indeed the 21 at the beginning must end a run of 2 and begin a run of 1. The latter cut must be \(S(1+y)\) for an even \(y\). There is one initial 2, then all the agreeing runs, then one more common digit in the first differing run. Since \(F(y)>y\), the reverse calculation terminates. Thus the common lengths are among \(G^i(0),G^i(1)\), \(i\ge0\).

Use the ordered thresholds
\[
  a_0,\ d_1,\ a_1,\ d_2,\ a_2,\ d_3,\ldots=1,2,3,5,6,9,\ldots,
 \qquad a_h=G^h(0)+1,\quad d_h=G^{h-1}(1)+1\ (h\ge1).
\]
This is the same \(a_h\) as in Section 1. Both sequences obey \(B_{h+1}=S(B_h)+1\). Define
\[
                  H_h=\{y>0:F^j(y)\text{ even},\ 0\le j<h\}.
\]
By (4) the return set for an initial word of \(V\) is
\[
 \begin{array}{c|c}
    d_h\le n<a_h & F^h(H_h)\\
    a_h\le n<d_{h+1} & F^h(\{y\in H_h:V_y=2\}).
 \end{array}                                                       \tag{5}
\]
The second line also applies at \(h=0\). A prefix in the first line can have either driver seed. This difference from the initial word of \(W\) is necessary.

Denote the least positive return by \(R_V(n)\) with the convention of infinity. Both choices of threshold separately satisfy \(R_V(B_{h+1})\ge F(R_V(B_h))\). The margin of six in
\[
                 F^j(B_i+6)\ge B_{i+j}+6
\]
follows from \(F(x)+2\ge S(x)+1\) and the lower sum of eight in six digits. Thus
\[
 \boxed{\quad F^k(B_{H+1}+6)\le R_V(B_H)
           \ \Longrightarrow\
           R_V(n)\ge F^k(n)\quad(n\ge B_H).\quad}                \tag{6}
\]
This uses monotonicity on the whole interval up to \(B_{H+1}\), then induction, exactly as for \(W\). For \(x\ge354294\), the bound \(1.4999x\le S(x)\le1.5001x\) gives \(1.4998x\le F(x)\le1.5001x\). The [certificate table](data/suffix_bounds.csv) uses exact values below that threshold, a rounded-down upper iterate to check the premise of (6), and \(\lfloor1.4998^k\rfloor\) as the resulting factor at all larger arguments. By (1) this factor is valid also for **all** the indicated positive starts \(a\le n/5\).

### The infinite alternative

The ratios \(R_V(n)/n\) are bounded if some positive \(x\) has \(F^i(x)\) even at all times. Indeed \(R_V(n)\le F^{h+1}(x)\) when \(d_h\le n<d_{h+1}\). For fixed \(x\) choose \(j\) with \(x\le F^j(1)\) and use \(F^h(1)\le d_{h+1}\), \(F(t)\le2t\) and \(d_{h+1}\le2d_h+1\). Otherwise \(\min H_h\to\infty\). Given \(k\), choose \(h\) with \(\min H_h\ge F^k(d_1+6)\), and apply \(F^h\) and (6). This proves \(R_V(n)/n\to\infty\). The same alternative holds on every fixed positive tail by (1).

An infinite even orbit of \(F\) is equivalent to such an orbit for at least one of the two maps \(x\mapsto S(x)\) and \(x\mapsto S(x)-1\). Indeed at positive even \(x\), if \(W_x=2\) then \(F(x)=S(x)\) and \(W_{F(x)}=2\), while if \(W_x=1\) then \(F(x)=S(x)-1\) and \(W_{F(x)}=1\). Conversely for either of those two maps, after the first step of an even orbit the required digit condition holds. The argument leaves open the existence of both kinds of orbit.

## 3. The three possible left histories of \(V\)

There are exactly three bilateral smooth rows with \(V\) beginning at the mark. To see this, write the past from nearest to farthest. Differentiating at the cut just after the mark gives another row with \(V\) beginning at its mark. If the parent past is \(t\), the original past is
\[
              \mathcal L(t)= I_2(t)\ \text{with its first digit removed}.
\]
Here the integration is read **backwards**, beginning with the run of 2 that ended at the original mark. The nearest past digit is preserved. If it is 2, the second past digit after lifting is 1. If it is 1, lifting complements the second past digit. Thus the possible first two past digits are \(21,11,12\) in this order of reading. The first pair is fixed and the other two are interchanged.

These pairs determine the entire past. Given the first \(m\) past digits of a parent, the first \(\sum_{i=1}^m t_i\) past digits of its lift are known. One site is lost at the mark and the first digit of the following run is guaranteed. Hence the known length increases by at least one whenever the known portion has a 2. Even a starting 11 becomes 12 at the next step. Tracking the pairs back arbitrarily far and lifting again proves uniqueness. For existence, begin with any bilateral row having the desired pair at a far parent level (adjust the pair for parity) and \(V\) to the right. Integrate back with the stated cut convention. Each resulting row is smooth for as many derivatives as the chosen depth. Compactness as the depth increases gives fully smooth rows of each kind.

In particular **each** tail \(W[a:]\) at \(a\ge1\) has exactly three bilateral smooth completions, because the extension argument forces all letters back to \(V\). Each of \(W\) and \(K\) itself has exactly **one**. Prescribing \(W\) selects the nearest past digit 2 and this forces the next digit 1, also as prescribed by \(K\).

These are possibilities in the full smooth language. A positive occurrence of an arbitrarily long prefix of \(V\) preceded by a 2 is equivalent to recurrence of \(W\). If occurrences at arbitrarily large lengths have preceding digit 1, both second-past choices then occur at arbitrarily large lengths. To see this, take one parent step in (4). The driver agreement still tends to infinity and the second past digit is flipped. Pass to a subsequence with a common initial pair before that step. No assertion that all three histories occur in the classical word follows from the bilateral construction.

## 4. How the lists were checked

For \(p=1+y\), the condition \(y\in H_h\) is exactly equality of the first \(h\) entering colors at \(p\) and 1 in \(W\). The physical distance is \(S^h(p)-S^h(1)=F^h(y)\). Indeed before step \(i\), agreement in \(V\) is at least \(G^i(0)\ge S^i(1)-1\). Consequently all digits between 1 and the comparison cut \(S^i(1)\) agree with their translates. Taking partial sums transports the shift by \(F\). Equality of the next entering colors is precisely evenness of the current shift. This proves both statements inductively.

The [recording code](first_replay.cpp) retains all visits to the second tile's phase. The [raw lists](data/suffix_hits.csv) give height, driver index, physical position of the cut, tile width, the driver digit, the preceding two driver digits in nearest-first order, and the exact agreement of the driver suffix with \(V\). A zero-width final record bounds the scanned interval. The verifier transports the agreement by (4) and the preceding letters by Section 3. It compares the lists obtained independently at adjacent heights over every common scanned interval. The sublist with preceding digit 2 is compared with the [initial-key list](data/repeat_hits.csv) at the preceding driver index. This follows because advancing from that digit is a permutation of phases.

The [result table](data/suffix_returns.csv) uses mode \(d\) or \(a\) as in (5). Exact rows include the two physical past digits (outer, then nearer), the agreement length and the scan height. Height zero in the last column denotes a direct string search. A final row with exact flag zero gives only an exclusion bound. The short cases and the transfer of copies in (1) are also tested directly by [the verifier](suffix_repeats.py).
