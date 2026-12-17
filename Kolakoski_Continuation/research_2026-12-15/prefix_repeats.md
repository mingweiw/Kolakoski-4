# The first positive return of the initial block

15 December 2026

This calculation leads to an **infinite** conclusion. A finite search for the first repeated copy of one designated word forces a lower bound for the recurrence time of **every longer initial block**, with no cutoff at the search length. It also distinguishes two qualitatively different possibilities for the longest proper border of an initial block. It does not decide whether the classical word is recurrent.

For \(X=W=221121\ldots\) or \(X=K=1W\), write
\[
 R_X(n)=\min\{z>0:X[z:z+n]=X[0:n]\},
\]
taking the minimum of the empty set to be infinity. These shifts count **physical digits**, as distinct from the number of tiles in [the phase return experiment](returns.md). Positions start at zero.

**Finite input and infinite consequence.** The [last complete return interval](data/repeat_tail.csv) gives
\[
 R_W(n)=R_K(n+1)=2\,783\,069\,382\,940\,141
      \quad(5\,748\,474\le n\le8\,622\,645).
\]
This yields the [attained minimum](data/repeat_minima.csv) of \(R_W(n)/n\) on the **whole** half-line \(n\ge5\,748\,474\), at \(n=8\,622\,645\). For \(K\) increase both endpoints by one. At the next height the excluded range alone suffices in Theorem 2. In particular
\[
     R_X(n)\ge 2\,144\,382\,091\,n
        \quad(X=W,K,\ n\ge8\,622\,647).
\]
An infinite return distance is allowed in this inequality.

## 1. A recursion for all return sets

Set \(S(x)=\sum_{i<x} W_i\). Use the following integer thresholds beginning with \(1,2,4,7,11,18,\ldots\):
\[
       b_0=1,\qquad
       b_{h+1}=S(b_h-1)+2=S(b_h)+{\bf1}_{W_{b_h-1}=1}.
\]
Define the list of positive driver indices
\[
  E_h=\{p>0:W_p=2,\quad S^i(p)\text{ even for }0\le i<h\}.
\]
Denote its first element by \(p_h\), using infinity when it is empty. Write \(r_h=S^h(p_h)\), extending \(S\) to fix infinity.

**Theorem 1.** For each \(b_h\le n<b_{h+1}\), the entire set of positive starting positions of the initial \(n\) digits of \(W\) is \(S^h(E_h)\). In particular
\[
 \boxed{\begin{aligned}
    R_W(n)&=r_h\quad (b_h\le n<b_{h+1}),\\
    R_K(n)&=R_W(n-1)\quad(n\ge3),\qquad R_K(1)=3,\ R_K(2)=4 .
 \end{aligned}}                                                       \tag{1}
\]
The positive distances \(r_h\), while finite, increase strictly. In fact
\[
         r_{h+1}\ge S(r_h),\qquad
         r_{h+1}=S(r_h)\ \Longleftrightarrow\ r_h\ {\rm even}
                                                    \quad(r_h<\infty). \tag{2}
\]

**Proof.** Any occurrence of a block beginning in 22 starts at an entire run. Its position is \(S(p)\) with \(p\) even. If the two driver tails at 0 and \(p\) agree for exactly \(c\) letters, their outputs agree for exactly \(S(c)+1\) letters. The first \(c\) runs are the same and the next has the same color but different length. One more letter agrees and the following one differs. If the tails coincide indefinitely the same transformation holds with infinity. Hence a match of length at least \(b_{h+1}\) after expansion is equivalent to the even-cut condition and a driver match of length at least \(b_h\).

More explicitly, the possible agreements of positive shifts starting with 2 are \(1=b_1-1\) or, when the agreement is at least two, the image \(S(c)+1\) of a shorter positive agreement. The cut index decreases at each inverse step, since \(S(x)>x\) for \(x>0\). This rules out an infinite agreement and shows that every positive agreement is \(b_j-1\) for some \(j\ge1\). Induction gives the set formula on each entire interval. The thresholds tend to infinity. Every copy of the initial 22 of \(W\) at a positive shift has a preceding 1, so prefixing that 1 gives the assertion for \(K\). Finally \(E_{h+1}\) just deletes from \(E_h\) those indices with odd \(S^h(p)\), proving (2).

This proves that recurrence of \(W\) is equivalent to nonemptiness of every \(E_h\). Even if only one positive occurrence is postulated for each initial block, arbitrarily late repetitions follow from (2). These repetitions also bring back every factor. The statement is equivalent for \(K\).

## 2. From one measured return to every later length

The digits have no triple. Hence
\[
                   S(x+3)\ge S(x)+4.
\]
In particular
\[
                   S^j(b_i+3)\ge b_{i+j}+3                       \tag{3}
\]
for all \(i,j\ge0\). The three extra digits absorb the possible one-digit loss at each endpoint, without adding a new loss for every step.

**Theorem 2.** If a lower bound \(Z\le r_H\) and a nonnegative integer \(k\) satisfy
\[
                       S^k(b_{H+1}+3)\le Z,                       \tag{4}
\]
then
\[
 \boxed{\quad R_W(n)\ge S^k(n)\quad (n\ge b_H),\qquad
              R_K(n)\ge S^k(n)\quad(n\ge b_H+1).\quad}            \tag{5}
\]
For \(K\), use \(H\ge1\).

Indeed (2), (4), commutation of iterates and (3) give
\[
                 r_{H+j}\ge S^j(Z)\ge S^k(b_{H+1+j}+3).
\]
The interval in (1) ends before \(b_{H+1+j}\) for \(W\) and at \(b_{H+1+j}\) for \(K\). There is no limiting assumption in this proof. A failed search with a certified exclusion interval supplies a valid lower bound \(Z\) too.

The [rational check](prefix_repeats.py) uses
\[
             1.4999\,x\le S(x)\le1.5001\,x
                     \qquad(x\ge D_{11}=354294).                 \tag{6}
\]
For completeness, \(S(x)=(3x+\Delta(x))/2\), where \(\Delta\) is the excess of twos. On the computed prefix ranges starting just after \(D_{11}\) the [two extrema per range](data/prefix.csv) give \(|\Delta(x)|/x\le1/5000\). At \(D_{11}\) itself use its exact endpoint sum. Beyond the last range the [height-28 interval estimate](smooth_bound.md) gives \(|\Delta(x)|\le(x+25151710)/8192\), sufficient there. In (4) use literal partial sums for arguments below \(D_{11}\), then iterate the upper bound in (6) rounded down. On the right of (5), for \(n\ge D_{11}\) use the lower bound in (6) repeatedly. The [resulting certificates](data/repeat_bounds.csv) include the number of steps, an integer lower bound for the ratio, the last upper iterate and the measured or excluded return distance.

The finite and infinite conclusions can be combined. To minimize \(R_X(n)/n\) over \(n\ge A\), it suffices to test the right endpoints of the intervals meeting the requested range, up to the last known return. Compare the minimum with a proved lower bound for the whole remaining half-line. In the [minimum table](data/repeat_minima.csv), a 1 in the exact column means the finite minimum is at most that bound and the last column is a genuine minimizing length. A 0 indicates only a lower bound, with no asserted witness.

## 3. Longest borders and an all-even orbit

The following alternative does not need any numerical result.

* If some positive \(p\) with \(W_p=2\) has \(S^i(p)\) even for every \(i\ge0\), the ratios \(R_X(n)/n\) are bounded. In fact the nondecreasing \(p_h\) eventually stabilize at the least such \(p\). Choose \(j\) with \(p\le S^j(1)\). Since \(b_h\ge S^h(1)\), \(r_h\le2^j b_h\).
* Otherwise \(p_h\to\infty\), allowing a value of infinity. Fix any \(k\) and choose \(H\) with \(p_H\ge S^k(5)\). By (3), \(S^H(5)\ge b_{H+1}+3\). This gives (4) and (5). Since \(S(n)\ge4n/3\) (use the first one or two twos before partitioning into triples), \(R_X(n)/n\to\infty\).

Equivalently the all-even condition can omit the seed requirement. If \(p>0\) has an all-even orbit, \(S(p)\) starts with digit 2 and is on that orbit.

A proper border of length \(l\) of a word of length \(m\) is an initial block that also ends the word, \(0\le l<m\). Write \(B_X(m)\) for the longest such length in \(X[0:m]\). In the second case, \(R_X(B_X(m))\le m-B_X(m)\) for positive borders, so \(B_X(m)/m\to0\). In the first case \(R_X(n)\le Cn\), so at lengths \(m=R_X(n)+n\) the relative border is at least \(1/(C+1)\). In particular, vanishing of the relative border is equivalent to the absence of any such infinite even orbit. A numerical lower bound \(R_X(n)\ge cn\) for all \(n\ge n_0\) gives \(B_X(m)\le \max(n_0-1,m/(1+c))\) at **every** length \(m\).

## 4. Relation to the appearance function

For the [least covering prefix](appearance.md), an exact identity is
\[
             T_W(n)+1=\max\{T_K(n),\,n+R_K(n)\}.                 \tag{7}
\]
Requiring every smooth word in \(W\) is the same as requiring a positive start in \(K\). Only its own initial word can be affected by excluding the start at zero. For \(n\ge2\) we also have \(T_W(n-1)+1\le T_K(n)\), by extending each shorter word by one letter on the left.

In particular if prefixing a 1 saves anything compared with \(T_W(n)+1\), the last-arriving word in \(W\) must be the initial word of \(K\). This holds on a **whole plateau** of \(T_W(n)-n\) or throughout none of it. To see this, let its common last start be \(u\). A copy of a longer initial word of \(K\) cannot first appear earlier than a shorter one. If the latter is last in \(W\) at the first length of this plateau, its extensions along \(K\) arrive at the same \(u\) for the rest of the plateau. Conversely agreement of the word at \(u\) with the initial word of \(K\) at any length implies it at the first. Except at the first length the saving in (7) is then exactly one, by the lower bound just proved. The [exception table](data/repeat_exceptions.csv) is checked on the common partition of all the intervals, including the shift by one length in that lower bound.

## 5. Verification

For heights 1 to 4 the [first positions](data/prefix_repeats.csv) are found by literal substring search. For larger heights seek the single key with all bits equal to one, including the seed bit. It cannot recur at index 1 (wrong parity) or 2 (wrong seed). The [search](first_after.cpp) can target this key alone, or [the replay](first_replay.cpp) can include it when visiting the keys required for the appearance function. Searching the initial phase means the same driver index must satisfy **all** the even conditions. For small heights the verifier checks both endpoints of each interval directly on the actual digit arrays.

The [longer lists](data/repeat_hits.csv) give every such key in the simultaneous searches. Each list ends with a sentinel of width zero specifying the excluded upper endpoint. At a hit \(p\) the column called agreement gives the literal number of initial letters in common between \(W\) and its shift by \(p\), before any of these integrations. If this number is \(b_{j+1}-1\), the corresponding physical agreement is exactly \(b_{h+j+1}-1\). Hence a single list also gives **all** the higher initial-block returns up to the same physical endpoint, by just filtering. The verifier checks for exact equality of the lists on every common scanned interval, including the inferred agreement heights. It uses the [last list extensions](data/repeat_tail.csv) to continue the first-return table and to certify an exclusion interval at the next height.
