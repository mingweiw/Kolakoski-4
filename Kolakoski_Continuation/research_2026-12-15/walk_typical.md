# Walk multiplicity at a typical canonical site

17 December 2026 · Proposed proof with integer bounds for review

The [random walk model](walk_law.md) assigns more probability to sites where many paths meet. Here we instead take a **uniform** string \(w\) of \(n\) trits. These are the first \(n\) decisions at a site of the canonical law \(\rho\). Equivalently take one of the \(2\cdot3^n\) slots in all shifted \(n\)-tiles, including both choices of seed and all integration colors, with equal weight per slot.

Number the starts of runs by \(S(i)\) and write \(P(i)=S(i)-1\). The shifted tile of \(i\) goes from \(P^n(i)\) inclusive to \(P^n(i+1)\) exclusive. The path count from its own top site \(i\) to the observed slot is
\[
             m(w)=e M_{w_1}\cdots M_{w_n} e^{\mathsf T},
             \qquad e=(1,0,0,0,0,0).
\]
This is the [path identity](walk_fixed.md), with letters nearest the observed slot first. At each step the path may go to either \(P\) or \(S\). The greedy path uses the largest possible parent each time, so \(m(w)\ge1\).

**Theorem.** Under independent uniform trits,
\[
 \begin{aligned}
        \frac{\log m(w)}n&\ \longrightarrow\ \ell
                                 &&\text{almost surely and in mean},\\
        0.24812995&<\ell<0.24855260,\\
        \frac1n\log\frac{\rho[A_n]}{\nu[A_n]}
                       &\ \longrightarrow\ d=\log(4/3)-\ell
                                 &&\text{almost surely and in mean}.
 \end{aligned}                                                        \tag{1}
\]
Here \(A_n\) is the first digit and these trits, and \(\nu\) is the random walk law. Thus \(d\) is also the limiting relative entropy per trit in this direction. The lower bound used in the [phase test](walk_matches.md) is \(\ell/\log 2>0.35797\).

For comparison the typical log count per step **under walk sampling** with random colors is \(2\log2-h\), about \(0.3225\), from the [endpoint calculation](walk_information.md). That calculation counts paths from the actual start. A canonical slot here is counted from its own greedy ancestor.

## 1. A monotone lower approximation

For reference, the actions of the matrices on a column \(x=(a,b,c,d',f,g)^{\mathsf T}\), in row order, are
\[
 \begin{aligned}
 M_0 x&=(a+b,c,b,g,0,c+f)^{\mathsf T},\\
 M_1 x&=(a+c,b,c+d',f,d',b+g)^{\mathsf T},\\
 M_2 x&=(a,0,a+c,b,c+d',0)^{\mathsf T}.
 \end{aligned}
\]
Since \(m(wu)\ge m(w)m(u)\) and \(1\le m(w)\le2^n\), the superadditive ergodic theorem gives the first convergence in (1). Write \(p=(16,4,12,4,5,7)^{\mathsf T}\). The ratio
\[
                     \frac{eM_w p}{16m(w)}
\]
lies between 1 and \(2^j\), where \(j\) is the length of the part after the last \(0202\), or \(n\) if that string is absent. Indeed the reset leaves a multiple of \(e\) and each further matrix has row sums at most two. Under uniform trits \(j\) has a uniformly exponential tail, by testing disjoint four-letter blocks from the end. Thus the logs differ by a bounded amount in mean and by \(o(n)\) almost surely. Now use \(\nu[A_n]=eM_w p/(32\cdot4^n)\) and \(\rho[A_n]=1/(2\cdot3^n)\).

For a new independent uniform trit \(t\), put
\[
                a_k=E_{t,w}\log\frac{m(tw)}{m(w)},\qquad |w|=k .
\]
Then **\(a_k\) increases weakly to \(\ell\)**. The point is that adding an older trit at the right can only increase the displayed ratio. In detail let \(r=eM_w,\ s=eM_t M_w\), numbering the coordinates from 1. We have
\[
                         r_1 s_i\ge s_1 r_i \qquad(1\le i\le6).      \tag{2}
\]
Consequently \(s x/(r x)\ge s_1/r_1\) for every nonnegative column with first entry positive. Take \(x=M_u e^{\mathsf T}\) for the older letters. The Cesàro mean of the increments is \(E\log m(w)/|w|\), so the limit is as claimed.

To prove (2), realize the word with greedy top site \(p_0\), endpoint \(y\) and one additional integration with greedy trit \(t\). Fix a coordinate \(i\). The word from an earlier top site \(p'\) to \(p_0\), inclusive, can be chosen in class \(i\) from
\[
                            1,11,12,112,121,122
\]
up to complementation. Choose its last digit to be the required greedy parent digit. Each word and its complement occurs in the smooth language. The prescribed trits fix successive greedy sides and run colors up to the final digit, independently of this left context. In particular the digit at \(y\) is chosen to realize \(t\). The entries \(r_i,r_1\) count paths to \(y\) from \(p',p_0\), and \(s_i,s_1\) count paths to the new endpoint after one more step. The last step can come from \(y\), and the only other possible predecessor is \(y-1\), since \(y\) is the largest one. If present, add its path counts to those of \(y\).

The number of pairs from \(p',p_0\) to \(y,y-1\) is no greater than the number to \(y-1,y\). A pair reversing order must meet at some intermediate site since all edges from the earlier of two sites end weakly to the left of all edges from the later one. Exchange the two paths after their first meeting to get an injection. This gives (2), including the case of no other predecessor.

## 2. A bound from the opposite end

The next calculation gives an upper bound independent of (2). Observe a block \(w\) of \(k\) trits followed by a fresh \(t\). The row \(R\) before this block may be any row \(eM_v\). Set
\[
       X=M_w M_0 p,\quad Y=M_w M_1 p,\quad Z=M_w M_2 p,
       \qquad (a,b,c)=(X_1,Y_1,Z_1).
\]
All three first entries are positive. For \(S_i=X_i+Y_i+Z_i>0\) define
\[
       N_i=X_i b c+Y_i a c+Z_i a b,\qquad H=\max_{i:S_i>0}N_i/S_i .
\]
The sum of the three columns is \(4M_w p\). The factor multiplying \(R M_w p\) when \(t\) is appended has expected log, conditional on \(R,w\), at most
\[
            U(w)=\log(4/3)+\min\{0,\log H-\tfrac23\log(abc)\}.        \tag{3}
\]
For the first option use the arithmetic mean of the three factors, exactly \(4/3\). For the second apply the geometric mean inequality to \(RX/a, RY/b, RZ/c\). The ratio of the resulting weighted sum \(\sum R_i N_i\) to \(\sum R_i S_i\) is at most \(H\). This proves (3). Average over the uniform block at each time after the first \(k\) letters and telescope. The bounded mean log difference from §1 gives
\[
                                 \ell\le E_w U(w) .
\]

The bound becomes exact in the limit. If \(w\) contains \(0202\), the three columns are proportional because the product at this string has rank one. Both the log increment and (3) are then independent of \(R\) and equal in conditional mean. Otherwise the increment lies between \(-C(k+1)\) and \(\log4\) for \(R=e\), by integer positivity and bounded row sums. For the assertion about the limit, couple the finite initial row with a longer past on the same last \(k\) trits. With either past the absolute log increment is bounded by a constant times one plus the distance to the most recent reset, using the entire available past if none occurs. The exponential tail is uniform in past length. Agreement on a reset in the last \(k\) letters therefore gives an exponentially small difference in expectations, also for (3) since it lies between the conditional mean for \(e\) and \(\log(4/3)\). This argument yields computable approximations without a stationarity assumption on a hidden state.

## 3. Integer certificates

**Lower bound.** The [column program](walk_columns.cpp) starts at \(e^{\mathsf T}\) and prepends every trit. Up to length 14 it combines equal columns after dividing out their greatest common divisor, retaining the count. This preserves all later ratios. Beyond 14 it branches directly, with zero in the class column to indicate that no further grouping was done. For each resulting column with first three entries \(a,b,c\), add
\[
                           \log(a+b)+\log(a+c)-2\log a .
\]
Divide the total by \(3^{k+1}\). The [table](data/walk_columns.csv) gives lower and upper bounds on \(a_k/\log 2\) at scale \(2^{40}\). At \(k=21\), using \(10\,460\,353\,203\) suffixes with multiplicity, the scaled bounds are \(393598620055,393598620057\).

**Upper bound.** The [second program](walk_majorant.cpp) prepends letters to \(X,Y,Z\) simultaneously, starting with the three one-letter columns. Compare candidate fractions \(N_i/S_i\) by exact cross products. For the maximizing index sum a lower bound for
\[
             \max(0,\,2\log_2(abc)+3\log_2 S_i-3\log_2 N_i)
\]
over the \(3^k\) blocks. Once the columns are proportional, account for every continuation with the same bound. The [table](data/walk_majorant.csv) gives this sum at scale \(2^{40}\), the resulting upper bound for \(\ell/\log 2\) and the running minimum, at the same scale. The first bound uses \(2-\log_2 3\) rounded upwards and subtracts the scaled sum divided by \(3^{k+1}\) rounded down. At \(k=18\) the scaled result is \(394269033424\), using \(387\,420\,489\) blocks.

The [binary log routine](walk_bits.hpp) removes an exact power of two, then repeatedly squares an interval for a mantissa in \([1,2]\), rounding outwards at scale \(2^{56}\). A square reaching 2 determines a one bit and is halved. At any ambiguous comparison the routine returns the full remaining interval. It retains at most 40 fractional bits. For the upper calculation with large integers, keep 19 leading bits rounded in the required direction before invoking this routine. At length at most 20 the entries have sum per row at most \(64\cdot2^{20}\), so the cubic numerators and fourth-degree cross products fit in unsigned 128 bits. The lower calculation bounds the histogram sizes by the [Fibonacci path bound](walk_words.md) and checks all indices.

**Separate replay of the increments.** A [row calculation](walk_typical.cpp) uses (2) with every \(t,w\) through \(k=21\). It stops at proportional rows and counts all their extensions. The [record](data/walk_typical.csv) includes a second, usually looser, upper estimate. For an independent older suffix \(u\), set \(x=M_u e^{\mathsf T}\). Then
\[
              E[x_i/x_1]\le z_i,\qquad z=(9,12,24,21,22,29)/9 .
\]
Indeed start with \(e^{\mathsf T}\). For the last five ratios, prepending an independent letter bounds the next mean by the affine map
\[
         v\longmapsto
         \begin{pmatrix}0\\1\\0\\0\\0\end{pmatrix}
          +\frac13
         \begin{pmatrix}
           1&1&0&0&0\\ 0&1&1&0&0\\ 1&0&0&1&1\\
           0&1&2&0&0\\ 1&1&0&1&1
         \end{pmatrix}v .
\]
Use the displayed matrix actions and \(b/(a+b),c/(a+c)\le1\) in the second coordinate of this map. The last five entries of \(z\) are a fixed point. By (2) and \(\log(1+x)\le x\) the excess of the limiting mean increment over \(a_k\) is therefore at most the mean of
\[
                      \sum_i z_i\frac{r_1s_i-s_1r_i}{r_1s_1}.
\]
The tail column sums the upward roundings at scale \(2^{32}\). The score sums the differences of logs at scale \(2^{48}\), using \(2\operatorname{atanh}((a-b)/(a+b))\) through degree 35 after removing powers of two. The argument is at most \(1/3\). In units of the last place the argument and its square have errors below 1 and 2, the odd powers below 4 by induction, and the omitted tail below 1. Each log on \([1,2]\) therefore has one-sided error below 182 units. Fewer than 26 such terms suffice per integer. Allow \(8192\) units in either direction for the difference. The lower and upper columns give the successive best bounds in nats at scale \(2^{48}\).

The [Python checker](verify_walk_typical.py) compares the two directions and replays shorter cases using matrices built by literal integration. For the decimal conversion use \(0.69314718055<\log 2<0.69314718057\), for example by the same series at \(1/3\). The numerical bounds here refer only to the canonical and random sampling laws. No assertion about a particular fixed address is needed.
