# Finite inequalities from overlapping stacks

15 December 2026

A search on a stack of \(h+1\) rows gives an inequality at every shift of that stack in a run hierarchy. We combine those inequalities to give bounds for **each finite length**. There are two versions, one for an arbitrary smooth interval, the other for prefixes of the classical word. The latter exploits the relationship between one prefix and the next run integral. The coefficients and additive errors for both versions can be checked as rational numbers.

## 1. How to read the bounds

In the [results](data/tower.csv) divide **imbalance_up_x1e15** by \(10^{15}\) to get \(r\), and use **constant_up** as \(c\). Write \(\Delta=\#_2-\#_1\), \(W=221121\ldots\), \(D(n)=\Delta(W[0:n])\). Each row means the following inequality for **all** \(n\ge1\).

| Mode | Conclusion |
|---|---|
| positive | \(D(n)\le rn+c\) |
| negative | \(-D(n)\le rn+c\) |
| interval | \(|\Delta(I)|\le rn+c\) for any length-\(n\) interval in a smooth hierarchy |

Use the minimum over applicable rows at the desired \(n\). At the same prefix length adding the initial 1 in \(1W\) changes the discrepancy by at most two. The column **twos_out_x1e15** gives the appropriate outward-rounded endpoint for the **limiting** two-frequency, using the unrounded slope. For an interval row it gives the upper endpoint and one minus that value gives the lower one. Limits need not exist. The last two columns bound relative discrepancy at lengths at least \(10^{12}\) and \(10^{15}\), in units of \(10^{-15}\). The goal column records a parameter used to choose multipliers. It has no bearing on the range of validity.

For example the small demonstration using just the height-12 searches and three blocks gives
\[
     -0.002479972446386\,n-913\ \le D(n)
             \le 0.002475513416752\,n+1022 .
\]
For these parameters the interval optimization keeps the original height-12 bound. The prefix conclusions use the annuli in section 4.

The height-33 stack with three blocks gives, at **every** prefix length,
\[
 -0.000031221291968\,n-73690101\ \le D(n)
                     \le 0.000031220561085\,n+46527724 .
\]
In particular every subsequential two-frequency in \(W\) or \(1W\) belongs to
\[
                [0.499984389354016,\ 0.500015610280543].
\]
For a smaller additive term the two-block fit at \(10^{12}\) gives
\[
 -0.000031233614470\,n-128708\ \le D(n)
                     \le 0.000031235356502\,n+130270 .
\]
These statements do not assume convergence. The [last-exception calculation](departures.md) trades a slightly wider slope for a sharp finite starting length. For arbitrary smooth intervals the stack alone gives \(|\Delta(I)|\le0.000093661682725\,n+79879026\) by the three-block fit. The distinction between the domains comes from using consecutive annuli in the classical prefix.

## 2. Common input and notation

Use a completed [fixed-charge stack](fixed_cost.md) with the improved coefficients \(\beta,K\) from [the integer estimate](growth.md). For a smooth driver interval \(v\), let \(d_j\) be the signed discrepancy of its \(j\)-th expansion, from \(j=0\) through \(h\). Changing the last entering color negates \(d_h\) while leaving all the preceding rows unchanged. Changing the penultimate entering color negates \(d_{h-1}\) and preserves \(|d_h|\) to within three, since the alternating sum of a complemented word is the negative of the old alternating sum up to the alternating sum of the constant 3. So
\[
        |d_h|+|d_{h-1}|+\left|\sum_{j=0}^{h-2}d_j\right|
                 \le \beta |v|+K+3 .                              \tag{1}
\]
The search allowed every choice of the entering colors. In both versions below take \(p=h+1,\ q=3/2,\ \rho=1/q\). Let \(P_j\) be an upper bound for the absolute discrepancy of any single \(j\)-tile and \(B_j=\sum_{0\le v<j}P_v\). Use \(P_0=1\), the [single-tile measurements](data/tile_bounds.csv), the [additional peaks](data/observed.csv) when present and \(P_{j+1}=2P_j\) beyond the measured heights.

Let \(n_0=n\) be the actual length to be bounded. In either version we have a list of lengths and signed discrepancies \(n_i,D_i\) satisfying
\[
       |n_i-q n_{i+1}-D_{i+1}/2|\le1 .
\]
The index now increases **toward the ancestors**. Define
\[
        X_i=q^i n_i,\quad Y_i=q^i D_i,\quad
        Z_i=n-\tfrac13\sum_{j=1}^i Y_j .
\]
Then \(|X_i-Z_i|\le\sum_{j=0}^{i-1}q^j\le2q^i\). As a baseline take the [interval certificate](smooth_bound.md) with \(|D_i|\le n_i/Q_0+C_0\). Consequently
\[
             \pm Y_i\le Z_i/Q_0+q^i(C_0+2/Q_0).                   \tag{2}
\]

## 3. Arbitrary intervals

Start with \(I_0=I\). To lift one interval to a parent, round each endpoint down to the preceding run cut, keeping a cut unchanged, and take the interval of complete runs between these cuts. Allow an empty interval. Put \(n_i=|I_i|\), \(D_i=\Delta(I_i)\). Each endpoint changes by zero or one in the lower row, proving the length recurrence with error at most one.

If we expand \(I_{i+h}\) directly \(j\) times in its true phases, the discrepancy of the result differs from \(D_{i+h-j}\) by at most \(2B_j\). To prove it, telescope the two endpoints through the successive roundings. Each individual rounding moves a cut across at most one digit. When subsequently expanded \(v\) times this contributes the discrepancy of one \(v\)-tile. This argument works also for coincident endpoints. Substituting in (1) and multiplying by \(q^i\) gives
\[
 \begin{aligned}
  |Y_i|+\rho|Y_{i+1}|+
           \left|\sum_{j=2}^h\rho^j Y_{i+j}\right|
     &\le\beta\rho^h Z_{i+h}+q^i C_{\rm int},\\
 C_{\rm int}&=K+3+2\sum_{j=1}^h B_j+2\beta .                     \tag{3}
 \end{aligned}
\]
The \(2\beta\) covers the replacement of \(X\) by \(Z\). Flipping the final sign in (1) is what isolates the discrepancy of the actual interval, even though the search scored the whole stack.

## 4. Classical prefixes

Put \(S(t)=\sum_{u<t} W_u\). Choose \(n_{i+1}\) maximal with \(S(n_{i+1})\le n_i\) and put \(D_i=D(n_i)\). The gap \(n_i-S(n_{i+1})\) is zero or one. The baseline on the annulus \([n_{i+1},S(n_{i+1}))\) additionally gives
\[
     |Y_i-\rho Y_{i+1}|
       \le\frac{\rho}{2Q_0}(Z_{i+1}+Y_{i+1})+
                              q^i(C_0+1+1/Q_0).                   \tag{4}
\]
Here \(S(t)-t=(t+D(t))/2\).

Apply (1) to \(v=W[n_{i+p}:S(n_{i+p})]\). Its successive expansions are consecutive intervals. For \(0\le j\le p\) the discrepancy at endpoint \(S^j(n_{i+p})\), measured from the origin, differs from \(D_{i+p-j}\) by at most \(B_j\), by the same one-endpoint telescoping as before. The terms before the last two telescope. Thus
\[
 \begin{aligned}
 |Y_i-\rho Y_{i+1}|+\rho|Y_{i+1}-\rho Y_{i+2}|
       +|\rho^2Y_{i+2}-\rho^pY_{i+p}|
    &\le\frac{\beta\rho^p}{2}(Z_{i+p}+Y_{i+p})+q^i C_{\rm pre},\\
 C_{\rm pre}&=K+3+B_p+2B_{p-1}+2B_{p-2}+\beta .                   \tag{5}
 \end{aligned}
\]
This keeps the error of rounding through many levels on the scale of **tile discrepancies**. Treating all shifted endpoints as arbitrary intervals of their maximal possible length would be expensive.

## 5. Certification by nonnegative sums

Take indices \(0\) through \(p\) times the number of blocks. Expand absolute values in (2)–(5) by all sign choices, using (2) and (3) for intervals, (2), (4), (5) for prefixes. Substitute the displayed formula for \(Z_i\) to get rows
\[
                   \sum_j c_j Y_j\le u n+v .
\]
All row coefficients are rational. The objective is \(Y_0\) or \(-Y_0\). In the interval case the same upper bound holds for either sign because \(Y_0\) occurs only as an isolated absolute value. This also explains why the sign of an earlier-row discrepancy must be kept when substituting it in \(Z_i\).

[The verifier](tower.py) uses the [integer multipliers](data/tower_weights.csv) in units of \(10^{-18}\). These give a proposed nonnegative sum. It subtracts its coefficients from the objective and repairs any residuals exactly, in descending order of \(j\). At \(j\), the two rows (2) have opposite signs of their \(Y_j\) coefficients and no later variables. Use the appropriate row multiplied by the nonnegative rational needed to cancel the residual. For \(j>0\) the coefficients are \(1+1/(3Q_0)\) and \(-1+1/(3Q_0)\). At zero they are 1 and \(-1\). After the last repair every coefficient agrees exactly. Summing the right sides with those same multipliers proves the asserted bounds, then we round outwards.

A linear programming solver suggested the initial multipliers. Its convergence, residual tolerances and optimality statements play no role in the proof. Verification of these certificates uses the Python standard library.
