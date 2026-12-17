# Quantitative recurrence of component labels

17 December 2026 · Proposed proof for review

Assume that the canonical smooth row is nonergodic horizontally. Follow the stationary path of its components from parent to child and use the [three symbols](orbit_moments.md) distinguishing a unique child or the two children of a split. Write \(X_i\) for this sequence of labels. Let \(N_h(L,m)\) be the number of lags \(1\le d\le L\) where
\[
         X_{d+1}\ldots X_{d+h}\quad\text{agrees with}\quad X_1\ldots X_h
             \quad\text{except at most }m\text{ positions}.
\]
Floors of \(L,m\) are implicit. The process need not have independent blocks or a known rate of mixing.

**Theorem.** Each of the following quantities decays exponentially in \(h\), uniformly even given the initial component on the full set of the sibling rules. Put \(q=3/2\).
\[
\begin{array}{ll}
 \Pr\{N_h(1.5156^h,0)>0\},&
 E N_h(1.5097^h,0),\\
 E N_h(1.5035^h,0)^2,& E N_h(q^h,0)^{2.56},\\
 E N_h(q^h,h/2000),& E N_h(q^h,h/6000)^2 .
\end{array}                                                        \tag{1}
\]
In particular, almost surely, eventually at every height the first \(h\) labels have **no** copy within \(h/2000\) errors at the first \(q^h\) positive lags. This is a statement about successive integrations. A horizontal shift preserves all these component labels and is a different experiment.

## 1. Price of a specified continuation

Let \(a=24577/49152,\ b=1-a\) as in [the split bound](orbit_majorization.md). Given all components so far, the probability of any specified next word \(w\) is at most
\[
                  A(w)=a^{\,\#\{\text{nonstars in }w\}} .
\]
Indeed from each component the next label specifies the next component, and every split has both probabilities at most \(a\). The stationary conditional rule given the last component suffices since earlier components are functions of it.

For \(s>0\) put \(c=a^s\) and define \(R_s\) by
\[
                     R_s^3=acR_s+bc^2,\qquad R_s>0 .
\]
If \(W=X_1\ldots X_h\), then uniformly
\[
                         E A(W)^s\le c^{-1} R_s^h .                \tag{2}
\]
To prove it, use the [four types](mod8.md) and the vector \(v_P=1,v_V=1/R_s,v_D=c/R_s,v_U=c/R_s^2\). Here \(c<R_s<1\) by substitution. At a split multiply by \(c\) and take the probability-weighted mean of the child entries. At \(P\) the larger entry is \(v_V\), so the result is bounded by \(c(av_V+bv_U)=R_s v_P\). At \(D\) the larger option is \(P,P\), giving \(c=R_s v_D\). The two other types give equality as well. Induction gives (2) since \(\max v/\min v=1/c\). It allows arbitrary correlations between a first word and the initial component of a later block.

## 2. Counting matches

Write \(H=\sum_{i\le m}\binom hi2^i\). Given \(W\), at any lag \(d\ge h\) the probability of a match, even conditional on all components up to time \(d\), is bounded by
\[
                         U=H a^{-m} A(W).
\]
Each of the words uses at least the number of nonstars in \(W\) minus \(m\). For \(0<d<h\), condition only on the first \(d\) steps. The next \(h\) symbols for a match have at most \(H\) possibilities, by copying from lag \(d\) and specifying the discrepancies as we go. Two stars can never be consecutive, so each word has probability at most \(a^{\lfloor h/2\rfloor}\). Hence the count at these short lags has \(s\)-th moment at most \(h^{s+1} H a^{\lfloor h/2\rfloor}\).

Write \(M\) for the remaining count at lags \(d\ge h\). If \(0<s\le1\), then \(\Pr\{M>0\mid W\}\le (LU)^s\) and \(E(M^s\mid W)\le(LU)^s\). For any \(s\ge1\) we have
\[
              E(M^s\mid W)\le C_s h^s \big(LU+(LU)^s\big).          \tag{3}
\]
Indeed group the lags by residue modulo \(h\), so distinct blocks within a group are disjoint. For the count \(Y\) in one group and any integer \(j\ge1\) its conditional falling factorial moment of order \(j\) is at most \((LU)^j\), by exposing the selected blocks in order. Thus for \(k=\lceil s\rceil\) its \(k\)-th moment is at most \(C_k((LU)+(LU)^k)\). When \(LU\le1\), use \(Y^s\le Y^k\) for integer counts. When \(LU\ge1\), use the power-mean inequality. Summing the groups by convexity gives (3).

For exact matches the condition for exponential decay at \(L=l^h\) is therefore \(l^s R_s<1\), also requiring \(lR_1<1\) when \(s>1\). These are sufficient conditions. We have
\[
       R_1<0.662377,\qquad R_2<0.442346 .
\]
At \(s=1/100,\ l=1.5156\) and at \(s=64/25,\ l=3/2\), the rational-power test
\[
             a(al^2)^s+b(a^2l^3)^s<1                              \tag{4}
\]
is equivalent to \(l^s R_s<1\). It follows by substitution in the cubic. For \(m=\lfloor h/n\rfloor\), the binomial bound \(H\le[(1+1/n)(2n)^{1/n}]^h\) gives \(Ha^{-m}\) at most \(1.0051^h\) for \(n=2000\), and \(1.00185^h\) for \(n=6000\). Use these factors to increase \(l=q\) respectively. The short-lag contribution remains exponentially small. These strict comparisons give (1) and are checked with [rational arithmetic](verify_majorization.py).

## 3. Why these moment orders have a limit

A general theorem from the same branching data cannot replace 2.56 by 2.58 in (1). Consider the **abstract** stationary four-state chain with no \(D,D\) delay and fair split probabilities. At \(P\) distinguish \(V,U\) by 0,1. At \(D\) use either 0 or 1, going to \(P\) in both cases. Give a free step the label \(*\). The chain is irreducible and aperiodic by the return lengths two and three at \(P\). Its labeled histories can be retained as states if unique ancestry is wanted.

Let \(p_w=\Pr\{W=w\}\). Some fixed power of the transition matrix is strictly positive, so for every sufficiently long intervening gap, conditional on the initial block, the chance of the same \(w\) is at least \(c_0 p_w\) for a uniform \(c_0>0\). This uses a lower bound on each state probability by a positive constant times its stationary probability. By Jensen, for \(s>1\) and \(L=\lfloor q^h\rfloor\) large,
\[
              E N_h(L,0)^s\ge (c_0 L/2)^s\sum_w p_w^{1+s}.
\]
The sum is bounded below by the corresponding sum from state \(P\) times its stationary mass to power \(1+s\). From \(P\) the [comparison rate](orbit_moments.md#1-all-positive-orders) at order \(1+s\) is exactly the root \(R_s\) above with \(a=b=1/2\). At \(s=129/50\) and \(l=3/2\), (4) is reversed strictly. Hence this moment grows exponentially in the example. The reversal uses rare words with many copies, and is compatible with eventual absence of short returns almost surely. This chain is an example for the abstract rules alone.
