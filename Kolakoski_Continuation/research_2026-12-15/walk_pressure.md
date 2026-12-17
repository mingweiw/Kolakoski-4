# When several walks meet at one site

17 December 2026 · Proposed proof and exact counts for review

Start \(s\) independent fair walks at one site of the **same** integration column. The orientations of the column are themselves independent fair choices, one per level, as in the [information calculation](walk_information.md). What is the chance the \(s\) endpoints coincide? The common site is not specified. With \(p_n^f\) the conditional endpoint law given orientations \(f\), this chance is
\[
                      B_n(s)=E_f\sum_x p_n^f(x)^s .
\]
The sum is over reachable sites. We can also use any real \(s\ge0\), with \(B_n(0)\) the expected number of such sites.

**Theorem 1.** For each integer \(s\ge2\) there is a primitive \(s^2\)-state integer matrix \(K_s\) with
\[
                B_n(s)=\frac{(K_s^n)_{00}}{2^{(s+1)n}} .
\]
For two walks the numerator starts at \(1,4,20\) and satisfies
\[
            a_{n+3}=9a_{n+2}-21a_{n+1}+12a_n .
\]
In particular the probability decays like a positive constant times \((\lambda/8)^n\), with \(5.669079088282<\lambda<5.669079088283\).

**Theorem 2.** For every real \(s\ge0\) the limit
\[
                  \Lambda(s)=\lim_n n^{-1}\log B_n(s)
\]
exists. It is real analytic with strictly positive second derivative, including a one-sided analytic extension at zero. With \(h\) the [entropy of the six-state model](walk_law.md) and \(\varphi=(1+\sqrt5)/2\),
\[
\begin{gathered}
 \Lambda(0)=\log(3/2),\quad \Lambda(1)=0,\quad
 \Lambda'(1)=\log2-h,\\
 \Lambda(2)=\log(\lambda/8),\qquad
 \lim_{s\to\infty}\Lambda(s)/s=\log(\varphi/2).
\end{gathered}
\]
The average over orientations is **inside** the logarithm. A single prescribed column may behave differently.

## 1. A small matrix for each integer order

Two paths once three sites apart can never meet. Retain only configurations of span at most two, with these states.

* State 0 has all \(s\) walks at one site.
* Span one has positive counts \(i,s-i\) at consecutive sites.
* Span two has counts \(i,j,k\) with \(i,k>0\), \(j\ge0\) and \(i+j+k=s\). Record also whether the two successive gap letters agree. The gap letter between consecutive sites is the digit at the earlier one, so it gives the spacing of their two run starts.

There are \(1+(s-1)+2\binom{s}{2}=s^2\) states. For a transition draw the gap word \(g\) uniformly from its two complementary versions. Count the empty word twice. This is legitimate because positions on this level were decided without its final color. Changing that color complements every letter and preserves the recorded type. At the first step use the same factor two for the empty word.

Let starts be the partial sums of \(g\), beginning at zero. From a site of multiplicity \(m\) and start \(z\), place \(l\) at \(z\) and \(m-l\) at \(z+1\) with weight \(\binom ml\). Multiply these weights, add coincident counts and discard spans above two. To get the next type, start the new gap word with color 1. For each letter of \(g\) append the current color, then its opposite if the letter is 2, and flip the current color. After the loop append the current color once. Restrict to the gaps between the first and last occupied positions. This is integration from a shifted cut, with its final overall orientation irrelevant. Sum the weights by output state to obtain the row of \(K_s\). The normalization is \(2^{s+1}\) per layer. The unused final color replaces the artificial first factor two.

Every span-one state occurs after a split at the initial site. From span one with gap 1, counts \(i+j,k\) can give \(i,j,k\) of mixed type by sending all \(k\) to the right. With gap 2 use counts \(i,j+k\), sending all \(i\) to the right, to give the equal type. Conversely every span-one state merges with gap 1, and every equal type merges with gaps \(11\). A mixed type using gaps \(21\) can first move the two extremes inward, with the middle group sent to the right. This gives equal type. The loop at zero proves primitivity.

At \(s=2\) order the states as coincident, adjacent, two apart equal, two apart mixed. Then
\[
                  K_2=\begin{pmatrix}
                  4&4&0&0\\
                  1&3&1&2\\
                  0&1&0&2\\
                  0&0&1&1
                  \end{pmatrix}.
\]
The row starting at zero has form \((a,b,c,2c)\) after each power. The first three entries update to \(4a+b,4a+3b+c,b+2c\). Their characteristic polynomial gives the recurrence. The root interval follows by substitution and monotonicity for arguments above five.

The [integer table](data/walk_moments.csv) gives the Perron roots through \(s=24\). The [program](walk_moments.py) multiplies positive integer vectors, enclosing the root between the minimum and maximum coordinate ratios before rounding outwards at scale \(10^{12}\). It compares the powers with literal endpoint profiles for every orientation list through depth ten. Some resulting rates, rounded for display, are
\[
 \begin{array}{r|r|r}
 s & \text{Perron root} & \Lambda(s)/(1-s)\\\hline
 2&5.669079&0.344415\\
 3&8.356779&0.324758\\
 4&12.633099&0.309805\\
 8&74.413633&0.275526\\
 16&3082.489229&0.250001\\
 24&136032.252762&0.239480
 \end{array}
\]

## 2. Comparing all real orders

Use the trit word law \(q(w)=eM_wp/(16\cdot4^{|w|})\) and put \(Z_n(s)=\sum_{|w|=n}q(w)^s\). Comparing the terminal address with the pair of the orientations and the endpoint gives
\[
                2^{(1-s)n}B_n(s)\asymp_s Z_n(s).                  \tag{1}
\]
Indeed the left side is the power sum for that pair. The power sum for the address is \(2^{1-s}Z_n(s)\). Each record admits at most seven choices of the other, as proved in [§1 of the information paper](walk_information.md). This also handles support sizes at zero.

For a distribution \(a\) on the six hidden states let \(Z_n^a(s)\) be the analogous sum from that initialization, counting only words of positive probability. Uniformly in \(n,a\),
\[
                         Z_n^a(s)\le C_s Z_n(s).                  \tag{2}
\]
The distribution after three unobserved steps from state 1 is positive on every state, hence dominates \(a\) up to a fixed factor. Sum over the 27 prefixes of length three and use the power inequality for splitting a mass. Finally \(Z_{n+3}(s)\le C'_s Z_n(s)\) by splitting at the other end. At \(s=0\) (2) is immediate. Conditioning on the first \(n\) letters therefore gives \(Z_{n+m}\le C_s Z_n Z_m\). Subadditivity after multiplying by this constant proves existence of the finite limit
\[
                       P(s)=\lim_n n^{-1}\log Z_n(s).
\]
It also gives \(Z_n(s)\ge C_s^{-1}e^{nP(s)}\). By (1), \(\Lambda(s)=P(s)+(s-1)\log2\).

## 3. A power series from the first reset

Let \({\cal R}\) consist of the strings ending at their **first** completed \(0202\). A string with no occurrence belongs to \({\cal D}\), including the empty string. Set
\[
      F_s(z)=\sum_{w\in{\cal R}}q(w)^s z^{|w|},\qquad
      G_s(z)=\sum_{w\in{\cal D}}q(w)^s z^{|w|}.
\]
Parsing into disjoint complete pieces followed by a residual gives a formal identity
\[
                    \sum_{n\ge0} Z_n(s)z^n=\frac{G_s(z)}{1-F_s(z)}.       \tag{3}
\]
After the pattern the state is always 1, so no overlap correction is required.

**Exponential bound for missing a reset.** Sample a length \(n\) word with probabilities proportional to \(q(w)^s\). After any prefix with \(m\ge7\) letters left, there is a probability at least \(c_s>0\) of seeing a reset in the next seven places, uniformly in the prefix and in \(m\). To prove this, take the posterior hidden distribution for the prefix under \(q\). By positivity after three steps there is a choice of three trits followed by \(0202\) with conditional probability at least some fixed \(\delta>0\). After it, the remaining word starts from state 1. Ignoring the common weight of the prefix, this contributes at least \(\delta^s Z_{m-7}(s)\) to the sum. The total is at most \(C_s Z_m(s)\) by (2), hence at most a constant times \(Z_{m-7}(s)\) by the bounded cost of extending seven steps. This proves the claim.

Consequently the terms of \(G_s\) at length \(n\), and also those of \(F_s\) by testing groups in the first \(n-1\) positions, are bounded by \(C e^{-cn} Z_n(s)\) before multiplication by \(z^n\). Both series converge in a larger disk than \(|z|\le e^{-P(s)}\). They also converge locally jointly in complex \(s,z\) there since \(4^{-|w|}\le q(w)\le1\). At the positive boundary \(z=e^{-P(s)}\) the left side of (3) diverges by the lower bound for \(Z_n\). Thus
\[
                       \sum_{w\in{\cal R}} q(w)^s e^{-P(s)|w|}=1.        \tag{4}
\]
The root is simple because lengths are positive. The analytic implicit function theorem gives the claimed analyticity. For clarity, the positive root of (4) in \(z\) is unique, and \(P\) is continuous by the uniform log probability bound. At zero use the extension from (4).

Under the probability weights in (4) put \(R=-\log q(w)\), \(L=|w|\). Twice differentiating gives
\[
         P'(s)=-E_s R/E_s L,\qquad
         P''(s)=E_s(R+P'(s)L)^2/E_s L>0.
\]
The two length-five pieces of different probability in the [normal limit proof](walk_information.md) ensure strict positivity. At \(s=1\) these are the actual first-piece probabilities, giving \(P'(1)=-h\). Also \(P(0)=\log3\) and \(P(1)=0\). Finally the largest \(q(w)\) is within constant factors of \(F_{n+1}/4^n\) by the sharp Fibonacci bounds in that paper. Bound \(Z_n(s)\) between this largest probability to power \(s\) and \(3^n\) times that power. Taking the two limits gives the last formula of Theorem 2.

The reset calculation and the finite collision matrices give two descriptions of the same real function at the positive integer orders. They give no independence assumption for an actual walk on a prescribed hierarchy.
