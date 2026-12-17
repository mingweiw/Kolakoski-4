# Ancestry counts and sums of powers of positions in every smooth interval

https://chatgpt.com/space/page_424f4fb8a6f48191b45882e8148fc526

**An unconditional bound for the classical word.** At a site of a smooth row, number the trits in its run ancestry from $j=1$ at the bottom to $h$ at the top. They specify a singleton U, first child L or second child R. For any fixed integer $d\ge0$ put

```math
 V_d=\left(\sum_{j=1}^h j^r\,1_{\{t_j=U\}},\
            \sum_{j=1}^h j^r\,1_{\{t_j=R\}}\right)_{r=0}^d.
```

On **every** interval of $N$ consecutive sites, take $h=\lfloor(\log_2 N)/2\rfloor$ and sample the site uniformly. Then

```math
 \Pr\{V_d=g(\text{lower address})\}\le C_d h^{-(d+1)^2}. \tag{1}
```

Here $g$ is any prediction from the digit and up to $\lfloor h/2000\rfloor$ lowest trits. The prediction may be chosen after seeing the interval. A list of at most $m$ predictions multiplies the bound by $m$. The moments for L are determined by the other two. This applies in particular to all prefixes and translated intervals of $221121\ldots$.

For counts alone the exponent is one. Including sums of positions gives four, and including sums of squares gives nine. These are bounds for the joint event. The argument provides no cancellation for the unweighted digit sum.

# The stronger Fourier statement

Use $e(x)=\exp(2\pi i x)$ and $\|x\|_{\mathbb T}$ for distance to an integer. Write

```math
 P(j)=\sum_{r=0}^d a_r j^r,\qquad Q(j)=\sum_{r=0}^d b_r j^r,\qquad
 \Delta_D=\min\left\{1,\max_{0\le r\le d}h^r
    \max\left(\mathrm{dist}(a_r,D^{-1}\mathbb Z),
              \mathrm{dist}(b_r,D^{-1}\mathbb Z)\right)\right\}.
```

For some integer $D=D(d)$ and positive constants $c,C$ depending only on $d$, the following holds on every seed-two tile of height $h$, in arbitrary entering colors. Use its uniform leaf law. For $|F|\le1$ depending on the type and offset of the bottom $k$-tile, $k\le h/1000$,

```math
 \left|E F e\left(\sum_{j=1}^h
   P(j)1_{\{t_j=U\}}+ Q(j)1_{\{t_j=R\}}\right)\right|
 \le C\exp(-c h\Delta_D^2). \tag{2}
```

No bound for the size of $D$ is needed. This statement allows a finite set of rational frequencies where the estimate is trivial. For example, $j^2-j$ is always even, so some lattice qualifications are essential. In degree zero the [full joint character estimate](https://chatgpt.com/space/page_b9417c9e83dc8191946c74acfa9a3af0) already gives $D=1$.

The new point is that one cannot simply replace a constant weight by its value at the current height. Two paths may acquire the same number of right turns at different heights. Instead we keep the entire integer linear combination of shifts produced by each short comparison, and show that failure of enough comparisons forces both coefficient lists into a small rational neighborhood.

# An elementary inverse estimate for polynomials

Fix $\rho>0$ and degree $d$. Suppose a polynomial $A(j)=\sum c_r j^r$ satisfies $\|A(j)\|_{\mathbb T}\le\epsilon$ at $\rho h$ or more integers $1\le j\le h$. For all sufficiently large $h$ and small $\epsilon>0$, depending only on $\rho,d$, there is a positive integer $q\le C_{\rho,d}$ with

```math
 \|q c_r\|_{\mathbb T}\le C_{\rho,d}\epsilon h^{-r}
 \qquad(0\le r\le d). \tag{3}
```

First, if $\|k x\|_{\mathbb T}\le\eta$ on a positive fraction of $1\le k\le h$, two such indices differ by a bounded positive $q$, giving $\theta=\|qx\|_{\mathbb T}\le2\eta$. If $\theta=0$ we are done. Otherwise partition into classes modulo $q$. In each class the lifted sequence advances by $\pm\theta$. At most $(h\theta/q+3)(2\eta/\theta+1)$ entries can lie in the indicated neighborhoods, by counting the integer centers met and the visits per center. Summing the classes gives $O(h\eta+q\eta/\theta)$. Thus $\theta=O(\eta/h)$ for sufficiently small $\eta$.

Now induct starting with constants. Among positive shifts $k\le h$, at least $c_\rho h$ have at least $c_\rho h$ pairs of good indices $j,j+k$, by counting all pairs and using the upper bound $h$ per shift. Apply induction to $A(j+k)-A(j)$, of degree at most $d-1$, with error $2\epsilon$. Use one common multiple of the bounded denominators. For a fixed bounded positive integer $q_0$ this gives

```math
 \|k q_0 d c_d\|_{\mathbb T}\le C\epsilon h^{1-d}
```

on the indicated shifts. The preceding linear estimate makes $c_d$ within $O(\epsilon h^{-d})$ of a rational with bounded denominator $q_1$. Subtract that rational times $j^d$, multiplying by $q_1$, and discard the remaining degree-$d$ term at a cost $O(\epsilon)$ on the full interval. Induction on the remaining polynomial proves (3).

# Two independent tests determine both polynomials

Let $S$ denote the shift of the argument by one. Every comparison used below has phase

```math
 A(S)P(j)+B(S)Q(j), \tag{4}
```

where $A,B$ are integer Laurent polynomials from a fixed finite list. Its total coefficients are the pair $(A(1),B(1))$. These are exactly the differences obtained by counting the two kinds of steps with constant weights.

Suppose two tests with linearly independent total coefficient pairs each have phase within $\epsilon$ of an integer on a positive fraction of heights. The two sets of heights can be disjoint. By (3) each test polynomial has coefficients within $O(\epsilon h^{-r})$ of rationals with bounded denominators. On degree-at-most-$d$ polynomials the shift matrix is triangular with diagonal one. The joint coefficient map of the two tests, ordered by descending degree, is block triangular with diagonal blocks given by the two total coefficient pairs. Its inverse is a fixed rational matrix. The error at degree $r$ is a fixed linear combination of errors at degrees at least $r$, hence $O(\epsilon h^{-r})$. It follows that **both** $P,Q$ have coefficients this close to rationals of a bounded common denominator.

# Which comparisons are available

We use two proved ingredients with their finite certificates, the [singleton comparison](https://chatgpt.com/space/page_99ed032b08608191a7be5e8a9c13d5c0) and the [four-site comparison with both trits](https://chatgpt.com/space/page_b9417c9e83dc8191946c74acfa9a3af0). The following explains precisely what is reused from those proofs and why the arithmetic change is allowed.

A window comprises $n=10000$ upward steps, extended by nine lower steps for the witnesses. At any common prefix in the retained window comparison, the direct path has a sibling on the comparison side, while the competing path has a different run there. The identical current tile $x$ and the common outward digits obtained in the next nine descents provide comparisons at equal heights between the two realizations. If a tested witness has nonnegligible physical share, its internal weighted sum has identical direction in both realizations. This remains true for (2), because its height, type, lower weights and terminal test are the same. Dividing out the direction at $x$ therefore compares the two path multipliers relative to $x$. Taking a quotient of two such comparisons is also allowed.

Each relative comparison consists of differences of sums of individual edge phases from that window. The trit at height $j+i$ contributes $0$, $P(j+i)$ or $Q(j+i)$. Thus (4) holds for the **actual** paths, with shifts bounded by $n+9$ and bounded integer coefficients. Even when the formal neighbor calculation cancels unspecified integer counts, one must retain all individual edges for (4). There are only finitely many possible tests. We need just the following three families.

1. In the singleton proof, a consecutive pair with the specified sibling flag has total pair $(\pm1,0)$ on the right and $\pm(1,-1)$ on the left. This uses that the two paths each add one right turn before precisely one adds a singleton, in the outward reading convention.

2. In the joint proof use the first rule, called mode 2, throughout. Its single-witness or paired tests have right-turn difference of absolute value one or two. The additional consecutive-pair tests on the left have total pair $\pm(1,-1)$. Thus **every** test in this family has second coordinate nonzero. The original restriction on the weight near $-1$ was used to guarantee phase separation for that rule. We test separation directly here.

3. Reverse the reading direction in the joint proof. A common factor at each height can be removed, changing the polynomials to $P-Q,-Q$. Thus the pairs from item 2 become $(a,-a-b)$ with $b\ne0$. None is parallel to $(1,-1)$. The lower test is relabeled by reversing the marked lower tile.

The jump labels and free counts in the joint proof only select which tests and charges apply. They use the unweighted counts and still obey the same integer rules. In particular we never equate two shifted phase polynomials just because their total coefficients coincide.

# Proof of the exponential estimate

If (2) fails for every $D$, choose examples indexed by $\nu$ with $D_\nu=\nu!$, $C=e^\nu$, $c=1/\nu$ violating it. Then $\Delta=\Delta_{D_\nu}>0$, $h\Delta^2\to\infty$, and the negative log modulus of the normalized sum is $o(h\Delta^2)$.

Use the path change of probability in the two cited proofs. Write $S_x$ for the sum in tile $x$ using only its internal edges and the terminal test. The new probabilities $P_*$ of children are proportional to $|S_y|$, with $\rho_x=|S_x|/\sum_y|S_y|$. With $Q_*$ the physical descent law and $k_0=\max(k,360)$ the stopping height, the same telescoping gives

```math
 D(P_*\Vert Q_*)+\sum_x P_*(x)(-\log\rho_x)=o(h\Delta^2)
```

where the sum runs over nonterminal path nodes. Indeed their sum is bounded above by the assumed cost at the root. The argument uses only that the edge factors have modulus one. The conditional expected squared error of a direction after transporting it one level is $2(1-\rho_x)$.

Use the same retention step. Averaged over window locations, the conditional total variation of the extended window descent tends to zero, and the expected sum of its direction losses is $o(\Delta^2)$. This follows from the chain rule since its width is fixed. Take $\alpha,\eta$ tending to zero sufficiently slowly. Except for windows of vanishing mean probability, the conditional variation is below $\alpha\eta/2$ and the conditional expected loss is $o(\alpha\eta\Delta^2)$. Every subtile of physical share at least $\alpha\eta$ then has transported direction within $o(\Delta)$ of the root direction by the squared error bound and Cauchy–Schwarz. Discard marked lower tiles of share below $\alpha$, at mean cost at most $2^n\alpha+o(1)$. Thus each comparison using only witnesses of length at least $\eta$ times that of $x$ would give a phase within $\epsilon_\nu=o(\Delta)$ of an integer. Choose a single positive error bound covering all comparisons, including quotients. It may be chosen before deciding which family to use, since there are finitely many and the paths have the same weights up to relabeling under reversal.

Pass to a subsequence on which the fraction of heights where each possible test is within $\epsilon_\nu$ of an integer converges. Call a test frequent if its limiting fraction is positive. By the two-test argument, any two frequent tests have parallel total pairs. Otherwise a bounded denominator would divide $\nu!$ eventually, giving $\Delta\le O(\epsilon_\nu)=o(\Delta)$.

At least one entire family therefore contains **no frequent test**. Use item 1 if it contains none. If a frequent test there has pair parallel to $(1,0)$, use item 2. If its pair is parallel to $(1,-1)$, use item 3. Discard all window locations meeting an exceptional height for any test of that chosen family. Their fraction tends to zero because the window length and the list of tests are fixed. In each remaining window, every required test forces one of its witnesses to be missing or short. Otherwise it would have met the error bound defining the exceptional set.

# The entropy contradiction

For clarity, the estimates from the two comparison proofs now apply with the same constants. At fixed height $m$, the lower type and the $n$ upward trits are equivalent to the upper type and marked position of that lower tile. Thus the mean conditional entropy per trit given the lower type is at least

```math
 \log(1.49992)-\frac{\log(1.50008/1.49992)+\log2}{999}-o(1)
 >0.4046-o(1).
```

The estimate uses path entropy from the length bounds and the telescoping of the type entropies, independent of edge phases. The mean relative entropy to the reference path law per step has upper limit below $0.000107$.

For the upper bound, the retained records and rejection indicator cost at most $0.0056+o(1)$ per trit. The additional discarded locations cost $o(1)$ even at the full price $\log3$ per trit. The short-witness implications used for the charges are exactly those just proved. All remaining estimates involve only probabilities, the unweighted collar geometry and the certified inequalities. In particular the binary hole overlap maxima are $66.9375$ and $77.3125$, respectively. The reference-law costs and pressure bounds give the following upper limits, in the notation of those proofs.

| Chosen comparison | Price including boundary term | Remaining witness cost | Total including records |
| --- | ---: | ---: | ---: |
| Singleton | 0.235 | 0.152 | 0.3926 |
| Joint mode 2 or its reversal | 0.222 | 0.169 | 0.3966 |

The global pressure inequality is applied in just **one** family on the entire tile. There is no assumption about local entropy in subintervals of heights. Both upper limits contradict the lower bound. This proves (2).

# From Fourier estimates to prediction

The integral over one coefficient $x$ of $\exp(-c' h^{2r+1}\mathrm{dist}(x,D^{-1}\mathbb Z)^2)$ on the unit circle is at most $C_{d} h^{-r-1/2}$ by summing over the $D$ centers. Where $\Delta_D=1$ we can use $Ce^{-ch}$. Else its square dominates the average of the squared scaled distances. Integrating (2) in all coefficients therefore costs at most

```math
 O_d\left(\prod_{r=0}^d h^{-2r-1}\right)
 =O_d(h^{-(d+1)^2}).
```

Fourier inversion allows the negative phase of the predicted vector as $F$, giving (1) on tiles. A list follows by a union bound.

For an interval, two clipped $h$-tiles cost at most $2^{h+1}/N$. By the length bounds in the singleton proof and the absence of triples among the drivers, there are $O(N\cdot1.49992^{-h}+1)$ complete tiles. A unary tile with at least $h/2$ initial singleton steps has length $O(1.50008^{h/2})$, so their total fraction is exponentially small in $h$. Every other tile reduces to a binary seed with at least $h/2$ levels, with a fixed additive contribution to the prediction from the removed top steps. Numbering from the bottom keeps all remaining indices unchanged. This proves the stated interval version, and also the corresponding Fourier bound since the shorter scale in $\Delta_D$ loses at most a factor $2^d$.

# A residue consequence

Take a modulus $m_r$ for each pair of degree-$r$ coordinates, each coprime to $D$. When $m_r=o(h^{r+1/2})$ for every $r$, the vector of residues approaches the uniform product law in total variation jointly with the actual lower address, meaning that address keeps its own marginal and becomes asymptotically independent of the residues. Indeed the sum of the nonconstant Fourier bounds controls this distance by duality over $F$. Multiplication by $D$ permutes residues for each modulus. For frequencies below the cutoff $\Delta_D=1$ the Gaussian sums in each coordinate are bounded by

```math
 1+2\sum_{j\ge1}\exp\left(-c_d h^{2r+1} j^2/(D m_r)^2\right)=1+o(1).
```

Take their product and subtract the constant term. The other frequencies cost exponentially little even after multiplying by the polynomial number of modes.

All these bounds concern information in the upper trits. At the constant character the right side of (2) need not be small. The proof gives no estimate for the mean digit at that character.
