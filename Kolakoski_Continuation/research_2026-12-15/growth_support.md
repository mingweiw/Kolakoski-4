# Low growth, missing words and the interval of eigenmeans

15–16 December 2026

A possible gap in the set of mean digits for stationary eigenmeasures would have a concrete consequence. A whole range of slow trajectories, and every stationary eigenmeasure with mean in that range, would have to omit **the same finite smooth word**. There is a threshold for this obstruction that can also be characterized by typical trajectories in the sense of Baire category.

## 1. The threshold

Use the literal integrations \(I_1,I_2\) and write \(L_j(v,\omega)\) for the length after integrating a finite smooth word \(v\) with the first \(j\) colors of \(\omega\). The order starts at the input word. Define
\[
  m_j(v)=\min_\omega L_j(v,\omega),\quad
  s(v)=\liminf_{j\to\infty} m_j(v)^{1/j},\qquad
  r_*=\sup_{v} s(v),
\]
where the supremum is over all nonempty finite smooth words. In particular \(s(1)=1\). Let \(r_-,r_+\) be the limiting minimum and maximum roots for seed 2, and let \(u\) be the almost sure log growth rate with independent fair colors. These three values exist by the [variational](variational.md) and [fair growth](fair_speed.md) results. All rates below are multiplicative.

A list of colors is **disjunctive** if it contains every finite binary block, using symbols 1 and 2. A residual assertion here holds on a countable intersection of open dense subsets in the ordinary cylinder topology.

**Theorem 1.** One has
\[
               r_-\le r_*\le e^u\le 3/2\le r_+ .
\]
On every disjunctive list, simultaneously for every nonempty finite smooth \(v\),
\[
    \liminf_j L_j(v,\omega)^{1/j}\ \ge r_* .
\]
On a residual set of such lists, for each of these \(v\) the set of all subsequential limits is precisely
\[
                               [r_*,r_+].                      \tag{1}
\]
In particular \(r_*\) is the *minimum* lower rate attainable on disjunctive lists, separately or simultaneously for all these inputs. The lower bound in (1) need not be prescribed in advance by the constant \(r_-\) for unrestricted lists.

**Theorem 2.** Let \(\mathcal R\) be the set of eigenmeans on the whole smooth shift. Thus \(r\in\mathcal R\) if a horizontally stationary probability \(\nu\) satisfies \(A\nu=\nu/r\) for the [linear run derivative](eigenlaws.md). Then
\[
     \boxed{\quad \{r_-\}\cup [r_*,r_+]\ \subseteq\mathcal R
                  \ \subseteq [r_-,r_+] .\quad}                  \tag{2}
\]
For every \(b<r_*\) there is a finite smooth \(z\) with the following properties.

* Every eigenmeasure with \(r\le b\) has \(\nu[z]=0\).
* No trajectory whose lower growth rate is at most \(b\) contains \(z\) in **any** of its finite words, including the input. Even its color list misses a specified finite block depending only on \(z\).
* If the lower rate of \(S^j(1)\) for \(W=221121\ldots\) is at most \(b\), then \(z\) is absent from the whole of \(W\). Here \(S(n)=\sum_{i<n}W_i\).

Consequently if some \(b\) strictly between \(r_-\) and \(3/2\) is excluded as an eigenmean, these same conclusions hold with that \(b\). Neither a strict separation of the thresholds nor an actual gap is asserted.

## 2. Any prescribed word can be forced somewhere

Every finite smooth word \(z\) occurs inside some literal expansion \(I_c 2\) with a finite list \(c\). Indeed the canonical stationary probability \(\rho\) assigns positive mass to \([z]\) by the [trimmed derivative rule](returns.md). Its height-\(j\) cuts have intensity \((2/3)^j\). The probability of a cut strictly inside a specified window of length \(|z|\) is at most \((|z|-1)(2/3)^j\), eventually smaller than \(\rho[z]\). Hence there is an occurrence in one tile. A seed-1 expansion is a prefix of the seed-2 expansion with the same colors.

There are two useful consequences.

1. If \(z\) occurs at any step \(i\) of a trajectory, then
   \(L_{i+j}(v,\omega)\ge m_j(z)\) for all \(j\). Integration maps an occurrence to a contiguous subword, with possible changes of its entering colors. In particular the lower rate is at least \(s(z)\).
2. A block \(2c\) anywhere in the color instructions forces such an occurrence. Immediately after the initial 2 of that block, the current word starts with digit 2. The subsequent instructions \(c\) act on this digit first.

This proves the lower rate for disjunctive lists and the omission assertion for slow paths, choosing \(s(z)>b\). It also gives the inequalities for \(r_*\). Use \(v=2\) for the lower bound and apply the fair growth theorem to every proposed \(z\) for the upper bound. In fact the slow lists can be covered by a proper subshift of finite type. If \(a=1+|c|\), the number of their distinct length-\(j\) prefixes is at most \(2^j(1-2^{-a})^{\lfloor j/a\rfloor}\), by testing disjoint positions. This count concerns paths with low **limiting inferior** rate.

## 3. The generic interval

Fix an input \(v\) and a finite prefix of instructions, with current output \(w\) at step \(i\). All such \(w\) remain smooth by the trimmed derivative test. For each \(\delta>0\) and any lower cutoff on the time one can extend the instructions so that
\[
                 L_{i+j}(v,\omega)^{1/(i+j)}<r_*+\delta .
\]
Indeed \(s(w)\le r_*\), and at arbitrarily large \(j\) one may use a minimizing continuation for that horizon. Thus reaching this open inequality after the chosen cutoff defines an open dense set.

The analogous inequality with \(>r_+-\delta\) is open dense as well. First append color 2, then maximize the expansion of the initial 2 of the new word at an arbitrarily large horizon. Conversely no upper rate exceeds \(r_+\), since each of the original letters produces a subword no longer than the maximal expansion of 2 at that height.

Intersect these sets for all inputs, positive rational tolerances and time cutoffs, and also require every finite block to occur. Each block requirement is open dense. Baire's theorem and the disjunctive lower bound now give the two endpoints. The differences between successive normalized log lengths tend to zero, since a single integration grows length by a factor in \([1,2]\). This fills the interval, proving (1). Category and the fair product probability are distinct ways of describing a typical path. Equality of the two notions of lower rate is open here.

## 4. From one oscillating trajectory to stationary probabilities

Take a list realizing (1) from seed 2. Write \(l_j\) for the successive lengths, and \(\nu_j\) for the law obtained by repeating the current word periodically and choosing a uniform shift. For \(r_*<r<r_+\) put \(w_j=l_j/r^j\). These weights have subsequences tending to zero and others tending to infinity, exponentially along each chosen subsequence.

Take intervals \([a,b]\) tending to infinity on which both endpoint weights are at most \(1/k\) and some interior weight is at least \(k\), with \(k\to\infty\). Every weak limit of
\[
              \frac{\sum_{j=a}^b w_j\nu_j}{\sum_{j=a}^b w_j}
\]
is stationary on smooth rows. Indeed only boundedly many sites at the periodic join can violate a fixed smooth cylinder condition, and \(l_a\to\infty\). For each fixed cylinder the local rule gives
\[
         A\nu_{j+1}=(l_j/l_{j+1})\nu_j+O(1/l_{j+1}).
\]
Use the bounded local start test across joins as in the [eigenmeasure construction](eigenlaws.md). Multiplication by \(w_{j+1}\) turns the main term into \(w_j\nu_j/r\). After summation and normalization the endpoint error is \(O(k^{-2})\), and the remaining error is \(O(1/l_a)\). Thus every limit solves the claimed eigenmeasure equation. Compactness supplies the endpoints for a nondegenerate interval. The extremal realizations \(r_\pm\) and the reverse inclusion in (2) are already proved in the eigenmeasure note, covering the degenerate case too.

## 5. Support and a finite quantitative test

For any stationary eigenmeasure at \(r\), and any nonempty finite smooth \(z\),
\[
                   \boxed{\quad \nu[z]\,m_j(z)\le |z|r^j .\quad}        \tag{3}
\]
Indeed at height-\(j\) starts the top law has intensity measure \(A^j\nu=\nu/r^j\). Count the full expansion from each such start with top word \(z\). Its length is at least \(m_j(z)\), and each physical site can be covered at most \(|z|\) times, since it belongs to just one \(j\)-tile. Stationarity gives (3) by counting coverage at the origin. Thus even \(\limsup m_j(z)^{1/j}>r\) would suffice to force zero mass. In particular every eigenmean of a full-support probability is at least \(r_*\).

The same count on the prescribed row, without any limiting law, gives
\[
   N_z(W[0:n])\,m_j(z)\le |z| S^j(n),                              \tag{4}
\]
where occurrences may overlap. If \(z\) occurs anywhere, fix one \(n\) containing it. Choose \(t\) with \(S^t(1)\ge n\). Then \(S^j(n)\le S^{j+t}(1)\). Taking lower roots gives the claimed implication for \(W\). In particular full occurrence, even once per word, would imply
\[
                 \liminf_j S^j(1)^{1/j}\ge r_* .
\]
With **positive lower frequency** of every \(z\), (4) instead gives \(R_-\ge r_*\) for the uniform lower speed of all prefix-sum chains in [the classical eigenmean interval](eigenlaws.md). These conclusions distinguish a lower rate at one fixed starting position from one uniform over arbitrarily late starting positions.

The implications concern the entire smooth language. They give no proof of universality or of ordinary half-density. The [finite test](growth_support.py) checks forced embeddings, the overlap count in (4), and minimum lengths on small trees. It does not test a limiting growth rate.
