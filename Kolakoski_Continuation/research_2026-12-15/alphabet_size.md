# How many letters would a morphic presentation require?

16 December 2026 · Proposed proof for review

We count letters in **any** finite substitution generating the classical \(W=221121\ldots\) or \(K=1W\). Its substitution steps can be unrelated to the actual runs. An arbitrary final output morphism is allowed, including empty images, provided the encoded prefixes grow without bound. This gives a different question from the [size of a presentation that follows the runs](finite_keys.md).

The [cycle-space and junction argument](twelve.md) strengthens the alphabet bound to **twelve** using the two interval estimates. The degree and cycle restrictions here are its first step.

## 1. A dimension bound for each cycle of ergodic laws

Suppose a presentation on \(D\) used letters exists. The [finite-cycle theorem](finite_cycles.md) shows that the ergodic probabilities carried by the bilateral hull form finitely many cycles under differentiation. For an ergodic probability \(e\), let \(\lambda(e)\) be its mean digit in \(\{1,2\}\). For each cycle \(C\), put
\[
     s_C=|C|,\quad
     \beta_C=\prod_{e\in C}\lambda(e),\quad
     r_C=\beta_C^{1/s_C},\quad
     d_C=[\mathbb Q(\beta_C):\mathbb Q].
\]

**Theorem.** Each \(r_C\) is a real algebraic integer dominating the absolute values of its conjugates. Moreover
\[
            \boxed{\quad D\ \ge\ \sum_C s_C d_C .\quad}           \tag{1}
\]
Each summand is at least the degree of \(r_C\). All cycles with positive mass in a prefix limit have the common speed \(r\) of the finite-cycle theorem. If the ordinary digit mean fails to exist, there is a contributing cycle of length \(s\ge2\) and
\[
                     D\ge 1+s[\mathbb Q(r^s):\mathbb Q].          \tag{2}
\]
The extra letter in (2) matters for the small cases.

There are two substitutions in the proof. One is the arbitrary presentation whose alphabet we are bounding. The other is the (possibly much larger) substitution on infinite keys whose existence follows from [the morphicity criterion](complement_criterion.md).

### Algebraic integrality for all the cycles

Use the key substitution with column incidence matrix \(M\), where column \(x\) counts the children of type \(x\). The key at a site is determined by a finite raw word starting there. In fact a fixed forward window determines the parity, by the absence of odd-shift coincidences above a fixed length. Expanding that window starting with the prescribed color supplies at least as many sites. Repeating gives every future parity. Thus keys extend as continuous labels to the bilateral hull, with exactly their true expansion rules. These assertions can also be checked on each finite block by copying a sufficiently long context from \(W\).

Write \(z_e\) for the probability vector of keys. Let \(e'\) be any ergodic law, and \(e\) its differentiated law. Sampling the beginnings of runs in \(e'\) gives the parent row with law \(e\). At those beginnings the parent color is the first child digit. It agrees with the prescribed parity rule at the corresponding site of the differentiated row, by copying a finite context into \(W\) and using the same rule at its true parents. Counting all children with intensity \(1/\lambda(e)\) gives
\[
                           M z_e=\lambda(e) z_{e'} .
\]
Consequently \(M^{s_C}z_e=\beta_C z_e\). Restrict to the positive support of \(z_e\), which has no images leaving it under this power. The restricted nonnegative integer matrix has spectral radius \(\beta_C\) by its strictly positive eigenvector. Every conjugate of \(\beta_C\) is also an eigenvalue there. This proves the algebraic assertions, including those for the positive root \(r_C\). The matrix argument applies also to cycles that have no mass in any prefix limit.

## 2. Which laws are seen by a general substitution?

Return to the given presentation \(\tau(\sigma^\infty(A))\). Take a common power of \(\sigma\) so that its nonzero irreducible diagonal blocks are primitive. Every used letter still occurs in an iterate of \(A\), since the initial words are nested. Ignore classes that never reach a nonempty output. Write
\[
                   N_n(x)=|\tau\sigma^n(x)|.
\]
As in [the growth calculation](macro_repeats.md), each growing letter has \(N_n(x)\sim c_x n^{b_x}\alpha_x^n\), \(c_x>0,\ \alpha_x>1\). Bounded letters have eventually periodic outputs. For a growing letter \(\alpha_x\) is the largest accessible Perron root reaching output, and \(b_x+1\) is the greatest number of blocks of that root along an accessible path to output. These statements follow from the product of block resolvents, with no cancellation of the positive leading projections. The exclusion of unbounded purely polynomial growth uses the bounded powers of the classical word.

Call a primitive class with Perron root \(\alpha>1\) **terminal at its rate** if it reaches no other contributing class of root at least \(\alpha\). Smaller growing classes may be accessible.

**Lemma.** Each such class \(B\) has a single limiting law \(\nu_B\) in the long output words from its letters, and every cylinder probability of this law belongs to \(\mathbb Q(\alpha)\). Every ergodic law of the bilateral hull equals one of these \(\nu_B\). For the ergodic laws contributing to prefix limits, one can restrict to classes of the initial growth rate \(\alpha_A\).

Here and below, a limiting law of a long block means the limiting frequencies of all fixed finite words, ignoring the two ends. These are invariant laws on the hull since end effects vanish.

**Proof of the first assertion.** For a fixed nonempty output word \(w\) the vector \(f_n\) of its internal occurrence counts in the letter images obeys
\[
                         f_{n+1}=B_0^{\,T} f_n+b_n ,
\]
where \(B_0\) is the column incidence matrix of the powered presentation. The joining counts \(b_n\) are eventually periodic integers. For each letter store the prefix and suffix of length at most \(|w|\) of its output and its length truncated there. This finite tuple updates deterministically by concatenation. It decides all occurrences crossing joins, counting a window spanning several joins just once, also in the presence of empty images. Thus the generating functions are rational over \(\mathbb Q\), with the extra poles from \(b_n\) on the unit circle. The length vector has the same recursion without \(b_n\).

On a class terminal at its rate, the leading pole is simple at \(1/\alpha\), and all other contributions are \(o(\alpha^n)\). The coefficient of \(\alpha^n\) belongs to \(\mathbb Q(\alpha)\) by evaluating the rational function after cancelling \(1-\alpha z\), with zero allowed. On that class both leading coefficient vectors lie on the same Perron line of the transposed block because contributions from lower blocks have smaller rate. Dividing word counts by lengths therefore gives one common cylinder probability in the claimed field.

**Reduction of the other letters.** Fix a growing letter \(x\) and write \(\alpha=\alpha_x,\ b=b_x\). Partition its \(n\)-th output at an intermediate level as the \(k\)-th outputs of letters of \(\sigma^{n-k}(x)\). First let \(n\) tend to infinity at fixed \(k\), then increase \(k\). The number of copies of any contributing letter \(y\) in \(\sigma^m(x)\) is \(O(m^b\alpha^m)\). Indeed a fixed further number of steps gives positive output from that letter. Thus the limiting upper mass from all letters with \(\alpha_y<\alpha\), including bounded letters, tends to zero as \(k\to\infty\).

If \(y\) can reach a block of rate \(\alpha\) strictly downstream from its own class, its count is \(o(m^b\alpha^m)\). In the block path formula every path ending at \(y\) can still append at least one more class of root \(\alpha\). It has therefore used at most \(b\) such classes, or has strictly smaller exponential rate. This leaves only letters in classes terminal at rate \(\alpha\). The proportion of windows crossing joins of the retained \(k\)-blocks is \(O_w(\alpha^{-k})\), by the same count bound, apart from the already discarded mass. Therefore every limiting row law of the outputs from \(x\) is a convex combination of the finitely many corresponding \(\nu_B\).

Now take a generic long segment for any ergodic law on the hull and copy it into the output. Partition by fixed \(n\)-th letter images, losing at most two partial blocks. The gaps of bounded output between growing blocks have bounded total length uniformly in \(n\), by [the gap proof](finite_cycles.md#1-only-finitely-many-ergodic-probabilities-are-needed). For each fixed window length the omitted proportion from gaps and joins tends to zero as \(n\) increases. Thus the ergodic law belongs to the convex hull of the \(\nu_B\), by compactness and the preceding reduction, and extremality gives equality with one of them.

Finally a prefix of length \(l\) fits into the least initial image of length \(N_n(A)\ge l\), and \(N_n(A)=O(l)\) since successive ratios are bounded. In the intermediate partition of this whole image, all the negligible parts are still negligible for that prefix. At most one additional \(k\)-block is cut, negligible as \(n\to\infty\) at fixed \(k\). Every prefix limit therefore belongs to the convex hull of the \(\nu_B\) of rate \(\alpha_A\). To extract its individual ergodic laws, one needs the additional fact that these \(\nu_B\) are ergodic. We prove it next.

For a class terminal at its rate, almost all the mass of a long iterate is in whole \(k\)-blocks of that class in the iterated limit just used. For a fixed cylinder function, all such \(k\)-blocks have averages within \(o_k(1)\) of the same value. For a window of length \(l\) averaged over starting sites, the expected fraction of discarded sites is bounded by their proportion up to end errors. At most two partial \(k\)-blocks cost \(O_k(1/l)\), and internal join errors cost \(O_w(\alpha^{-k})\). Pass first to the infinite output law at fixed \(l,k\), then let \(l\) and finally \(k\) tend to infinity. The mean absolute deviation of the window average from the common value tends to zero. This for all cylinders proves ergodicity and completes the lemma.

## 3. Counting disjoint classes

The cylinder field of any law \(e=\nu_B\) contains the probabilities of **all its derivatives**. The probability of a given word at run starts is a finite sum of ordinary cylinder probabilities divided by the run-start intensity. One needs only finitely many sites since runs have length at most two. Iterating gives the assertion. Hence \(\beta_C\) belongs to \(\mathbb Q(\alpha_B)\) for every class chosen to realize a law of \(C\). Its degree \(d_C\) is at most the degree of \(\alpha_B\), which is at most the number of letters of \(B\). Distinct laws require distinct primitive classes. This proves (1).

If a prefix limit gives positive weight to \(e\), its normalized derivative is again a prefix limit, by reading the complete runs and dropping a possible partial end run. The weight on the derivative of \(e\) stays positive. Thus the full cycle contributes, and by the lemma all its laws have distinct classes of root \(\alpha_A\). If all contributing cycles were singletons, all their digit means would equal \(r\) by [the common-speed theorem](finite_cycles.md). All prefix means would then converge. So nonconvergence gives a contributing cycle of length at least two. None of the corresponding classes can contain \(A\), since \(A\) reaches the others of the same rate. This proves (2).

## 4. Numerical consequences

Here are the implications of [the arithmetic tests](perron.md). We indicate the precision of the input to each one. Write \(I_Q=[3/2-1/(2Q),3/2+1/(2Q)]\).

* Already \(r\in I_{8192}\) excludes every presentation on at most six letters. The argument needs only the norm of \(2r-3\).
* With \(r\in I_{32000}\), any presentation needs **at least eight letters**, and **at least eleven if the ordinary frequency does not exist**. Indeed the degree of \(r\) is at least eight, and \(s[\mathbb Q(r^s):\mathbb Q]\ge10\) for \(s\ge2\). Apply (1) and (2). An eight-letter presentation would be primitive after powering. Otherwise some letter would remain outside the single class requiring those eight letters. If all eight belong to it, primitivity of that powered block is precisely the assertion.
* The degree-eight possibility has only [38 candidates](data/perron_eight.csv), all nonunits with negative trace. In particular if the ordinary fraction of twos exists and is algebraic of degree at most seven, or of degree eight but not given by a listed root minus one, neither \(W\) nor \(K\) is morphic. The same holds for a transcendental fraction. In each excluded case the [morphicity criterion](complement_criterion.md) gives unbounded complementary pairs and odd-shift repetitions, and the [complexity dichotomy](linear_complexity.md) gives \(P_W(n)/n\to\infty\).
* With the [smooth-language interval](fixed_cost.md) \(I_{28000}\), **every** cycle costs at least eight letters by (1), and a cycle of length at least two costs at least ten. Thus a presentation with at most fifteen letters forces just one cycle. With the two interval bounds together, it also forces linear complexity.

### Why a small alphabet forces linear complexity

Suppose \(D\le15\). Use the powered presentation of §2. There is one cycle \(C\) of length \(s\). It contributes in full. Write \(\alpha=\alpha_A\) and \(d=d_C\). The \(s\) chosen classes of rate \(\alpha\) each need at least \(d\) letters. An additional class of that rate costs at least \(d\), even if it lies upstream, by the field degree of \(\alpha\). Any growing letter with smaller growth rate also requires an additional class of at least \(d\) letters. Indeed follow it to a class terminal at its rate. That class gives a law of the same cycle and the field argument applies to it.

If \(s=1\), then \(d\ge8\), so neither possibility can occur. If \(s\ge2\), the ordinary mean cannot exist here. Otherwise the limits of the digit means in the initial images would give \(r\in\mathbb Q(\alpha)\), by taking the leading coefficients of the two rational generating functions for length and sum. The pole may have higher order, which still gives coefficients in the same field. This would require at least eight letters in **each** of two classes.

In the latter case, the primitive class containing \(A\) must have internal radius strictly smaller than \(\alpha\). To prove this, suppose its own radius is \(\alpha\). Among all accessible letters only those in this initial class can have output lengths of order \(n^{b_A}\alpha^n\). A path leaving the class has already used one of the maximal-rate blocks. On the class, lengths and digit sums of that order both have their leading vectors on the same Perron line, since all downstream inputs to the recursion have smaller order. Thus all the leading blocks have one limiting digit mean. Every prefix fits inside the least covering initial image. Subdivide that image a fixed \(l\) levels from the top. At fixed \(l\) the lower-order blocks have negligible total mass as the image level tends to infinity. The one cut block costs a relative \(O(\alpha^{-l})\) by the length asymptotics and the bounded ratio of successive covering lengths. Letting \(l\to\infty\) gives convergence of the ordinary mean, a contradiction.

So \(A\) is a further letter outside all classes of maximal rate. If it belongs to a smaller internal class it still reaches the maximal ones, hence cannot belong to a class terminal at a smaller growth rate. Either extra possibility in the first paragraph would therefore cost at least \(1+(s+1)d\) letters. This exceeds fifteen. Indeed \(sd\ge10\), the [power tests](perron.md) also exclude \(d=2\) at \(s=5,6\), and \(d=1\) requires \(s\ge18\).

We have proved that all growing letters have the same exponential rate with no polynomial prefactor. Their level-\(j\) lengths are uniformly comparable to \(\alpha^j\); the bounded gaps have uniformly bounded lengths. At a level where each growing image has length at least \(n\) and at most a constant times \(n\), a length-\(n\) window uses at most two of these images and the intervening or bordering bounded gaps. There are only a bounded number of such configurations at each level and \(O(n)\) offsets. This proves the claim.

## 5. An obstruction from the determinant of the key substitution

The incidence matrix \(M\) of the compatible presentation is **totally unimodular**. Multiply each row by a sign according to the first entering color on that child. A column for a 1 has one nonzero entry. A column for a 2 has two entries with opposite signs since the children occupy consecutive positions. Every square submatrix of this signed matrix has determinant \(0,1\) or \(-1\). Expand along a column with at most one entry, or, when all columns have two, sum the rows to get zero. Row sign changes preserve the assertion.

The common contributing speed \(r\) is an eigenvalue of \(M\). For example take a positive linear combination of the \(z_e\) around its cycle, weighting successive laws so that multiplying by \(M\) scales the combination by \(r\). The consistency condition is exactly \(r^{s_C}=\beta_C\).

Consequently if \(r\) has degree eight, \(M\) must be singular. Otherwise \(\det M=\pm1\) would make \(r\) an algebraic unit, contrary to the degree-eight list. There is a combinatorial way to express this restriction. Make a graph with one vertex per used key and one extra ground vertex. For every 2 join the two child keys. For every 1 join its child to ground. The signed incidence matrix with the ground row deleted agrees with the signed \(M\), up to column signs. This graph has one fewer edge than vertices. Nonsingularity is equivalent to being a tree, by the usual leaf elimination or the row sum on any component missing ground. Thus in the degree-eight case the graph is disconnected and contains a cycle.
