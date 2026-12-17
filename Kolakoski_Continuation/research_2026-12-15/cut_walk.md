# A balanced walk that concentrates on few sites

17 December 2026 · Computer-assisted proof for review

The classical Kolakoski word is \(K=1W\), with \(W=22112122\ldots\). Number \(W\) from zero and let \(S(i)=\sum_{j<i}W_j\). At each positive index \(i\), take one of two steps with equal probabilities,
\[
                     i\longmapsto S(i)-1\quad\text{or}\quad S(i).
\]
These are the two sides of a run boundary. They are also the two [cut conventions](relative_lengths.md) used for observing the word. The digits there are opposite. Consequently the digit seen after **each** step is a fresh fair choice of 1 or 2, irrespective of the starting index or any earlier choices. The parities of the visited indices are also independent fair bits, considered separately.

Start at 1. The sites reachable at step \(n\) form precisely
\[
                         1,\ldots,S^n(1),
\]
where powers denote iteration. Thus \(2^n\) paths, spelling **every binary word once** in the successive visited digits, give an exactly balanced sampling of this entire prefix. How close is the sampling to uniform on its sites?

**Theorem 1.** The total variation distance tends to **one exponentially fast**. More precisely, the endpoint law \(p_n\) and the uniform law \(u_n\) on the reachable sites satisfy
\[
  1-\|p_n-u_n\|_{\rm TV}
      =\sum_x\min(p_n(x),u_n(x))
      \ \le\ C(1480/1483)^{n/13}.                                 \tag{1}
\]
For any \(1.480<r<1.483\), some set of at most \(r^n\) sites has probability at least
\(1-C(1.480/r)^{n/13}\), while the prefix has at least \(c\,1.483^n\) sites.

The constants are absolute. The same bound (1) holds for **any** probability law \(p_0\) on a finite set of \(m\) positive starting sites, with \(u_n\) uniform on the union of their reachable sites. The two size bounds are then multiplied by \(m\). The starting law can change with \(n\).

At step 42 from index 1, the [exact count](data/cut_walk.csv) gives \(48\,864\,152\) sites. The \(9\,750\,479\) sites of above-average multiplicity account for about \(81.90\%\) of the paths. The total variation distance is \(0.61947045\). These numbers illustrate the phenomenon. The proof uses separate inequalities on at most thirteen steps.

This is an obstruction to transferring balance by closeness of the two sampling laws. Two very different laws can still agree on the single digit. The ordinary density of twos remains open here.

## 1. Reachability and its growth

Write \(P(i)=S(i)-1\) for \(i\ge1\) and \(X_t\) for the index visited at time \(t\). From one site \(i\), the reachable interval at time \(t\) has endpoints \(P^t(i),S^t(i)\), both included. Indeed the images of two consecutive indices overlap or touch since \(S(j+1)-S(j)\) is 1 or 2. Also \(P(1)=1\). Two indices at distance at least three stay at least three apart after **any** choices. Every three successive digits include a 2, so \(P(i+3)\ge S(i)+3\). In particular at most three different starting sites can reach any one endpoint.

Here and below all finite inequalities are checked by the [integer verifier](verify_cut_walk.py). For growth, integrate each possible triple containing both digits twelve times, with all \(2^{12}\) choices of the entering colors. In one integration a digit \(d\) gives \(d\) copies of the current color and successive input digits alternate colors. All \(24\,576\) outputs have mean digit at least \(l=1483/1000\) and length at most 584.

The whole row \(W\) can be tiled by these outputs. Group its driver into consecutive triples before the twelve integrations. Thus every interval of length \(j\) has digit sum at least \(lj-C_0\), with \(C_0=2\cdot584\), allowing for two partial tiles. If \(L_t\) is the number of reachable sites from a given start, then
\[
        L_{t+1}\ge L_t+1,\qquad L_{t+1}\ge l(L_t-1)+2-C_0 .
\]
Indeed the next length is two plus the digit sum over all but the last site in the present interval. The first bound takes \(L_t\) above the fixed point of the second affine bound by at least one in a uniformly bounded number of steps. Iterating gives \(L_t\ge c_0 l^t\). The reachable union from \(m\) sites therefore has size at least \(c_0 m l^t/3\).

## 2. Two local estimates

Begin afresh at an arbitrary single index. Write \(a_j(x)\) for the number of paths reaching \(x\) at step \(j\), and \(C_s(x,y)\) for the number of length-\(s\) paths from \(x\) to \(y\). In particular,
\[
           a_{j+s}(y)=\sum_x a_j(x)C_s(x,y),\qquad
           \sum_x a_j(x)=2^j .
\]
Two bounds will be useful. The first gives an entropy estimate. The second controls the tails needed in (1). All logarithms are natural.

**One step.** The entropy of the penultimate site conditional on the last satisfies
\[
                   H(X_{11}\mid X_{12})>\log(19/14).              \tag{2}
\]
Indeed the joint probabilities on edges out of \(x\) are \(a_{11}(x)/2^{12}\) each. Thus the conditional entropy times \(2^{12}\) is the logarithm of
\[
       \frac{\prod_{y} a_{12}(y)^{a_{12}(y)}}
            {(\prod_x a_{11}(x)^{a_{11}(x)})^2}.
\]
Products use only positive counts. The verifier compares this ratio with \((19/14)^{4096}\) by integer cross multiplication.

**Six steps.** Uniformly over the starting site,
\[
  2^{-13}\sum_y
     \left(\sum_x C_6(x,y)\, a_7(x)^{6/5}\right)^{5/6}
          \le \theta,\qquad \theta=\frac{37}{50}.                 \tag{3}
\]

Here is the whole enumeration for the two inequalities. At any step record the path counts on the current interval \([a,b]\) and the word of gaps \(W_a\cdots W_{b-1}\). It is initially the empty word, with count vector \((1)\).

* Each old count sends a copy to two consecutive sites. The starts of those pairs have successive spacings given by the gap word. A gap 1 adds two counts at their common site. A gap 2 keeps the two contributions separate.
* To generate the new gap word use either first digit \(c=1,2\). For each gap \(d\) append \(c\), append \(3-c\) also if \(d=2\), then replace \(c\) by \(3-c\). After all gaps append the current \(c\). Indeed the interval starts just before a run and the final gap ends just before the last run starts. This is the shifted integration followed by one digit.
* The last transport of the counts needs only the preceding gap word. Thus (2) takes \(2^{11}\) cases and (3) takes \(2^{12}\). These lists cover all actual intervals. No assumption about the realization of every list is necessary.

For (3), after seven steps replace each count \(a\) by the least integer \(z\) with \(z^5\ge 2^{150} a^6\). Transport the resulting integers for six further steps by the same additions. At each endpoint replace its new value \(v\) by the least integer \(b\) with \(b^6\ge 2^{30}v^5\). This rounds up at both powers using the same scale \(2^{30}\). The largest sum of the final integers divided by \(2^{43}\) was
\[
                \frac{6\,506\,551\,690\,964}{8\,796\,093\,022\,208}
                     < \frac{37}{50}.
\]

## 3. From local to global

For the entropy estimate, use \(H(X_t\mid X_{t-1})=\log2\). The chain rule and conditioning also on \(X_{t-12}\) give for \(t\ge12\)
\[
 H(X_t)-H(X_{t-1})=\log2-H(X_{t-1}\mid X_t)
             \le\log(28/19)
\]
by (2). This holds for arbitrary starting laws. In particular
\[
                    H(p_n)\le H(p_0)+n\log(28/19)+11\log(19/14). \tag{4}
\]
We need an additional argument to prove concentration. An entropy upper bound alone would still allow a mixture with a uniform part.

**Power estimate.** Put \(\alpha=12/13\). We claim
\[
 \boxed{\displaystyle
    \sum_x p_n(x)^\alpha
    \le\theta^{-12/13}(2\theta)^{n/13}
                         \sum_x p_0(x)^\alpha .}                  \tag{5}
\]
Define the unnormalized weights \(v_t(x)=2^t p_t(x)\). They propagate by the very same additions. Along the sampled path put
\[
                D_t=\log\frac{v_t(X_t)}{v_{t-1}(X_{t-1})}\ge0.
\]
Every realized edge has positive weights and the numerator includes the denominator.

For a window starting at time \(s\) put
\[
         Z_s=\exp\left(-\frac16\sum_{t=s+8}^{s+13}D_t\right).
\]
We show that its conditional expectation given the history through \(s\) is at most \(\theta\). Fix that history and use \(a_j\) in §2 from its current site \(X_s\). Given also \(X_{s+13}=y\), a specific path \(\pi\) for the last six steps, starting at \(x\) and ending at \(y\), has conditional probability
\[
            A_\pi=\frac{a_7(x)}{a_{13}(y)} .
\]
If instead only \(y\) were given under the original law, the probability of the very same path segment would be
\[
            B_\pi=\frac{v_{s+7}(x)}{v_{s+13}(y)} .
\]
The sum of the \(B_\pi\)'s over the paths possible under the fixed history is at most one. In general there can be additional paths to \(y\) from other histories. Telescoping gives \(Z_s=B_\pi^{1/6}\), so Hölder gives
\[
            \sum_\pi A_\pi B_\pi^{1/6}
                   \le \left(\sum_\pi A_\pi^{6/5}\right)^{5/6}.
\]
Multiply by \(a_{13}(y)/2^{13}\) and sum over \(y\). Each \(x\) contributes \(C_6(x,y)\) paths to the inner sum. This gives exactly the bound (3).

Take all windows \(s=0,\ldots,n-13\). In a fixed residue class of \(s\) modulo 13 they do not overlap except at endpoints. Successive conditioning from the last window shows that the expectation of their product, even given \(X_0\), is at most \(\theta\) to the number of those windows. Each \(D_t\) enters at most six windows overall. By nonnegativity, then by Hölder over the thirteen classes,
\[
 E\left[\left.e^{-\sum_{t=1}^n D_t/13}\right|X_0\right]
 \le E\left[\left.\prod_s Z_s^{1/13}\right|X_0\right]
 \le \theta^{(n-12)/13}.
\]
For \(n<13\) the bound also holds by \(D_t\ge0\). Multiply by \(v_0(X_0)^{-1/13}\), average, and use the definition of \(v_n\). The result is (5).

## 4. Concentration and the cost of sampling uniformly

Write \(M\) for the size of the reachable union. Since \(\sum_x p_0(x)^\alpha\le m^{1/13}\), (5) and the length bound give
\[
 \sum_x p_n(x)^\alpha u_n(x)^{1-\alpha}
   \le \theta^{-12/13}\left(\frac{m (2\theta)^n}{M}\right)^{1/13}
   \le C\left(\frac{1480}{1483}\right)^{n/13}.
\]
This dominates the overlap in (1). For the set of size at most \(m r^n\), take the sites with \(p_n(x)\ge1/(m r^n)\). On the remaining sites bound \(p_n\) by \(p_n^\alpha/(m r^n)^{1/13}\) and apply (5).

**Corollary.** Start from one site. Any rule that reaches a uniform terminal site after \(n\) steps must have an entropy deficit of at least
\[
           n\log(1483/1480)/12-O(1)
\]
in its sequence of left and right choices. The same is true for the sequence of visited digits, or for the sequence of visited parities. Indeed each determines the choices from the known start.

For the proof, the deficit relative to \(n\log 2\) is relative entropy with respect to the fair path law. Grouping by endpoint bounds it below by \(D(u_n\Vert p_n)\). By Jensen,
\[
           -\alpha D(u_n\Vert p_n)
                \le \log\sum_x p_n(x)^\alpha u_n(x)^{1-\alpha}.
\]
Apply the preceding estimate. More generally, even for dependent choices with deficit \(o(n)\), the endpoint still concentrates on the sets of size \(r^n\) above. Their complement has probability at most \(C(1.480/r)^{n/13}\) under the fair law. Giving it probability \(b\) costs at least \(b\log((r/1.480)^{n/13}/C)-\log2\) by grouping into the two events.

## 5. A boundary shared by all routes

There is a different sense in which the walk *does* lose memory of how it started. Suppose the endpoint is given. To infer the last few steps one can often discard the starting weights altogether.

**Theorem 2.** Fix \(n\ge h\ge b\ge1\). At time \(n-h\) allow **any** prior distribution on positive sites, followed by \(h\) fair steps. Except on a set of final sites of probability at most
\[
              \left(1-\frac{306}{8192}\right)^{\lfloor(h-b)/13\rfloor},
                                                                    \tag{6}
\]
the conditional distribution of \((X_{n-b},\ldots,X_n)\) given \(X_n=y\) is the same for **every** prior that can reach \(y\) with positive probability. The exceptional set is defined independently of the prior. Its probability is bounded under each such walk.

To prove this, run a trial of thirteen steps from any current site. At each intermediate layer \(j=1,\ldots,12\) consider every site \(i\) in the interior of the reached interval. With \(k=13-j\), mark all terminal sites in
\[
              [\,S^k(i-1)+3,\ P^k(i+1)-3\,].
\]
Take the union over these tests. For any marked site \(z\), choose a witnessing pair \(i,j\). **Every** path ending within distance two of \(z\) must have visited \(i\) at layer \(j\), even if the trial began elsewhere. Indeed an index below \(i\) reaches at most \(S^k(i-1)\), and one above it reaches at least \(P^k(i+1)\).

Every continuation from \(z\) has this property too. More precisely, for any future site reached by that continuation, any path to the same future site must have been within two of \(z\) at the end of the trial, by the separation property in §1. Thus it too passed through \(i\) during the trial.

Here is the finite check. For each of the \(4096\) gap histories used for (3), store at each layer the list of first-child positions \(s_i\), starting at zero and increasing by the successive gaps. At the final layer initialize \(L_i=R_i=i\). In reverse layer order replace the lists by
\[
                  L'_i=L_{s_i},\qquad R'_i=R_{s_i+1}.
\]
These are the least and greatest final positions attainable from each index in the layer. Mark from \(R'_{i-1}+3\) to \(L'_{i+1}-3\), inclusively, whenever the interval is nonempty. Add the final path counts at the marked positions just once each. The smallest sum is 306 and the largest is 2530, out of 8192 paths.

Use disjoint trials starting at time \(n-h\) and ending by \(n-b\). Given the full past before any trial, the probability of a mark at its end is at least \(306/8192\). Iterated conditioning bounds the probability of no success by (6). If one trial succeeded along a path ending at \(y\), **all** routes to \(y\) passed through one fixed site at a fixed time at or before \(n-b\). The factor giving the probability of reaching that site cancels when conditioning on \(y\). The conditional suffix law is therefore the same for all priors with positive probability at \(y\). This proves the theorem with the exceptional set consisting of sites where conditional laws can differ.

For example, calculate a reference law separately at each \(y\) by giving equal initial weights to all its possible ancestors \(h\) steps back. There are at most three. One can find them by reversing the run edges, and propagate only weights that can still reach \(y\). The expected total variation error in the conditional suffix law is at most (6). The expected absolute error in its entropy is at most \(b\log 2\) times (6), since there are at most two incoming edges at any positive site. For \(b=1\), this approximates the reverse entropy term in §3 after averaging over the **true** endpoint law. The theorem gives no replacement for those averaging weights.

## 6. What was counted

The [enumerator](cut_walk.cpp) starts at 1. It keeps the positive integer multiplicity \(a_n(i)\) of each reachable index and checks the total number of paths, the weight on odd sites and the weight on twos. The [table](data/cut_walk.csv) includes the peak multiplicity and its first position, sites of peak and unit multiplicity, and the second and third power sums. At step 42 there are just 15 sites with a unique path. The maximum of \(90\,934\,196\) occurs once, at \(27\,127\,402\).

For a row with \(B=2^n\) paths and \(M\) sites, define
\[
            A=\{i:M a_n(i)>B\},\qquad T=\sum_{i\in A} a_n(i).
\]
The columns for above-average sites and paths are \(|A|\) and \(T\). The overlap numerator is \(B|A|+M(B-T)\) over denominator \(BM\). Thus the distance in (1) is \(T/B-|A|/M\). At step 42, \(T=3\,602\,057\,408\,244\). There are \(24\,431\,890\) twos on the full interval, while exactly half the paths end at a two.

A second pass checks every propagated weight directly from its incoming edges. An index at the start of run \(j\) has predecessor \(j\), and one at the end of run \(j\) has predecessor \(j+1\), restricted to the preceding support. A singleton run can give both. Runs are numbered from zero. The Python verifier also reconstructs the first 31 rows by literal prefix sums and explicitly checks the two separate history bijections through fifteen steps from each of four roots in its extended mode.

The calculations establish exponential separation of the sampling laws and loss of prior dependence in the **conditional past**. The outstanding question about ordinary density asks about the digit under uniform site sampling. At index 1 the question already matters on the special prefixes considered here, and arbitrary prefixes require further control.
