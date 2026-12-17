# Pair and triple collisions of component labels

17 December 2026 · Proposed proof for review

Assume the canonical row law is nonergodic. Turn a path of components into a word of length \(h\), writing \(*\) at a single-child step and otherwise 0 or 1 to distinguish the two complementary children by a fixed measurable rule. Given the top component the word identifies the terminal component exactly. We count from the top down. Reversing every word makes no difference to these bounds.

Write \(p_w\) for the probability of the resulting word. For the stationary component process, uniformly even conditional on the initial component,
\[
  \boxed{\qquad \sum_w p_w^2\le 2(0.662363)^h,\qquad
                \sum_w p_w^3\le 4(0.442330)^h .\qquad}             \tag{1}
\]
The two bases are strictly below \(2/3\) and \(4/9\). The first sum is the chance of agreement for two independent samples and the second for three. The same upper bounds apply with different initial components for the independent samples, by Hölder. The bounds also hold for fair colors. For the [physical length tilt from a fixed row](common_orbits.md) slightly larger constants work, as specified below.

## 1. All positive orders

Use the split bound \(a\), \(b=1-a\), from [the majorization theorem](orbit_majorization.md). For real \(t>0\) let \(s=a^t+b^t\), and let \(R=R_a(t)\) be the unique positive solution of
\[
                 R^3=a^t R+b^t s.                                \tag{2}
\]
Existence and uniqueness follow by division by \(R^3\). For the four reference vectors in that theorem the \(t\)-power sums follow a linear recursion with weights \(a^t,b^t\) at splits. A positive right eigenvector at \(R\) has entries
\[
                v_P=1,\quad v_V=1/R,\quad v_U=s/R^2,\quad v_D=s/R.
\]
Since at height zero the four sums are one, at every height \(h\) each reference sum lies between \(R^h v_X/\max v\) and \(R^h v_X/\min v\). This proves the following bounds for every allowed tree from type \(X\), by convexity or concavity and majorization.
\[
 \begin{array}{ll}
 \displaystyle\sum_w p_w^t\le (v_X/\min v) R^h & (t>1),\\[3pt]
 \displaystyle\sum_{w:p_w>0} p_w^t\ge (v_X/\max v) R^h & (0\le t<1).
 \end{array}                                                       \tag{3}
\]
At zero take a limit to count the support. These rates are sharp for the abstract rules. For \(t>1\), \(s<R<1\) by substitution in (2), so the largest ratio of entries is \(1/s\le2^{t-1}\). For \(a=24577/49152\), substitution of the displayed decimal bases into (2) gives strict upper bounds at orders two and three respectively. This proves (1). The conclusions extend to mixtures of starting laws by Jensen, with the bounds independent of \(X\). They hold given the whole preceding history in the direction from parent to child by the reverse Markov rule. In contrast, conditioning on a complete marked **row** can change the probabilities, as in §3.

In particular the exponential rate in the lower bound for the number of terminal components is
\[
             R_a(0)=1.5213797068\ldots,\qquad R_a(0)^3=R_a(0)+2 .
\]
The exponent for the Shannon entropy lower bound is
\[
    -(\log R_a)'(1)
       =\frac{1+b}{2+b}(-a\log a-b\log b).
\]
For example to obtain the latter asymptotic lower bound, divide log power sums by \(1-t\) with fixed \(t>1\), use that Shannon entropy is at least this Rényi entropy, take the lower limit per step, and then decrease \(t\) to 1. The comparison vector achieves the exponent, by also taking \(t<1\).

## 2. The orbits with fair colors

Under fair colors let \(O\) run through the orbits of entering lists at a fixed typical row and \(Z_h(t)=\sum_O |O|^t\). Put \(u=2^t\) and let \(\Lambda(t)\) be the unique positive root
\[
              \Lambda^3=u(\Lambda+2).
\]
We have \(\Lambda(t)=2^t R_{1/2}(t)\) for \(t\ge0\). In fact for all real \(t\)
\[
 \begin{split}
 Z_h(t)&\ge c_t\Lambda(t)^h &&(t\le1),\\
 Z_h(t)&\le C_t\Lambda(t)^h &&(t\ge1).                              \tag{4}
 \end{split}
\]
To include negative orders, work directly with the orbit recursion. A free step contributes a factor \(u\), a split adds the two child sums. With \(\Lambda=\Lambda(t)\) the vector
\[
 v_P=1,\quad v_V=u/\Lambda,\quad v_U=2u/\Lambda^2,\quad v_D=2/\Lambda
\]
has exact multiplier \(\Lambda\) in every rule except possibly \(D\to D,D\), where it has multiplier 2. This gives the lower inequality if \(\Lambda\le2\) and the upper inequality otherwise, by induction from height zero. Constants \(\min v/\max v\) and its reciprocal work. The [four-label subgroups](section_models.md) have equality of exponential rates for every real order.

The fair upper bound gives a collision exponent strictly better than \((2/3)^{t-1}\) exactly in the range \(1<t<t_*\), where \(3<t_*<4\). In fact \(\log\Lambda\) is strictly convex. Implicit differentiation gives
\[
 (\log\Lambda)'=(\log2)\frac{\Lambda+2}{2\Lambda+6},
\]
strictly increasing. Thus \(f(t)=\log\Lambda-t\log2+(t-1)\log(3/2)\) is strictly convex, \(f(1)=0\), and substitution gives \(f(3)<0<f(4)\). In particular one cannot extend this third-order comparison to all orders using only the sibling rules.

## 3. A prescribed top row with length weighting

For a fixed typical top row \(y\) with initial digit \(d\), let the list have law \(Q_d[\omega]=L_{h+1}(d,\omega)/(d\,3^h)\), where the last color of the extra expansion does not affect length. This is the [coupling used at a physical mark](coincident_returns.md). It need not use the probabilities in (2) at each split. But by the [uniform length certificate](growth.md),
\[
          Q_d[\omega]\le 3.09\,\gamma^h 2^{-h},\qquad
          \gamma=1.500015600271525/(3/2).
\]
Indeed \(L_{h+1}(d,\omega)\le2.058023\,(1.500015600271525)^{h+1}\), including \(d=1\) by prefix inclusion. Sum over each class and apply the fair result. Thus, uniformly in \(y\),
\[
       \sum_w p_w^2\le20(0.662373)^h,\qquad
       \sum_w p_w^3\le120(0.442337)^h .                            \tag{5}
\]
Unlike an entropy rate alone, these bounds control the most probable parts of the distribution at each fixed horizon.

## 4. Guessing many words at once

In all three experiments, for **any** list of at most \((3/2)^h\) guesses the probability that one is right is at most \(\sqrt{20}(0.9968)^h\), by Cauchy–Schwarz and (1) or (5). The list may depend arbitrarily on the given starting component or top row in the respective statement. It may also depend on earlier observations in the stationary parent-to-child process. It is chosen before the random continuation.

One can even allow \(\lfloor h/2000\rfloor\) errors among the \(h\) labels. A ternary Hamming ball has size at most \((1+2x)^h x^{-h/2000}\) for \(0<x<1\), by the binomial theorem. Taking \(x=1/4000\), this is below \(1.0047^h\) for positive \(h\). The same argument with the union of those balls now gives the bound \(\sqrt{20}(0.9992)^h\). At a single lag in a dependent path there is a stronger collision argument in [the repetition note](label_repeats.md).

[Exact rational checks](verify_majorization.py) verify the quoted inequalities. The hypothesis of nonergodicity has not been established. If the canonical law is ergodic the component label is constant and the collision probabilities equal one.
