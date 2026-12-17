# The law of the infinite maximal orbit and of the motion on it

16 December 2026 · Proposed proof for review

Use the [extension theorem](tree_extensions.md) and its notation. A Haar decoder is an element of the closed run-decoder group \(\Gamma\) chosen uniformly on each finite image. We condition on \(e=\pi=1\), the necessary and sufficient condition for a maximal ray through all depths. The conditioning has probability \(1/4\). This is a group model. Choosing a starting cut in the classical word or a uniform smooth driver would be a different experiment.

**Theorem.** There is an exact sampling description.

1. The infinite maximal orbit is \(\mathcal T_f\) for **independent fair labels** \(f(u)\) on all vertices of the binary tree of free bits.
2. Conditional on \(\mathcal T_f\), the decoder has Haar law on the first-flipping half of its closed setwise stabilizer.
3. Identify \(\mathcal T_f\) with the zero labeling by any one decoder sending it there. In these coordinates the induced action has first flip 1. At every vertex choose the left child's flip by an independent fair coin. The right child's flip is its sum modulo two with the parent's flip.

There is a second experiment with the same independent labels. Start at a **fixed** \(\mathcal T_f\) and apply an unconditional Haar decoder. Its image is an independently labeled fair tree, and the induced binary map on the free bits has the full Haar distribution on binary tree automorphisms. The image and the binary map are dependent.

## 1. Uniformity and abelian data

At resolution \(r\) the number of label trees is
\[
                  M_r=2^{2^r-1}.
\]
Every tree is obtainable and the action on this finite set is transitive by the extension theorem. The event \(e=\pi=1\) is conjugation invariant. Conjugating a decoder transports its maximal set by the conjugator, so the projection of the maximal set is uniform on this transitive space. This proves the first statement at every resolution.

The same proof works conditional on **any specified odd 2-adic sum \(A=a\)** and \(e=1\), using Haar probability on that fiber. Indeed \((e,A)\) is a homomorphism into an abelian group. The fiber is invariant under conjugation and its conditional Haar law is also invariant. This assertion prescribes the sum, not all the alternating sums in the [section calculation](haar_sections.md).

## 2. Two stabilized finite trees and one infinite one

For each \(r\ge1\), every decoder \(g\) with \(e=\pi=1\) stabilizes exactly **two** of the \(M_r\) truncated trees, and these agree through \(r-1\) pairs. One is the truncation of its maximal orbit. The other is obtained by flipping the final bit of all its lists. This gives a different tree, and the flip commutes with every decoder because it only exchanges the two children of each vertex in the last generation.

To exclude any further invariant trees, each fixed tree has stabilizer of Haar mass \(1/M_r\). Exactly half of this stabilizer flips the first bit, since the infinite stabilizer already contains such an element. Stabilizing a tree requires \(e=\pi\) by the first pair. Consequently a uniform decoder conditional on \(e=\pi=1\) stabilizes on average
\[
                        M_r\frac{1/(2M_r)}{1/4}=2
\]
trees. The pointwise lower bound gives equality for every finite image, as each image has positive probability. This also shows directly why conditioning on a stabilized tree at the very last observed pair can be misleading.

## 3. Passing to a conditional law on the limit tree

At a finite resolution one can therefore choose a uniform tree and then a uniform decoder in the first-flipping half of its stabilizer. Equivalently choose the conditional decoder first and then one of its two stabilized trees with equal probabilities. The latter tree agrees with the true maximal orbit on every fixed shorter resolution.

To pass to the limit, couple the first sampling order by taking one fair infinite labeling \(f\). As \(r\) increases the first-flipping stabilizer cosets of its successive truncations form decreasing compact sets. At any fixed group depth their images stabilize and equal the image of the intersection, by compactness. The uniform probabilities there project uniformly onto the finite images. Thus for any cylinder test on group elements the conditional expectations converge pointwise in \(f\) to those for the first-flipping half of the infinite stabilizer. Multiply by any fixed cylinder test on \(f\) and pass to the limit by bounded convergence. The other sampling order identifies the joint law. This proves assertion 2.

In zero-label coordinates the stabilizer induces the whole group of portraits satisfying \(\epsilon_u=\epsilon_{u0}+\epsilon_{u1}\). A continuous surjective group homomorphism sends Haar law to Haar law, also on a corresponding coset. Uniformity on every finite image with root flip 1 gives exactly the independent choices in assertion 3.

## 4. What a random change of cut does to a fixed tree

Apply an unconditional Haar element to one fixed \(\mathcal T_f\). The target through \(r\) pairs is uniform by transitivity. Given this target the induced maps of the first \(r\) free bits are uniform on a coset of the finite induced stabilizer. Its size is \(2^{2^{r-1}}\). To check this at finite depth directly, equation (1) of [the extension theorem](tree_extensions.md) must hold through generation \(r-2\). Any such choice of flips extends. At generation \(r-1\) choose the still unspecified children to satisfy (1) and continue. This also shows that allowing decoders which only stabilize the truncation gives the same induced stabilizer at the indicated resolution.

A fixed binary automorphism through depth \(r\) determines the target labeling through generation \(r-2\) by (1). It allows every choice of the final \(2^{r-1}\) labels. Thus it has probability
\[
             \frac{2^{2^{r-1}}}{M_r}\frac1{2^{2^{r-1}}}
                     =\frac1{M_r}.
\]
There are \(M_r\) binary tree automorphisms at that depth, proving the full Haar assertion. Knowing the automorphism through one further level already determines all the present output labels.

The [finite checks](verify_tree_extensions.py) enumerate decoder actions and the two stabilized trees at small depths. The [expansion argument](tree_averages.md) studies the consequences of independent labels for positive run expansions.
