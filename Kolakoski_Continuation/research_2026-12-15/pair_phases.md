# The two parity sums together

15 December 2026

An alternating sum throws away the sum of the two parity classes. Keeping both gives a finite test with a particularly large separation. In the nonergodic case the residue distribution modulo eight must have limiting **total variation distance greater than 0.822 from uniform**, averaged over short addresses and parities in canonical tiles. In the ergodic case the distance tends to zero at every fixed address depth. Here and throughout this note the order of the limits matters.

The proof uses [the section relations](phase_potentials.md) for the canonical horizontal law \(\rho\). We give exact optima for five statistics in that finite relaxation at equal branch probabilities. The same five states show that extending those relations to arbitrarily high powers of two cannot by itself force an alternating phase modulo sixteen.

## A finite experiment

For every oriented \(h\)-tile \(w\), number its sites from zero. At site \(i\) record
\[
 Z_i=\left(\sum_{\substack{j<i\\j\ {\rm even}}}w_j,\
            \sum_{\substack{j<i\\j\ {\rm odd}}}w_j\right)\pmod 8
       \quad\text{in }G=(\mathbb Z/8)^2.
\]
Group the sites of **this tile** by parity of \(i\) and local marked \(k\)-address, \(k\le h\). In each nonempty class take the histogram of \(Z_i\), normalized to a probability \(\nu\). Use any one of the statistics \(F\) below. Write \(R_F(h,k)\) for their average weighted by class size over all tiles, divided by \(2\cdot3^h\). Let \(u\) be uniform on \(G\), and \(H_2\) denote entropy in bits. In the first two rows take the maximum over \(0\le a,b<t\) with at least one odd.
 
| Statistic \(F(\nu)\) | Uniform value | Lower bound on nonergodic branch before correction |
|---|---:|---:|
| \(\max_{a,b}\left|\sum_z \nu(z)e^{2\pi i(a z_1+b z_2)/4}\right|\), \(t=4\) | 0 | \(5/6\) |
| Same with \(t=8\) | 0 | \(1/2\) |
| \(6-H_2(\nu)\) | 0 | \(8/3\) |
| \(64\sum_z\nu(z)^2\) | 1 | \(22/3\) |
| \(\|\nu-u\|_{\rm TV}=\tfrac12\sum_z|\nu(z)-u(z)|\) | 0 | \(79/96\) |

**Theorem.** For each row the iterated limit
\[
                       L_F=\lim_{k\to\infty}\lim_{h\to\infty}R_F(h,k)
\]
exists. Under ergodicity \(R_F(h,k)\to F(u)\) at every fixed \(k\). Under nonergodicity the right column bounds \(L_F\) from below after subtracting, respectively,
\[
  \frac{25}{24}\epsilon,\qquad
  \frac{37}{24}\epsilon,\qquad
  \frac43\epsilon,\qquad
  \frac{31}6\epsilon,\qquad
  \frac{43}{192}\epsilon,
\]
where \(\epsilon\) bounds \(|\lambda/(3/2)-1|\) for every component mean digit \(\lambda\). In particular the small [interval certificate](smooth_bound.md) gives \(\epsilon=1/720\) and the last lower bound becomes \(113717/138240>0.822\). If \(k\to\infty,\ h\ge k\), then \(\liminf R_F(h,k)\ge L_F\). Consequently even one sequence along which the variation liminf is at most 0.822 would prove canonical ergodicity. A transfer to the prescribed infinite word is a separate question.

Each \(F\) is continuous, convex and invariant under translation and interchange of the coordinates. Refinement increases the statistic in \(k\). Concatenating whole \(h\)-tiles can only decrease it by convexity. A change of origin acts by translation and possibly interchange and simply relabels the parities. When averaging over the \((h+1)\)-tiles the multiset of their \(h\)-subtiles is uniform on types with multiplicity three. Indeed a single upper expansion gives \(1,2,11,22\), with each lower entering phase equally often at every chosen site by the permutation rule. This proves monotonicity in \(h\) and the asserted comparison with the iterated limit.

## The limiting law within a class

For a horizontal ergodic component let \(H\) be its phase subgroup with root flip \(e\), digit sum \(A\) and alternating sum \(B\) as in [the subgroup calculation](phase_potentials.md). Use a finite phase depth sufficient for the coordinates modulo 16. The root stabilizer maps additively to
\[
 K=\left\{\left(\frac{A(g)+B(g)}2,\frac{A(g)-B(g)}2\right)\bmod8:
                 g\in H,\ e(g)=0\right\}\subset G.
\]
Division here uses representatives modulo 16, which is why reduction modulo eight at the outset would lose information. Conjugacy can interchange the coordinates. Let \(u_K\) denote uniform probability on \(K\), and \(\sigma\) the horizontal component distribution under \(\rho\). We claim
\[
                         L_F=\int F(u_K)\,d\sigma.                 \tag{1}
\]

To see this, take an ergodic sheet of the finite regular phase extension for the component. Its conditional group coordinate is uniform on \(Hc(x)\) over the row \(x\). Reading one site flips the root bit. Thus the square of the extension is ergodic on each of the two bit classes. Indeed any invariant subset of one class together with its one-step translate would be invariant under the full extension. The projection to the base is an ergodic piece of \(T^2\). The two projections exhaust the component, possibly giving the same piece twice.

On the bit-zero class, the pair of coordinates above increases by \((x_0,x_1)\) at a two-step move. On the other class interchange the coordinates to obtain the same increment. Conditional on the base and the bit class, the pair is uniform on a coset of \(K\), up to this interchange. This follows by picking a representative of that bit in \(Hc(x)\) and multiplying it on the left by \(H\cap\ker e\). The projected extension is ergodic on the resulting sheet.

The two-sided ergodic theorem on this sheet gives the joint frequencies of the short addresses and the residue pairs, for almost every row in the piece and an initial residue in its fiber. Any other initial residue simply translates the entire orbit. Apply the same argument for the other parity. The marked enclosing tiles grow without bound almost surely, since the probability of a tile of length at most \(m\) is at most \(m(2/3)^h\). Intervals containing the mark are handled by the two averages in the positive and negative directions, with an incomplete pair negligible. Thus at fixed \(k\) the limiting normalized histogram in each positive-mass class is a mixture of uniform coset laws conditional on the marked \(k\)-address, up to a common translation or interchange. Zero-mass classes contribute zero in the limit. The possible change of origin with \(h\) has no effect on \(F\).

As \(k\) grows, the increasing addresses recover the marked row almost surely. Conditional expectations of the finite coset distributions converge to those distributions by martingale convergence. Bounded convergence, first on each piece and then on components, proves (1). This argument uses the canonical fact that at level \(h\) each type and offset has probability \(1/(2\cdot3^h)\).

Under ergodicity the phase group is full by the [parity criterion](mod8.md) and the finite Frattini argument. In fact the group cannot fix the root, and types \(U,V\) are interchanged by complementation. In the full group the words \(11,12,21\) give \((1,1),(1,2),(2,1)\), generating \(G\). Every coset law above is already uniform, proving the fixed-\(k\) assertion.

## Five integer potentials

Use the [53 labels and 402 allowable transitions](phase_potentials.md) in the nonergodic case. For the label \(p=(\text{kind},a,b,f,c)\), the preimage lattice of \(K\) in \(\mathbb Z^2\) is generated by
\[
 \left((a+b)/2,(a-b)/2\right),\qquad (f/2,-f/2),
\]
together with \(8\mathbb Z^2\). For the first two generators the invariant factors are
\[
 g=\gcd(a+b,a-b,f),\qquad d_1=g/2,\qquad d_2=af/g.
\]
This follows from the gcd of the entries and the absolute determinant \(af/2\). After reduction modulo eight the index is \(I=\min(8,d_1)\min(8,d_2)\). A primitive character modulo \(t=4,8\) trivial on \(K\) exists exactly when \(d_2\ge t\). Indeed this asks for an element of order \(t\) in the annihilator, whose exponent is \(\min(8,d_2)\). Hence the five scores \(G_F(p)=F(u_K)\) are
\[
  {\bf1}_{d_2\ge4},\quad {\bf1}_{d_2\ge8},\quad \log_2 I,\quad I,\quad 1-I^{-1}.
\]
[The verifier](verify_pair_phases.py) also enumerates the images and characters directly.

The [integer potentials](data/pair_potentials.csv) satisfy for every row \((p,x,y)\)
\[
 2w(p)-w(x)-w(y)+s(G_F(x)+G_F(y))\ge2m,\qquad
                              |w(x)-w(y)|\le d .
\]

| Column | \(s\) | \(m\) | \(d\) |
|---|---:|---:|---:|
| primitive4 | 24 | 20 | 50 |
| primitive8 | 48 | 24 | 148 |
| bits | 12 | 32 | 32 |
| count | 12 | 88 | 124 |
| variation | 768 | 632 | 344 |

There is a reason the rewards are evaluated at the **children**. With \(\tau=(\lambda/(3/2))\sigma\), the stationary reverse chain under \(\tau\) chooses each split child with probability \(\lambda_{\rm child}/3\), within \(\epsilon/2\) of half. A sole child is symmetric with mean \(3/2\), and is recorded twice. Consequently
\[
 \int G_F\,d\sigma=\int (G_F(x)+G_F(y))/2\,d\tau(p)
\]
by undoing the tilt at the chosen child. This identity does not require the score to be complement invariant. Replacing the half-weighted potential at the children by its actual conditional expectation costs at most \(d\epsilon/2\). Integrating cancels the potential terms by stationarity and gives \(L_F\ge (m-d\epsilon/2)/s\).

## Sharpness of the relaxation and a barrier at sixteen

Consider the following rows with equal branch probabilities. Here \(D_0,D_1\) are two labels of kind \(D\).

| Label | \((a,b,f,c)\) | Children | Mass in sixths |
|---|---|---|---:|
| \(P\) | \((1,3,8,0)\) | \(U,V\) | 2 |
| \(U\) | \((4,0,8,0)\) | \(D_1,D_1\) | 1 |
| \(V\) | \((2,0,8,1)\) | \(P,P\) | 1 |
| \(D_0\) | \((2,0,8,0)\) | \(P,P\) | 1 |
| \(D_1\) | \((2,2,4,0)\) | \(D_0,D_0\) | 1 |

Incoming masses reproduce the last column. All five rows pass the tests, with mean rewards exactly the five uncorrected bounds. This proves optimality over the equal-weight section relaxation. Every label allows some \(B\) nonzero modulo 16, and every \(d_2\le8\).

The same projected relations work over the 2-adic integers, hence at every larger power of two. For a root-fixing parent with even \(A\), let the child pairs be \((r,b'),(s,-b')\). The parent pair is \(((r+s)/3,s-r)\).

* At \(D_0,V\) use opposite orientations of \(P\). Take \(s\equiv r\bmod8\) and \(b'\equiv3r\bmod8\). The parent image is exactly \(2\mathbb Z_2\times8\mathbb Z_2\).
* At \(D_1\) take arbitrary even \(r,s\) and \(8\mid b'\). The parent image consists of the even \(A\) with \(B\equiv A\bmod4\).
* At \(U\) take even \(r,s\), \(s\equiv r\bmod8\) and \(b'\equiv r\bmod4\). The parent image is \(4\mathbb Z_2\times8\mathbb Z_2\). For each swap sum \(z\) divisible by four the required \((3z,0)\) lies at \(D_1\).
* At \(P\) take \(4\mid r,\ 2\mid s,\ 8\mid b'\). The image has \(A\) even and \(B\equiv3A\bmod8\). For odd \(A\) the swap sums \(0,3A\) supply the required coset representative.

In each case the listed choices project onto both child images. Surjectivity onto the stated parent image follows by taking \(r=(3A-B)/2,\ s=(3A+B)/2\). Thus finer moduli with only these projected tests still admit the obstruction to further lifting. The ergodicity of \(\rho\) is left open.

The [closed subgroup construction](section_models.md) now realizes the five-label diagram inside the full generated phase group, together with a four-label mixing alternative. The remaining distinction is whether such subgroups arise from actual smooth ergodic components.
