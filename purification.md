# Delayed purification at positive measurement rate

This companion to the [half-chain proof](proof.md) treats the complementary question of purification, discussed for example by [Gullans and Huse](https://arxiv.org/abs/1905.05195) and in [Open Quantum Problems B20](https://openquantumproblems.com/p/B20). We give a separate derivation since the terminal geometry differs.

## Statement

Use the same measurements, gates and open chain of even length $L\ge4$, now starting from the maximally mixed state. Let $\rho(t)$ be the normalized **whole-chain** state conditioned on the gates, masks and Born record. Write
$$
 \kappa=(1-q^{-4})^{-1/2},\qquad
 \beta_0=3\kappa^2(q^{-1/2}+2p_0)<1,\qquad
 a=\log(1/\beta_0).
$$
For all $0\le p\le p_0$ and integers $t\ge2$,
$$
 \mathbb E S(\rho(t))\ge 2aL-2\log t-O_{q,p_0}(1).             \tag{P1}
$$
In particular the entropy remains at least $aL-O_{q,p_0}(1)$ in expectation at each time $2\le t\le e^{aL/2}$. The circuit itself has no added reference operations.

## Opposite terminals

Purify the initial state by $L$ Bell pairs to a reference $C$. All final sites now belong to terminal $A$. The postselected pure state on $AC$ has reduced state $\rho(t)$ on $A$. Build the network of [§2](proof.md) with the $L$ reference pairs as extra physical edges, always undeleted. They comprise the initial state vector in (3), so the conditional gate law is unchanged. Use (4)–(7) with terminal dimension $N=q^L$.

The gate strip in §4 is unchanged. There is a single fan at the top from $A$ and a single fan at the bottom from $C$. Join the bottom fan to the inputs in site order. Consecutive suppliers there coincide or have distance two on the lowest zigzag. Thus every bounded face is a digon, triangle or quadrilateral. Triangulate each quadrilateral by one auxiliary diagonal. There is no auxiliary edge between $A$ and $C$.

The outer boundary has a left and a right arc from $C$ to $A$. On the left this consists of the reference wire at site one, all the two-row side wires there, and the final wire at that site. There are $\lceil t/2\rceil+1\le t$ such edges. The right arc is analogous. This describes the two sides also for a final idle layer at the ends.

## A signed sum of crossing paths

Label $C$ and the $D_g$ vertices with bit $0$ and $A$ and the $\Theta_g$ vertices with bit $1$. As in §4 join opposite-label edge midpoints through every bounded small face with two such edges. A path connecting the left and right boundary arcs receives the sign of the bit change on its left edge when traversing the left arc from $C$ to $A$. Include both starting labels when enumerating paths.

For each assignment the signed sum over these left-to-right paths is exactly **one**. In fact the sum over all changes along the left arc is $1-0=1$. A path with both endpoints on the left contributes two opposite changes and hence cancels. To check this cancellation, orient every small bounded face consistently around its boundary. In a face with crossings, the two changes are opposite. Passing from one face to the next reverses the traversal direction on the shared edge and reverses the sign again. Thus the endpoints of any boundary-to-boundary path have opposite changes with respect to the consistent boundary orientation. On the left arc this orientation is throughout the same as $C$ to $A$ or throughout its reverse. The claimed cancellation follows.

Given a path and the labels at its starting edge, the incident labels along the path are forced. Conversely, fixing these labels suffices for that path to occur, independently of all other labels, by the two-crossing rule. The signed identity therefore gives an exact decomposition of (6) as a sum of the expressions (9) with coefficients $+1$ or $-1$. An assignment with several paths is included with its correct net coefficient before any triangle inequality.

## Bounds

Each path has $n\ge L$ physical crossings. Indeed its crossed edges have even intersection with every bounded small face boundary, hence also with every cycle modulo two. Along the left boundary arc the path crosses exactly one edge. Every route from $C$ to $A$ has the same intersection parity, by taking the symmetric difference with that arc. The $L$ physical routes following the individual site wires are edge-disjoint.

There are at most $2t\,3^{n-1}$ paths with initial endpoint labels and $n$ physical crossings. There are at most $t$ choices for the first edge, two labelings on it and at most three exits for each subsequent passage through an original bounded face. Given the exit, the internal route across the subdivision is unique. At most $n-1$ diagonals are crossed, giving at most $2n-1$ fixed negative gates. Free gates can be summed first exactly as in §5 of the main proof. The undeleted crossed edges, including any crossed reference edges, supply isolated maximally mixed halves after tracing the positive endpoints. Consequently (10) and the mask average of §6 give
$$
 \mathbb E_{\rm masks,records}\epsilon
 \le\sqrt r\sum_{n\ge L}2t\,3^{n-1}\kappa^{2n-1}(q^{-1/2}+2p_0)^n
 =K'\sqrt r\,t\beta_0^L,
 \qquad K'=\frac{2}{3\kappa(1-\beta_0)}.
$$
Write $b=2aL-2\log t$. For $b\le0$ the entropy bound is immediate. Otherwise take $k=\lfloor e^{b-z}\rfloor$, $r=\lfloor e^{b-2z/3}\rfloor$ for $0\le z\le b$. These are at most $q^L$ since $2a\le\log q$. Equation (7) bounds the mean mass in the first $k$ eigenvalues by $(2+K')e^{-z/3}$. Integrating as after (13) gives
$$
 \mathbb E S(\rho(t))\ge b-3\log(2+K')-3,
$$
proving (P1).
