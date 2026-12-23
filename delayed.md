# Delayed purification for qubits and all higher dimensions

**Theorem.** In the same monitored chain, now initialized in the maximally mixed state, let $\rho(t)$ be the whole-chain state conditional on the gates, masks and Born outcomes. There are absolute constants $c,p_*>0$ and $L_0$ such that for every finite $q\ge2$, every even $L\ge L_0$ and $0\le p\le p_*$,
$$
 \Pr\!\left\{ \max_{0\le t\le \lfloor e^{cL}\rfloor}
               \|\rho(t)\|_\infty > e^{-cL}\right\}\le e^{-cL}.     \tag{P2}
$$
In particular the entropy in nats is at least $cL$ simultaneously throughout this interval except with exponentially small probability. The maximum is over integer times on one trajectory. This is the mixed-input counterpart to the [qubit volume law](qubits.md). The [explicit purification estimate](purification.md) gives another bound in large dimension.

## 1. Reference and geometry

Purify the initial state by a Bell pair from each initial site to a reference $C$. All final sites belong to $A$. The postselected state on $AC$ is pure. Thus $Z_t=\|\rho(t)\|_\infty$ also equals the largest eigenvalue of the reference state. Under the physical filtration, the reference state is a matrix martingale, since every subsequent operation after averaging its new outcomes is trace preserving on the chain. Convexity of the largest eigenvalue makes $Z_t$ a nonnegative submartingale. This will allow us to round the final observation time **up**.

First take $2\le q<16$. We use the [qubit network](network.md), with the [Weyl changes](all-dimensions.md) for higher dimensions. The initial reference pairs are always intact. They are part of the normalized initial vector in the computation of the record density. In the contraction rule a reference edge at a selected input is a terminal $C$ edge, with vector $|0\rangle$. Its scalar normalization is exactly that of a traced final edge. The rank test uses $N=q^L$.

Fix a large integer $b$ and set $w=\lfloor L/(4b)\rfloor\ge4$. For an integer $H\ge2$, observe the circuit at
$$
 t'=Hb+1.
$$
Write the light-cone coordinates as $u=bi+\mu$, $v=bj+\nu$ with $0\le\mu,\nu<b$, allowing negative cell indices. The gate at $(u,v)$ lies on bond $x=x_0+u-v$ at step $s=2-b+u+v$. Choose $x_0$ within one of $L/2$ and congruent to $2-b$ modulo two. Use the cells
$$
 z=i-j,\qquad h=i+j,\qquad -w\le z\le w,\quad 0\le h\le H.
$$
At each $h$, $z$ runs in steps of two with $z\equiv h\bmod 2$. All these bonds lie strictly inside the chain for large $L$, by $|x-x_0|\le bw+b-1$. The physical depth range $1\le s\le t'$ retains precisely

* the triangular halves $\mu+\nu\ge b-1$ in the bottom row $h=0$,
* full $b\times b$ cells for $1\le h\le H-1$,
* the triangular halves $\mu+\nu\le b-1$ in the top row $h=H$.

Each bottom triangle receives $2b$ reference ends. Give it label zero. Each top triangle has $2b$ terminal outputs. Give it label one. An intact bottom triangle sends constant spin zero to its two output sides, and an intact top triangle sends constant spin one to its two input sides. This follows by propagating equal spins through the projections in the appropriate direction.

## 2. A signed identity

Neighboring rows of cells are joined when their $z$ coordinates differ by one. These physical joins run east or north in the $(i,j)$ grid and consist of $b$ wires each. Every full cell tests the outgoing join to its east if it exists. Otherwise it tests the join to its north. At least one exists. The test joins are distinct, since a join has a unique source. Use the two labels from [network §2](network.md), including the rule for a defective group.

Draw an auxiliary edge between each consecutive pair of cells in the same row $h$. This gives triangles with two physical joins and one auxiliary edge. The two sides of the strip are zigzags of $H$ physical joins each, connecting the leftmost cells, respectively the rightmost cells, in successive rows. At top and bottom the labels are constant along each row.

Join the two changed edge midpoints in each triangle with a change. For each path from left to right give it the sign of the bit change along the left boundary in the direction from $h=0$ to $h=H$. For every assignment their signed sum is one. Indeed the changes on the left sum to one and paths returning to that side give opposite changes. Orienting all small faces consistently proves this cancellation, since the incoming and outgoing changes are opposite in each triangle and the orientation reverses across any shared edge. A path from the boundary cannot repeat a crossed edge or close into a loop.

As in [the signed-path argument](purification.md), a path together with its first labels determines all incident labels, and these labels suffice for the path to occur. Thus we obtain an exact signed decomposition by keeping only these filters for each path. This identity holds before taking norms, even if an assignment contains several crossing paths.

Let $n$ count physical crossings. Both endpoint crossings are physical and there are at most $n-1$ auxiliary crossings, since each small triangle has just one auxiliary edge. There are at most $2n-2$ passages, each changing $z$ by at most two. The endpoint midpoints are separated by $2w-1$ in $z$, hence $n\ge w/2$. Counting the first edge, its labels and at most two continuation choices per passage gives at most $2H\,4^n$ labeled paths of size $n$.

## 3. Crossing cost

Select every incident cell and the test neighbor of each incident full cell. This uses $O(n)$ cells and contains both endpoints of every fixed filter. The exterior first step in [network §2](network.md) permits arbitrary correlations on all the other exposed legs, including those at the zigzag sides.

The argument of §§4–5 of [the qubit proof](qubits.md) applies with the following details. A cell is bad if a wire incident to it is deleted. Otherwise triangular cells have the phases given above and full cells use the [two-sided estimate](diamond.md). Outside the exceptional terms of that estimate, each full cell agrees with its phase on at least $15b/16$ positions of each side. A phase difference on a join costs at most $2^{-7b/8}$. A wrong label on a full cell with a controlled test neighbor costs at most $e^{-c_1 b}$ on its test join, by (N6) or the phase difference bound.

There are $n$ distinct physical joins crossed between opposite labels. For each, consider the incident pair and any test neighbors of the pair. A cell occurs in at most twelve of these lists, at most four directly and at most four for each of its two possible incoming tests. Each list containing only controlled cells has either a phase difference or a wrong full-cell label. A given join is used at most five times for these costs, once directly and at most four times for its unique testing source. Thus with $B$ bad cells and $E$ exceptional terms chosen at good full cells, the suppression is at least the factor
$$
 \exp[-c_2 b(n-12(B+E))_+-c_3 bE].
$$
Here and below the positive constants are absolute. Summing the choices and including the bounds for good and bad cells gives
$$
 \mathcal Z(\tau)\le
 \exp\big(C_4 n\log^2(2b)-c_4 b n+C_5 b^2 B\big)
$$
uniformly in the exterior state and record. Each deletion spoils at most two selected cells. At most $C_6 b^2 n$ independent mask slots are incident to these cells. By (N3), the triangle inequality and the Bernoulli exponential moment,
$$
 \mathbb E_{\rm masks,records}\epsilon
 \le 2H\sqrt r
 \sum_{n\ge w/2}
 \exp\!\left[n\left(\log 4+\tfrac12 C_4\log^2(2b)
 -\tfrac12 c_4 b+C_6 b^2p(e^{C_5 b^2}-1)\right)\right].
$$
Take $b$ sufficiently large and then $p_*>0$ sufficiently small so the bracket is at most $-c_4 b/4$. For all sufficiently large $L$ this gives
$$
 \mathbb E_{\rm masks,records}\epsilon\le H\sqrt r\,e^{-aL}         \tag{P3}
$$
for some absolute $0<a\le\log 2$.

## 4. Simultaneous times

For $q\ge16$ the same conclusion (P3) holds after decreasing $a$ and $p_*$ if needed. Indeed the estimate immediately before (P1)'s conclusion in [the explicit proof](purification.md) is $K'\sqrt r\,t'\beta_0^L$. For $p_*\le1/32$ we have $\beta_0\le4096/4369$ and a bounded $K'$. Since $b$ is fixed, $t'=Hb+1\le (b+1)H$.

Take $T=\lfloor e^{aL/4}\rfloor$ and $H=\max(2,\lceil(T-1)/b\rceil)$, so $t'\ge T$ and $H\le T+2$. With $r=\lfloor e^{aL/2}\rfloor$ the leading-eigenvalue bound (N1) and (P3) give
$$
 \mathbb E Z_{t'}\le 2e^{-aL/2}+H e^{-3aL/4}\le5e^{-aL/2}.
$$
By the nonnegative submartingale maximal inequality,
$$
 \Pr\!\left\{\max_{0\le t\le T}Z_t>e^{-aL/4}\right\}
 \le e^{aL/4}\mathbb E Z_{t'}\le 5 e^{-aL/4}.
$$
Equivalently one can stop at the first threshold crossing and use the submartingale property up to $t'$. Taking $c=a/8$ and increasing $L_0$ if necessary gives (P2).
