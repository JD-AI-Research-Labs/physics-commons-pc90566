# A fixed interval of measurement rates for monitored **qubits**

## 1. Statement

In the open monitored Haar chain of [PC-90566](https://github.com/OpenRSI-Foundation/physics-commons/issues/4136) take **$q=2$**. Start in the specified product state, or any independent pure state, on an even number $L$ of sites. At each step alternate the odd and even matchings, beginning with odd, using independent Haar two-qubit gates. After each layer measure each site independently in the computational basis with probability $p$, retaining the Born record. Write $\rho_A$ for the normalized state of the left half, tracing the right half $C$.

**Theorem.** For some absolute $p_*>0,\alpha>0,L_0$ and all $0\le p\le p_*$, even $L\ge L_0$ and integer $t\ge L$,
$$
             \mathbb E\|\rho_A(t)\|_\infty\le e^{-\alpha L}.        \tag{Q1}
$$
In particular $\mathbb E S(\rho_A(t))\ge\alpha L$ in nats, and the probability that the min-entropy in nats is below $\alpha L/2$ is at most $e^{-\alpha L/2}$. These follow from Jensen and Markov. The expectation includes masks, gates and records, separately at each time. This strengthens the [explicit dimension-16 result](proof.md) on local dimension. The present argument does not give a comparably useful numerical rate.

We retain the Bell-pair representation and the idea of summing free measurements from the [chain proof](proof.md) and [McGinley, Ho and Malz](https://arxiv.org/abs/2410.23248). Motivated by the Pauli splitting in our [qubit strip proof](https://github.com/JD-AI-Research-Labs/physics-commons-pc90565/tree/28785e0c476e202fc5d6d8b4b02c27bfed1e8f72), we split groups of wires. A new [two-sided estimate](diamond.md) allows an arbitrary boundary state, including correlations between inputs and outputs. The [network calculation](network.md) supplies the exact constants and explains the Born normalization. We use both notes as parts of the proof.

## 2. A triangular region inside the chain

Choose a sufficiently large integer $b$, fixed independently of $L,t$. Let $m$ be the largest even integer at most $L/(4b)$, taking $L$ large enough that $m\ge8$. Use the lattice points
$$
          u,v\ge0,\quad u+v\le mb-1
$$
for gates on bond $x=x_0+u-v$ at step $s=t-(mb-1)+u+v$. Choose $x_0$ within one of $L/2$ so that $x_0\equiv t-(mb-1)\pmod 2$. These gates exist because the left site of the active bond has the parity of the step. The entire triangle lies in the interior of the chain and after step one. The two inputs come from the west and south whenever their predecessors are in the region. The outputs go east and north, except at the top $u+v=mb-1$ where they go to terminal sites.

Use cells indexed by $i=\lfloor u/b\rfloor,j=\lfloor v/b\rfloor$. For $i+j<m-1$ these are full squares of $b\times b$ gates. At $i+j=m-1$ they are the triangular halves with local coordinates summing to at most $b-1$. Each shared side between horizontal or vertical neighbors has exactly $b$ wires. Each triangular cell supplies $2b$ consecutive terminal sites. Label the first $m/2$ triangles from the left (increasing $i$) by one and the other half by zero. Indeed the last bond of the left group is $x_0-1$, so its last site is $x_0$. With the possible displacement of one site, at most one triangle has terminals on both sides of the actual cut. Always allow this triangle as an exceptional **location**, independently of the mask.

Assign a binary label to every full cell by splitting the $b$ wires from it to its east neighbor as in [network §2](network.md). On an intact group, label one retains the Pauli strings with at least $b/2$ nonidentity entries and zero retains the rest. On a group with any deletion, label zero gives the original factor and one gives zero. These test groups are disjoint, and the sum over labels restores the exact state for each fixed mask and effective record.

## 3. A path and its selected cells

In the grid of cell indices join horizontal and vertical neighbors and the pairs $(i+1,j),(i,j+1)$ where both exist. This triangulates the region with the top row forming the slanted boundary. In each small triangular face connect the midpoints of the two edges with different endpoint labels, if present. There is exactly one crossing on the top boundary, at the central change of label. The path from there ends on $i=0$ or $j=0$. No edge is crossed twice. The sign of the first change is fixed, and each next crossing shares a vertex with the preceding one. Thus the path specifies its incident labels, and fixing those labels forces that same path for all assignments elsewhere.

Let $n$ count the horizontal and vertical crossings. Each small face has exactly one diagonal, so there are at most $n+1$ diagonal crossings. The starting midpoint has both coordinates $m/2-1/2$. Each passage changes a coordinate by at most one and there are at most $2n$ passages. Hence $n\ge m/8$. The number of possible paths with given $n$ is at most $2^{2n+1}$, by two choices per passage and summing over the possible lengths.

Sum over the unconstrained labels first, keeping the filters only on the incident full cells. Select all incident cells and also the east neighbor of each incident full cell. This uses at most $C_0 n$ cells for a numerical constant $C_0$. It includes both ends of all filtered groups and every pair joined by a horizontal or vertical crossing. The resulting signed operator for this path can be estimated by (N3) in [the network calculation](network.md). In particular $Z$ there is the operator before terminal compression for the selected gates and a normalized exterior state $\tau$. We next bound $\mathcal Z(\tau)$ uniformly in $\tau$ and the effective record.

## 4. Suppression per crossing

A selected cell is **bad** if it is the exceptional location from §2 or any wire incident to any of its gates is deleted. This includes all internal, terminal and exposed wires. Let $B$ be the number of bad selected cells. The other cells are good.

* For a good full cell use the expansion (D1) from [the square estimate](diamond.md) of its transfer matrix $W_b$ in product spin vectors on its four sides. The sum of absolute coefficients is at most $\exp(C\log^2(2b))$. For the exceptional terms of (D2) this sum is at most $\exp(-cb)$. Each remaining term has one common bit agreeing with all but at most $b/16$ positions on **each** side. Call this bit its phase.
* A good triangular cell with terminal bit $z$ supplies precisely a product of spins $z$ on its two input sides. Indeed the terminal spins in (N3) are equal throughout the cell. The transposed Haar projection preserves matching spins, so they propagate to the inputs with coefficient one. This triangle has phase $z$.
* For a bad cell use the coordinate expansion in the Pauli basis of the network. The sum of absolute coefficients costs at most $\exp(Cb^2)$. There are at most $4b^2$ gate legs, with four coordinates each, and every individual transfer entry, terminal factor and deletion vector entry in the network rule has magnitude at most one. For a deleted shared wire keep the two independent deletion vectors at their respective cells. A fixed impossible label on a defective group gives zero.

In each product term all remaining edge contractions have magnitude at most one. For two spin sides this follows from (N6), also with a filter. A join involving a coordinate side fixes its Pauli indices, again giving at most one. At exposed wires, even when some indices are fixed by bad cells, use (N5). In particular there is no dimensional factor for the unmeasured exterior of the triangle.

For a fixed choice of exceptional full cells in (D2), let $E$ be their number. Treat these and the bad cells temporarily as uncontrolled. Between two controlled cells of different phases the shared group gives at most $2^{-7b/8}$ by the spin overlap. If a controlled full cell has a fixed label different from its phase and its east neighbor is controlled, this east join costs at most $e^{-c' b}$. Indeed different phases already give this. With common phase zero fewer than $b/2$ positions can have two ones, so label one is impossible. With common phase one at least $7b/8$ positions have two ones, so label zero is exponentially suppressed by (N6).

Each of the $n$ crossed neighboring pairs consists of two incident cells with different labels. Associate to the pair its two cells and the east test neighbors of its full cells. Each cell belongs to at most eight such lists, since it can occur directly or as the east neighbor of just one other cell, and a cell has at most four crossed neighboring edges. At least $n-8(B+E)$ pairs therefore have only controlled cells in their lists. For each of these pairs either the phases differ across that side, or one of its full cells has the wrong label for its phase. In the latter case use its east test. A given join is used at most five times, once as the crossed side and at most four times as a test of its western cell.

The product of all join factors thus costs at most
$$
          \exp[-c_5 b\, (n-8(B+E))_+].
$$
The exceptional expansions also cost $e^{-cb E}$. Since $n\le(n-8(B+E))_++8(B+E)$, summing over at most $2^{C_0 n}$ choices of exceptional cells yields
$$
 \mathcal Z(\tau)\le
 \exp\big(C_6 n\log^2(2b)-c_6 b n+C_7 b^2 B\big)              \tag{Q2}
$$
for absolute positive constants. Absolute values were taken only after the exterior was conditioned and the two-sided cell decompositions made. In particular signs of the original filters cause no positivity assumption on the corresponding states.

## 5. Averaging the mask

For any given geometric path, at most $C_8 b^2 n$ independent mask slots are incident to selected cells. A measured slot can make at most two of those cells bad. Hence $B\le1+2Y$ with $Y$ the sum of those independent Bernoulli variables. With (N3) and (Q2), the mean contribution of this path to $\epsilon$ is at most
$$
 \sqrt r\,\exp\left(
    C_7 b^2/2+C_6 n\log^2(2b)/2-c_6 b n/2
        +C_8 b^2 n\, p(e^{C_7 b^2}-1)\right).
$$
Here the path sum may include zero terms, and the bound is uniform before averaging the record. The geometric paths and their prescribed labels can be enumerated independently of the mask. Choose $b$ large enough that
$$
    \log 4 + C_6\log^2(2b)/2 \le c_6 b/8,
$$
then choose $p_*>0$ so small that $C_8 b^2 p_*(e^{C_7 b^2}-1)\le c_6 b/8$. The triangle inequality and the count in §3 now bound $\mathbb E_{\rm masks,records}\epsilon$ by
$$
    2\sqrt r\,e^{C_7 b^2/2}\sum_{n\ge m/8} e^{-c_6 b n/4}
       \le \sqrt r\, e^{-aL}
$$
for some absolute $a>0$ and all sufficiently large $L$, since $m\ge L/(4b)-2$ and $b$ is fixed. This estimate has no dependence on $t$.

Decrease $a$ if needed so $a\le\log 2$, and use $r=\lfloor e^{aL/2}\rfloor\le 2^{L/2}$. With $k=1$ in (N1) the mean largest eigenvalue is at most $2e^{-aL/2}+e^{-3aL/4}$, proving (Q1). No estimate of the actual transition point follows.
