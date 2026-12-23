# A volume law for Born trajectories of a monitored Haar chain

## 1. Result

Consider the [model of PC‑90566](https://github.com/OpenRSI-Foundation/physics-commons/issues/4136). Take an open chain of even length $L$ with fixed local dimension $q\ge2$ and initial state $|0\rangle^{\otimes L}$. At each odd step apply independent Haar $U(q^2)$ gates on odd bonds and at each even step on even bonds. After **each** layer measure each site independently with probability $p$ in the computational basis, including idle end sites. Retain the Born outcomes and normalize the pure trajectory. All masks and gates are fresh. Write $A$ for the left half, $C$ for the right half and $S$ for von Neumann entropy in nats.

**Theorem.** A sufficient condition for a volume law at every integer $t\ge L$ is
$$
 \beta=\frac{3}{1-q^{-4}}\left(q^{-1/2}+2p\right)<1.
$$
In fact, for any fixed $p_0$ satisfying this condition and all $0\le p\le p_0$,
$$
 \mathbb E\,S(\rho_A(t))\ge
 \log(1/\beta_0)\,L-O_{q,p_0}(1),
 \qquad
 \beta_0=\frac{3(q^{-1/2}+2p_0)}{1-q^{-4}}.                  \tag{1}
$$
This holds also for any independent pure initial state. The expectation includes masks, gates and records, separately at each fixed time. In particular **$q=16$ and $p_0=1/32$** answer the existence question affirmatively. One can take $c=\log(1/\beta_0)/2$ for all sufficiently large even $L$. We also bound the mass in the leading eigenvalues of $\rho_A$ in (13).

The proof uses the distillation and separating-wall method of [McGinley, Ho and Malz](https://arxiv.org/abs/2410.23248), especially §§IV–V and Eqs. (42)–(59) on measurement-induced entanglement in two dimensions. We give the steps needed here explicitly. Conditioning on the measurement outcomes converts the **entire spacetime** circuit into a network of Bell pairs measured by local Haar-unitary Choi POVMs. The centered maps for these POVMs have squared Hilbert–Schmidt norm amplification at most $(1-q^{-4})^{-1}$. The two terminal regions are adjacent, giving a distinguished interface whose location at the top is fixed. Counting just this interface makes the estimate uniform even for arbitrarily large $t$.

## 2. A tensor network with the exact Born law

Fix a measurement mask. Draw a vertex for each gate, with two input and two output legs of dimension $q$. Each output continues along its site to the next active gate or, at the end of the circuit, to terminal $A$ or $C$. Call these lines **physical edges**, keeping parallel edges distinct. Each has one or two measurement slots. The second slot occurs only if a site is idle for a layer before the next gate or at the end. Every site is active at step one. The slots partition all mask decisions.

An edge is deleted if any of its slots is measured. All measurements on that edge then have the same outcome, since there is no intervening unitary. Let $m$ count deleted edges, and fix one effective outcome $y_e$ for each. Let $G$ be the number of gates. There are $2G$ physical edges. Build a normalized state $\Psi$ on all vertex and terminal legs as follows.

* An undeleted edge carries the Bell pair $q^{-1/2}\sum_i|i,i\rangle$.
* A deleted edge carries $|y_e,y_e\rangle$.
* The remaining first-layer inputs carry the initial state.

These factors are in tensor product. We use $\Psi$ also for the associated density operator.

At each gate put $d=q^2$ and take the rank-one measurement with bra
$$
 B_U=\sqrt d\sum_{i,j=1}^d U_{ji}\langle i,j|,\qquad
 T(X)(U)=B_U X B_U^\dagger,                                   \tag{2}
$$
relative to normalized Haar measure on $U(d)$. Here $i$ denotes the two incoming indices and $j$ the two outgoing indices. The first Haar moment gives $\int B_U^\dagger B_U\,dU=I$. Thus $T$ is a measurement channel with scalar density as output.

For any collection $\mathbf U$ of gates, contracting these bras against the state vector gives exactly
$$
 d^{G/2}q^{-(2G-m)/2}\,|\psi_{\mathbf U,y}^{\rm un}\rangle
 =q^{m/2}|\psi_{\mathbf U,y}^{\rm un}\rangle,                  \tag{3}
$$
where the vector on the right before scaling is the original unnormalized trajectory on $AC$. Indeed an undeleted edge identifies the indices with the Bell normalization, and a deleted edge fixes the two indices as a rank-one projector would. This also holds for edges ending at the terminals.

Write $\omega_y(\mathbf U)$ for the actual Born probability of the indicated record conditional on the original gates and mask. The network density with respect to product Haar measure is $q^m\omega_y(\mathbf U)$. Its integral is one by POVM completeness. Thus the original probability of $y$ after integration over the gates is $q^{-m}$, and the network samples exactly the conditional gate law given $y$. Its normalized terminal state is the original normalized trajectory. We will bound the conditional expectation for every $y$ and then average. No assertion of uniform outcomes at fixed gates is needed.

## 3. Two centered maps

For a gate write $D(X)(U)=\operatorname{Tr}X$ and $\Theta=T-D$. The norm on matrices below is Hilbert–Schmidt, denoted by $\|\cdot\|_2$. On functions with matrix values we integrate its square against the reference probability measure.

**Gate bound.** With $\kappa=(1-q^{-4})^{-1/2}$,
$$
 \int|\Theta(X)(U)|^2\,dU\le\kappa^2\|X\|_2^2.                \tag{4}
$$
For a direct proof let $M_U=B_U^\dagger B_U$. It is a scalar multiple of a maximally entangled projector on $d$ by $d$, has trace $d^2$ and both partial traces $d I$. Hence $M_U-I$ lies in the product of the two traceless operator spaces. Its law is invariant under independent unitary conjugations on the two legs by left and right Haar invariance. Its covariance on that product space is scalar. Indeed the conjugation action on traceless complex matrices is irreducible. Averaging over diagonal phases with a nontrivial matrix-entry character extracts an off-diagonal matrix unit from any element with such an entry. Any nonzero traceless diagonal element first acquires one by a two-index rotation. Permutations and rotations of a matrix unit span all off-diagonal units and diagonal differences. Schur's lemma on the first factor and then on the second gives the scalar claim. The covariance trace is
$$
 \|M_U-I\|_2^2=d^4-d^2.
$$
Dividing by $(d^2-1)^2$ gives $d^2/(d^2-1)=\kappa^2$, proving (4).

**Terminal bound.** Write $N=q^{L/2}$, and let $1\le r\le N$ be an integer. Let $V$ be the first $r$ rows of a Haar $U(N)$ matrix, with distribution $dV$. Define a measurement on $A$ retaining an $r$-dimensional quantum output, and its centered version, by
$$
 T_A(X)(V)=\frac Nr V X V^\dagger,\qquad
 \Theta_A(X)(V)=T_A(X)(V)-\frac{I_r}{r}\operatorname{Tr}X .
$$
This instrument preserves integrated trace since $\mathbb E V^\dagger V=(r/N)I$. It satisfies
$$
 \int\|\Theta_A(X)(V)\|_2^2\,dV\le\|X\|_2^2.                 \tag{5}
$$
To see this take $Y=X-I_N\operatorname{Tr}X/N$ and $P=V^\dagger V$. By the two-copy unitary twirl $\mathbb E(P\otimes P)=a I+bF$, where $F$ swaps the copies. Taking traces against $I,F$ yields $a=(r^2-r/N)/(N^2-1)\le r^2/N^2$. Expanding $\mathbb E\operatorname{Tr}(P Y^\dagger P Y)$ gives $a\|Y\|_2^2+b|\operatorname{Tr}Y|^2=a\|Y\|_2^2$. This gives (5) after multiplication by $(N/r)^2$.

### From the centered output to leading eigenvalues

For this fixed mask and effective record define
$$
 X(\mathbf U,V)=
 \left(\Theta_A\otimes \operatorname{Tr}_C
       \otimes\bigotimes_{g=1}^G T_g\right)(\Psi)(\mathbf U,V),
 \qquad
 \epsilon=\int\|X(\mathbf U,V)\|_1\,d\mathbf U\,dV,             \tag{6}
$$
using the trace norm. By (3), $\epsilon$ is the conditional mean of $\int\|\Theta_A(\rho_A)(V)\|_1dV$.

Write $\lambda_1\ge\cdots\ge\lambda_N$ for the eigenvalues of $\rho_A$. For a fixed normalized state let $\rho^{(k)}$ retain the first $k$ terms of its spectral decomposition, $1\le k\le N$. For each $V$ take $Q_V$ to be the projection onto the image under $V$ of the span of these $k$ eigenvectors. Then
$$
 \operatorname{Tr}T_A(\rho^{(k)})(V)
 \le\operatorname{Tr}\big[Q_V T_A(\rho_A)(V)\big]
 \le k/r+\|\Theta_A(\rho_A)(V)\|_1 .
$$
The first inequality uses positivity and support, the second uses $\operatorname{rank}Q_V\le k$. Integrating, then averaging the original normalized states, gives
$$
 \mathbb E\sum_{i=1}^k\lambda_i
 \le k/r+\mathbb E_{\rm masks,records}\epsilon .               \tag{7}
$$
This avoids any continuity estimate with a dimension-dependent loss.

## 4. A distinguished path in the circuit graph

Keep the physical edges of the graph even when their Bell pairs were deleted. Add one auxiliary edge $e_*$ joining $A$ to $C$ above the circuit. We describe the planar embedding for even $L\ge4$ and $t\ge L$.

Place the gate on bond $x$ at step $s$ at $(x,t-s)$, with the second coordinate increasing downwards. Interior wires join diagonally adjacent vertices in consecutive rows. The side wires across idle steps join $(1,y)$ to $(1,y+2)$ and similarly at $L-1$ whenever both vertices exist. The bounded faces of this gate strip are diamonds and side triangles. Indeed between neighboring rows the diagonal edges form a zigzag from one side to the other. The region between two successive zigzags consists of the diamonds between consecutive shared vertices and a triangle wherever the side is closed by a two-row wire. The lowest zigzag between steps one and two is on the outer face. The input state on the first-layer legs adds no graph edges.

At the top, join each final site to its terminal in site order by a fan of edges, first the $A$ sites and then the $C$ sites. Consecutive sites have supplying gates that coincide or are separated by at most two edges of the upper zigzag. Distinct top gates two bonds apart are linked via their common neighbor one row below. A final idle end site uses the gate one row below and only one zigzag edge to the next supplier. Thus each additional bounded face has two terminal wires and zero, one or two zigzag edges, with $e_*$ also present for the face between the two fans. In particular all bounded faces have degree at most four, except for the one incident to $e_*$ which has degree at most five. Parallel edges can bound digons.

Triangulate the bounded faces of degree four or five by drawing one or two auxiliary diagonals inside each. Keep digons. These auxiliary edges carry no quantum systems, and $e_*$ is on the outer face.

### The path and its certificates

Expand every $T_g=D_g+\Theta_g$ in (6). Label the gate $+$ for $D_g$ and $-$ for $\Theta_g$, with $A$ fixed $-$ and $C$ fixed $+$. In each bounded triangle or digon, exactly zero or two edges have opposite endpoint labels. In the latter case join their midpoints inside the face. The path starting at the midpoint of $e_*$ must end at another outer boundary edge, since at every interior midpoint used there is degree two and the starting point has degree one. No edge is crossed twice. Other arcs or loops are immaterial.

For a realized path $W$, its ordered crossed edges starting with $e_*$ uniquely determine all labels on their endpoints. In each triangle the incoming and outgoing edges share a vertex, so the two known incoming labels determine the labels of the outgoing edge. The digon case is immediate. Conversely, fixing just these endpoint labels forces this exact path for **every** assignment on the other vertices, because each visited face already has its two required crossings. Thus the sets of assignments so specified partition all assignments. This is what allows unrestricted sums on all other gates, including possible additional interfaces.

Write $n$ for the number of physical edges crossed, including the last edge. We need three bounds.
$$
 n\ge L/2,\qquad
 \#\{W\text{ with }n\text{ physical crossings}\}\le 4\cdot 3^{n-1},
 \qquad
 \#\{\text{fixed negative gates}\}\le 2n+1.                   \tag{8}
$$

For the length bound, the crossed edges, including $e_*$ and any crossed auxiliary diagonals, have even intersection with the boundary of each bounded face. Summing boundaries modulo two gives even intersection with every simple cycle. Consequently every physical path from $A$ to $C$ must cross this set on a physical edge, by adjoining $e_*$ to a simple such path.

There are at least $L/2$ edge-disjoint physical paths from $A$ to $C$. To see this, trace site labels from the final row backwards for $L$ steps, formally interchanging the two labels at every active bond and leaving idle sites unchanged. This permutation reverses the order. In detail, a label moves one step in the same direction at each layer until it reaches an end, stays put for one layer and then moves in the opposite direction. An initially idle label starts with that pause. A label starting at $i$ and heading right has $L-i$ right steps, one pause and $i-1$ left steps. The left-going case is symmetric. Both end at $L+1-i$, independently of the starting parity. For each pair $i,L+1-i$ the labels therefore meet in a gate, since their relative order reverses. Follow their two traces to their first such meeting and join there. Distinct traces use disjoint physical edges because interchanges just permute the two wires. The resulting paths can be shortened to simple paths without adding edges. This proves the first part of (8).

For the count, consider a passage through an original bounded face before triangulation. Given the entering edge and the departing edge, the route through its subdivision is unique, since the adjacency graph of the small faces across its inserted diagonals is a tree. The route cannot repeat a crossed edge. Thus there are at most four departure choices from the initial face and at most three on each subsequent passage. After leaving the initial face the only possible passages back into it enter by a physical edge. Even there the departure cannot be $e_*$, already used, so at most three choices remain. This proves the middle bound. The first passage can cross at most two diagonals. All later passages through ordinary faces cross at most one each. **Across all passages** through the initial face at most two diagonals can be crossed. There are $n$ passages ending with physical edges, so at most $n+1$ diagonals are crossed overall. Each physical or diagonal crossing fixes at most one negative gate, while $e_*$ fixes none. This proves the last bound.

## 5. Summing all other gates before taking norms

For a path $W$ let $H$ be its fixed negative gates and $P$ its fixed positive gates. The remaining gates $F$ are free. The partition in §4 and multilinearity give the exact decomposition $X=\sum_W X_W$, with
$$
 X_W=\left(\Theta_A\otimes\operatorname{Tr}_C
       \otimes\bigotimes_{g\in H}\Theta_g
       \otimes\bigotimes_{g\in P}D_g
       \otimes\bigotimes_{g\in F}T_g\right)(\Psi).              \tag{9}
$$
In particular the free gates use their original positive measurement channels.

First trace $C$ and $P$, and perform all free measurements, keeping their outcomes. This gives an ensemble of normalized states $\tau$ on $A$ and $H$ with total probability one. The $D_g$ outcomes just supply uniform reference measures. Let $\ell$ be the number of undeleted physical edges crossed by $W$. Every such edge is a Bell pair from $A$ or $H$ to $C$ or $P$. The trace on the positive end leaves its other half maximally mixed in tensor product with all remaining systems. The free operations act on none of these halves. Even after conditioning on their outcomes we therefore have
$$
 \|\tau\|_2\le q^{-\ell/2}.                                   \tag{10}
$$
This uses only the independent Bell edge factors, allowing any pure input on the initial legs.

For the remaining operations, use $\|Z\|_1\le\sqrt r\,\|Z\|_2$ on the $r$-dimensional output and Cauchy–Schwarz over the remaining probability measures. The Hilbert-space operator norms from (4) and (5) multiply on tensor products because all these reference measures are independent. Thus each normalized state contributes at most $\sqrt r\,\kappa^{|H|}\|\tau\|_2$. Integrating the free outcomes with their actual weights gives
$$
 \int\|X_W\|_1\le \sqrt r\,\kappa^{2n+1}q^{-\ell/2}.           \tag{11}
$$
The estimate is independent of the effective outcome values. In particular we may now use the triangle inequality over the distinguished paths.

## 6. Averaging the mask and choosing the output size

The set of possible paths and their certificates depend only on the circuit geometry. Each physical edge is deleted with probability at most $2p$, independently between edges because their measurement slots are disjoint. Since no physical edge repeats on the path,
$$
 \mathbb E_{\rm masks}q^{-\ell/2}\le(q^{-1/2}+2p)^n.
$$
Combining (8) and (11), for $p\le p_0$ we obtain
$$
 \mathbb E_{\rm masks,records}\epsilon
 \le \sqrt r\sum_{n\ge L/2}4\cdot3^{n-1}\kappa^{2n+1}(q^{-1/2}+2p)^n
 \le \frac{4\kappa}{3(1-\beta_0)}\sqrt r\,\beta_0^{L/2}.        \tag{12}
$$
No factor proportional to $t$ occurs since the starting edge of the path is fixed.

Let $a=\log(1/\beta_0)>0$, $K=4\kappa/[3(1-\beta_0)]$. For $0\le z\le aL$ take
$$
 k=\lfloor\exp(a L-z)\rfloor,\qquad
 r=\lfloor\exp(a L-2z/3)\rfloor .
$$
Then $1\le k\le r\le N$ since $\beta_0\ge q^{-1/2}$. From (7) and (12) we obtain
$$
 \mathbb E\sum_{i=1}^{\lfloor\exp(a L-z)\rfloor}\lambda_i
 \le(2+K)e^{-z/3}.                                            \tag{13}
$$
In particular $\mathbb E\|\rho_A\|_\infty\le(2+K)e^{-aL/3}$.

Conditional on the trajectory, draw an index $I$ with probabilities $\lambda_i$. Since $\lambda_i\le1/i$, the mean entropy is at least $\mathbb E\log I$. By integration of the lower tail in (13),
$$
 aL-\mathbb E\log I
 \le\mathbb E(aL-\log I)_+
 \le\int_0^{aL}\min(1,(2+K)e^{-z/3})\,dz
 \le 3\log(2+K)+3.
$$
For $q=16$ and $p_0=1/32$, $\beta_0=(15/16)/(1-16^{-4})<1$. This proves (1) at fixed finite dimension and positive rate. The condition is sufficient only and gives no location for the phase transition.
