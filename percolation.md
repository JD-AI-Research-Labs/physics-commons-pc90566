# Finite dimensions approaching the percolation threshold

## 1. Statements

Use the [open monitored Haar chain](proof.md) at even length $L$, finite integer dimension $q\ge2$ and integer time $t\ge L$. Write $S$ for the von Neumann entropy in nats of the left half on the normalized pure trajectory. All probability statements use the actual gates, masks and Born outcomes. The estimates below allow any independent pure initial state and are uniform in $t\ge L$.

* For each fixed $p_0<1/2$ there exist $Q<\infty$, $a>0$ and $L_0$ such that at **every** $q\ge Q$, $0\le p\le p_0$ and $L\ge L_0$,
$$
                  \mathbb E\|\rho_A\|_\infty\le e^{-aL}.         \tag{R1}
$$
* For fixed $p>1/2$ we have $\mathbb E S=O_p(\log q)$. At $p=1/2$ we have $\mathbb E S=o(L\log q)$ as $L\to\infty$, uniformly in $q$.

In particular define $p_{\rm vol}(q)$ as the supremum of rates $u$ for which the lower bound in PC‑90566 holds at that $q$, with a positive entropy coefficient and a size threshold uniform over $0\le p\le u$. Then
$$
             p_{\rm vol}(q)\le 1/2,\qquad
             \lim_{q\to\infty}p_{\rm vol}(q)=1/2 .                \tag{R2}
$$
Indeed (R1) implies $\mathbb E S\ge aL$ by Jensen. The definition needs no monotonicity of the quantum observable.

We also obtain the joint large-size and large-dimension limit for every fixed $p$,
$$
 \lim_{\substack{L\to\infty\\ q\to\infty}}\,
 \sup_{t\ge L}\mathbb E\left|
 \frac{S}{L\log q} -
 \begin{cases}
  \mu_p/2 & p<1/2,\\
  0 & p\ge1/2
 \end{cases}\right|=0.                                         \tag{R3}
$$
Here $\mu_p>0$ is the horizontal first-passage time constant in §5, in units where a step changes the horizontal coordinate by one. No relation between $L$ and $q$ is required.

[Skinner, Ruhman and Nahum](https://arxiv.org/abs/1808.05953), especially Fig. 6 and §III, give the minimal-cut and percolation picture for the rank observable. We use its elementary rank upper bound. The lower bound here is for the normalized von Neumann entropy. It uses the two-copy measurement estimate from the [chain proof](proof.md) on individual masks.

Our percolation inputs are the [Harris–Kesten theorem as proved by Bollobás and Riordan](https://arxiv.org/abs/math/0410359), including absence of an infinite cluster at $1/2$, and the [exponential cluster-volume bound, Vanneuville, Theorem 1](https://arxiv.org/abs/2304.12110). Thus for independent bond occupation with parameter $s<1/2$ on the square lattice, the cluster at any fixed vertex has at least $k$ vertices with probability at most $C_s e^{-c_s k}$.

## 2. The cut graph and the two boundary fans

Use the planar graph in [§4 of the chain proof](proof.md) **before** its face triangulation, including the auxiliary edge $e_*=AC$. A physical edge has cost zero if measured and one otherwise. Let $K$ be the minimum cost of a physical edge cut separating $A$ from $C$ after omitting $e_*$. Then $K\le L/2$ by cutting the left terminal wires.

Equivalently, start at the bounded face incident to $e_*$ and follow a dual path, crossing physical edges until the first exit to the outer face. The minimum cost of such a path, including its exit edge, is $K$. In one direction, label the two sides of any cut and take the distinguished interface of §4 there, erasing passages across auxiliary diagonals. This gives a dual trail whose cost is at most that of the cut. In the other direction, a simple dual route together with $e_*$ crosses an even number of edges on every bounded face boundary. These crossed edges meet every cycle evenly by addition modulo two. Hence they form a cut, by assigning a vertex the parity of the number of such edges on a route to it from $A$. The endpoints of $e_*$ have different labels. The same argument applies to a trail with repeated visits to faces, provided no crossed edge repeats.

For the product initial state, the tensor network across this cut gives
$$
                         S\le K\log q.                           \tag{R4}
$$
Indeed each intact crossed edge contributes a sum over $q$ indices and every measured edge factors on the two sides, so the Schmidt rank is at most $q^K$. For arbitrary initial states the same reasoning works for any cut keeping all first-layer gates together. We will use such cuts for the upper bound in (R3).

Here is the exact dual lattice needed for the estimate. Place a gate on bond $x$ at time $s$ at $(x,y)$ with $y=t-s$ increasing downwards. Bounded faces are indexed by
$$
 1\le x\le L-1,\qquad -1\le y\le t-2,\qquad x+y\equiv t+1\pmod2 .
                                                                  \tag{R5}
$$
Each pair of these points differing by $(\pm1,\pm1)$ corresponds to a single physical edge between the two faces, and these are all interior dual edges. For $L\ge4$ this follows by listing the gaps in the circuit.

* At $y=-1$ put the gap between the two final outputs of each top gate. It is a digon for equal terminals and a triangle with side $e_*$ for different terminals.
* At $y=0$ put the gap at each bond $x$ between different final suppliers. Its lower boundary goes through the gate at $(x,1)$ and its top sides are the two neighboring terminal wires, with $e_*$ also present at the central change of fan. At either idle end only one lower edge is needed. The terminal wire between consecutive gaps joins their two face indices, one at $-1$ and one at $0$. Only the very first and last terminal wires adjoin the outer face.
* For $1\le y\le t-2$, put each diamond about the missing gate location $(x,y)$, with the two neighbors at $(x,y\pm1)$ and the two at $(x\pm1,y)$. At $x=1$ or $L-1$ the outside neighbor is absent and a two-step side wire closes the triangle. Each gate-to-gate edge between consecutive rows, except on the lowest zigzag, separates the two diagonally adjacent gaps or diamonds on its sides, allowing side triangles. The lowest zigzag borders the outer face.

Thus **all** interior dual edges correspond to distinct single measurement slots. The two-slot wires are on the outside, usable only at exit. There is an exit from every face at $x=1$ or $x=L-1$, and the other exits are on $y=t-2$. The starting face has $x=L/2$ and $y\in\{-1,0\}$. In particular the entire trail except its last edge is embedded in an ordinary square lattice rotated and rescaled to steps $(\pm1,\pm1)$. An original face may be visited twice after undoing the triangulation. No physical edge repeats.

## 3. Long paths must pay for intact edges

Fix $p_0<1/2$ and choose $p_0<p'<1/2$. Couple to the infinite lattice containing (R5), with each bond independently assigned zero cost with probability $p\le p_0$ and cost one otherwise. In this section zero-cost bonds are called open. For a fixed starting vertex there are constants $\delta,c,C>0$ depending only on $p_0$ and the choice of $p'$ such that
$$
 \Pr\{\text{some trail of length }j\text{ from the vertex costs }<\delta j\}
 \le C e^{-cj}.                                                 \tag{R6}
$$
A trail may revisit vertices and has distinct edges.

To prove this choose one witnessing trail deterministically whenever it exists. Independently open each remaining closed edge with probability $(p'-p)/(1-p)\ge p'-p_0>0$. Conditional on the original configuration the chosen trail becomes entirely open with probability at least $(p'-p_0)^{\delta j}$. Its $j$ distinct edges require at least $j/2$ vertices since the degree is four. The $p'$ cluster-volume bound applies at the original starting point. Taking $\delta$ sufficiently small proves (R6). Thus if $D$ is the maximum length of such a cheap trail, zero if none, then $\Pr(D\ge k)\le C'e^{-c'k}$ for $k\ge1$.

For any distinguished path of the chain proof with $n$ physical crossings and $\ell$ intact ones, we have
$$
 \ell\ge K,\qquad n>D+1\ \Longrightarrow\ \ell\ge\delta(n-1).
                                                                  \tag{R7}
$$
Use the starting face as the fixed starting vertex and discard only the exit edge. Extra independent lattice costs outside (R5) merely extend the mask. All these estimates are uniform in the circuit duration.


## 4. Entropy within a linear additive error of the cut bound

At a fixed mask and effective record use (6), (7) and (11) in [the chain proof](proof.md). The path count there is at most $4\cdot3^{n-1}$, the length is at least $L/2$, and each path contributes at most $\sqrt r\,\kappa^{2n+1}q^{-\ell/2}$ to $\epsilon$, where $\kappa=(1-q^{-4})^{-1/2}\le2$. Choose a constant $Q_1>1$ sufficiently large that $12 Q_1^{-\delta/2}\le1/2$. For $q\ge Q_1$ use
$$
 q^{-\ell/2}\le (q/Q_1)^{-K/2} Q_1^{-\ell/2}.
$$
For $n>D+1$ the remaining sum is bounded by a convergent geometric series by (R7). For $n\le D+1$ use $Q_1^{-\ell/2}\le1$. Therefore, with $B=K\log(q/Q_1)$,
$$
                 \epsilon\le \sqrt r\, e^{C(1+D)}e^{-B/2}        \tag{R8}
$$
where constants here may depend on $p_0$. This inequality holds for every extension of the mask used in §3.

Given these mask variables use $k=\lfloor e^{B-z}\rfloor$, $r=\lfloor e^{B-2z/3}\rfloor$ for $0\le z\le B$. They are admissible since $K\le L/2$. Applying the leading-eigenvalue bound (7) conditionally gives
$$
       \mathbb E_{\rm cond}\sum_{i\le k}\lambda_i
       \le (2+e^{C(1+D)})e^{-z/3}.
$$
Conditioning on the additional independent lattice variables has no effect on the gate law. Integrate the lower tail of the logarithm of the eigenvalue index sampled with probabilities $\lambda_i$, as after (13) there. This yields
$$
            \mathbb E_{\rm cond} S\ge B-C'(1+D).
$$
Averaging and using the bounded mean of $D$ gives, for all $q\ge2$,
$$
             \mathbb E S\ge \mathbb E K\log q-C''_{p_0} L.       \tag{R9}
$$
For $q<Q_1$ this follows just from nonnegativity by enlarging the constant. Thus (R4) and (R9) give a two-sided estimate for product input, with a dimension-independent additive error per site.

For (R1), except with probability $O(e^{-cL})$, $D<L/2-1$. Then every path satisfies $\ell\ge\delta(n-1)$. Choose the fixed $Q$ still larger so that $12 Q^{-\delta/2}\le 1/4$. For every $q\ge Q$, use $Q^{-\delta(n-1)/2}$ for each physical path weight $q^{-\ell/2}$ and sum from $n\ge L/2$. This gives $\epsilon\le\sqrt r\,e^{-c_0 L}$ for some $c_0>0$ and all large $L$. Taking $k=1$ and $r=\lfloor e^{c_0L/2}\rfloor$, decreasing $c_0$ if needed, gives an exponentially small mean largest eigenvalue. On the excluded masks it is at most one. This proves (R1).

## 5. The passage-time constant

Use the infinite lattice of §3 translated to contain the origin. Write $T(x,y)$ for the minimum total cost among all routes between vertices $x,y$. The deterministic graph distance is the maximum-coordinate distance, so $T(x,y)\le\|x-y\|_\infty$. Let
$$
 \mu_p=\inf_{d\ge2,\ d\ {\rm even}}
             \frac{\mathbb E\,T(0,(d,0))}{d}.
$$
Subadditivity by translation shows this is also the limit along even $d$. It is positive for $p<1/2$. In fact any simple minimizing route to $(d,0)$ has length at least $d$ and hence costs at least $\delta d$ unless $D\ge d$. The expected value of a passage time to any vertex $x$ is at least $\mu_p\|x\|_\infty$. For the first coordinate, reflect the route to get
$$
 2\mathbb E\,T(0,x)\ge \mathbb E\,T(0,(2x_1,0))\ge 2\mu_p|x_1|,
$$
and use axis symmetry for the other.

We give details for convergence of the cuts to avoid requiring any shape theorem at a boundary. First,
$$
 \operatorname{Var}T(0,x)\le C_p(1+\|x\|_\infty).               \tag{R10}
$$
Restrict to a finite square centered at the origin of radius at least $\|x\|_\infty+1$. The passage cost is at most $\|x\|_\infty$ by a shortest lattice route. Pick a simple minimizing route with deterministic tie breaking. Its length is at most $D+\|x\|_\infty/\delta$, by (R6). The Efron–Stein inequality bounds the variance by the sum over edges of the expected squared positive cost increases upon independently resampling one edge. Indeed reveal the independent edges one at a time. The variance is the sum of the mean squares of the increments of the conditional expectations. For each increment use the conditional variance formula as half the expected squared difference under two independent draws of that edge. Jensen over the as yet unrevealed edges bounds this by half the corresponding expected squared difference of the costs themselves, which equals the expected squared positive increase by symmetry. Each increase is at most one and possible only on the chosen route. This proves the bound for every such square. Let the radius grow and use bounded convergence to obtain (R10).

For $R=L/2-2$ and $L$ large, every dual route from the starting face to an exit reaches maximum-coordinate distance $R$ before leaving (R5). Its cost is at least
$$
                    M_R=\min_{\|x\|_\infty=R}T(0,x),
$$
after translating the root. Fix $\zeta>0$. Choose a net of $O_\zeta(1)$ lattice points of this perimeter within distance $\zeta R$ of every perimeter point, possible for large $R$ by spacing the points along the four sides. The deterministic distance bound and (R10) give
$$
 \mathbb E(\mu_p R-M_R)_+
 \le \zeta R+O_{p,\zeta}(\sqrt R).
$$
Indeed at the net points the expected positive shortages are bounded by the standard deviations, and the maximum is bounded by their sum. Sending $\zeta$ down to zero gives
$$
                   \mathbb E(\mu_p L/2-K)_+=o(L).              \tag{R11}
$$

For an upper estimate let $K_{\rm side}$ minimize over routes exiting a lateral side and staying in rows $y\le \lfloor t/2\rfloor$ of (R5). Such routes keep all first-layer gates together in the corresponding cut, since the entire lowest zigzag is untouched. Thus $S\le K_{\rm side}\log q$ for every input allowed here and all large $L$.

Fix $\zeta>0$. Choose even $d$ with $\mathbb E T(0,(d,0))\le(\mu_p+\zeta)d$. Choose a fixed lattice square of radius $M\ge d+2$ centered at the origin such that the same passage restricted to this square has mean at most $(\mu_p+2\zeta)d$, by bounded convergence. Starting at the central face, go down $2M$ steps zigzagging to return to the same horizontal coordinate. At this depth concatenate translates of the restricted horizontal passage to the right in increments of $d$, stopping while the remaining distance to $x=L-1$ is between $M$ and $M+d$. All the translated squares fit for large $L$, uniformly in $t\ge L$. The remaining distance can be covered by zigzagging horizontally to the lateral edge and exiting. The total additional cost outside the translated passages is $O(M+d)$. Any loops can be erased. Linearity of expectation suffices even for overlapping translated squares. This proves
$$
 \mathbb E K_{\rm side}\le (\mu_p+2\zeta)L/2+O(M+d).
$$
Since $K\le K_{\rm side}$, (R11) and $\zeta\downarrow0$ give $K/L,K_{\rm side}/L\to\mu_p/2$ in $L^1$, uniformly in $t\ge L$.

Finally
$$
 0\le\mathbb E\left(\frac{K_{\rm side}}L-\frac{S}{L\log q}\right)
 \le\frac{\mathbb E(K_{\rm side}-K)}{L}+\frac{C''_{p_0}}{\log q}
$$
by (R9). This proves (R3) for $p<1/2$.

## 6. The opposite regime

For $p\ge1/2$ use the physical gate graph directly. Keep each ordinary gate-to-gate wire when intact, with probability $1-p$. A two-step side wire between $(1,y)$ and $(1,y+2)$ can be subdivided at $(0,y+1)$, and on the other side similarly at $x=L$. Both new bonds must be retained for that wire to transmit, exactly the two independent mask decisions. All these bonds are distinct from the ordinary ones. Thus connectivity is dominated by independent bond occupation at $1-p$ on the infinite rotated square lattice.

Keep final sites separate in this argument. For a fixed record the measured links factor, so a connected component touching only left final sites and no first-layer gate supplies a pure tensor factor on the left. The same holds for any measured final site separately. Only left sites whose supplying gate can reach a right supplier or the initial row need to be counted. Counting all such sites even if their terminal wires are deleted only increases the bound. The entropy is at most their number times $\log q$. This reasoning permits arbitrary entanglement in the input, since all components reaching the initial row are counted.

A left site $i$ has a supplying gate at coordinate $x=i$ or $i-1$, in row zero or one. Reaching a right supplier requires horizontal displacement at least $L/2-i$, and reaching the initial row requires displacement at least $t-2$. Therefore, with $\psi_s(k)$ the probability that a fixed lattice vertex has an occupied cluster of radius at least $k$ at occupation $s$,
$$
 \mathbb E S\le \log q\sum_{k=0}^{L/2-1}\psi_{1-p}(k)
$$
for $t\ge L\ge4$. For $p>1/2$ the sum is bounded by the subcritical volume estimate. At $p=1/2$, $\psi_{1/2}(k)\to0$ by absence of an infinite cluster and the sum is $o(L)$ by Cesàro averaging. This proves the remaining statements, including (R3) by nonnegativity.
