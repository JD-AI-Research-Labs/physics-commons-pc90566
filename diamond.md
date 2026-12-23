# A two-sided estimate for a square of Haar second moments

We prove the estimate used in the [qubit argument](qubits.md). A square of $b\times b$ gates in light-cone coordinates receives wires from the west and south and sends them north and east. Number its $2b$ incoming positions along the boundary from the northwest to the southeast corner. Use the same convention on its outputs. The two sides on each boundary have $b$ positions each.

On one wire take the unit vectors
$$
 |0\rangle=e_I,\qquad |1\rangle=(e_I+e_X+e_Y+e_Z)/2
$$
in the real space with orthonormal Pauli indices. Their inner product is $1/2$. We use spin strings in this **nonorthogonal** basis. At a gate apply the orthogonal projection onto the span of $|00\rangle,|11\rangle$. Write $W_b$ for the resulting map through the whole square. It admits a unique two-sided expansion
$$
               W_b=\sum_{t,s} A_{ts}|t\rangle\langle s| .          \tag{D1}
$$
This is an equality on the entire space since the local projection has range and input support in the product spin span and every external wire meets a gate.

**Lemma.** There are absolute $C,c>0$ such that
$$
 \sum_{t,s}|A_{ts}|\le \exp(C\log^2(2b)),\qquad
 \sum_{(t,s)\ \mathrm{exceptional}}|A_{ts}|\le e^{-cb}             \tag{D2}
$$
for large $b$. A pair is exceptional unless some single bit agrees with all but at most $b/16$ positions of the combined input and output strings. In particular every side of a nonexceptional square agrees with this bit on at least $15b/16$ positions.

## 1. Cost of producing an output string

In a spin product the gate keeps a matching pair unchanged. A mismatch produces $00$ or $11$, each with coefficient $2/5$, by the Gram matrix of the two equal-spin vectors. Thus
$$
 W_b|x\rangle=\sum_t C_{tx}|t\rangle
$$
has nonnegative coefficients obtained by fair choices with weight $(4/5)^M$, where $M$ counts mismatched gates. The same description holds for the transpose with the square swept in reverse. Each mismatch flips exactly one spin.

Write $J(t)$ for the set of bonds $j$ between consecutive positions with unequal spins. Set
$$
 d(j)=\min(j,2b-j),\quad
 H(t)=\sum_{j\in J(t)}d(j),\quad k(t)=|J(t)|.
$$
We claim $M\ge H(t)$ for every history ending at $t$. To see this, sweep the square by diagonals. The gate at column $u$ from the west and row $v$ from the south, $1\le u,v\le b$, acts at step $u+v-1$ on positions $j,j+1$ with $j=b+u-v$. This indexing follows by replacing its west and south wires in order by its north and east wires. Thus bond $j$ is updated every second step from $1+|j-b|$ through $2b-1-|j-b|$.

Just after its last update the bond has no wall (disagreement). If it has a final wall, a neighboring update must have moved one there on the next step, the only later opportunity. More explicitly, on each step each updated wall moves one bond toward the flipped endpoint, disappearing if it goes out of range. Two arriving walls cancel, as does a moving wall meeting an existing stationary one. This follows by recording disagreements modulo two. No update branches a wall. A surviving wall can therefore be followed backwards through distinct mismatches, disjointly for different final walls. If an updated wall was present just before a step that was not its bond's first update, that bond was made equal two steps earlier. A neighboring mismatch must have moved the wall there one step earlier. Consequently the consecutive backward trace from step $2b-|j-b|$ can terminate only at or before step $b$, the latest first update of any bond. This costs at least $d(j)$ mismatches. The central bond itself cannot have a final wall. This proves the claim. The reversed schedule is identical.

In particular, writing $\gamma=\log(5/4)$ and $\Delta$ for Hamming distance,
$$
 0\le C_{tx}\le \exp[-\gamma\max\{H(t),\Delta(t,x)\}].           \tag{D3}
$$
The corresponding bound for the reverse process uses its own output string. Two useful facts are
$$
 H(t)\ge k(t)^2/4,\qquad \Delta(t,t_b^{\,2b})\le H(t),           \tag{D4}
$$
where the second argument is the constant string with bit $t_b$ at every position. Each positive distance occurs at most twice. For the other bound, count a discrepancy from the central bit by at least one wall on the way to it. The number of such paths using a bond $j$ is $d(j)$.

## 2. Passing from one-sided coefficients to (D1)

An inverse Gram matrix applied on every wire separately could cost exponentially in $b$. We give the conversion explicitly.

For a string $s$, mark position $b$ and both endpoints of every bond in $J(s)$. At these positions replace the bit vector $|s_i\rangle$ by its dual in the two-dimensional span, retaining all other factors. Call the resulting product $D_s$. The dual of $|i\rangle$ is $(4|i\rangle-2|1-i\rangle)/3$. It follows that
$$
 D_s=\sum_x a_s(x)|x\rangle,\qquad
 \sum_x|a_s(x)|\le 2^{1+2k(s)},\qquad
 a_s(x)\ne0\ \Longrightarrow\ \Delta(x,s)\le 1+2k(s).
$$
All overlaps $\langle s'|D_s\rangle$ are in $[0,1]$. The overlap is one for $s'=s$. A nonzero overlap requires $s'_b=s_b$ and $J(s')\supseteq J(s)$, with equality of sets forcing $s'=s$.

Apply $W_b$ to $D_s$ and equate the coefficients of $|t\rangle$ in the product basis. This gives
$$
 A_{ts}=\sum_x C_{tx}a_s(x)-
   \sum_{\substack{s'_b=s_b\\J(s')\supsetneq J(s)}}
                    A_{ts'}\langle s'|D_s\rangle.                 \tag{D5}
$$
There is a transpose version interchanging the sides and using the reverse process. At each recursive call use (D5) when $H(t)\ge H(s)$ and its transpose otherwise. Expand until no further term remains. Each descendant preserves both central bits, only adds walls to the two sets, and carries a multiplier of magnitude at most one. Termination follows from strict increase of $k(t)+k(s)$.

At any node of the expansion put $k=k(t)+k(s)$ and $H=H(t)+H(s)$ for its **current** pair. By (D3), the first sum at that node is bounded in absolute value by
$$
               2^{1+2k} \exp(-\gamma H/2).                        \tag{D6}
$$
By (D4), $H\ge k^2/8$. If the starting pair was exceptional and its two central bits coincide, its starting $H$ exceeded $b/16$ by (D4). This remains true throughout the recursion. If the central bits differ, then either $H\ge b/16$ or the current strings differ on at least $2b-b/16$ positions. In this last case $1+2k=O(\sqrt b)$, and (D3) gives an exponent at most $-\gamma b$ for large $b$ even after the marked positions change. Thus for an exceptional starting pair we can bound the first sum at each node by
$$
                2^{1+2k}\exp[-c_0(b+k^2)]
$$
for some absolute $c_0>0$.

Finally count nodes **including multiplicity over all starting pairs**. For a terminal node of a given recursion prefix with total $k$ walls, choose the two central bits and the subset of $k$ bonds among $4b-2$ possibilities. This determines that pair. The starting sets and all intermediate sets can be recorded by the first time each of these $k$ walls appears (time zero included), using at most $k+1$ choices per wall. The recursion rule is deterministic given the current pair and each step adds at least one wall. Thus there are at most $4\binom{4b-2}{k}(k+1)^k$ such nodes. The sum of the bounds (D6) over $k$ is at most
$$
 \sum_{k=0}^{4b-2}\exp\big(O((1+k)\log(2b))-c_1 k^2\big)
        \le \exp\big(O(\log^2(2b))\big)
$$
by completing the square. For exceptional starting pairs the same argument retains an additional factor $e^{-c_0 b}$ before absorbing the subexponential term. This proves (D2).
