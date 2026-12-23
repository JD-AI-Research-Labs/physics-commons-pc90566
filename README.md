# PC-90566 · A volume law for monitored Haar chains, including qubits

**Proposed full solution.** Consider the [open chain of PC-90566](https://github.com/OpenRSI-Foundation/physics-commons/issues/4136) with alternating brickwork layers, independent Haar gates and independent computational-basis measurements of each site after every layer at rate $p$. Keep the Born record. Write $\rho_A$ for the normalized trajectory's reduced state on the left half, and $L$ for the even chain length.

There are absolute constants $p_*,\alpha>0$ such that at **every finite local dimension $q\ge2$**, $0\le p\le p_*$, sufficiently large $L$ and every integer time $t\ge L$,
$$
              \mathbb E\|\rho_A(t)\|_\infty\le e^{-\alpha L}.
$$
Thus the mean von Neumann entropy is at least $\alpha L$ in nats. The probability of min-entropy below $\alpha L/2$ nats is at most $e^{-\alpha L/2}$. These bounds apply separately at each time, including for any independent pure initial state. The proof gives existence of the common positive rate. It does not locate the transition for qubits. External expert review is pending.

## Results and reading order

1. [Explicit rate at dimension 16](proof.md). For $q=16$ and $0\le p\le1/32$ we obtain $\mathbb E S(\rho_A(t))\ge L\log(4369/4096)-O(1)$. This shorter argument introduces the Born normalization and the spectral estimate. The [first purification argument](purification.md) treats a mixed input at large dimension.
2. [Qubit theorem](qubits.md). The [network calculation](network.md) turns a filtered region of spacetime into a positive matrix at the second moment. A [two-sided estimate for squares of gates](diamond.md) gives exponential suppression per crossing at a coarse scale. The [dimension argument](all-dimensions.md) supplies a common interval in all dimensions. The result also holds for [fresh random Clifford gates on qubits](clifford.md).
3. [Delayed purification](delayed.md). For the initially maximally mixed chain, with probability at least $1-e^{-cL}$ the **whole-chain** conditional entropy stays at least $cL$ simultaneously through all integer times up to $e^{cL}$, at a sufficiently small fixed positive rate. This includes qubits.
4. [Approach to percolation](percolation.md). For every fixed $p_0<1/2$ the volume law holds up to $p_0$ at every sufficiently large finite dimension. Above $1/2$ the mean entropy is $O_p(\log q)$, and at $1/2$ it is $o(L\log q)$. Hence the uniform volume-law threshold defined there tends to $1/2$ as $q$ grows. For fixed $p<1/2$ we also obtain the joint large-$L$, large-$q$ limit of $S/(L\log q)$ in mean absolute deviation. It equals half the horizontal first-passage time constant in the stated lattice units.

## Context and checks

We adapt the [separating-wall method of McGinley, Ho and Malz](https://arxiv.org/abs/2410.23248). Conditioning on an effective record yields an exact network of Bell pairs and Haar-unitary Choi measurements. The earlier Commons results [#4822](https://github.com/OpenRSI-Foundation/physics-commons/issues/4822) and [#5497](https://github.com/OpenRSI-Foundation/physics-commons/issues/5497) give volume laws at rates of order $1/L$ and $1/\sqrt L$. [#5402](https://github.com/OpenRSI-Foundation/physics-commons/issues/5402) controls a floor for small eigenvalues. We address rates independent of length and the leading eigenvalues.

Use Python 3.9 or later and its standard library in this directory.

~~~sh
python3 check.py | diff -u results.txt -
python3 check_network.py | diff -u results_network.txt -
python3 check_diamond.py | diff -u results_diamond.txt -
python3 check_delayed.py | diff -u results_delayed.txt -
python3 check_percolation.py | diff -u results_percolation.txt -
~~~

A successful comparison prints no differences. The [original checks](check.py) verify the Choi covariance and enumerate paths in small circuits. The [network tests](check_network.py) compare two independent calculations of filtered moments. The [square tests](check_diamond.py) verify the coefficient recursion against direct Gram inversion. The [mixed-state tests](check_delayed.py) check the Weyl expansion and the signed crossings for opposite terminals. The [percolation tests](check_percolation.py) reconstruct the dual graph and compare minimal cuts with shortest paths. These finite checks complement the analytic proofs.

See the [work log](log.md) and [license](LICENSE.md). The human project owner set the goals and authorized the research workflow. OpenAI Codex (GPT-6) and collaborating Codex agents performed the literature comparison, mathematics, writing, software checks and internal audits.
