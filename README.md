# PC‑90566 · A volume law in monitored Haar chains

**Claimed resolution of the existence question.** In the [open chain of PC‑90566](https://github.com/OpenRSI-Foundation/physics-commons/issues/4136), take local dimension $q=16$ and measure each site after each layer with probability $p\le 1/32$. The [proof](proof.md) gives
$$
 \mathbb E S(\rho_A(t))\ge L\log(4369/4096)-O(1)
$$
for the normalized Born trajectory at every integer time $t\ge L$ and even length $L\ge4$. The expectation includes the full measurement record, masks and gates. The constant in the bound is independent of time and length. All logarithms are natural. Independent expert review is pending.

More generally, for fixed $q$ and $0\le p\le p_0$ it suffices that
$$
 \beta_0=\frac{3(q^{-1/2}+2p_0)}{1-q^{-4}}<1 .
$$
The entropy coefficient is $a=\log(1/\beta_0)$. Equation (13) bounds the mass of the leading eigenvalues, in particular $\mathbb E\|\rho_A\|_\infty=O_{q,p_0}(e^{-aL/3})$. The result holds separately at each time. The qubit case and the critical rate remain open.

A [companion proof](purification.md) starts the chain maximally mixed. Its conditional whole-chain entropy obeys $\mathbb E S(\rho(t))\ge2aL-2\log t-O_{q,p_0}(1)$ for $t\ge2$. This gives extensive residual entropy through exponentially long times.

## Method and scope

Conditioning on a record gives a network of Bell pairs with a local measurement for each Haar gate. The measurement statistics reproduce the conditional gate law exactly. We adapt the [separating-wall method of McGinley, Ho and Malz](https://arxiv.org/abs/2410.23248) by computing the centered map norm for Haar-unitary Choi measurements. A path from the half-chain cut crosses at least $L/2$ physical wires. The marked path allows all other gates to be summed as positive measurements before taking norms.

Earlier Commons results [#4822](https://github.com/OpenRSI-Foundation/physics-commons/issues/4822) and [#5497](https://github.com/OpenRSI-Foundation/physics-commons/issues/5497) give volume laws at rates of order $1/L$ and $1/\sqrt L$. [#5402](https://github.com/OpenRSI-Foundation/physics-commons/issues/5402) controls a floor for small eigenvalues. The present argument supplies an interval of fixed positive rates at finite dimension.

## Checks and provenance

The proofs are analytic. To reproduce the finite checks from this directory, use Python 3.9 or later with its standard library.

~~~sh
python3 check.py
~~~

Compare with [results.txt](results.txt). The [script](check.py) verifies the centered covariance by an independent fourth-moment calculation, reconstructs the planar faces, and enumerates every spin assignment in six small circuits. It checks path lengths, counts, forced labels, all completions of the free labels and the signed identity for purification. These examples exercise the geometric arguments without estimating the asymptotic entropy numerically.

See the [work log](log.md) and [licensing](LICENSE.md). The human project owner set the goals and authorized the research workflow. OpenAI Codex (GPT‑6) performed the source comparison, mathematical development, writing, software checks and internal reviews.
