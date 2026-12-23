# A common interval for all finite local dimensions

**Corollary.** In [the qubit theorem (Q1)](qubits.md) one may take constants $p_*,\alpha,L_0$ working simultaneously for every integer $q\ge2$. Here $q$ is the on-site dimension, gates are Haar on $U(q^2)$ and the retained rank-one measurements use the computational basis of that dimension.

For $q\ge16$ this follows directly from (13) in the [explicit proof](proof.md). At $p_0=1/32$ we have $\beta_0\le4096/4369<1$ and $\kappa\le(1-16^{-4})^{-1/2}$ uniformly. The largest eigenvalue has mean at most $(2+K)e^{-aL/3}$ there, with $K$ bounded above and $a$ bounded below by a positive constant.

Here are the changes to the cell proof for $2\le q<16$. We spell them out because the basis is generally complex.

## Edge expansions and second moments

Let $P$ run over the $q^2$ Weyl matrices $X^j Z^k$, $0\le j,k<q$, where $X$ cyclically shifts the basis by one and $Z|x\rangle=e^{2\pi i x/q}|x\rangle$. These matrices are unitary and orthogonal for the Hilbert–Schmidt inner product, by the shift and the geometric sum of roots of unity. Only the identity has nonzero trace. No primality assumption is needed. Write $\sigma_P=P/\sqrt q$. For an intact edge use
$$
 \Phi=\frac1q\sum_P \sigma_P\otimes\overline{\sigma_P}.
$$
The bar denotes entrywise conjugation in the computational basis. This identity follows by orthonormal completeness. Use the conjugated basis on the second end, with the same index $P$. The double-copy calculation is a squared HS norm, with a complex conjugate in its second factor. A deleted edge has a product of projectors. For each end the expansion of a basis projector has coefficient of modulus $q^{-1/2}$ for each of the $q$ diagonal Weyl matrices and zero for all other indices.

Use the conditional gate law (2)–(3) of [the explicit proof](proof.md). For the gate Gram matrix, the normalized identity entry has squared amplitude $q^4$. On the traceless-by-traceless sector the Gram matrix is $q^4/(q^4-1)$ times identity, by the covariance computation in (4) there. It vanishes on the two mixed sectors. This holds in any orthonormal basis adapted to the identity and traceless subspaces, including products of the chosen Weyl or conjugated Weyl bases. Thus the rule in [network §3](network.md) uses $q^4 W$ in place of $16 W$, with
$$
 W_{\mathbf Q,\mathbf P}=
 \begin{cases}
  1 & \mathbf P=\mathbf Q=II,\\
  (q^4-1)^{-1} & \mathbf P\ne II,\ \mathbf Q\ne II,\\
  0 & \text{otherwise}.
 \end{cases}
$$
In the notation of (N3)–(N5), the common scalar becomes
$$
 q^{4G-2(m+a+c)-h-u}=q^{-a-c-u}.
$$
Thus the terminal spin vectors and the deletion vector are respectively
$$
 |0\rangle=e_I,\qquad
 |1\rangle=q^{-1}\sum_P e_P,\qquad
 v=\sum_{P\ {\rm diagonal}} e_P.
$$
Indeed at an intact traced end the squared identity trace is $q$, and a deleted retained end sums over $q$ diagonal coordinates. At the exposed inputs the tensor is the squared modulus of the unnormalized Weyl expectation. Taking adjoints for expansion coefficients makes no difference to that modulus for a Hermitian state. The proof of (N5) is again Parseval with factor $q^{-|J|}$, and the bound with fixed individual indices still follows from unitarity.

## Uniformity of the geometric estimates

The overlap of the two spins is $1/q$. The matrix $W$ projects onto their equal-pair span. Each mixed update has coefficients $q/(q^2+1)\le2/5$. The local dual of spin $i$ has coefficients
$$
 \frac{|i\rangle-q^{-1}|1-i\rangle}{1-q^{-2}}
$$
with absolute sum $q/(q-1)\le2$. Thus the entire [square estimate](diamond.md) holds with the same bounds. The multiplicative cost for a differing site at a join is $1/q\le1/2$, and the success probability in (N6) is $1-q^{-2}\ge3/4$. The same majority filter and the same exponential penalty work. The crude expansion for bad cells has at most $(q^2)^{4b^2}$ coordinate assignments per cell with entries of modulus at most one. Since $q<16$ this is uniformly bounded by $\exp(C b^2)$.

All geometry, deletion probabilities and counts in §§2–5 of [the qubit proof](qubits.md) are unchanged, and the rank choice there fits in $q^{L/2}$. These bounds give a common set of constants for $2\le q<16$. Taking the smaller rate and exponent and the larger size threshold of the two ranges proves the corollary.
