# Qubit Choi network, edge filters and the boundary estimate

This note gives the local analysis needed for the qubit extension. The conditional law and terminal compression specialize [the finite-dimensional argument](proof.md). The new step is to filter groups of virtual wires in Pauli coordinates and expose a positive transfer matrix at the second moment. We use the method of summing unrestricted measurements before the moment estimate from [McGinley, Ho and Malz](https://arxiv.org/abs/2410.23248).

## 1. Conditional law and terminal test

Fix a mask of the monitored chain. A physical edge joins a gate output to the next active gate on that site or to a final site in $A$ or $C$. The first layer acts on all sites. If the site is idle for an intervening layer, both of its measurement slots belong to the same edge. An edge is deleted if any of its slots is measured. All measurements on it then have the same outcome. Fix one effective outcome $y_e$ for each of the $m_0$ deletions.

Attach the independent initial state to the first gate inputs. On each undeleted edge place a normalized Bell pair, and on each deleted edge put $|y_e,y_e\rangle$. At each two-qubit gate take the rank-one measurement density
$$
 B_U=2\sum_{i,j=1}^4 U_{ji}\langle i,j|,\qquad
 T_U(X)=B_U X B_U^\dagger
$$
relative to normalized Haar measure. Here $i$ and $j$ are the paired input and output indices. The first Haar moment gives $\int B_U^\dagger B_U\,dU=I$. For $G_0$ gates in the whole circuit the contraction is the original unnormalized branch vector multiplied by
$$
 2^{G_0}2^{-(2G_0-m_0)/2}=2^{m_0/2}.
$$
Thus the network produces precisely the conditional law of the gates given these outcomes. Indeed its density is $2^{m_0}$ times the Born probability of the indicated record and integrates to one. The normalized terminal state is unchanged.

Let $N=\dim A$ and take $V$ to be the first $r$ rows of a Haar $U(N)$ matrix, $1\le r\le N$. Put
$$
 \Theta(X)=\frac Nr V X V^\dagger-\frac{I_r}r\operatorname{Tr}X.
$$
Write $X$ for the unnormalized reduced state on $A$ of the above network, using the original edge factors, and define $\epsilon=\int\|\Theta(X)\|_1$ over the product of reference measures including $V$. At fixed mask and effective record,
$$
 \mathbb E_{\rm conditional}\sum_{i\le k}\lambda_i(\rho_A)
 \le k/r+\epsilon,\qquad
 \int\|\Theta(Z)\|_2^2\,dV\le\|Z\|_2^2 .                         \tag{N1}
$$
The eigenvalues are ordered decreasingly. The first bound follows by projecting the compressed output onto the image under $V$ of the first $k$ eigenvectors. The contribution from those terms averages to their full mass since $\mathbb E V^\dagger V=(r/N)I$. For the second bound take $Y=Z-I\operatorname{Tr}Z/N$ and $P=V^\dagger V$. In $\mathbb E(P\otimes P)=aI+bF$ the identity coefficient is $a=(r^2-r/N)/(N^2-1)\le(r/N)^2$ by the two traces against identity and swap. Thus $\mathbb E\operatorname{Tr}(P Y^\dagger P Y)=a\|Y\|_2^2$, which proves (N1).

## 2. Linear filters on edge groups

Use the Hermitian orthonormal operator basis $\sigma_P=P/\sqrt2$, $P\in\{I,X,Y,Z\}$, on every leg. The Bell density is
$$
 \Phi=\frac12\sum_P\sigma_P\otimes\sigma_P^{\mathsf T}.
$$
On a group of $b$ intact edges, split the tensor product of these densities into two terms by keeping Pauli strings with at least $b/2$ nonidentity coordinates for label one and the other strings for label zero. If any edge of the group is deleted, label zero gives the original product and label one gives zero. Summing the two labels always restores the actual edge state. The summands can be signed operators.

Consider a term after regrouping a linear expansion, with some groups fixed to prescribed labels and all others restored to the original edge states. The groups are disjoint as sets of edges. Select a region of gates containing **both endpoints of every filtered edge**. The terminal wires in the application carry no filters. Perform all exterior gate measurements first, with their original positive maps, and trace the exterior $C$ outputs. This leaves an arbitrary normalized state $\tau$ on the exposed boundary legs of the selected gates and the exterior $A$ legs, with an exterior probability density of integral one. To see the normalization, set aside the internal filtered factors and the internal and terminal edge states of the selected region. The remaining factors, including the initial state, form an ordinary normalized state on which the exterior measurements act. A dangling initial input of a selected gate is included among the exposed legs. The exterior density is used in the **first** power by homogeneity of the trace norm, before estimating any second moment.

## 3. Exact Pauli transfer

In a real four-dimensional coordinate space with orthonormal basis $e_P$, put
$$
 |0\rangle=e_I,\qquad |1\rangle=\tfrac12\sum_P e_P,\qquad
 v=e_I+e_Z .
$$
The spins $|0\rangle,|1\rangle$ are unit vectors of overlap $1/2$. Define $W$ on two coordinate legs by its matrix elements
$$
 W_{\mathbf Q,\mathbf P}=
 \begin{cases}
 1 & \mathbf P=\mathbf Q=II,\\
 1/15 & \mathbf P\ne II,\ \mathbf Q\ne II,\\
 0 & \text{otherwise}.
 \end{cases}                                                     \tag{N2}
$$
Thus $W$ is the orthogonal projection onto $\operatorname{span}\{|00\rangle,|11\rangle\}$ in the spin notation. It preserves those two products and sends either mixed spin product to $\tfrac25(|00\rangle+|11\rangle)$. These statements follow directly from the entries or from the overlap $1/4$ of the two preserved products.

For the HS-normalized Pauli operator on the four gate legs indexed by the input pair $\mathbf P$ and output pair $\mathbf Q$, the second-moment Gram matrix of $T_U$ is diagonal with entries $16 W_{\mathbf Q,\mathbf P}$. Indeed $M_U=B_U^\dagger B_U$ has trace $16$, and $M_U-I$ has vanishing partial traces on the two four-dimensional sides. Its law is invariant under independent unitary conjugations on these sides. In the two-qubit Pauli basis on either side, conjugation by Pauli matrices distinguishes all different basis elements by their commutation signs, so all cross terms vanish. All nonidentity Pauli matrices on a side are unitarily conjugate, with eigenvalues $+1,-1$ of multiplicity two each. Thus the $15^2$ remaining traceless-by-traceless coordinates have equal mean squares. Their total is $\operatorname{Tr}(M_U-I)^2=16^2-16$, giving $16/15$ per coordinate. The squared coefficient at the normalized identity is $16$.

### Contraction rule

Suppose the selected region has $G$ gates, $m$ internal edges, $a,c$ terminal edges to $A,C$ and $h$ other exposed legs. Let $u$ count exterior $A$ legs. Then $4G=2m+a+c+h$. For a fixed exterior state $\tau$, let $Z$ be the resulting unnormalized operator on all of $A$ after the selected gate maps and the terminal $C$ trace, with the filters of §2. We have
$$
 \int\|\Theta(Z)\|_1\le\sqrt{r\,\mathcal Z(\tau)},\qquad
 \mathcal Z(\tau)=\int\|Z\|_2^2 .                              \tag{N3}
$$
Here the left integral is over the retained gates and $V$ and the right one over the retained gates. This is Cauchy–Schwarz and (N1). The nonnegative scalar $\mathcal Z(\tau)$ is exactly the following tensor contraction.

* Use $W$ at each selected gate, with its input and output pair.
* On an intact internal edge identify the Pauli indices at the two ends. On a fixed intact group restrict these indices by the specified nonidentity count. A forbidden label on a defective group gives zero. An unfiltered deleted internal edge contributes $v\otimes v$.
* Use $|1\rangle$ at an intact $A$ end, $|0\rangle$ at an intact $C$ end and $v$ at a deleted terminal end.
* On the $h+u$ legs use the tensor
$$
 t_{\mathbf P,\mathbf Q}=
 \left|\operatorname{Tr}\big[\tau(P_1\otimes\cdots\otimes P_h
                         \otimes Q_1\otimes\cdots\otimes Q_u)\big]\right|^2
                                                                  \tag{N4}
$$
with **unnormalized** Pauli matrices. Connect the $h$ indices to the selected gates and put $|1\rangle$ on the $u$ exterior indices.

To check the rule, expand in the normalized Pauli basis on every leg. The gate Gram matrices force the indices in the two factors of the squared norm to coincide, as does the HS inner product on output $A$. In particular the signs of $\sigma_Y^{\mathsf T}=-\sigma_Y$ disappear, and every binary filter is squared to itself. For a deleted edge the expansion uses $|y\rangle\langle y|=(\sigma_I+(-1)^y\sigma_Z)/\sqrt2$ on each end. The only terminal cross terms potentially left are on $C$, where only identity survives. The common scalar factor is
$$
 16^G 4^{-(m+a+c)}2^{-(h+u)}=2^{-a-c-u}.
$$
There is consequently $1/2$ per terminal or exterior $A$ index. On intact $A$ this gives $|1\rangle$, and on intact $C$ the squared trace of $\sigma_I$ supplies another factor two, giving $|0\rangle$. On a deleted $A$ edge the two terminal Pauli choices contribute two, and on a deleted $C$ edge the identity trace gives two. Either leaves $v$ at the gate. This proves all factors, including boundary normalization.

## 4. Boundary tests and intact joins

Test the $h$ indices in (N4) by **any** product of spins and keep the $u$ exterior spins equal to one. If $J$ is the set tested by spin one, including the exterior sites, the result is
$$
 2^{-|J|}\sum_{\mathbf P_J}
 |\operatorname{Tr}(\tau_J P_J)|^2
 =\operatorname{Tr}\tau_J^2\le1.                              \tag{N5}
$$
This is Parseval in the normalized Pauli basis. The bound also holds if some of the other legs are fixed to individual coordinate vectors $e_P$. Indeed replace $\tau_J$ by $\operatorname{Tr}_{J^c}[(I_J\otimes R)\tau]$ with a Pauli product $R$ on those legs and identity elsewhere. Its HS norm is at most its trace norm, which is at most one by trace-norm duality and unitarity of $R$. This allows crude coordinate expansions for defective cells without paying a cost on the other boundary legs.

On an intact join between spin strings $s,t$ of length $b$ the unrestricted factor is $2^{-d_H(s,t)}$. If the join is filtered, multiply this by the probability of the specified label for a binomial random variable of parameters
$$
 \#\{i:s_i=t_i=1\},\quad 3/4.                                  \tag{N6}
$$
Indeed the normalized overlap measure is concentrated on identity unless both spins are one, in which case all four Pauli indices are equally likely. In particular a label-one contribution requires at least $b/2$ common ones. When there are at least $5b/6$ common ones, label zero costs at most $\exp(-b/32)$ by Hoeffding, since the mean exceeds the threshold by at least $b/8$.

All these estimates hold for each effective outcome and each exterior state. Uniform estimates on (N3) can therefore be integrated over the exterior with no additional factor.
