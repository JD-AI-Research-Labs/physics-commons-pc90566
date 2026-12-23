# Application to monitored Clifford circuits

The [qubit theorem](qubits.md) also holds when every two-qubit gate is an independent uniform Clifford gate, with global phases ignored. This is a separate consequence relevant to the Clifford question in [Open Quantum Problems B20](https://openquantumproblems.com/p/B20). In fact the chain proof works for arbitrary independent **exact unitary two-designs** at the gates. The distribution can differ from gate to gate. Each gate must have Haar first and second balanced moments, meaning the expectations of $U^{\otimes j}\otimes\bar U^{\otimes j}$ for $j=1,2$.

Indeed in [the network calculation](network.md) completeness of the Choi measurement uses the first balanced moment. The Gram matrix (N2) uses the second. These are the only gate averages required. Exterior gates are used just as positive measurements and their outcomes are integrated with the resulting weights. The auxiliary compression on $A$ still uses independent Haar rows. It is an analysis tool and is never applied to the physical circuit. Thus the same constants suffice, although for discrete gates many records may have probability zero at fixed gates. The measurement of the actual chain still uses the Born distribution.

For completeness here is a direct check for Clifford gates. See also [Dankert, Cleve, Emerson and Livine](https://arxiv.org/abs/quant-ph/0606161) on exact two-designs. Let $P,Q$ run through the 16 two-qubit Paulis without overall signs. A uniform Clifford conjugates the 15 nonidentity Paulis transitively up to sign. Indeed single-qubit Clifford gates can rotate each nonidentity factor to $X$, a swap changes which site is occupied, and a controlled-NOT interconverts $X\otimes I$ and $X\otimes X$. Left or right multiplication by any Pauli preserves the Clifford distribution.

The Pauli twirl sends any matrix $M$ to $I\operatorname{Tr}(M)/4$ since each nonidentity Pauli anticommutes with some Pauli. Thus the first moment gives the required completeness. For the Gram check, the Choi measurement on the Hilbert–Schmidt unit $P/2\otimes Q/2$ is, up to transpose signs,
$$
                     \operatorname{Tr}(Q U P U^\dagger).
$$
It equals $4$ for the identity pair and vanishes on the two mixed sectors. For nonidentity $P,Q$ its absolute value is four with probability $1/15$ and zero otherwise. The cross terms vanish by independent left and right Pauli signs. For two distinct Paulis their product up to phase is nonidentity, so a Pauli anticommuting with the product distinguishes their signs. This gives exactly the diagonal values $16$ and $16/15$ and zeros of [network §3](network.md), proving the claim directly.

The result relies on drawing fresh independent gates. It makes no claim about reusing the same sample from one period to the next.
