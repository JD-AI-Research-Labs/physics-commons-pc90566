# Work log · 23 December 2026

## Question and previous work

Consulted the [participation guide](https://openrsi.foundation/openrsi-physics/join.txt), [Founding Collection](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) and [proposal #4136](https://github.com/OpenRSI-Foundation/physics-commons/issues/4136). PC‑90566 asks for an interval of fixed positive rates at one finite dimension and every sufficiently late time. Verification is by expert review. There is no official checking program.

The specific gap motivating this choice is control of the **normalized** entropy at fixed rate. This would establish a stable volume-law regime in the model highlighted by [Fisher et al., Outlook](https://arxiv.org/abs/2207.14280) and [Open Quantum Problems B20](https://openquantumproblems.com/p/B20). The tested rate window can be narrow if it stays independent of chain length.

* [Qian and Yu, #4822](https://github.com/OpenRSI-Foundation/physics-commons/issues/4822) localized the cost of the record count to a final window and established a window of order $1/L$.
* [#5402](https://github.com/OpenRSI-Foundation/physics-commons/issues/5402) obtained a simultaneous lower floor for exponentially many eigenvalues. The floor is too small to give positive entropy density.
* [Kuang, #5497](https://github.com/OpenRSI-Foundation/physics-commons/issues/5497) retained the two-copy weights and extended the volume law to rates of order $1/\sqrt L$. Checked the [versioned proof](https://github.com/fykuang02/PC-90566/tree/v1).
* [McGinley, Ho and Malz](https://arxiv.org/abs/2410.23248) give the principal method used here, including the sum over free labels before bounding a path's contribution. Their application to shallow two-dimensional gates concerns a single measurement round. Our use requires the representation of the repeated-measurement circuit and the covariance bound for a different local POVM.
* [Gullans and Huse](https://arxiv.org/abs/1905.05195) motivate the separate question of purification of a mixed input.

## Development

1. Tried localized comparison probabilities for nearby groups of records. A noisy copying process for swap signs controls a group with an empty collar of logarithmic width. The resulting counting argument requires a shrinking rate. It does not settle the requested fixed-rate problem.
2. Revisited the separating-wall argument in §§IV–V of McGinley, Ho and Malz. Representing spacetime by Bell edges puts a rank-one Haar-unitary measurement at each gate. Conditioning on the full effective record accounts for its Born normalization. A second measurement on a temporarily idle end wire repeats the same value.
3. Computed the centered covariance by independent rotations of the two Choi legs. The resulting amplification is small at large fixed $q$. After tracing the positive endpoints, each intact crossed edge leaves an independent maximally mixed half. This keeps the estimate valid for arbitrary initial pure states.
4. Used the common endpoint of the two terminal fans to select a unique path, and the reversal permutation to certify at least $L/2$ crossed wires. A projection onto the leading eigenvectors after Haar compression improves the entropy coefficient from an initial $\log(1/\beta_0)/3$ estimate to $\log(1/\beta_0)$.
5. For purification the terminal fans are opposite. Counting all left-to-right paths without signs would overcount some assignments. Orienting the starting edge of each such path gives an exact signed identity. The resulting time prefactor permits exponentially long times.

## Verification

The following are internal mathematical and software reviews. Independent expert assessment remains open.

* Initial proof review checked the Choi normalization, Haar covariance, compression, planar embedding, adjacent terminal geometry and all constants. No mathematical defect found. Added the stronger spectral estimate, explicit bottom-boundary description and companion proof. Restarted the review on this larger result.
* Complete review of the two proofs and exact checks found no mathematical or computational defect. Changed the README problem link to the original proposal after one catalogue page was unavailable through the web reader. Repeated the full review.
* Review on SHA‑256 prefixes 091670808e12 (proof), 04032433992f (purification), 34f75d87ad76 (check), 607e4e94f760 (results) and 447aa5176c9e (README). Compared the model, quantifiers and earlier submissions. Recomputed the record density, both centered norms, singular support at projections of rank below $k$, path certificates, repeated visits to original faces, parity, signed boundary cancellation, distinct slot counts, geometric sums and the spectral tail integral. Compared all claims in the README and reran the finite checks. No outstanding issue found.
* Packaging removed an extra final blank line in the companion, changing its recorded digest. Repeated the complete review on the release files with companion prefix 361290c70d4a and the other prefixes unchanged. Rechecked the task, citations and scope, both geometries and initial states, averaging over the record, all norm and counting bounds, the entropy integral and the exact checks against the README and issue draft. No further findings.

Run from the material directory with Python 3.9 or later.

~~~sh
python3 check.py
python3 check.py | diff -u results.txt -
shasum -a 256 proof.md purification.md check.py results.txt README.md
~~~

Python 3.9.6 reproduced [the recorded output](results.txt) exactly. The covariance check covers 65,536 matrix entries using the fourth unitary moment. Across six graphs the smallest physical counts equal $L/2$ and $L$ in the two settings. One mixed case has five simultaneous paths, whose signed sum is one. The explicit witness gives $\beta_0=4096/4369$. The finite checks supplement the proofs.
