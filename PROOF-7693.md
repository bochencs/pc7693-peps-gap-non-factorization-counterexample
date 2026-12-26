# A uniform open PEPS parent gap does not force relative boundary factorization

## Statement and scope

The answer to [Physics Commons PC-7693](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7693) under its stated assumptions is negative. One fixed tensor field on the infinite square lattice, with bond dimension 2 and physical dimension 16, has all three properties below.

1. Every site map is invertible. Every finite rectangle is injective without blocking.
2. Every positive eigenvalue of the canonical open-rectangle parent Hamiltonian is at least $7/16$. Its terms are nearest-neighbor orthogonal projections.
3. On arbitrarily large squares with the required decomposition, every pair of invertible factors on the two allowed overlapping arcs satisfies

$$
\left\|\rho_{ABC}^{1/2}(R_{\rm out}L_{\rm out})^{-1}
    \rho_{ABC}^{1/2}-I\right\|\ \ge\ \frac{480}{481}.
\tag{1}
$$

Thus even the first of the four estimates fails. The factors can be non-Hermitian.

The field depends on horizontal position and is independent of rectangle size. The site maps have uniformly bounded norms. Their inverse norms grow without bound toward the right. The question assumes neither translation invariance nor a uniform inverse bound. The example leaves those stronger questions open. We allow arbitrary small four-leg perturbations at every site, including examples with strictly nondiagonal boundary Gram matrices.

## 1. The tensor field

At each vertex $v=(i,j)\in\mathbb Z^2$, identify both the virtual input and physical output with four qubits in left, right, up, down order. Use normalized maximally entangled pairs on internal bonds. Set

$$
q=2^{-12},\qquad
s_i=q^{1+2\max\{i,0\}},\qquad
W_i=\begin{pmatrix}1&s_i\\1&q\end{pmatrix}.
$$

Define a positive diagonal operator $D_i$ and site map $T_v$ by

$$
D_i|l,r,u,d\rangle=\sqrt{W_i(l,r)}\,|l,r,u,d\rangle,\qquad
T_v=F_vD_i,\qquad \|F_v-I\|\le 1/256 .
\tag{2}
$$

Choose the $F_v$ once on the lattice. The identity works. For a concrete coupled choice take $F_v=I+(|+\rangle\langle+|)^{\otimes 4}/256$ at all sites, where $|+\rangle=(|0\rangle+|1\rangle)/\sqrt 2$. Every entry of $T_v^\dagger T_v$ in the computational basis is then strictly positive. Contraction gives the same property for the boundary Gram matrices.

The two-by-two table $W_i$ specifies individual positive weights. Its rank is irrelevant to invertibility of the sixteen-dimensional diagonal matrix $D_i$. The map $V_R$ appends fixed bond vectors to the free boundary indices and then applies $\bigotimes_{v\in R} T_v$. Hence $V_R$ is injective. Write $\rho_R=V_R^\dagger V_R$.

For each internal edge $e=vw$, let $h_e$ project orthogonally onto the complement of the range of $V_{\{v,w\}}$. Put $H_R=\sum_{e\subset R}h_e$. The invertible product of all site maps takes the subspace with bond $e$ fixed and all other registers arbitrary onto $\ker h_e$ in the full rectangle. It takes intersections onto intersections. Thus $H_R$ is frustration free and $\ker H_R=\operatorname{im} V_R$.

## 2. The gap

First put $F_v=I$ everywhere. The vertical bond ground projector simply fixes its two qubits to their maximally entangled vector. For a horizontal edge between columns $i,i+1$, fix the external horizontal labels $a,c$ on these two sites. The two internal qubits must lie on the line through

$$
\sum_{b=0}^1 \sqrt{W_i(a,b)W_{i+1}(b,c)}\,|b,b\rangle .
\tag{3}
$$

The vertical registers are unrestricted. Different $a,c$ occupy orthogonal blocks.

Define reference excited projectors $k_e$ by retaining the vertical projectors and replacing the horizontal ground line (3) by the coordinate line $|b_*,b_*\rangle$, where $b_*=0$ for $i<0$ and $b_*=c$ for $i\ge 0$. This is a commuting family. The horizontal constraints are diagonal and the vertical bonds use distinct vertical qubits.

In (3) the squared coefficient at the other value of $b$, divided by the squared coefficient at $b_*$, is at most $q$. For $i<0$ the ratio is $q$. For $i\ge 0,c=0$ it is $W_i(a,1)\le q$. For $i\ge 0,c=1$ it is $s_{i+1}/[q W_i(a,1)]\le q$, since $s_{i+1}=q^2s_i$. By the sine of the angle between the lines, the unperturbed excited projectors differ from $k_e$ in norm by at most $\sqrt q=1/64$.

Restoring $F_v$ changes an edge ground subspace $M$ to $UM$, where $U=F_v\otimes F_w$ and $r=\|U-I\|\le 2/256+1/256^2<1/100$. Unit vectors in $M$ are within $r$ of $UM$. Unit vectors in $UM$ are within $r/(1-r)$ of $M$. The norm difference of the two orthogonal projections is bounded by the sum, since $P-Q=(I-Q)P-Q(I-P)$. The sum is less than $1/32$. Therefore

$$
\|h_e-k_e\|\le \epsilon=3/64 .
\tag{4}
$$

For distinct edges $e,f$ sharing a vertex, the sums $h_e+h_f$ and $k_e+k_f$ have equal kernel dimension. For the former, the invertible site maps on the three sites reduce the constraints to fixing two disjoint pairs of qubits, leaving dimension $2^{12-4}$. The reference kernels give the same count for vertical pairs and mixed pairs. For two successive horizontal edges, fix the two exterior horizontal bits. The right constraint uniquely determines its internal pair from the right exterior bit. The left constraint now determines its own internal pair. All six vertical bits remain free.

Since $k_e,k_f$ commute, the positive spectrum of their sum starts at least at one. By (4), equality of kernel dimensions and the min-max principle, every positive eigenvalue of $h_e+h_f$ is at least $1-2\epsilon$. Squaring gives

$$
h_eh_f+h_fh_e\ \succeq\ -2\epsilon(h_e+h_f).
$$

Disjoint pairs have positive semidefinite anticommutators. Each edge has at most six neighbors. Hence $H_R^2\succeq (1-12\epsilon)H_R=(7/16)H_R$, independently of the position and shape of the open rectangle.

## 3. Comparing four boundary compressions

Consider any rectangle with columns $1,\ldots,N$. Select one horizontal row and denote its two exterior horizontal bits by $x,y$. Write $V_{xy}$ for $V_R$ with these bits fixed. It acts on the remaining boundary inputs. We prove

$$
V_{01}^\dagger V_{01}\ \preceq\ a^2 V_{11}^\dagger V_{11},\qquad
V_{10}^\dagger V_{10}\ \preceq\ b^2 V_{00}^\dagger V_{00},
\tag{5}
$$

where

$$
a=\frac{2q}{1-2\sqrt q}=\frac1{1984},\qquad
b=\frac2{1-2\sqrt q}=\frac{64}{31},\qquad ab=\frac1{961}.
$$

These operator inequalities apply to arbitrary superpositions of the other boundary labels.

Expand the selected row in horizontal paths $t_0=x,t_1,\ldots,t_N=y$. Before applying the $F_v$, each term has a horizontal ket $\bigotimes_{i=1}^N |t_{i-1},t_i\rangle$ and amplitude proportional to $\prod_{i=1}^N\sqrt{W_i(t_{i-1},t_i)}$. All remaining degrees of freedom, including the vertical bonds of that row, are independent of this path by (2). The normalized bond factors are common to every path.

In $V_{01}$ group paths by the position $j$ of the first 1. Their first $j$ horizontal kets are $j-1$ copies of $|0,0\rangle$ followed by $|0,1\rangle$. Replace that prefix by $j$ copies of $|1,1\rangle$. This gives exactly the paths in $V_{11}$ whose first $j$ steps stay at 1. The suffix is unchanged. The original amplitude divided by the replacement amplitude is $\sqrt{s_j/q^j}=q^{(j+1)/2}$.

For each $j$, take the matrix unit sending the replacement prefix back to the original prefix, zero on the orthogonal complement of the replacement. Extend it by identity on all vertical registers. Conjugate it by the product of the $F_v$ on those $j$ sites and extend by identity elsewhere. Denote the result by $M_j$. Since $\|F_v\|\|F_v^{-1}\|\le 257/255<2$, its norm is at most $2^j$. This proves the exact map identity

$$
V_{01}=\sum_{j=1}^N q^{(j+1)/2} M_j V_{11}.
\tag{6}
$$

Only the target paths are partitioned. The selected subsets of source paths may overlap.

For $V_{10}$ group paths by their first 0. Replace the first $j-1$ copies of $|1,1\rangle$ and the next $|1,0\rangle$ by $j$ copies of $|0,0\rangle$ in $V_{00}$. The ratio is $q^{(j-1)/2}$. The same construction gives $V_{10}=\sum_{j=1}^N q^{(j-1)/2} M'_j V_{00}$, with $\|M'_j\|\le 2^j$. Apply the two identities to any common input vector and sum the geometric bounds to prove (5).

## 4. A determinant obstruction for arbitrary overlapping factors

Write the boundary as left, middle $z$, right. Both chosen bits lie outside $z$, with $x$ on the left and $y$ on the right. Fix all other left and right labels to zero and retain every degree of freedom on $z$. Let $J_{xy}$ insert those exterior basis labels. Define

$$
G_{xy}=J_{xy}^\dagger \rho_R J_{xy},\qquad
S_{xy}=J_{xy}^\dagger \sigma J_{xy},\qquad
\sigma=R_{\rm out}L_{\rm out}.
$$

All $G_{xy}$ are positive definite. By support, $S_{xy}=R_y L_x$, with $R_y$ the right-label diagonal block of $R_{\rm out}$ and $L_x$ the left-label diagonal block of $L_{\rm out}$, both acting on $z$. Off-diagonal exterior blocks cannot contribute because only one factor acts on each exterior side. In particular

$$
|\det S_{00}|\,|\det S_{11}|=|\det S_{01}|\,|\det S_{10}|.
\tag{7}
$$

Set $\delta=\|\rho_R^{1/2}\sigma^{-1}\rho_R^{1/2}-I\|$. If $\delta\ge1$ there is nothing to show. Otherwise put $B=\rho_R^{-1/2}\sigma\rho_R^{-1/2}$. The inverse bound gives $\|B\|\le(1-\delta)^{-1}$ and $\|(I-B)u\|\le\delta\|Bu\|$. For unit $u$ we have $\|Bu\|\ge(1+\delta)^{-1}$. Squaring the second inequality therefore gives

$$
2\operatorname{Re}\langle u,Bu\rangle\ge 1+(1-\delta^2)\|Bu\|^2\ge 2/(1+\delta).
$$

The normalized compression $G_{xy}^{-1/2}S_{xy}G_{xy}^{-1/2}$ is a compression of $B$ by the isometry $\rho_R^{1/2}J_{xy}G_{xy}^{-1/2}$. Its singular values lie between $1/(1+\delta)$ and $1/(1-\delta)$. For $m=\dim\mathcal H_z$ this gives

$$
\frac{\det G_{xy}}{(1+\delta)^m}\le |\det S_{xy}|
\le\frac{\det G_{xy}}{(1-\delta)^m}.
\tag{8}
$$

The compressed version of (5) implies $\det G_{01}\det G_{10}\le (ab)^{2m}\det G_{11}\det G_{00}$, by determinant monotonicity on positive matrices. Combining (7) and (8) and taking $2m$-th roots gives

$$
\frac{1-\delta}{1+\delta}\le ab=\frac1{961}.
$$

This proves (1). In fact let $H$ be the height. Choose every left row endpoint equal to $x$ and every right row endpoint equal to $y$. Holding the other inputs fixed, apply (5) successively to the $H$ rows. This replaces $a,b$ by $a^H,b^H$ in the compressed inequalities. The same determinant argument gives

$$
\delta \ \ge\ \frac{961^H-1}{961^H+1}.
\tag{9}
$$

For each finite rectangle the product $\sigma=\|\rho_R\|I$ gives error strictly below one. Thus along growing squares the infimum of the error for this single product tends to one.

The obstruction is invariant under invertible bond gauges, consistent with [Lucia, Pérez-García and Pérez-Hernández, §3.4.3](https://arxiv.org/pdf/2107.01628). Indeed let $X=X_l X_z X_r$ be a product on the three boundary sectors. The transformation $\rho_R\mapsto X^\dagger \rho_R X$ takes the product to

$$
X^\dagger \sigma X
  = (X_z^\dagger X_r^\dagger R_{\rm out} X_r)
    (X_l^\dagger L_{\rm out} X_l X_z)
$$

with the same respective supports. The relative error is unchanged by unitary conjugation with $\rho_R^{1/2} X(X^\dagger\rho_R X)^{-1/2}$. Invertibility gives the converse transformation.

The growth of the site condition numbers also survives any such gauge. Write $\kappa$ for the ratio of largest to smallest singular value. For a site in column $i\ge 1$ multiply $T_v$ on the right by a product $Y$ of four invertible leg maps. Test $T_vY$ on the normalized vectors proportional to $Y^{-1}|x,y,0,0\rangle$, and denote the squared output norms by $p_{xy}$. The four input normalization factors cancel in $p_{00}p_{11}/(p_{01}p_{10})$ by product structure. Thus

$$
\kappa(T_vY)^4\ \ge\ \frac{p_{00}p_{11}}{p_{01}p_{10}}
   \ \ge\ \kappa(F_v)^{-4}\frac{q}{s_i}
   = \kappa(F_v)^{-4}q^{-2i}.
$$

In particular a choice of virtual bases cannot turn (2) into a uniformly conditioned tensor field.

## 5. Geometry and comparison

For every sufficiently large integer $\ell$, take the square of side $6\ell$ starting at column 1, with widths $\ell,4\ell,\ell$ for $A,B,C$. Take the central $2\ell$ legs on each horizontal side of $B$ as $z$. They have the stipulated margins. The aspect bound holds eventually for every fixed exponent in $(0,1)$. The argument works for any other allowed $z$ because the selected exterior bits stay on opposite sides. This proves failure of the requested implication.

The mechanism is the relative norm. Changing the distant endpoint can alter a small boundary weight by a large relative factor. A uniform open gap permits this effect.

- [Kastoryano, Lucia and Pérez-García, §II.A, Definition 9 and Conjecture 30](https://arxiv.org/pdf/1709.07691) define site-dependent maps on a graph, the edge parent and the required relative errors. Their translation-invariant MPS argument uses a fixed tensor. Here the site dependence is essential.
- [Cirac, Garre-Rubio and Pérez-García, §1.2 and Question 6](https://arxiv.org/pdf/1903.09439) assume translation-invariant interactions in their setup and ask about a short-range Gibbs representation. The example leaves that version open. [Kastoryano, §2.3](https://arxiv.org/pdf/2609.27993) explicitly discusses inhomogeneous families and the need for a uniform small-region gap. Here the bound in §2 includes every such region.
- [Qian and Yu, PC-7693, issue 4806](https://github.com/OpenRSI-Foundation/physics-commons/issues/4806) establish sufficiency under a uniform local order bound and product-diagonal boundary conditions. The weights $s_i$ violate the uniform order bound. Their scalar log-ratio argument motivates checking ratios. Equations (5)–(8) compare operators and allow arbitrary non-Hermitian factors.
- [Titov, PC-7064, local kernel and gap test](https://github.com/DTitovAI/physics-commons-research/blob/c7e74801b70a83f6ba98d3e20decc9436b7462c2/pc-7064-boundary-screening/proof.md) uses horizontal and vertical chains with a fixed stochastic matrix and an adjacent-projector comparison. The [review of that work](https://github.com/OpenRSI-Foundation/physics-commons/issues/2839) also treats general fixed positive stochastic matrices. Section 2 adapts that comparison to spatially varying directed reference constraints and arbitrary small four-leg perturbations. The obstruction here is relative factorization on an increasing buffer.
- [Liu, PC-7037](https://github.com/KangqiaoLiu/physics-commons-solutions/blob/5b35f98c3780e04e08c3d995bde2facb78155731/PC-7037/proof.md) treats clustering in a chosen cylindrical state and nonlocality of boundary logarithms. The present example controls the entire open-rectangle parent spectrum and directly rules out the relative product.
- [Kastoryano, Theorem 1](https://arxiv.org/pdf/2609.27993) assumes a common boundary response estimate. [Kang, Theorem 2](https://github.com/d3741141-arch/m7-peps-gap-bounds/blob/76ce65d692310e4f84e369baed511174b8ff6e61/paper/manuscript.pdf) treats uniformly weak diagonal interactions. Neither hypothesis is inferred here from a gap.
