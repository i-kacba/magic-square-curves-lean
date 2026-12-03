> **Unrefereed import.** Copied from the note `ExternalGeometry.md` of the owner's earlier squares attack (paused December 2026; previously unpublished; work done by AI agents under the direction of [@i-kacba](https://github.com/i-kacba)). The text is sanitised and otherwise unchanged: links to material that was not imported are replaced by plain text. Only the section on dominant rational self-maps is imported; the section on finite Brauer–Manin tests is omitted. Where the note says that something is kernel-checked or checked in Lean, that check was made in the earlier project (Lean 4.33.1) and has not yet been ported to this repository. The earlier board `m+a, m−a−b, m+b / m−a+b, m, m+a−b / m−b, m+a+b, m−a` is our layout with **a = S, b = D**. Status labels: [REPORT.md](REPORT.md).

# Geometric limits for the 3×3 magic square of squares

## Dominant rational self-maps

Let $V\subset\mathbb P^8$ be the surface of nine projective root coordinates. Auel and Singer, *The algebraic geometry of 3-by-3 magic squares of squares*, arXiv:2609.09351v1, §1.1 and Lemma 1.1, give the complete intersection of six quadrics, the 256 ordinary double points of type $A_1$, and the crepant resolution $\pi\colon X\to V$. Adjunction gives $\omega_V=\mathcal O_V(3)$ and $K_X=\pi^*K_V$. Thus $K_X$ is nef and big and $K_X^2=9\deg V=576$. Their Theorem 1 and §1.2 compute the geometric automorphism group of $V$ and its minimal resolution. It consists of the $2^8$ projective sign changes and the eight symmetries of the square, with group $(\mu_2^9/\mu_2)\rtimes D_4$. The proof uses the Gale dual of the nine diagonal coefficient functionals. In the dual grid, the four points on three collinear triples are the grid corners. Two of these corners are adjacent exactly when their joining line contains a grid edge midpoint. This recovers the cycle of four corners, and these four points form a projective frame, giving the dihedral bound. [Theorem 1](https://arxiv.org/html/2609.09351v1#Thmtheoremintro1) · [§1 and Lemma 1.1](https://arxiv.org/html/2609.09351v1#S1) · [§1.2](https://arxiv.org/html/2609.09351v1#S1.SS2)

For a dominant rational map $f\colon V\dashrightarrow V$ over $\mathbb Q$, lift it to a rational self-map of $X$ and resolve its graph. This gives a smooth projective $Z$ and morphisms $p,q\colon Z\to X$ with $p$ birational and $q$ generically finite of degree $d=\deg f$. In characteristic zero the determinant of the differential of $q$ gives $K_Z\sim q^*K_X+R$ with $R$ effective. Multiplication by the section cutting out $mR$ injects the sections of $mq^*K_X$ into those of $mK_Z$. Plurigenera are birational invariants on smooth projective varieties, and $q^*K_X$ is nef and big. Hence

$$
576=\operatorname{vol}(K_Z)\ \geq\ \operatorname{vol}(q^*K_X)
=(q^*K_X)^2=dK_X^2=576d.
$$

Thus $d=1$. The two birational morphisms identify the canonical rings by pullback. Since $\pi_*\mathcal O_X=\mathcal O_V$ and $\omega_X=\pi^*\mathcal O_V(3)$, that ring is $\bigoplus_{m\ge0}H^0(V,\mathcal O_V(3m))$. Its Proj is $V$ because $\mathcal O_V(3)$ is ample. The induced canonical-ring automorphism therefore recovers $f$ as a regular automorphism of $V$. All the geometric automorphisms in Theorem 1 are defined over $\mathbb Q$ by signed permutation matrices.

For a rational point in the distinct nonzero locus, clear denominators and divide by the gcd to obtain primitive integer roots, unique up to simultaneous sign. A signed permutation takes this vector to another primitive vector. Every dihedral permutation fixes the center cell, so the absolute value of its primitive root is invariant under every such dominant rational self-map.

