# 2-Element Centrality and Definable Field Sections in Groups of Finite Morley Rank

**Peiwei Wu and Qian Peng** · v1.0.0 · December 28, 2026

Qian Peng is the corresponding author. [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au)

[Paper](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Repository](https://github.com/zxcipo753/two-element-centrality-and-definable-field-sections-finite-morley-rank)

## Results

Let $G$ be a connected group of finite Morley rank with no infinite elementary abelian $2$-subgroup.

* **Theorems A and B.** If all Borel subgroups are nilpotent, every element of $2$-power order is central. A noncentral $2$-element yields a definable section $F^+ \rtimes P$, where $F$ is an infinite interpretable algebraically closed field of characteristic different from two. The scalar group $P \leq F^\times$ is infinite, connected and definable in the ambient structure. The theorem does not require $P=F^\times$.
* **Theorems C and D.** In odd type, every product of two involutions centralizes some maximal $2$-torus if and only if all involutions are central. In Prüfer $2$-rank one, if each involution lies on a unique maximal $2$-torus and some involution is noncentral, two distinct involutions have no common commuting neighbor.
* **Corollary E.** An infinite abstractly simple group of finite Morley rank with nilpotent Borel subgroups has no involutions. This answers the conjecture following Corollary A.2 of [Deloro and Wiscons](https://doi.org/10.1112/blms.12334). For infinite simple groups, covering all strongly real elements by connected centralizers of connected Sylow $2$-parts is equivalent to absence of involutions. The involution-free case of [Borovik and Burdges, Conjecture 1](https://arxiv.org/abs/0801.3958v2) remains open.

The field action belongs to a section. It gives no faithful representation of the ambient group by itself. The Cherlin–Zilber conjecture remains open.

## Reading the paper

Sections 2–3 develop the inversion and scalar arguments shared by the proofs. Section 4 proves the field-section theorem and centrality independently of the covering theorem. Section 4.4 gives the shorter centrality proof using the Key Lemma of [Altınel, Corredor and Deloro](https://arxiv.org/abs/2305.00830).

Sections 5–8 give the complete covering proof, superseding an earlier reduction to an involution-free section. Proposition 5.2 requires a **noncentral involution** for uniqueness under covering. Proposition 7.3 treats factorizations of the product of **distinct** points on a line. Section 9 proves the simple-group corollary and gives a projective example where generic coverage is insufficient.

The separate work on automorphisms, exchange, descent and observations in permutation actions is independent of the covering proof. Appendix A.1 shows that the upper block group acts regularly on complements of the first summand. These are $r$-planes only for $r=s$. In the chart argument in Appendix A.2, each word imposes finitely many conditions, so their intersection is generic. Appendix B gives the finite examples and the projective pair counts.

## Reproduction

Run the verification program with Python 3.8 or later.

```sh
python3 -I -B verify.py
```

The program uses only the standard library and needs no network access or input files. Checks remain enabled with `-O`. A successful run ends with `PASS: all finite checks completed.` and exits with status 0.

| Calculation | Location in the paper | Reproducible result |
| --- | --- | --- |
| Odd-order norm on $(\mathbb{Z}/4\mathbb{Z})^3$ | Section 4.1 | 86,016 invertible matrices, including 3,584 of order 3 and 3,072 of order 7 |
| Central quotients and involution lifts | Section 5.3 | 9,856 moved pairs and 41,792 lifts across four affine examples |
| Fixed lines and point reflections | Sections 7–8 | 12, 252 and 1,100 ordered collisions over the fields of orders 3, 7 and 11 |
| Projective involutions | Section 9.2 and Appendix B | 45,936 ordered distinct pairs and 3,984 unipotent products |
| Block stabilizers | Appendix A.1 | For $r=1$, $s=2$, the stabilizer orders are $p$ and $p^2$ at $p=3,5,7$ |
| Permutation words | Appendix A.2 | 64 relations among 3,905 words over each of the fields of orders 11 and 13 |

The code checks finite identities, examples and failure cases. The arguments about Morley rank, genericity and connectedness are mathematical proofs in the paper.

To rebuild the paper with Tectonic, direct the output to a separate directory. The bibliography is included in the source.

```sh
mkdir -p build
tectonic --outdir build main.tex
```

To check the distributed files, run the following command in the release directory.

```sh
shasum -a 256 -c SHA256SUMS.txt
```

The [manifest](SHA256SUMS.txt) covers the six other files. [CITATION.cff](CITATION.cff) describes the software release and [.zenodo.json](.zenodo.json) describes the preprint.

## Author contributions and AI disclosure

Peiwei Wu and Qian Peng conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.
