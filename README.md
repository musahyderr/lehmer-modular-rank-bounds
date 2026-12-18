# Mahler measure from sparse polynomial relations

**Syed Musa Hyder** (Independent Researcher, Hyderabad, India) · [ORCID iD 0009-0005-4038-0305](https://orcid.org/0009-0005-4038-0305)

[Paper (PDF)](paper1.pdf) · [LaTeX source](paper1.tex) · [Verification script](verify.py)

## Results

Let $P$ be a monic irreducible integer polynomial of degree $d$ with $M(P)>1$, and let $A \ge 1$. The span of a polynomial is the difference between its largest and smallest exponents with nonzero coefficients.

- **Theorem A (exact divisibility).** If $P$ divides an integer polynomial with $k \ge 1$ nonzero terms and span at most $Ad$, then $A\log M(P) \ge 1/(3025k^2)$.
- **Theorems B and B8 (modular divisibility).** Let $q \ge 2$ be an integer. Suppose $P$ divides $F$ modulo $q$ and the reduction of $F$ is nonzero with span at most $Ad$. With at most seven surviving terms, $A\log M(P)>10^{-12}$. With at most eight, $A\log M(P)>10^{-20}$.
- **Period-3 corollary.** If the interior coefficients of $P$ repeat with period three modulo some integer $q \ge 2$, then $\log M(P)>5\times 10^{-21}$.
- **Theorem C (multiplicative rank).** If the roots of $P$ generate a multiplicative group of rank $r \ge 3$ modulo torsion, then $\log M(P)>27/(16384r^{9/4})$. The root field need not be Galois.

**The unrestricted Lehmer conjecture remains open.**

## Methodology

The author directed the problem formulation, choice of assumptions, and research design. ChatGPT and Gemini assisted with proof exploration, independent adversarial checks of the arguments, and development of the verification script. The script independently certifies all numerical inequalities in the modular certificates using exact integer and rational arithmetic.

## Reproduction

Run from the repository root with Python 3.8 or later and assertions enabled. The script uses only the standard library.

```sh
python3 verify.py
```

## License

The paper, LaTeX source, and README are licensed under CC BY 4.0. The verification script is licensed under MIT. See [LICENSE](LICENSE).
