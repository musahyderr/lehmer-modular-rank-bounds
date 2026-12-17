# Mahler measure from sparse polynomial relations

Syed Musa Hyder · December 2026 · [Paper 1 (PDF)](paper1.pdf)

Let P be monic and irreducible over the integers with M(P) > 1. Write d for its degree and take A ≥ 1. The span is the difference of the extreme exponents with nonzero coefficients.

| Result | Hypothesis | Conclusion |
| --- | --- | --- |
| A | P divides a k-term integer polynomial of span ≤ Ad | A log M(P) ≥ 1/(3025 k²) |
| B | P divides a nonzero reduction modulo q ≥ 2 of span ≤ Ad with at most seven terms | A log M(P) > 10⁻¹² |
| B8 | Same modular hypothesis with at most eight terms | A log M(P) > 10⁻²⁰ |
| C | The conjugates generate a group of rank r ≥ 3 modulo torsion | log M(P) > 27/(16384 r^(9/4)) |

The rank estimate requires no Galois hypothesis on the root field. **The unrestricted Lehmer conjecture remains open.** Neither bounded sparse relations nor bounded rank are established in general.

## Reproduction

From the repository root, use Python 3.8 or newer with assertions enabled and a full TeX Live installation. The verifier requires only the Python standard library.

~~~sh
python3 verify.py
pdflatex -halt-on-error -interaction=nonstopmode paper1.tex
pdflatex -halt-on-error -interaction=nonstopmode paper1.tex
~~~

The expected leaf counts are 1321 for B, 294 for B8 case W and 50 for B8 case R. Appendix A explains the exact integer and rational arithmetic. The bibliography and polynomial data are embedded in the LaTeX source.

## Scope of verification

ChatGPT and Gemini assisted in developing, drafting and auditing the arguments. The verifier checks the finite certificates, coefficient patterns and numerical margins. It does not formally verify the full proofs. AI review does not constitute independent mathematical peer review.

The code is MIT licensed. The paper and its LaTeX source are licensed under CC BY 4.0. See [LICENSE](LICENSE).
