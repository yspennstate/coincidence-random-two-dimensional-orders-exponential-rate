# Coincidence of random two-dimensional orders: the exponential rate is one

Zenodo: [doi:10.5281/zenodo.24716514](https://doi.org/10.5281/zenodo.24716514) (all versions).

**Author:** Yitzchak Shmalo (Einstein Institute of Mathematics and the Rachel and Selim Benin School of Computer Science and Engineering, The Hebrew University of Jerusalem)

## Summary
Let $p_n$ be the probability that two independently sampled random two-dimensional partial orders on $n$ labelled elements coincide. Answering Subproblem 4 of Aldous and Brightwell (2001), we prove
$$\frac{1}{(n!)^2} \le p_n \le \frac{6 \exp(4\sqrt{3n})}{(n!)^2} \qquad (n \ge 1),$$
so $p_n = (1 + o(1))^n / (n!)^2$ and the exponential rate constant exists and equals $\beta = 1$. The proof combines Gallai's modular decomposition of permutation graphs with an injective plane-tree encoding and an explicit Lagrange-inversion bound for factorial-weighted trees.

## Repository Contents
- `main.tex` / [`main.pdf`](main.pdf) — Complete manuscript with full proofs, vector figures, exact tables through $n = 9$, symbol table, and provenance-backed AI disclosure.
- `figures/` — Vector PDF figures (`fig1_modular_tree_realizers.pdf`, `fig2_exact_coincidence_root_rate.pdf`, `fig3_realizer_distribution_and_audit.pdf`).
- `explore.py` — Exact enumeration of $a_n$ and realizer histograms through $n = 9$.
- `audit.py` — Independent three-color transitive-array enumeration and balanced-quadruple cut count verification.
- `tree_checks.py` — Exact root-recurrence vs Lagrange-inversion checks through $n = 100$.
- `independent_audit.py` — Independent exact integer verification of $a_n$ ($n \le 9$), direct realizer tests ($n \le 6$), and term-by-term Lagrange checks ($n \le 50$).

## Reproducibility
```bash
python explore.py
python audit.py
python tree_checks.py
python independent_audit.py --max-n 9 --tree-n 50
pdflatex main.tex && pdflatex main.tex
```
