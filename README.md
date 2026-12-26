# Exponential decay below the critical density for a long-range Glauber dynamics at finite time

Yitzchak Shmalo

Glauber dynamics on Z^2 with logistic update rule and kernel J(z) = 2^{-|z|_1}, started from independent spins of plus
density rho and observed at time one. The paper proves that below the critical density the one-arm probability for
nearest-neighbour plus paths decays exponentially in the distance. This answers, for one unbounded-range dynamics with
exponentially decaying couplings, a question left open by Alves, Amir, Baldasso and Teixeira (Ann. Inst. Henri Poincare
Probab. Stat. 60 (2024)).

Files:

- `paper.tex`, [`paper.pdf`](paper.pdf): the paper.
- `check_constants.py`: checks the numerical claims of Section 2 and Appendix A in exact rational arithmetic
  (Python 3, standard library; two grid evaluations are in floating point).
- `CHECK.log`: the output of `python check_constants.py`.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25147290 (all versions); current version https://doi.org/10.5281/zenodo.25159978
