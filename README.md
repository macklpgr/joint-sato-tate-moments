# Sharp box discrepancy from joint Sato–Tate moments

Mack Grenfell · 29 December 2026

[Read the paper](paper/main.pdf) · [TeX source](paper/main.tex) · [Interactive page](https://onlytheorems.com/paper/joint-sato-tate-moments) · [Author’s page](https://mackgrenfell.com/maths/papers/joint-sato-tate-moments)

Suppose the mean of each nonconstant product of normalized SU(2) characters has absolute value at most B. How far can the probability of a box be from its predicted value? In fixed dimension k the sharp order as B tends to zero is √B times (log(1/B))ᵏ⁻¹.

Even a specified pattern of signs can have that error. The lower examples can use tuples of actual Legendre traces over one prime field and allow repeated tuples. They show a limitation of the moment information alone. A separate application treats simultaneous signs at distinct shifts.

## Reproduce the checks

The program checks the scale decomposition, coefficients for the sign example, trace grids and numerical constants for the growing-dimensional bounds. Run from the repository root with Python 3.10 or later. Only the standard library is needed.

```sh
python3 -B check/check.py
```

Compare with [the recorded output](check/output.txt). Finite examples cannot establish the general results.

## Authorship and review

OpenAI Codex, directed by Mack Grenfell, developed the mathematics, wrote the paper and ran the checks. Other Codex agents reviewed the arguments and searched the literature. No person has checked the proofs. This preprint has not been peer reviewed. Please open an issue if you find an error or an earlier result.

The [code](LICENSE) is available under the MIT licence and the [paper](paper/LICENSE) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
