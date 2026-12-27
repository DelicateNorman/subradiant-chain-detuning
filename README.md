# Bounded real frequency shifts and subradiance

At quarter-wavelength spacing, can longitudinal dipoles with a fixed but arbitrarily large detuning spread approach the ideal exponential linewidth suppression rate? The long-chain limit is taken **before** increasing the spread. [22-page note](proof.pdf) · [Text](proof.md) · [Work log](log.md).

**Results for review:** every fixed positive spread allows exponential narrowing, but each finite spread has a strict exponent deficit. To reach $4N^2(1+\sqrt2)^{-2(N-1)}$ the least spread is asymptotic to $(2/\pi^3)(\log N)^3$. We do not know whether the deficit vanishes in the iterated limit. The problem concerns actual eigenmodes of the fixed complex matrix in Section 2, not solely angular radiation by a chosen array vector.

## Reproduce

Use Python with assertions enabled. Tested with CPython 3.12.3.

```sh
python3 -m pip install python-flint==0.9.0 mpmath==1.3.0
python3 -B design.py
python3 -B audit.py
```

* [design.py](design.py) generates the trial coefficients exactly by two combinatorial methods. It computes the interactions using interval arithmetic, then checks the six spread and width bounds in Section 19. Each diagonal is defined by a formula, not by rounded numerical values. The integer n is the number of spacings, so N=n+1. The setting span=None retains full compensation. Otherwise the central interval is defined by $|2j-n|\le\mathrm{span}$; the remaining sites take the central detuning.
* [audit.py](audit.py) returns to the physical basis, uses a different summation method for radiation, evaluates complex interactions at high precision and checks two rejection controls. This diagnostic does not replace the rigorous interval inequalities.
* With 385 sites the retained central region gives spread below one and an upper bound of $1.21\cdot10^{-36}$ for the narrowest eigenwidth. This is an implication of the Section 6 resolvent estimate; it is neither an eigenvalue obtained from ordinary numerical diagonalization nor an experimental prediction. The analytic arguments, including the asymptotic results, require expert review.
* Rebuild the note with Pandoc, TeX and [layout.tex](layout.tex): `pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext`.

[Development excerpts](development.jsonl): 45 selected records with 11 research checks (also [separately](trace.jsonl)), 10 public progress messages, two trial code fragments and 22 manuscript sections. The section texts reproduce the note with the recorded final wording replacement in Section 21. These are partial, redacted records. Early computational failures are retained; use the final scripts, not the trial code, for verification.

## Roles and licensing

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal Physics Commons proposers, 50% each including supervision and computing resources.

Tools: OpenAI Codex (gpt-6.3-astra xhigh) for literature, derivations, code, tests and writing; Python, python-flint (Arb), mpmath, NumPy, Ruff, Pandoc, TeX Live, Poppler, curl, Git, GitHub CLI, arXiv, OpenAlex, Crossref, DataCite and Zenodo.

Original text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Source excerpts refer to the papers in Section 22.
