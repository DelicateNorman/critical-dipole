# Equal currents at the dipole limit

[17-page note](proof.pdf) · [Source](proof.md) · [Layout](layout.tex) · [Selected tool records](trace.jsonl)

Can N equal parallel currents on a cylinder approximate the strongest uniform transverse field allowed by a nonnegative unit current distribution to within a bounded multiple of the critical attenuation scale? The precise question is (1). The note gives a positive lower bound after division by this scale, a matching logarithmic asymptotic, a forced grouping law and eleven finite exact-degree benchmarks. The bounded upper factor is unresolved.

## Reproduce the finite certificates

The argument in §§1–14 is analytic and does not rely on search or computation. For §§15–16 use Python 3.12 with assertions enabled. Tested with:

```sh
python -m pip install python-flint==0.9.0 numpy==2.5.5 scipy==1.18.1 mpmath==1.3.0
python designs.py
python crosscheck.py
```

[designs.py](designs.py) reads [angles.json](angles.json). Each record has odd M, total wire count N, group counts c on one side, and a vector z in radians containing the group centers followed by all half-widths except the first (zero). Repeated wires are allowed. Multiplicities and reflections are specified in §15. Saved decimals describe box centers; they are not asserted to be exact roots. With 260-bit Arb arithmetic the program proves an exact moment match nearby and checks that matching one more degree would violate the necessary node bound. Every listed case must pass. Corruptions of an angle, the allocation between groups, and the total are tested separately.

To repeat the optional exploratory search, use `python designs.py --search > trial.json` in a separate copy. The solver works first with squared widths (analytic continuation to negative trial values), then refines positive candidates in radians. The proposed centers may differ by platform. Search failure does not prove nonexistence. In the trace, the early individual-wire trials show degree, count, iteration, residual and first scaled locations; the later group trials show M, first even count allowed by (2), chosen count, minimum and maximum squared widths in grid units, initial center displacements and counts. The saved cases are certified independently of the search history.

[crosscheck.py](crosscheck.py) is a separate numerical diagnostic. It reconstructs individual angles with multiplicities and uses a 90-digit Chebyshev recurrence. It checks direct complex field samples against the exact summed kernel for M = 9, 25, 49 at radius 0.76, and independently tests the linear system in §9 including both frequency copies on odd and even grids. These exercises do not verify arbitrary answers to (1).

Rebuild the paper using Pandoc and TeX Live including newtx and sourcesanspro:

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

## Scope and attribution

The original problem here concerns field RMS at the largest feasible continuous dipole strength. The model is for an infinitely long magnet with no conductor thickness or lower spacing. [PC-90349](https://openrsi.foundation/openrsi-physics/commons/p/PC-090349/) instead places ring coils at random fixed positions and adjusts currents. Our literature search on 26 December 2026 covered the Physics Commons catalogs and issue history, arXiv, Crossref, DataCite and OpenAlex, using terms for equal-weight and trigonometric quadrature, doubling weights, discrete dipole magnets and cosine-theta windings. We checked the Gilboa–Peled theorem and related citations. We found no answer to the bounded-factor question; searches have date and coverage limits.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) are equal proposers, including equal supervision and computing resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, derivation, code, verification and writing. Additional tools include Python, python-flint, NumPy, SciPy, mpmath, Ruff, curl, Pandoc, TeX Live, Poppler, ImageMagick, Git and GitHub CLI. The JSONL contains selected redacted tool calls and output excerpts, not the full session. Text and data CC BY 4.0; code Apache-2.0.
