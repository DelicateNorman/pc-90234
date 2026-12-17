# PC-90234 · A lower bound for two-velocity zero modes

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90234) · [Proof PDF](proof.pdf) · [Proof and sources](submission/proof.md) · [Log](log.md) · [Dated technical records](trace/actions.jsonl)

The action J is at least **119/25 = 4.76** for arbitrary admissible fields on the entire plane. This improves the floor of 4.59 in [Jiewen Wang's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/2384). Two changes of amplitude give different necessary conditions; we combine the resulting costs before estimating the frequency dependence. Neither a new upper bound nor a width-0.10 bracket is claimed.

## Reproduction

Expert review, no official checker. In this directory run with assertions enabled (tested in Python 3.12.3, standard library):

```sh
python3 -IBS submission/verify.py
```

This checks the finite inequalities in Section 6 using [weights.json](submission/weights.json). See [outputs](check_output.txt). It does not check the analytic reduction. In the printed rounding lines, divide the integers by one million.

Optional checks and candidate search (tested with NumPy 2.5.5, SymPy 1.14.0, SciPy 1.18.1):

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -IB submission/audit.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -IB submission/search.py
```

The audit uses exact positive-axis root counts for the frequency tests in another variable. Its spherical quadrature and determinant and action trials are diagnostic only. The search uses linear programming with cuts from sampled matrix eigenvectors, and writes submission/candidate.json. Optimizer results can depend on software; if testing new weights use a scratch copy of the verifier alongside the new weights named weights.json.

Rebuild with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, code, verification and writing. Text and data: CC BY 4.0. Code: Apache-2.0. External materials keep their own terms.
