# PC-90255 · A sharp comparison for random covers in the ice model

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Problem #2478](https://github.com/OpenRSI-Foundation/physics-commons/issues/2478) · [Proof PDF](proof.pdf) · [Full text and references](submission/proof.md) · [Log](log.md) · [Selected timestamped technical actions, edits and output excerpts](trace/actions.jsonl)

**Partial result on Conjecture C.** In independent random N-lifts of connected regular base pseudographs of fixed even degree at least four, F/L converges to 2 in mean absolute error when the base order is o(log n), with n the total lift order. There are uniform first-moment estimates without that size restriction. For each fixed base an explicit difference of two expectations is independent of the base up to o(1), see (11). The proof does not give a uniform bound for each graph.

The estimates for the lower deviations use Srimani–Verstraëte–Yang and Zhu as specified in Section 4. The two upper estimates in (1) and the cancellation in (11) do not require Zhu's lower bound.

### Optional finite checks

Python 3.12.3, standard library only, assertions enabled:

```sh
python3 -IBS submission/covers.py
python3 -IBS submission/constants.py
```

[Output](check_output.txt). In the first table the columns are degree, base order, lift multiplicity, expected orientation count before normalization, and expected L. Different bases can share the first three columns; rows use the order in [covers.py](submission/covers.py). The second script checks the determinant and Gaussian constants by independent formulas. These diagnostics are not used as proof.

PDF build with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, derivation, code, checks and writing. Text and data: CC BY 4.0. Code: Apache-2.0. External materials retain their terms.
