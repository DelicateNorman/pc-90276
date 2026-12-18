# PC-90276 · Square fields and the cost of a small planar Dirac gap

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each).

[Proposal #2687](https://github.com/OpenRSI-Foundation/physics-commons/issues/2687) · [Four-page proof](proof.pdf) · [Source and references](submission/proof.md) · [Checks](check_output.txt) · [Work log](log.md) · [UTC technical excerpts](trace/actions.jsonl)

**Partial result.** For each fixed p > 2 the unrestricted cost of bringing the spectrum within λ of zero is at least a positive constant times 1/λ for sufficiently small λ. No radial, sign or support restriction. The lower coefficient in (1) is greater than 3.01188509 at p = 3 and is 8π/(3√3) at p = 4. An upper bound of order log(1/λ)/λ was given in the proposal. This leaves a logarithmic factor and the conjectured asymptotic open.

The key planar inequality controls the squared L² norm of a complex square field by one quarter of the product of the L¹ norms of divergence and curl. Even winding prevents repeated intersections of perpendicular flow lines. Phase averaging turns the resulting estimate into a bound on the spinor density.

### Reproduction

No official checker. With Python 3.12.3, SymPy 1.14.0 and python-flint 0.9.0 and assertions on, run here:

```sh
python3 -IB submission/check.py
```

This checks identities, controls and constants. It does not certify a numerical optimization over potentials or substitute for the analytic argument. Build the PDF with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, code, checks and writing. Text and data: CC BY 4.0. Code: Apache-2.0. External works retain their terms.
