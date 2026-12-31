# Spectral Gram corrections for distinct and simple zeros of the Riemann zeta-function

**Neil Thomson** · Prime-Pair Research Programme · Sharp Dyads VI · 31 December 2026

[Publication page](https://pealie.github.io/sharp-dyads-vi/) · [Paper (PDF, 10 pages)](https://pealie.github.io/sharp-dyads-vi/Sharp_Dyads_VI.pdf) · [Review package (ZIP)](https://github.com/Pealie/sharp-dyads-vi/archive/refs/tags/v1.0.zip) · [Reproduction guide](Reproducibility.md) · [SHA-256 checksums](SHA256SUMS)

## Two bounds from one certificate

Lean and nanoda verified both results on 30 December 2026. Each bound holds for the lower limiting proportion on both $T < \gamma \le 2T$ and $0 < \gamma \le T$. The denominator counts all non-trivial zeros with multiplicity.

| Count | Lower bound | Verification receipt (UTC) | Source and log |
| --- | ---: | ---: | --- |
| [Distinct zeros on the critical line](https://www.riemannzeta.fun/submissions/sharp-dyads-vi-237-spectral-distinct-v3) | **85.763258290986372843%** | [17:06:03.903](evidence/distinct/attestation.json) | [Lean](evidence/distinct/Solution.lean) · [Log](evidence/distinct/verifier.log) |
| [Simple zeros](https://www.riemannzeta.fun/submissions/sharp-dyads-vi-237-spectral-simple-v1) | **71.526516581972745687%** | [11:17:50.933](evidence/simple/attestation.json) | [Lean](evidence/simple/Solution.lean) · [Log](evidence/simple/verifier.log) |

The percentages are truncated. The [exact fractions](evidence/identifiers.json) satisfy $s = 2d - 1$. The [30 December ledger](https://github.com/josusanmartin/riemann/blob/42ea8c34bbaa0e20ec3214ca61a929232210907e/data/records.json) placed N Thomson (@Pealie) first on both tracks at that checkpoint. The results give no effective starting height.

## Where the improvement comes from

The construction retains Kristian Muri Knausgård’s 237 coordinates and 25 derivative detectors. It separates the discrepancy between zeros of multiplicity two and those of higher multiplicity. A correction on 70 coordinates is followed by a joint spectral fit of two Gram factors.

The [exact calculation](arithmetic/observed.txt) explains why the bound improves. The value before penalties falls slightly, but the residual penalty falls by **85.04%**. Across all 39,903 contributions the net gain over the two-level construction is approximately 0.0001059120662464 percentage points for distinct zeros. Section 7 compares all sixteen choices of old and new factors.

The two proofs share all 32 packed chunks. The Distinct proof applies the estimate directly. For the Simple proof, let $D$ count distinct zeros on the line, $S$ simple zeros and $N$ all zeros with multiplicity. The inequality $S \ge 2D-N$ transfers the bound to simple zeros.

## What the kernels checked

The analytic argument uses the Riemann hypothesis. The [challenge verifier](https://www.riemannzeta.fun/methodology) linked its compact proof of RH into each export before checking the results. Neither checked theorem retains an open RH hypothesis. Section 9 explains the distinction between the compilation interface and the exported proof. The paper is a preprint for independent specialist review.

## Reproduction

The [v1.0 release](https://github.com/Pealie/sharp-dyads-vi/releases/tag/v1.0) includes the paper, proof sources, manifests, logs, verification receipts, comparison data and numerical scripts. The complete evidence is also in the repository. From the extracted directory, with Python 3.11 or later and LZMA support, run

```sh
sha256sum -c SHA256SUMS
python3 -B arithmetic/check.py > reproduced.txt
diff -u arithmetic/observed.txt reproduced.txt
```

1. Compare the [evidence](evidence/) with the [pinned public submissions](Reproducibility.md#3-public-evidence).
2. Recalculate the rational bounds and the sixteen comparisons. The [optional refit](Reproducibility.md#2-optional-spectral-refit) reconstructs the numerical search.
3. Follow the [formal replay procedure](Reproducibility.md#formal-replay) to check both exports independently. The offline calculation reads the proof data. The kernel verdicts come from the archived verifier.

## Citation

N. Thomson, *Sharp Dyads VI. Spectral Gram corrections for distinct and simple zeros of the Riemann zeta-function*, Prime-Pair Research Programme, preprint v1.0, 31 December 2026. https://pealie.github.io/sharp-dyads-vi/

[BibTeX](citation.bib) · [Citation File Format](CITATION.cff) · [LaTeX source](Sharp_Dyads_VI.tex) · [Abstract](Abstract.md) · [Earlier preprint, Sharp Dyads II](https://pealie.github.io/sharp-dyads-ii/)

Page 10 describes authorship and AI assistance. The [source notices](NOTICE.md) explain attribution and the scope of the [Apache 2.0 licence](LICENSE).
