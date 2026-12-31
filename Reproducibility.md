# Reproducing Sharp Dyads VI

Neil Thomson · Prime-Pair Research Programme · Preprint v1.0 · 31 December 2026

The offline check establishes that the two archived proofs contain the same finite witness, evaluates that witness, and checks it against the published fractions. The optional refit reconstructs the search at the reported settings. The formal replay separately checks the mathematical implications from the trusted statements. The archived service performed the two kernel replays. This package was tested through the arithmetic and refitting stages.

## 1. Offline checks

Extract the archive into a fresh directory. Work in the directory containing this guide. The main check uses Python 3.11 or later with the standard library, including LZMA. The tested version was CPython 3.12.16. No network access is needed. Keep the original bytes, including line endings and control characters in the Lean source. The supplied Git attributes disable text conversion.

On Linux, the following commands verify the package, run the calculation and compare it with the retained output.

```sh
sha256sum -c SHA256SUMS
python3 -B arithmetic/check.py > reproduced.txt
diff -u arithmetic/observed.txt reproduced.txt
```

On Windows PowerShell, these commands verify the same file digests and display the calculation. The working directory must be the extracted package root.

```powershell
Get-Content -LiteralPath .\SHA256SUMS | ForEach-Object {
    $expected, $name = $_ -split '  ', 2
    $actual = (Get-FileHash -Algorithm SHA256 -LiteralPath $name).Hash
    if ($actual -ne $expected) { throw "Digest mismatch for $name" }
}
py -3 -B arithmetic/check.py
```

For source inspection, `python3 -B arithmetic/check.py --chunks expanded` writes 32 numbered files into a **new** directory. These are expanded command texts with references to embedded data. They are intended for reading in order. They do not form 32 separately compilable Lean modules.

| Paper | Location in the expanded witness |
|---|---|
| §§2–3 | 15 defines the height weight. 20 gives the multiplicity classes, words and deficit. 21 gives the detectors and windows. 24 defines the marked detectors, `InputsM`, `Programme.Verified` and `verification_lemma`. |
| §§4–6 | 00 contains `absSum`, `evC` and `finalIneq`. 06 gives the block list. 07 contains the correction data. The eigensolver is external to the proof. |
| §7 | 09–14 cover the block outputs and integer witnesses. 25 proves their arithmetic interpretation. 26–31 discharge the remaining table and certificate checks. |
| §§8–9 | 19 gives `ShortProbe.intervals`. 24 contains `record_of_bound`, `inputsM_of_RH` and `cor63`. 31 ends in `Distinct67.bound` and `Distinct67.record`. The track-specific wrappers follow the last packed chunk in each original file. |

### Expected results and limits

- The proof identity digest covers the literal path `submission.json`, a zero byte, its contents, the literal path `proof/Solution.lean`, a zero byte, then the raw source. This differs from both the source hash and the sealed solution export hash. The latter is compared with the archived log and attestation. The sealed export itself is not bundled.
- The contiguous common source begins with the section opening Lean command elaboration and ends with the newline after `#board_run 31`. Its SHA-256 is `bf6b6ecd65172406bacb04fd2b75a59f765f67e49f9da99d58f3aa47cf3aa1af`. The reader also verifies the declared packet lengths and checksums. Only text chunks 00, 06, 14, 25 and 31 differ from Knausgård’s predecessor. Bit and table packets are compared through decoded data.
- The code reconstructs the 247-word change of basis, the 25 by 25 inverse identity, the detector trace and 39,903 contributions. The 28,203 signed and 11,700 unsigned terms give the three exact integers in Section 7. The unrounded distinct objective exceeds the published value by about 5.149683 × 10⁻²⁰⁰. The program checks the new score on the denominator 2 × 10¹⁹⁸. The earlier certificate is independently enclosed within 10⁻¹⁹⁸ of its published value.
- The 16 masks use the order Y1M, m2, Z2, Z3. A one selects the VI factor. A zero selects the predecessor. The displayed differences are in millionths of the distinct **proportion**. They are computed as fractions before formatting. Only the original and final endpoints have the corresponding published proof records.
- The auxiliary positive-definiteness test in `arithmetic/weight.py` reads the lower triangle of an integer matrix. This matrix was obtained by rounding 2²⁴ times the inverse Cholesky factor of the floored weight rescaled by 2⁻⁵². The checker relies only on integer triangularity, a positive diagonal and the exact dominance inequality, so its construction need not be trusted.
- These tests treat the proof as data. They check the supplied moment tables for the identities exercised by the reader. Establishing the analytic moment theorems, checking all proof terms and auditing axiom dependencies require the formal verifier.

## 2. Optional spectral refit

The original run used NumPy 2.3.5 and SciPy 1.17.0. The following commands use a separate Python environment. The installation needs access to those distributions. The calculation itself is offline.

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install numpy==2.3.5 scipy==1.17.0
.venv/bin/python -B fit/controls.py
```

The script uses one BLAS thread and starts from the public two-level certificate. It re-solves each support with the same remaining controls, including the sign weight exponent −0.5, coupling 0.004, caps 104 and 104, shared width 236, first pivot exponent 0.3 and residual shift 0.1. The 28-row test uses the pure common coordinates and the 53-row test uses the first 53 rows. The full 70-row fit reproduced all archived integers and the three witnesses in the tested environment. Compare with [fit/observed.txt](fit/observed.txt). This is a replay of the selected parameters, not an exhaustive optimiser. Eigenspace orientation, pivot ties and floating-point differences can alter the rounded output on another platform. The offline check always evaluates the frozen proof.

## 3. Public evidence

| Track | Submission identifier | Pinned source directory |
|---|---|---|
| Simple | `sharp-dyads-vi-237-spectral-simple-v1` | [a545e400](https://github.com/josusanmartin/riemann/tree/a545e400a14305011b19200045590c793b67bea0/submissions/sharp-dyads-vi-237-spectral-simple-v1) |
| Distinct | `sharp-dyads-vi-237-spectral-distinct-v3` | [222a5d06](https://github.com/josusanmartin/riemann/tree/222a5d06e95349dfbb8b32cd2529d58686d801a9/submissions/sharp-dyads-vi-237-spectral-distinct-v3) |

Each local track folder flattens the four upstream paths `submission.json`, `proof/Solution.lean`, `verification/attestation.json` and `verification/verifier.log`. The archive identities, Git blobs, stage totals and export hashes are in [identifiers.json](evidence/identifiers.json). Compare bytes with the pinned public files to establish provenance independently of this archive. The checksums detect corruption of the supplied files and do not authenticate their publisher.

The two relevant tracks are preserved in [rankings.json](evidence/rankings.json). It contains only identifiers, tracks and scores. To verify its completeness, save the unmodified [records.json at 42ea8c34](https://github.com/josusanmartin/riemann/blob/42ea8c34bbaa0e20ec3214ca61a929232210907e/data/records.json) and run `python3 -B arithmetic/check.py --ledger /path/to/records.json`. The projection was checked against this complete snapshot. Older rows lacking exact fractions are compared conservatively by adding one unit in the last of 30 decimal places. The ranks apply to that checkpoint only.

## Formal replay

Use the upstream [compact verifier](https://github.com/josusanmartin/riemann/tree/222a5d06e95349dfbb8b32cd2529d58686d801a9/boat/compact) and [methodology](https://www.riemannzeta.fun/methodology). A fresh, isolated x86-64 Linux VM with systemd is required for each historical run. It needs sufficient host memory beyond the 28 GiB worker allowance, disk space for the runtime and exports, Git, curl, zstd, tar, Python 3, Node 22.13 or later and npm 10 or later. Review the pinned supervisor scripts before executing them. Keep secrets out of the VM. Installers require network access. Candidate execution is isolated by the supervisor.

Use the publication commit for each track. The later ranking checkpoint already uses a different time limit. The example assumes a fresh supervisor-owned, readable and writable working directory under `/opt`, outside home and temporary directories. The two accounts created below are disposable worker accounts. Start with **one** of the following pairs.

```sh
revision=a545e400a14305011b19200045590c793b67bea0
id=sharp-dyads-vi-237-spectral-simple-v1
```

```sh
revision=222a5d06e95349dfbb8b32cd2529d58686d801a9
id=sharp-dyads-vi-237-spectral-distinct-v3
```

The following commands reproduce the published worker procedure locally. They make no submission.

```sh
set -eu
umask 022
git clone --filter=blob:none --no-checkout https://github.com/josusanmartin/riemann.git ledger
cd ledger
git checkout --detach "$revision"
test "$(git rev-parse HEAD)" = "$revision"
work="$(dirname "$PWD")"
npm ci
bash boat/compact/install-toolchain.sh "$work/lean"
bash boat/compact/install-runtime.sh "$work/runtime" "$PWD/challenge/compact-runtime.json"
sudo useradd --create-home --shell /usr/sbin/nologin proofcheck
sudo useradd --create-home --shell /usr/sbin/nologin referee
python3 boat/compact/records-at-admission.py "$id" "$work/incumbent.json"
RIEMANN_RECORDS_PATH="$work/incumbent.json" \
  bash boat/compact/prepare-job.sh "submissions/$id" "$work/prepared"
date -u +%FT%T.%NZ
sudo bash boat/compact/run-job.sh "$work/prepared" "$work/runtime" "$work/lean" 28G "$work/replay.json"
date -u +%FT%T.%NZ
python3 - "$work/replay.json" "submissions/$id/verification/attestation.json" <<'PY'
import json, sys
from pathlib import Path
got, receipt = [json.loads(Path(s).read_bytes()) for s in sys.argv[1:]]
expected = receipt["compactReplay"]
for k in ("policyVersion", "nanoda", "referenceSha256", "solutionSha256"):
    if got.get(k) != expected[k]:
        raise SystemExit("Check replay field " + k)
print("Replay receipt matches the archived export identities.")
PY
```

A successful run must match the three target declarations and `riemannHypothesis`, respect the axiom list and obtain both kernel verdicts. A hash discrepancy calls for investigation of the toolchain and exact inputs. An isolated compilation or a local arithmetic pass cannot establish these facts. The outer UTC stamps measure a new invocation. They do not recover the original workers’ missing start and exit records.

The original logs show the compilation interface axiom `RiemannFoundation.alpogeRH`. At export [the linked theorem](https://github.com/josusanmartin/riemann/blob/222a5d06e95349dfbb8b32cd2529d58686d801a9/boat/compact/Main.lean) supplies that declaration. Both receipts pin the [compact foundation](https://github.com/lsernau/grh-lean/tree/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact) and [Zeta23](https://github.com/anthropics/formal-math/tree/3635e74826a4c1fcece7d1cd2b6fa75e43a00510). See the [Mathlib definition](https://github.com/leanprover-community/mathlib4/blob/56a005855ea17e0b0958f73ec801ae140b0a1679/Mathlib/NumberTheory/LSeries/RiemannZeta.lean#L185-L186) and [independent foundation checks](https://math.mit.edu/~drew/shortgrh/). The latter concern the foundation alone.

## Typesetting

With pdfLaTeX and the standard mathematics, Latin Modern, geometry, microtype, booktabs, xcolor, fancyhdr and hyperref packages, run these commands from the package root in a working copy.

```sh
pdflatex -interaction=nonstopmode -halt-on-error Sharp_Dyads_VI.tex
pdflatex -interaction=nonstopmode -halt-on-error Sharp_Dyads_VI.tex
```

The bibliography is embedded. The BibTeX and CFF files are for citing the paper. PDF creation time, font versions and identifiers may change a regenerated PDF digest. The supplied checksums describe the distributed files.
