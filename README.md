# Project Origin · Quantum communication

How much white noise lets a classical message of one bit reproduce quantum correlations? These checks accompany three preprints by Anton Meshchaninov, 30 December 2026.

[Project Origin](https://projectorigin.science/) · [One-bit lab](https://projectorigin.science/one-bit-lab) · [Automatic checks](https://github.com/Freemlen/Project-Origin-Quantum/actions/workflows/check.yml)

## What can I reproduce?

| Preprint | Calculation | Scope |
|---|---|---|
| [Sharp communication bounds at two prescribed inner products](https://doi.org/10.5281/zenodo.25775413) | [Gaussian protocol](two-products/check.py) | Numerical comparison of the error integral with a closed form in the one-bit case. The samples illustrate the approach of 4R/ε to 8/π. They do not prove optimality. |
| [One-bit simulation of quantum correlations at 12.5% white noise, v4](https://doi.org/10.5281/zenodo.25777314) | [Exact arithmetic](visibility/check.py) | Checks Lemma 2's four polynomial rows, the combination in §7.1, bounds on constants and the finite construction in §9. The analytic inequalities and universal protocol require the paper. |
| [The exact one-bit noise threshold for the E7 root correlations](https://doi.org/10.5281/zenodo.25788030) | [Boundary](e7/check_boundary.py) and [exhaustive search](e7/verify_e7.cpp) | Verifies all 3,969 entries of the simulated table at visibility 125/126 and checks the computer-assisted part of the upper bound. See the paper for the reduction to a finite search. |

In the last two papers Alice and Bob have input-independent shared randomness. Alice can send Bob one bit in the worst case. The target has uniform binary marginals. The noise fraction is p and the visibility is 1 − p.

**The two noise questions differ.** At 12.5% noise the E₇ table can be simulated, yet v4 constructs another finite table for which one bit fails. The universal threshold is still unknown. The [lab model](lab/one-bit-model.mjs) builds the actual 63 × 63 Gram matrix and applies only the published bounds.

## Run the interactive lab offline

Download [one-bit-lab.html](lab/one-bit-lab.html) with the **Download raw file** button on GitHub and open it in a browser. This single file includes the interface, styles, and calculation code. It needs no web server or installation. Its embedded model is checked against [one-bit-model.mjs](lab/one-bit-model.mjs).

Select **E₇ limit** for the exact threshold, or choose **12.5%** to contrast the E₇ result with the universal question. Pick a square to see the correlation and probability of equal signs. **Copy experiment link** creates a link to the public lab with the selected noise, row, column and scale. The simulation runs locally. Only opening a link requires a connection.

## Quick checks

Use Python 3.9 or later and Node.js 20 or later. These scripts use the standard libraries and work offline. Run from the repository root.

~~~sh
python3 two-products/check.py
python3 visibility/check.py
python3 e7/check_boundary.py
node --test lab/test.mjs
~~~

Each Python check ends in PASS on success. The Node tests cover the exact E₇ boundary, both ends of the universal interval, the identity G² = 9G, and the noiseless score 1008. The [reference output](e7/check_boundary.log) gives the signed orbit counts.

## Full E₇ verification

With a C++17 compiler on Linux, run the following from the repository root.

~~~sh
g++ -std=c++17 -O3 -march=native e7/verify_e7.cpp -o e7/verify_e7
./e7/verify_e7 > /tmp/origin-e7.log && diff -u e7/verify_e7.log /tmp/origin-e7.log
~~~

Omit `-march=native` for a portable build. Defining `-DE7_SCALAR` selects the scalar path explicitly. The vectorized path uses AVX-512BW where available. The program performs 12,382,917,120 score evaluations, including repeats. Allow more time on scalar hardware. An interrupted run is inconclusive.

A complete run finds 1,558 hits, no score above 1000, and deterministic traces 57, 59, 61 and 63 at equality. Compare with [the full output](e7/verify_e7.log). Dividing 1000 by 1008 gives 125/126. The boundary protocol establishes attainability at that visibility.

The workflow runs the quick checks and compiles the verifier on pushes to main and pull requests. A manual run also executes the exhaustive search.

## Attribution and status

The E₇ sources and reference logs come from the [v1 Zenodo archive](https://zenodo.org/records/25788030). The Bob response masks are from [senahimenohoshi's V21 certificate](https://github.com/senahimenohoshi/exact-extremal-certificates/blob/770743fd23ee9aef21a9d9fd3913be62836c8d5a/bell-rank-dichotomy/e7-noise-threshold-v21/witness_v21.json). The upstream MIT notice is preserved in [NOTICE.txt](e7/NOTICE.txt). The other scripts are companion calculations for this repository. Cite the individual preprints above for the mathematical arguments.

Anton Meshchaninov directed Project Origin. OpenAI models, including ChatGPT and Codex, contributed mathematical arguments, implementation, checks and writing. These are preprints. The checks are internal and do not establish peer review or priority.

© 2026 Anton Meshchaninov. All rights reserved for original material. Third-party material retains its original licence.
