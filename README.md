# ETV Saturation — Reproducibility Materials

This repository contains the computational source files, exact coordinates, selected output from the verified reproduction run, and instructions for reproducing the finite computations accompanying **Saturation for a boundary case of the Erdős–Tuza–Valtr problem**.

## Contents

- `code/`: the seven computational source files preserved byte-for-byte from the pinned private review package.
- `data/coordinates.csv`: the exact 9-point locally saturated example and the 10th-point extension.
- `results/reproduction-summary.txt`: publication-relevant output and limitations, with local machine details omitted.
- `reproduce_public.sh`: public-repository runner; unlike `code/reproduce.sh`, it does not require manuscript files in the repository root and does not log host-specific system details.
- `SHA256SUMS.txt`: checksums for the checked-in source and data files (excluding the manifest itself and generated run logs).

## Requirements

- Ubuntu or another Linux distribution
- Bash
- Python 3 (standard library only)
- `g++` with C++17 support
- GNU coreutils; `/usr/bin/time` is optional

## Reproduce

From the repository root:

```sh
./reproduce_public.sh
```

The runner builds the two C++ enumerators, runs the signotope enumerations and raw-mask audit, checks the exact-rational point-set arrangements, and executes the Case II and Case IV regression checks. It writes a local `results/reproduction-public.log` and `results/SOURCE_SHA256SUMS.txt`. Generated binaries and logs are not committed.

The preserved `code/reproduce.sh` is the manuscript-package runner. It additionally hashes `main.tex` and `references.bib`, which are not included in this code-only public repository.

## Reported results and scope

The enumerated ordered-signotope totals for 3–8 points are 2, 8, 62, 908, 24,698, and 1,232,944. The `(5,4,5)`-free counts through six points are 2, 7, 35, and 170; the `(6,4,6)`-free counts through eight points are 2, 7, 39, 326, 3,651, and 47,038. The exact arrangement checks give 748 regions and 13 safe cells for the displayed 9-point set, and 1,136 regions and zero safe cells after adjoining the displayed point.

The four-point signotope axiom is necessary for realizable point sets, but the enumerated class may also contain unrealizable sign patterns. Agreement between enumerators is a reproducibility check, not a formal correctness proof. Arrangement conclusions apply only to the displayed rational coordinates. No Lean-kernel proof or independently checked UNSAT certificate is supplied. The exact global value at `(6,4,6)` remains open; the established interval is `9 = sat_loc(6,4,6) ≤ sat_ETV(6,4,6) ≤ 10`.

## License

The computational source code in this repository is licensed under the MIT License; see `LICENSE`. The exact-coordinate data and reported results are not separately licensed by this notice.
