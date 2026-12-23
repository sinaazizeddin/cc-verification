# Exact verification of the local inequalities for cluster LP rounding

This repository verifies the ordinary- and degenerate-triangle inequalities
in the appendix **Parameters and verification of the local inequalities**.
The residual is

`P(T) = Delta(T) - cost(T) - h_move(T) - h_var(T)`.

The main script proves nonnegativity on the full feasible local domain
using exact rational polynomial bounds. It does not sample a numerical grid.
The mathematical reductions and interpretation of the charges are in the paper.

## Run the verification

Use Python 3.9 or later. This package was rerun with Python 3.12.16 and
SymPy 1.14.0. From the repository's root directory, run:

```sh
python3 checks/verify_local.py
```

This command uses only the Python standard library. A successful run exits
with status zero and ends with:

```text
PASS. 5 pair intervals and 847 ordinary leaves. Exact rational arithmetic.
```

The full expected output is in `results/verification.txt`.
The output label `Parameter set: simplified` denotes **the parameters used
in the current appendix**. Do not pass `--original` to verify that appendix.
The flag is retained solely for an older parameter set and is not needed
for the current result.

A leaf is one accepted tetrahedron together with one endpoint of the feasible
triple-mass interval. It certifies the entire region, not just its vertices.
There are 297 initial tetrahedra, 594 initial endpoint tests, and 847 accepted
leaves after subdivision. The five pair intervals cover both signs on [0,1].

## Optional symbolic audit

The positivity proof above needs no external packages. A separate symbolic
cross-check uses SymPy 1.14.0. To install it in a virtual environment and run it:

```sh
python3 -m venv .venv
```

Activate the environment on macOS/Linux:

```sh
source .venv/bin/activate
```

Or activate it in Windows PowerShell:

```powershell
.venv\Scripts\Activate.ps1
```

Then run:

```sh
python3 -m pip install -r requirements-audit.txt
python3 checks/audit_formulas.py
```

The expected output is in `results/identities.txt`. The audit checks both the
current (`Simplified`) and historical (`Submitted`) parameter sets, so both
labels occur in that output. For the current set it checks 178 branch/endpoint
cases and 398 ordinary-polynomial identities, as well as the edge identities
and boundary expansions.

The audit rebuilds the expressions from the four sampled membership states,
but shares the domain/branch routines with the primary verifier. It is an
algebraic cross-check, not an independent proof of domain coverage.

## Files

| File | Purpose |
| --- | --- |
| `checks/verify_local.py` | Budgets, charging parameters, marginal/joint probabilities, residuals, and positivity checks. |
| `checks/simplex.py` | Exact rational geometry, domain subdivision, and homogeneous polynomial arithmetic. |
| `checks/audit_formulas.py` | Optional symbolic cross-check of the formulas and boundary expansions. |
| `results/verification.txt` | Expected full output for the current appendix's positivity verification. |
| `results/identities.txt` | Expected output of the symbolic audit. |
| `requirements-audit.txt` | Pinned dependency for the optional audit only. |
| `VERIFICATION.md` | Mathematical description of the computation and its scope. |

## Connection to the appendix

The constants are `K = 5/7`, `GAMMA = 32/21`, and
`C = (8/47)*(1 + (4/3)*K*K) = 1976/6909`.
On positive edges the move weight is `(7/22)*(1-2*x)_+^4` and
`beta = 3*x*(1-2*x)_+`. On negative edges it is `C*x*x`.

The functions `edge`, `pair`, and `polynomials` in `verify_local.py`
implement the edge data, the residual `P(e)/2`, and a positive-denominator
multiple of the ordinary-triangle residual, respectively. All eight sign
orders are checked with signs attached to their sorted distances.

The supplied scripts are unchanged from the verification archive. This
repository omits the archive's old manuscript snippets and preview files.

## Scope

These programs certify the local inequalities only. They do not check the
partial set-based rounding bound, the node-move arguments, termination of
the rounding algorithm, or the subsequent SDP rounding. Those are separate
parts of the mathematical proof. The boundary argument for zero distances
and branch agreement is described in the appendix and in `VERIFICATION.md`.

The text files in `results/` are reference outputs, not inputs to the proof.
The programs recompute their checks from the formulas and the domain.
