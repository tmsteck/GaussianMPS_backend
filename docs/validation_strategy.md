# Validation Strategy

The backend should establish trust through calibration, not through a gap scan
alone.

## Why Gap Alone Is Insufficient

A nonzero finite-size gap only supports the adiabatic theorem for the exact
continuous evolution in a specified sector. It does not by itself certify:

- finite ramp-time error,
- Trotter or time-discretization error,
- truncation error in future MPS backends,
- wrong-sector drift,
- local observable mismatch.

For this reason, every large-scale claim should first be anchored to smaller
cases where ED or DMRG references are available.

## Required Diagnostics

For each validation case, record:

- final fidelity where ED is possible,
- DMRG overlap/energy when ED is no longer possible,
- minimum gap along the ramp,
- final energy error and variance,
- charge-sector diagnostics,
- orbital occupancies,
- spin/orbital moment proxies,
- SOC expectation,
- double occupancy.

## Gapped Tests

Use gapped tests to show successful preparation:

- atomic-limit `t2g + SOC` Mott-insulating parameter sets,
- small bath-coupled insulating clusters once bath support is added,
- simple avoided-crossing or band-insulator sanity cases.

## Gapless Tests

Use gapless tests to show that the backend refuses to overclaim:

- open-shell or degenerate atomic sectors,
- metallic bath discretizations with shrinking finite-size gaps,
- parameter paths that cross spin/orbital multiplet transitions.
