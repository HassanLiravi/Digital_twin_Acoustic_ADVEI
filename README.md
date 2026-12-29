# 3D acoustic singular boundary method for barriers

MATLAB code for the sound field around a 3D barrier standing on the ground, using the singular boundary method (SBM).

It solves the exterior Helmholtz problem for a rigid barrier (Neumann condition) and a sound-absorbing barrier (Robin condition). The ground is included with image sources. The systems are solved with matrix-free GMRES, so the full matrices are never stored.

## Requirements

MATLAB R2016b or later. No toolboxes are needed.

## Usage

Run the example from the repository folder:

```matlab
runBarrierExample
```

It plots the geometry and the sound pressure level along a line of receivers. All parameters (barrier size, mesh spacing, frequency, absorption, source and receivers) are at the top of the script.

## Files

| File | Purpose |
| --- | --- |
| `runBarrierExample.m` | Example: parameters, solution and plots |
| `solveSbmHalfSpace.m` | SBM solver for the half-space problem |
| `createBarrierMesh.m` | Point mesh on the barrier surface |
| `pointSourceHalfSpace.m` | Incident field of a point source above the ground |

## Conventions

- Time dependence is `exp(-i*omega*t)`.
- The ground is the plane `z = 0`.
- Surface normals point into the barrier.
- Total pressure = incident pressure − SBM pressure.

## Citation

If you use this code, please cite:

Digital twin framework for acoustic wave propagation problems
