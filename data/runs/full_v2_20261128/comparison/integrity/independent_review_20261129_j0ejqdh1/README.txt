Independent completed-run integrity review, 2026-11-29

Run: full_v2_20261128
Runtime: Julia 1.11.7; Attractors.jl 2.0.5; DynamicalSystems.jl 3.7.0.
Frozen run manifest SHA256:
8edac854c28243ac1b25f9ffe249a7972951302a07250439e11e4dbde357b1f7

The preserved Julia script and its original log document successful checks of:
- All 169 recorded hashes: 18 frozen source files, 146 CSV exports,
  3 diagnostic CSVs, and 2 JLD2 caches.
- Recorded versions, frozen configuration, and cache search settings.
- Exact equality of all raw continuation references with the historical cache.
- All accepted equilibrium, stability, branch, and trajectory guards:
  95 of 97 references accepted, including all 48 on-state references.
  Off-state references at 784 and 798 ppm retained unchanged.
- Exact agreement of all 289 baseline and 144 finite-horizon CSV rows with
  their cached calculations, plus 48-level cutoff/count consistency.

A separate read-only CSV coverage check in the same review also passed:
146 expected files; 48 complete 60x60 basin grids; 192 trajectories with
3001 samples each; finite coordinates/transport; prescribed initial
perturbations (-0.16,+0.16), (+0.16,+0.16), (-0.16,-0.16),
(+0.16,-0.18) in model coordinates relative to the corresponding on-reference.
Raw/refined diagnostic point counts: 101/97; refinement audit records: 97.

No scientific, canonical, or paper files were edited. These files preserve
an already completed audit; copying them did not rerun any scientific checks.
The separate comparison report determines numerical differences from the
historical results; this integrity review does not assert numerical equivalence.

To rerun the preserved Julia audit, from the AMOCBox repository:
julia --project=data/runs/full_v2_20261128/source --startup-file=no <path-to-this-folder>/amocbox_completed_integrity.jl
The script retains the original absolute workspace path.
