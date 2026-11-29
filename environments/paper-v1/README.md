# Original paper environment

These `Project.toml` and `Manifest.toml` files preserve the environment of the
existing paper results: Julia 1.11.7, Attractors 1.36.0, and DynamicalSystems 3.6.7.
The default AMOCBox environment now uses Attractors 2.0.5 and DynamicalSystems 3.7.0.
Existing scientific values in `data/paper/` retain their v1 provenance.

Use the original experiment source at commit
`48d61610f72206f873ce58f1d2a994715ec4ddfe` with this environment. The current source
uses the v2 API; activating this environment while running current scripts is not
historical reproduction. DrWatson's project activation also makes it important
to place the preserved environment at the root of the original source checkout.

From the current `AMOCBox` repository, prepare an isolated checkout:

```bash
legacy_dir="../AMOCBox-paper-v1"
git worktree add --detach "$legacy_dir" 48d61610f72206f873ce58f1d2a994715ec4ddfe
cp environments/paper-v1/Project.toml environments/paper-v1/Manifest.toml "$legacy_dir/"
cd "$legacy_dir"
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

Use Julia 1.11.7 for the final command. This prepares the environment without
running experiments. Do not call `Pkg.update()` when reproducing the paper.
The original README describes the experiment commands; caches that are not
tracked by Git are not copied into the new checkout automatically.

The historical source has the former `attractor = on` label on its 910 ppm
AMOC-strength export. That value belongs to the off-state; the current repository
corrects the label to `off` without changing the numerical value.

The unresolved multipoint reference issue at 905.8 and 906.64 ppm is also part
of the historical results. Preserving this environment does not validate those
reference sets; see the current `PAPERINFO.md` for the qualification.
