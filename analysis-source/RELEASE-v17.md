# NQO1 Molecular Rescue Atlas — physical evidence upgrade

Version 17 adds an evidence studio (`#evidence17`) and five separate evidence layers. These are archival reanalyses and explicitly labeled geometry models, **not new molecular dynamics or treatment validation**.

- **Native simulation recovery**: ten serialized OpenMM systems, original solvated topologies, validation records, separate redox identities, and original Drive links/checksums. 59 primary recovered files (628,453,116 bytes). The 17 complete replica ZIPs exceed the connected file service's 256 MiB limit; they were inventoried but not downloaded. Original source parameter archives are separately indexed in the manifest. Full raw data remain at their original authorized source; the web atlas stores compact derived data.
- **Multiscale mechanics**: 28,311 positive geometric-network eigenvalues from nine actual structural states, 1,800 selectable sampled eigenvectors with participation/localization and matched-backbone subspace comparisons. In the 3D workbench, movement translates backbone/side-chain centroids with their assigned heavy atoms. This is not a physical vibration simulation: side-chain torsions, force-field energy and solvent motion are not modeled by this centroid network.
- **Ligand mechanics**: 56 exact archived poses, 2,744 pose/placement combinations (432 geometry-admitted, 2,312 held), freely moving rigid-ligand mechanical constraints in same-frame matched controls at three spring strengths. This does not establish binding affinity, stabilization or biological rescue.
- **Dynamic allostery**: eight condition-seed combinations, 48 actual archived frames, 23,444 contact edge records and eight full directional correlation matrices, plus 640 separate archived summary rows. The shared workbench can show exact second-seed atomic coordinates and actual hydrated FAD shells. A contact/reproducible co-motion relation is not causal allostery; the six samples per seed are sparse.
- **Redox workbench**: 28 original ORCA logs with 82 population analyses and 52 IRC frames. Atom populations and actual computed paths are visualized, not electron trajectories or absent volumetric density grids. Exact same-geometry alternative TS electronic solutions illustrate method/state sensitivity.

## Reproducible verification

Run these from project root (Node.js; Python preparation/independent tests require NumPy/SciPy and relevant original archived inputs):

```sh
node v17-integration-test.mjs
node multiscale17-test.mjs
node ligand-mechanics17-test.mjs
node dynamic-allostery17-test.mjs
node redox17-test.mjs
node native-solvent17-test.mjs
node workbench-integration-test.mjs
node atomistic-network-test.mjs
```

Open the static application with an ordinary local HTTP server at the `dist/` directory (ES modules and binary assets require HTTP). The app maintains its local software coordinate fallback when WebGL is unavailable. This release's live graphical browser QA could not be completed because the managed preview browser was unavailable; numerical, source-integrity, module interface and navigation tests passed. The release does not change viewing permissions or initiate paid compute.
