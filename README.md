# NQO1 Molecular Rescue Atlas — public edition
A research visualization and reproducible analysis interface for the human NQO1 dimer, quinone/FAD geometry and exploratory suppressor-model dynamics.

**Open the working public explorer:** https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/ (GitHub Pages)
Or run it locally with Python 3: python3 -m http.server 8771 --directory docs

## What's available
- Six public experimental PDB deposits: 1DXO, 4CF6, 5EA2, 5FUQ, 8RFM, 8RFN. PDB coordinates were retrieved from RCSB; source IDs and file checksums are in docs/data/structures/index.json. The 1DXO A/C dimer exhibits FAD N5–DQN C2 distances 3.509 Å and 3.601 Å. These are crystal distances, not kinetics.
- Actual NGL molecular graphics (vendored MIT-licensed NGL; included third-party notices), selectable chains/residues, surface and sticks, FAD focus, local PDB importer, software Cα projection fallback.
- Matched-core audit (17 original exploratory simulations, 680 saved frames): per-replica derived, non-personal CTD displacement, RMSF, DCC, contact statistics, block bootstrap intervals, effective sample size and factorial interaction contrasts. Each row is a short modeled trajectory, not clinical data or experimental activity.
- Original front-end module source in legacy-source/ with private resource links removed. The complete original research archive remains private. These legacy modules are not the public app entry point because they depend on private or unpublished assets.
- Analysis source in reproducibility/. It works against an authorized local input atlas with the original expected directory structure. Set NQO1_ATLAS_ROOT and NQO1_TOPOLOGY_DIR when rerunning raw-trajectory analyses. The public release does not redistribute original molecular dynamics trajectories, proprietary system inputs, ligand campaigns, unverified force-field parameters, private Drive pointers, or personal genome or health data. Derived outputs are supplied for inspecting the analyses; independent reconstruction from raw inputs requires authorization to access them.

## Most important findings
- Oxidized P187S+H80R+E247Q has lower median CTD displacement than P187S in both archived velocity seeds, with 366 identical common alignment Cαs and 98 CTD Cαs.
- This effect mostly resides on protomer A after separate local fits, not uniform reduction of within-run fluctuations. Oxidized factorial descriptor J is +0.281 and -0.176 Å in the two seeds.
- The reduced double suppressor is absent from the archived production set. Do not treat missing simulation as zero effect. No binding, catalytic turnover, clinical efficacy, or free-energy conclusion follows from these short trajectories.
- Archived candidate CHARMM/CGenFF cofactor topology is provisional; the 200 ps exploratory production samples are not equilibrium evidence. Actual model validation and independently initialized structures are necessary.

## Tests
node reproducibility/matched-core-audit-test.mjs
Run docs/ locally and use the included browser test with a dedicated Chromium CDP session on port 9437. Browser-tested structure loading, exact public catalytic distances, P187S residue identification, 390px mobile layout, and the factorial table. A physical gaming-GPU benchmark was not performed.

## Binder campaign inspection station

[Open the detailed campaign station](https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/full/binder-campaign.html). Explore 277 candidate identities, 56 exact archived poses, 65 isolated conformers, nearest atom contacts, FAD clearance, parent/analogue records, and conditional elastic-network results. Separate native control playback exposes 24 recovered protein/FAD checkpoints and their actual nearby solvent shell; these are not ligand-bound simulations. The original public dataset is reused without additional docking, synthesis claims or experimental efficacy assertions.

## Full public research atlas

[Open the complete explorer](https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/full/), with all 17 recovered protein/FAD trajectory playbacks (680 production frames), time-resolved distances, quality and Ramachandran diagnostics, covariances, structural comparisons, pocket cartography, ligand fingerprints/pharmacophores, toxicology, redox and matched factorial analyses. The older lightweight landing page remains available.

`docs/full/` is the version-20 static explorer and associated derived scientific assets. `analysis-source/` contains the archived analysis scripts; some require separately obtained original simulation inputs, and original absolute input paths or storage links are sanitized. To serve locally: `python3 -m http.server 8000 --directory docs`, then visit `http://localhost:8000/full/`. The full explorer is much larger than the lightweight landing, and downloads assets on demand. No private drive access is required for playback.

Original source storage links are replaced by a scope/provenance note; raw solvated checkpoints and vendor-specific original project files are not included. Scientific model construct labels and extracted coordinates are retained. The short MD replicas, provisional parameters, fitted reference quinone placements, ligand screening and electronic descriptors are hypotheses, not validated therapeutic rescue or equilibrium free energies.

### Atomic contact cinema
[Open the atom-scale FAD and ligand workbench](https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/full/atomic-contact.html). It uses the 17 previously recovered production trajectories (40 saved heavy-atom frames per replica, 155–350 ps), with 53 named FAD heavy atoms and 58 CCD connections at each site. Residue-minimum contacts, fixed atom-pair traces and frame counts are computed directly from the coordinates. The 56 archived rescue candidate poses are a separate static mode; orbiting their camera does not simulate ligand motion. The viewer renders true NGL ribbons, local atomic lines/sticks, contact links, and supports silent WebM/PNG export. Two rendered examples are included. No new dynamics or binding-energy calculation was run.

Run `node analysis-source/atomic-contact-test.mjs` from the repository root to validate all 680 native frames, both flavin sites, atom-name correspondence, 56 static poses and nearest contact distances. FAD CCD source and checksum are saved in `docs/full/data/atomic-fad-connectivity.json`. Displayed connections use single cylinders, not redox-specific bond orders. See the page's evidence limits before interpreting any distance.

### FAD coupling observatory

[Explore the archived cofactor geometry and contact coupling](https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/full/cofactor-coupling.html). From the already public 680 registered native frames, this viewer computes both exact-named outer fused-ring plane angles, chain-specific ring and non-ring residue contact footprints, Jaccard turnover, CTD and cross-dimer segment distances, and user-selectable descriptive coupling (Pearson/Spearman, split halves, first differences, and lag sensitivity). All 17 replica rows remain separate; factorial contrasts use complete same-seed squares only. Contacts, correlations and plane angles are geometric model descriptors, not catalytic activity or allosteric causality. No new simulations or private inputs were used.

Rebuild from the public coordinate arrays with `python3 analysis-source/cofactor-coupling.py` (NumPy). Validate binary and source checksums, independent coordinate minima, chain sums, correlation identities and absent factorial corners with `node analysis-source/cofactor-coupling-test.mjs`.

### Residue contact intervention atlas

[Open the residue-resolved FAD contact intervention atlas](https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/full/contact-intervention.html).
The page evaluates 549 archived protein residue labels (including model-specific B:-2, B:-1, B:0) across 17 derived 40-frame distance arrays. It computes matched-seed, same-redox P187S and suppressor contrasts, same-construct redox contrasts, H80R × E247Q factorial residuals, and WT-like descriptor shifts. Inspect both dimer chains, either FAD site, ring/non-ring/whole cofactor, occupancy or median distance, and time/cutoff sensitivity. Clicking any residue reveals the original per-corner traces and a residue-locked atom-scale viewer link for each saved frame. Missing corners are held. The weaker-seed magnitude and sign gates are descriptive robustness checks, not significance tests. The B:Phe107 negative occupancy factorial survives both seeds and sensitivities, but the additive null exceeds 100% in both seeds; the page explicitly identifies the mathematically forced ceiling residual. No new simulations or private inputs are used.

Run `node analysis-source/contact-intervention-test.mjs` to validate actual arrays, exact occupancy counts, contrast identity, missing corners, and ranked sign concordance.

## Saved-frame window sensitivity

[Open archived geometry window atlas](https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/full/window-sensitivity.html). Uses 16 already-public geometry arrays from all 17 short native trajectories (40 saved frames each). Every contiguous window from 5 to 40 frames is displayed separately for each seed and redox state, with full-trajectory contrasts, fixed-length ranges, sign disagreement and selected raw descriptor series. State summaries are computed separately; no frame is treated as an independent replicate. Missing factorial corners remain missing. Run `node analysis-source/window-sensitivity-test.mjs`. This is descriptive window sensitivity, not uncertainty, equilibrium or activity.

## Experimental XFEL cofactor geometry
[Open the dual-view public cofactor geometry workbench](https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/full/xfel-cofactor-geometry.html). Five NQO1 serial crystallography structures (9EZQ, 9EZS, 9EZR, 9ID0, 9EZT) from [Doppler et al. 2026](https://doi.org/10.1038/s42004-026-01908-9) and the independent duroquinone reference 1DXO yield 25 coordinate views, 12 modeled ligand placements and all 48 ligand–FAD candidate distances. The NADH-labeled crystal experiment deposits NAD heavy-atom models; the two 0.3 s refinements are not independent dynamics. NAD C4N to N5 and nearest duroquinone ring carbon to N5 are different descriptors. Pair assignment is geometrical and independent of PDB author chain, not proof of a productive pose. The measured 9EZT NAD C–FAD D N5 separation is 4.1092 Å, rather than the 26.3128 Å same-chain separation. Occupancies and B factors are deposited values, not kinetic constants. No aminochrome-bound structure or reaction rates are inferred.

Rebuild with `python3 analysis-source/xfel-cofactor-geometry.py /path/to/public/pdbs` (see script for source files). The JSON contains source checksums and CCD connectivity provenance. Verify `node analysis-source/xfel-cofactor-geometry-test.mjs`.
