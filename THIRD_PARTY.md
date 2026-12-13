# Third-Party Components

Original authors retain their copyrights and licenses. This repository does not relicense third-party code or model weights.

| Component | Source | License / retained files |
|---|---|---|
| PSICHIC | [huankoh/PSICHIC](https://github.com/huankoh/PSICHIC), local `PSICHIC-main` | Apache-2.0; `vendor/PSICHIC/LICENSE` |
| AutoDock Vina | [ccsb-scripps/AutoDock-Vina](https://github.com/ccsb-scripps/AutoDock-Vina), local snapshot | Apache-2.0; `vendor/AutoDock-Vina/LICENSE` |
| PBCNet2.0 | Local `PBCNet2.0-master`, Jie Yu and Xia Sheng | Upstream README states MIT; no separate license file was supplied. Original statement retained in `vendor/PBCNet2.0/UPSTREAM_README.md` |
| PLIP 3.0.1 | [pharmai/plip](https://github.com/pharmai/plip), local `plip-master` | GPL-2.0-only; `vendor/PLIP/LICENSE.txt` |

PSICHIC reference: Koh et al., *Nature Machine Intelligence* (2024), DOI: 10.1038/s42256-024-00847-1, as cited by the upstream project.

The submission retains inference components only. `scripts/plip_helpers.py` uses PDBQT conversion and interaction-extraction helpers from the existing local batch implementation. The supplied target assets are PDB 8V1Q and 8V1R with prepared docking receptors, protein-only PBCNet pockets, and reference ligands. Previous screening result tables are not included.

The bundled Vina executable is v1.2.5. Its accompanying source snapshot uses a different default build label.
