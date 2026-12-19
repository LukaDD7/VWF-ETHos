# WT A model 0 CHARMM-GUI output

- CHARMM-GUI job ID: `9756165465`
- Source input: `WT_A_model_0.pdb`
- Output program: GROMACS
- CHARMM-GUI force field: CHARMM36m
- Box: cubic, 150 Å per side
- Salt: 0.15 M KCl with charge neutralization
- Temperature in generated GROMACS MDP files: 310.15 K
- Original archive SHA-256: `a987d785bb9f4f8080dd2dc0d2f121bcfc825b99bc2e999b1f8dc0bdaad3df7c`

`charmm-gui.tgz` is the untouched original download. It contains the full CHARMM-GUI project and the `gromacs/` directory. Extract it on the compute server and use files from `charmm-gui-9756165465/gromacs/`. In particular, review that directory's `README`, topology, carbohydrate restraint, and MDP files before running. The CHARMM-GUI production MDP specifies 500,000 steps at 2 fs, which is 1 ns per production segment, and its README loops over ten segments. This is an initial CHARMM-GUI setup, not the study's finalized 200 ns production protocol. Follow the approved study run specs and perform the required topology and restraint checks before extending or running it.
