# Integrative Structural Modeling of the Ubi Complex and UbiT

Data and production scripts for cryo-EM refinement, ensemble simulation (EMMIVox), and integrative modeling (IMP) of the Ubi core complex and UbiT.

## Directory Structure

### Ubi\_complex\_modeling/
Cryo-EM ensemble refinement of the Ubi core complex (Chains E–K) using Bayesian inference with EMMIVox.

- **`1-Data/`**: Structural inputs, topology files, ion placements, and index groups.
  - `cryo.pdb`: Initial cryo-EM model.
  - `res_completed.pdb`, `step3_input_xtc.pdb`, `ions.pdb`: Setup coordinates.
  - `index.ndx`: Simulation atom selection groups.

- **`2-Production/`**: PLUMED input files for cryo-EM density-guided MD.
  - `emd_plumed_aligned.dat`: Target cryo-EM density representation.
  - `1-refinement/plumed_EMMI.dat`: Single-structure EMMIVox refinement configuration.
  - `2-ensemble/plumed_EMMI.dat`: Multi-replica EMMIVox ensemble refinement configuration.



### UbiT\_modeling/
Integrative modeling of dynamic UbiT on the Ubi core complex with cross-linking, and spherical vesicle restraints using the Integrative Modeling Platform (IMP).

- **`ubit.modeling.py`**: Main IMP modeling and sampling script (Replica Exchange Monte Carlo).
- **`data/`**:
  - `UbiT.pdb`: Initial UbiT model.
  - `complex_noT_zaligned.pdb`: Z-axis-aligned core complex structure.
  - `topology.txt`: Topology file containing multi-scale bead/rigid body definitions.
  - `ubi-C8-10units.fasta`: Sequence of complete Ubi complex including UbiT.
  - `ubxlinks.csv`: List of distance restraints selected from experimental cross-linking mass spectrometry (XL-MS) data involving UbiT.
