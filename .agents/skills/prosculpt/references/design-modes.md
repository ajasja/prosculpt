# Prosculpt Design Modes & YAML Templates

All templates below are cluster-agnostic. Replace `<OUTPUT_DIR>`, `<INPUT_PDB>`, `<PARTITION>`, and `<A3M_DIR>` with paths and partition names for your cluster.

> **Contig syntax quick reference:**
> - Letter + range (`B15-350`): take residues from input PDB.
> - Range without letter (`60-80`): generate that many new residues.
> - Exact generated length: pass as equal range (`40-40`, not `40`).
> - Chain break: `/0 ` (mind the trailing space!).
> - Wrap the whole contig string in quotes and brackets: `"[B15-350/0 60-80]"`.

---

## 1. Unconditional *De Novo* Generation

Generates backbones from scratch with no input PDB.

```yaml
task_name: unconditional_test

slurm:
  partition: <PARTITION>
  gres: gpu:1
  time: 01:00:00

num_tasks: 1
pdb_path: null
output_dir: <OUTPUT_DIR>
contig: "[150-150]"
num_designs_rfdiff: 2
num_seq_per_target_mpnn: 2
af2_mpnn_cycles: 1
num_models: 1
chain_break_cutoff_A: 2

sampling_temp: 0.1
backbone_noise: 0.0
use_a3m: False
prediction_model: AF3   # AF3 | Boltz2 | Colabfold

defaults:
  - installation
  - _self_

pass_to_rfdiff:
  - inference
  - potentials

inference:
  generatedWithProsculpt: true
potentials:
  generatedWithProsculpt: true
```

---

## 2. Protein Binder Design

**Critical rules:**
- Target PDB **must** start with Chain `B` (and `C`, `D`, … for multi-chain targets).
- Target must have no chain breaks (`C–N > chain_break_cutoff_A`).
- **`chains_to_design` must NOT be present** in the YAML.
- `ppi.hotspot_res` must reference the **input PDB chain ID(s)** (`B`, `C`, …) without quotes.
- Set `model_monomer: True` to also fold the binder alone and compute monomer self-consistency RMSD.
- For natural target proteins, `use_a3m: True` with a precomputed `.a3m` MSA in `a3m_dir` improves complex prediction accuracy; set `use_a3m: False` for quick tests.

```yaml
task_name: binder_design

slurm:
  partition: <PARTITION>
  gres: gpu:1
  time: 02:00:00

num_tasks: 1
pdb_path: <INPUT_PDB>           # Target as Chain B (and C, D... if multi-chain)
output_dir: <OUTPUT_DIR>
contig: "[B1-150/0 60-80]"      # Multi-chain target: "[B1-200/0 C1-150/0 60-100]"
num_designs_rfdiff: 2
num_seq_per_target_mpnn: 2
# chains_to_design MUST be omitted for binder design!
af2_mpnn_cycles: 1
num_models: 2
# model_order: 3,2              # Optional (Colabfold only)
chain_break_cutoff_A: 2

sampling_temp: 0.1
backbone_noise: 0.0
use_soluble_model: True
use_a3m: False                  # Set True + a3m_dir for natural targets in production
# a3m_dir: <A3M_DIR>
model_monomer: True
prediction_model: AF3           # AF3 | Boltz2 | Colabfold

defaults:
  - installation
  - _self_

pass_to_rfdiff:
  - inference
  - potentials
  - ppi
  - denoiser

inference:
  generatedWithProsculpt: true
potentials:
  generatedWithProsculpt: true
ppi:
  hotspot_res: [B59,B83,B91]    # Omit ppi block (and from pass_to_rfdiff) for unconstrained binding
denoiser:
  noise_scale_ca: 0
  noise_scale_frame: 0
```

---

## 3. Motif Scaffolding

Scaffolds one or more fixed functional motifs from an input PDB into newly generated flanks/linkers.

```yaml
task_name: motif_scaffolding

slurm:
  partition: <PARTITION>
  gres: gpu:1
  time: 02:00:00

num_tasks: 1
pdb_path: <INPUT_PDB>
output_dir: <OUTPUT_DIR>
contig: "[10-40/A163-181/10-40]"   # Multi-motif: "[10-20/A10-30/15-25/A50-70/10-20]"
num_designs_rfdiff: 4
num_seq_per_target_mpnn: 2
af2_mpnn_cycles: 1
num_models: 1
chain_break_cutoff_A: 2

sampling_temp: 0.1
backbone_noise: 0.0
use_a3m: False
prediction_model: AF3

defaults:
  - installation
  - _self_

pass_to_rfdiff:
  - inference
  - potentials

inference:
  generatedWithProsculpt: true
potentials:
  generatedWithProsculpt: true
```

---

## 4. Sequence Inpainting

Keeps the backbone of specified motif residues fixed while allowing their sequence identity to be redesigned (`contigmap.inpaint_seq`).

```yaml
task_name: inpaint_seq

slurm:
  partition: <PARTITION>
  gres: gpu:1
  time: 01:00:00

num_tasks: 1
pdb_path: <INPUT_PDB>
output_dir: <OUTPUT_DIR>
contig: "[5-5/A163-181/5-5]"
num_designs_rfdiff: 2
num_seq_per_target_mpnn: 5
af2_mpnn_cycles: 1
num_models: 1
chain_break_cutoff_A: 2

sampling_temp: 0.2
backbone_noise: 0.0
use_a3m: False
prediction_model: AF3

defaults:
  - installation
  - _self_

pass_to_rfdiff:
  - inference
  - potentials
  - contigmap

inference:
  generatedWithProsculpt: true
potentials:
  generatedWithProsculpt: true
contigmap:
  inpaint_seq: [A170-171/A179]   # No quotes; slash-separated ranges
```

---

## 5. Symmetry / Oligomer Design

Supported `inference.symmetry` values:
- Cyclic: `c2`, `c3`, `c4`, `c5`, …
- Dihedral: `d2`, `d3`, `d4`, `d5`, …
- Polyhedral: `tetrahedral`, `octahedral`, `icosahedral`

**Critical rules:**
- Put `symmetry:` **inside `inference:`** (not at the top level).
- Use **fixed lengths** (no variable ranges like `10-20`) in symmetric contigs:
  - De novo symmetric oligomer: `contig: ['40-40']` (total length per subunit, or total length depending on RFdiffusion symmetry convention — for `c2` with `['40-40']`, RFdiffusion builds a C2 oligomer with 20-aa subunits or 40-aa total; check your RFdiffusion version).
  - Symmetric motif scaffolding (e.g., C3): `contig: '[10/A29-41/10/0 10/B29-41/10/0 10/C29-41/10]'` with `inference.symmetry: c3`.
- Optionally enable oligomeric contact guiding potentials under `potentials:`.

```yaml
task_name: c2_symmetry

slurm:
  partition: <PARTITION>
  gres: gpu:1
  time: 02:00:00

num_tasks: 1
pdb_path: null                  # Or input PDB for symmetric motif scaffolding
output_dir: <OUTPUT_DIR>
contig: ['40-40']
num_designs_rfdiff: 2
num_seq_per_target_mpnn: 2
af2_mpnn_cycles: 1
num_models: 1
chain_break_cutoff_A: 2
skipRfDiff: False

sampling_temp: 0.1
backbone_noise: 0.0
use_a3m: False
prediction_model: AF3

defaults:
  - installation
  - _self_

pass_to_rfdiff:
  - inference
  - potentials

inference:
  symmetry: c2
  generatedWithProsculpt: true
potentials:
  generatedWithProsculpt: true
  # Optional oligomeric contact guiding potentials:
  # guiding_potentials: ["type:olig_contacts,weight_intra:1,weight_inter:0.1"]
  # olig_intra_all: True
  # olig_inter_all: True
  # guide_scale: 2.0
  # guide_decay: quadratic
```

---

## 6. Partial Diffusion

Diversifies an existing backbone (e.g., optimizing a binder in complex with its target) by adding partial noise (`diffuser.partial_T`) and denoising.

**Critical rules:**
- Input PDB **must** have **Chain A first** (the chain being diffused), followed by **Chain B** (fixed target/partner), with **sequential atom IDs** (`prepare_pdb.py clean` ensures this).
- Set `partial_diffusion: True` and `diffuser.partial_T: <steps>` (typically `5–20` out of 50; smaller = closer to starting backbone).
- The diffused chain's contig length (`64-64`) must **exactly match** the length of Chain A in the input PDB.
- `contigmap.provide_seq` is **0-indexed** (subtract 1 from PDB residue numbers) and specifies residues whose sequence is kept fixed during partial diffusion.
- Include `contigmap`, `denoiser`, and `diffuser` in `pass_to_rfdiff`.

```yaml
task_name: partial_diffusion

slurm:
  partition: <PARTITION>
  gres: gpu:1
  time: 02:00:00

num_tasks: 1
pdb_path: <INPUT_PDB>           # Chain A (64 aa, diffused) followed by Chain B (1-150, fixed)
output_dir: <OUTPUT_DIR>
contig: "[64-64/0 B1-150]"
num_designs_rfdiff: 4
num_seq_per_target_mpnn: 2
af2_mpnn_cycles: 1
num_models: 1
chain_break_cutoff_A: 2
omit_AAs: C
partial_diffusion: True
skipRfDiff: False

sampling_temp: 0.2
backbone_noise: 0.0
use_a3m: False                  # Or True + a3m_dir
model_monomer: False
prediction_model: AF3

defaults:
  - installation
  - _self_

pass_to_rfdiff:
  - inference
  - potentials
  - contigmap
  - denoiser
  - diffuser

contigmap:
  provide_seq: [0-5, 10-10, 60-63]   # 0-indexed! (subtract 1 from residue ID)
inference:
  generatedWithProsculpt: true
potentials:
  generatedWithProsculpt: true
denoiser:
  noise_scale_ca: 0
  noise_scale_frame: 0
diffuser:
  partial_T: 5
```

---

## 7. Sequence Redesign (Skip RFdiffusion)

Skips RFdiffusion completely and runs ProteinMPNN + structure prediction directly on an existing backbone, redesigning only selected residues or whole chains.

- `designable_residues`: list of `ChainResnum` tokens (e.g. `[A49, A50, A53]`), ranges, or a bare chain letter (e.g. `[A]`) to redesign an entire chain.
- `non_designed_chains_to_include`: partner chains kept fixed during ProteinMPNN and structure prediction.

```yaml
task_name: sequence_redesign

slurm:
  partition: <PARTITION>
  gres: gpu:1
  time: 02:00:00

num_tasks: 1
pdb_path: <INPUT_PDB>
output_dir: <OUTPUT_DIR>
contig: "[100-100]"             # Placeholder required by config parser
num_designs_rfdiff: 1
num_seq_per_target_mpnn: 20
af2_mpnn_cycles: 1
num_models: 1
chain_break_cutoff_A: 2

skipRfDiff: True
designable_residues: [A49, A50, A53, A56, A57]
non_designed_chains_to_include: [B]
# omit_AAs: C

sampling_temp: 0.1
backbone_noise: 0.0
use_a3m: False                  # Or True + a3m_dir
model_monomer: False
prediction_model: AF3

defaults:
  - installation
  - _self_

pass_to_rfdiff:
  - inference
  - potentials
  - denoiser

inference:
  generatedWithProsculpt: true
potentials:
  generatedWithProsculpt: true
denoiser:
  noise_scale_ca: 0
  noise_scale_frame: 0
```

---

## 8. Backbone Filtering & Post-Filtering Scoring

Can be added to **any** design mode above.

### A. RFdiffusion Backbone Filters (pre-MPNN)
Filters generated backbones before ProteinMPNN runs. Each plugin defines `filter_backbone(pdb, kwargs) -> bool`.

```yaml
rfdiff_backbone_filters:
  - filter_name: SS_filter
    filter_script: plugins/SS_filter.py
    delete_failed: false        # false moves failed backbones to failed_filters/
```

### B. Post-Prediction Metric Filtering & Dependent CPU Scoring Job
Filters `output.csv` into `filtered_output.csv` / `filtered_pdbs/`, optionally ranks/caps survivors, and optionally submits a **second CPU-only dependent Slurm array job** (`--dependency=aftercorr:<main_job_id>`) for heavy PyRosetta interface scoring.

```yaml
# Optional custom pre-filtering scoring script (default: scripts/scoring_script.py)
scoring_script: scripts/scoring_script.py
# scoring_script_arguments:
#   --flag: value

filtering:
  filtering_parameters:
    RMSD_sculpted:
      max: 2.0
    plddt:
      min: 80
  ranking_parameters:           # Optional; if present, all 3 keys are mandatory
    metric: plddt
    higher_better: true
    max_results: 50
  post_filtering_scoring_script: scripts/post_filtering_scoring_script.py
  post_filtering_scoring_script_arguments:
    --chain_pairs: "A_B"        # Or "all", "A_B,A_C", "AB_CD"
  filtering_slurm:              # Overrides installation.yaml's filtering_slurm:
    cpus-per-task: 8
    # partition: <CPU_PARTITION>
```

---

## 9. Passing Extra Arguments to ProteinMPNN or AlphaFold

```yaml
pass_to_mpnn:
  --omit_AAs: "C"
  --backbone_noise: 0.1

pass_to_af:
  --templates: ""               # Empty string for boolean switches
  --custom-template-path: /path/to/templates/
```
