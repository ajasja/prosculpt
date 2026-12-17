---
name: prosculpt
description: >-
  Create, configure, validate, and run Prosculpt protein design jobs
  (RFdiffusion -> ProteinMPNN -> Colabfold / Boltz2 / AF3 -> scoring ->
  filtering) on any Slurm HPC cluster. Use when the user asks to design
  proteins, binders, motif scaffolds, symmetric oligomers, sequence-inpainted
  structures, partial-diffusion variants, or sequence redesigns with Prosculpt,
  or needs to prepare input PDBs, write Prosculpt YAML configs, pick free
  Slurm GPUs, submit array jobs via slurm_runner.py, or merge outputs.
---

# Prosculpt Protein Design on Slurm

## Overview

Prosculpt automates the end-to-end protein design pipeline:
**RFdiffusion** (backbone generation) → **ProteinMPNN** (sequence design) → **Structure Prediction** (`Colabfold`, `Boltz2`, or `AF3`) → **Scoring & Filtering** (PyRosetta / custom plugins). Jobs are configured via Hydra YAML files and submitted as Slurm array jobs with `slurm_runner.py`.

## Dependencies

- **pdb-database** (optional): Use when fetching experimental structures by PDB ID before preparation.
- **biomolecular-structure-viewer** (optional): Use when visually inspecting input targets or designed models.

## Quick Start

1. **Inspect cluster GPUs & Prosculpt install** (on the cluster or over SSH):
   ```bash
   # Find all GPU nodes, free/busy GPUs, and free CPUs on ANY Slurm cluster
   sinfo -N -h -O Partition:14,NodeList:16,StateCompact:8,Gres:22,GresUsed:26,CPUsState:14 \
     | awk '$4 ~ /gpu/ {split($4,a,":"); n=split($4,a,":"); tot=a[n]+0; m=split($5,b,":"); split(b[m],c,"("); used=c[1]+0; free=($3~/down|drain/?0:tot-used); printf "%-14s %-16s %-7s FREE:%2d BUSY:%2d TOT:%2d CPUS(A/I/O/T):%s\n",$1,$2,$3,free,used,tot,$6}'
   ```
   Also inspect `<PROSCULPT_DIR>/config/installation.yaml` to confirm `prosculpt_python_path`, available prediction backends, and default `slurm:` settings.
2. **Prepare the input PDB** (if not unconditional design): run [scripts/prepare_pdb.py](./scripts/prepare_pdb.py) to rename chains, convert modified residues (`TPO→THR`, `SEP→SER`, `MSE→MET`), verify there are no chain breaks (`C–N > 2.0 Å`), and optionally identify interface hotspots. See [references/pdb-preparation.md](./references/pdb-preparation.md).
3. **Write a job YAML** for the desired design mode using the templates in [references/design-modes.md](./references/design-modes.md).
4. **Submit** via `slurm_runner.py` (offer to run a small test batch first: `num_tasks: 1`, `num_designs_rfdiff: 1`, `num_seq_per_target_mpnn: 2`, before scaling up):
   ```bash
   <prosculpt_python_path> <PROSCULPT_DIR>/slurm_runner.py /path/to/job.yaml
   ```
5. **Monitor & merge outputs**:
   ```bash
   squeue -j <JOB_ID>
   tail -f <output_dir>/logs/slurm-<JOB_ID>_*.out
   # After multi-task runs finish:
   <prosculpt_python_path> <PROSCULPT_DIR>/merge_csv.py --output_dir <output_dir>
   ```

## Choosing a Design Mode

Select the mode that matches the user's goal and read its full YAML template and rules in [references/design-modes.md](./references/design-modes.md):

| Design Mode | Key YAML Settings | Input PDB Requirements |
|---|---|---|
| **Unconditional** | `pdb_path: null`, `contig: "[150-150]"` | None |
| **Binder design** | `contig: "[B1-150/0 60-80]"`, `ppi.hotspot_res`, omit `chains_to_design` | Target must start at **Chain B** (then C, D…), no chain breaks |
| **Motif scaffolding** | `contig: "[10-40/A163-181/10-40]"` | Motif chain(s) intact |
| **Sequence inpainting** | `contigmap.inpaint_seq: [A170-171/A179]` + `contigmap` in `pass_to_rfdiff` | Input scaffold with motif |
| **Symmetry / oligomers** | `inference.symmetry: c2` (or `cN`, `dN`, `tetrahedral`, `octahedral`, `icosahedral`), fixed-length contigs | None (de novo) or symmetric motif |
| **Partial diffusion** | `partial_diffusion: True`, `diffuser.partial_T: 5`, `contigmap.provide_seq` (0-indexed!) | Chain **A** (diffused) before Chain **B** (fixed), sequential atom IDs |
| **Redesign (skip RFdiff)** | `skipRfDiff: True`, `designable_residues: [A49, ...]`, `non_designed_chains_to_include: [B]` | Complete backbone PDB |
| **Filtering & scoring** | `rfdiff_backbone_filters`, `filtering:` (`filtering_parameters`, `ranking_parameters`, `post_filtering_scoring_script`) | Any mode above |

## Workflow

### 1. Clarify Ambiguities Before Running
Before submitting a cluster job, confirm with the user if unspecified:
- **Cluster & Prosculpt path**: SSH host / cluster environment and path to the Prosculpt installation.
- **Design mode & biological target**: Target chain(s), binder length or scaffold contig, hotspot residues (or unconstrained), symmetry order, or `partial_T`.
- **Prediction backend**: `AF3`, `Boltz2`, or `Colabfold`, and whether custom `.a3m` MSAs exist (`use_a3m: True/False`).
- **Scale**: Offer to run a small test batch first (`num_tasks: 1`, `num_designs_rfdiff: 1`, `num_seq_per_target_mpnn: 2`) to verify the setup before submitting a larger production run.

### 2. Inspect Cluster Resources & Installation
Read [references/slurm-and-backends.md](./references/slurm-and-backends.md) for full Slurm & backend guidance:
- Run the generic GPU discovery command above to choose a partition that has **both free GPUs and free CPUs** (a node with free GPUs but 0 free CPUs will still queue).
- Check GPU architecture compatibility (`AF3` and `Boltz2` typically require newer/higher-VRAM GPUs such as A40/L40S/A100/H100; older 11 GB GPUs like GTX 1080 Ti are best reserved for small `Colabfold` tests).
- Always set a realistic `slurm.time` (e.g., `01:00:00` for small tests) so Slurm backfill can start the job ahead of long multi-GPU jobs.

### 3. Prepare the Input PDB
Use [scripts/prepare_pdb.py](./scripts/prepare_pdb.py) for repeatable, stdlib-only PDB preparation:
```bash
# Inspect chains, numbering gaps, peptide C-N breaks, and HETATMs
python3 scripts/prepare_pdb.py inspect input.pdb

# Clean Chain E -> Chain B, convert TPO/SEP/MSE to THR/SER/MET, drop ligands/waters
python3 scripts/prepare_pdb.py clean input.pdb --chains E:B --output target_B.pdb

# Find target residues contacting a native partner chain (for hotspot selection)
python3 scripts/prepare_pdb.py hotspots input.pdb --target-chain E --partner-chain I --rename-target B --cutoff 4.5
```
See [references/pdb-preparation.md](./references/pdb-preparation.md) for all structural edge cases.

### 4. Write & Validate the YAML Config
- Always include:
  ```yaml
  defaults:
    - installation
    - _self_
  ```
- Keep `generatedWithProsculpt: true` inside `inference:` and `potentials:` so Hydra does not overwrite RFdiffusion's default sub-configs with `null`.
- Put every RFdiffusion group you configure (`inference`, `potentials`, `ppi`, `contigmap`, `denoiser`, `diffuser`) in `pass_to_rfdiff`.
- Do **not** put `--array` in `slurm:`; use `num_tasks: N` instead.
- Offer to test the config on a small batch first (`num_tasks: 1`, `num_designs_rfdiff: 1`, `num_seq_per_target_mpnn: 2`) before launching a large production array.

### 5. Submit, Monitor, and Collect Results
- Submit with `<prosculpt_python_path> <PROSCULPT_DIR>/slurm_runner.py <job.yaml>`.
- Verify the job enters `R` (or check `squeue --start -j <JOB_ID>` and `scontrol show job <JOB_ID>` if `PD`).
- Logs are automatically placed in `<output_dir>/logs/` (and `<output_dir>/scoring_logs/` if `post_filtering_scoring_script` is enabled).
- Each array task writes `<output_dir>/01/`, `02/`, … with `output.csv`, `output_pdbs/`, `filtered_output.csv`, and `filtered_pdbs/`. Merge multi-task CSVs with `merge_csv.py --output_dir <output_dir>`.

## Utility Scripts

- [scripts/prepare_pdb.py](./scripts/prepare_pdb.py): Stdlib-only CLI with subcommands `inspect`, `clean`, and `hotspots` to prepare PDB files for Prosculpt binder, motif-scaffolding, partial-diffusion, and redesign jobs.

## Common Mistakes

1. **Setting `chains_to_design` in binder design**: Must be completely omitted for binder design, otherwise the target chain is fixed incorrectly and its sequence gets mutated.
2. **Wrong chain ID or breaks in binder targets**: Target must start at Chain `B` (then `C`, `D`…) with no missing residues or `HETATM` modified amino acids (`TPO`, `SEP`, `MSE`) causing C–N distances > `chain_break_cutoff_A` (default 2 Å).
3. **1-based vs. 0-based indexing in `contigmap.provide_seq`**: For partial diffusion, `provide_seq` is **0-indexed** (subtract 1 from the residue number), whereas `contig` and `ppi.hotspot_res` use PDB chain + residue numbers.
4. **Missing `generatedWithProsculpt: true` or missing `pass_to_rfdiff` entry**: Omitting the dummy key causes Hydra to nullify RFdiffusion defaults; forgetting to add `ppi`, `contigmap`, `denoiser`, or `diffuser` to `pass_to_rfdiff` silently ignores those parameters.
5. **Omitting `slurm.time` on shared clusters**: Defaults to the partition maximum (often 7+ days), blocking Slurm backfill even when GPUs are free.
6. **File transfer over SSH when `.bashrc` prints text**: `scp`/`sftp` fails with `Received message too long` if the remote `.bashrc` prints to stdout; pipe files via `cat local_file | ssh host 'cat > remote_file'` instead.
