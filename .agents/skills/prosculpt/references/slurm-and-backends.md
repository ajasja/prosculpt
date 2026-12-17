# Slurm Cluster Execution, Backends, and Recovery

This guide is cluster-agnostic and works on any Slurm HPC cluster where Prosculpt is installed.

---

## 1. Discovering Free GPUs & CPUs on Any Slurm Cluster

Before selecting a partition, check **both** GPU availability and CPU availability (a node with free GPUs but 0 free CPUs will still keep your job pending).

### Formatted Free / Busy GPU Table (Works on Any Cluster)
```bash
sinfo -N -h -O Partition:14,NodeList:16,StateCompact:8,Gres:22,GresUsed:26,CPUsState:14 \
  | awk 'BEGIN{printf "%-14s %-16s %-7s %4s %4s %5s  %s\n","PARTITION","NODE","STATE","FREE","BUSY","TOTAL","CPUS(A/I/O/T)"}
         $4 ~ /gpu/ {
           n=split($4,a,":"); tot=a[n]+0;
           m=split($5,b,":"); split(b[m],c,"("); used=c[1]+0;
           free=($3~/down|drain/?0:tot-used);
           printf "%-14s %-16s %-7s %4d %4d %5d  %s\n",$1,$2,$3,free,used,tot,$6;
           tf+=free; tu+=used; tt+=tot
         }
         END{printf "%-39s %4d %4d %5d\n","TOTAL",tf,tu,tt}'
```

### Checking Queue Wait Times & Why a Job Is Pending
```bash
squeue -u $USER
squeue --start -j <JOB_ID>
scontrol show job <JOB_ID>
```
**Backfill tip:** If your job shows `PENDING (Priority)` with a distant `StartTime`, check `TimeLimit` in `scontrol show job <JOB_ID>`. Omitting `slurm.time` uses the partition default (often 7+ days), which prevents Slurm backfill. Set a realistic `slurm.time` (e.g., `01:00:00` for small tests) in the YAML or update a pending job live:
```bash
scontrol update JobId=<JOB_ID>_1 TimeLimit=01:00:00
```

---

## 2. How `slurm_runner.py` Merges Slurm Settings

`slurm_runner.py` merges `<PROSCULPT_DIR>/config/installation.yaml`'s `slurm:` block with the job YAML's `slurm:` block (**job YAML keys win**):

- Always inspect `<PROSCULPT_DIR>/config/installation.yaml` first to see:
  - `prosculpt_python_path` (always use this Python to invoke `slurm_runner.py` and `merge_csv.py`)
  - Default `slurm.partition`, `slurm.gres`, `slurm.exclude`, `slurm.cpus-per-task`
  - Default `filtering_slurm:` (CPU partition for post-filtering PyRosetta scoring)
  - Which prediction backends (`colabfold_run_command`, `boltz_*`, `af3_run_command`) are configured.
- **Never set `--array` in `slurm:`** — set `num_tasks: N` at the top level of the YAML. `slurm_runner.py` automatically creates `-a 1-N` and assigns each task `<output_dir>/01/`, `02/`, …
- **Log directories:** By default, `slurm_runner.py` forces Slurm `-o/-e` into `<output_dir>/logs/` (and `<output_dir>/scoring_logs/` for post-filtering scoring) and creates those directories automatically. Pass `--allow-custom-log-path` only if you intentionally want custom log paths.
- **Arbitrary sbatch flags:** Either add them as YAML keys under `slurm:` (e.g. `mem: 42G`, `time: 04:00:00`, `partition: gpu-a40`, `gres: gpu:1`) or pass a raw string via `slurm_options_string: "--constraint=ampere"`.
- **Small test batch before scaling up:** Rather than a dry-run, offer to submit a minimal end-to-end test batch first (`num_tasks: 1`, `num_designs_rfdiff: 1`, `num_seq_per_target_mpnn: 2`, `slurm.time: 01:00:00`) to verify PDB parsing, container paths, and structure prediction before launching a full production array:
  ```bash
  <prosculpt_python_path> <PROSCULPT_DIR>/slurm_runner.py /path/to/job.yaml
  ```

---

## 3. Prediction Backends & GPU Compatibility

Set `prediction_model:` to one of:

| Backend | GPU Requirements | Notes |
|---|---|---|
| `AF3` | High-VRAM Ampere+ GPU (e.g. A40, L40S, A100, H100) | Fast, high accuracy; requires AF3 weights & databases configured in `installation.yaml`. |
| `Boltz2` | Modern CUDA GPU (recommended ≥ 24 GB VRAM, `slurm.mem: 42G` for large complexes) | Fast diffusion-based folding; uses `boltz_options` / `boltz_preparation_script` from `installation.yaml`. |
| `Colabfold` | Works on most CUDA GPUs (including older 11–12 GB cards for small complexes) | Uses AlphaFold2-multimer v3; supports `model_order: 3,2` and `num_models: 1..5`. |

### Using Custom `.a3m` MSAs (`use_a3m: True`)
For natural target proteins (especially in binder design), providing precomputed ColabFold `.a3m` MSAs improves target structure prediction:
1. Save the target sequence as FASTA (exact match to the cleaned input PDB).
2. Run ColabFold on the target to generate its `.a3m` file(s).
3. Place the `.a3m` file(s) in a dedicated directory (`a3m_dir`) and ensure each filename contains `Chain_X` (e.g., `target_Chain_B.a3m`) matching the chain letter in your input PDB.
4. Set `use_a3m: True` and `a3m_dir: /path/to/a3m_dir` in the YAML.
5. For quick smoke tests or *de novo* designs, set `use_a3m: False` (runs single-sequence mode).

---

## 4. Outputs, Merging, and Recovery

### Directory Structure
```text
<output_dir>/
├── logs/                           # Slurm stdout/stderr for main array job
├── scoring_logs/                   # Slurm logs for post-filtering scoring job (if enabled)
├── ps2slurm_<task>_<ts>.txt        # Exact per-task commands submitted to Slurm
├── 01/                             # Task 1 outputs
│   ├── 1_rfdiff/                   # RFdiffusion backbones + .trb metadata
│   ├── 2_mpnn/                     # ProteinMPNN sequences
│   ├── 3_models/                   # Predicted structures (AF3 / Boltz2 / Colabfold)
│   ├── output_pdbs/                # Renamed final predicted PDBs
│   ├── output.csv                  # Per-model metrics (pLDDT, pAE, RMSD, etc.)
│   ├── filtered_pdbs/              # Models passing `filtering:` (or all if omitted)
│   └── filtered_output.csv         # Filtered metrics table
├── 02/                             # Task 2 outputs (if num_tasks > 1)
└── ...
```

### Merging Multi-Task Results
```bash
<prosculpt_python_path> <PROSCULPT_DIR>/merge_csv.py --output_dir <output_dir>
```

### Automatic Restart & Partial Re-runs
- `auto_restart: 2` — automatically retries failed sub-stages (RFdiffusion / ProteinMPNN / prediction) without losing completed steps.
- `only_run_analysis: True` — re-runs only final scoring/CSV generation if the main stages already finished.
- `only_run_post_filtering_scoring: True` — re-runs only `post_filtering_scoring_script` on an existing `filtered_output.csv`.

---

## 5. Remote File Transfer Tip (SSH)

If a cluster's `.bashrc` prints banners on login (causing `scp`/`sftp` to fail with `Received message too long`), transfer files cleanly over stdin:
```bash
cat local_file.yaml | ssh <cluster> 'cat > /remote/path/job.yaml'
```
On Windows PowerShell:
```powershell
Get-Content -Raw local_file.yaml | ssh <cluster> 'cat > /remote/path/job.yaml'
```
