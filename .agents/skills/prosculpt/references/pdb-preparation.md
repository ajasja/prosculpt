# Input PDB Preparation Rules for Prosculpt

Most Prosculpt runtime failures come from subtle PDB formatting issues before RFdiffusion or ProteinMPNN even starts. Always inspect and clean experimental PDBs before running a job.

## Key Structural Requirements

1. **Binder design chain naming**:
   - The target protein **must start at Chain `B`** (and use `C`, `D`, … for additional target chains).
   - RFdiffusion always writes the newly designed binder as Chain `A` and the target as Chain `B` (+ `C`, `D`, …); mismatched target chain IDs cause ProteinMPNN chain-fixing errors.
2. **No chain breaks (`C–N` > `chain_break_cutoff_A`)**:
   - Prosculpt's `rechain.py` splits a chain whenever consecutive peptide `C–N` distance exceeds `chain_break_cutoff_A` (default `2.0 Å`), which breaks ProteinMPNN fixed-position mapping.
   - Common cause of hidden breaks: **post-translationally modified residues** stored as `HETATM` (`TPO` phosphothreonine, `SEP` phosphoserine, `PTR` phosphotyrosine, `MSE` selenomethionine). RFdiffusion drops `HETATM` records, leaving a 1-residue gap!
   - Solution: convert modified residues to their parent standard amino acid `ATOM` records (`TPO → THR`, `SEP → SER`, `PTR → TYR`, `MSE → MET`), dropping extra modification atoms (`P`, `O1P`, `O2P`, `O3P`) or renaming `SE → SD` for `MSE`.
   - If genuine missing internal loops exist in a crystal structure, either trim to a continuous domain, model the missing loop first (e.g., with AlphaFold/PDBFixer), or split the target into separate chains in the contig (e.g., `[B1-44/B47-360/0 60-80]` if appropriate, or increase `chain_break_cutoff_A` cautiously only for minor ~2.1 Å proline geometry deviations).
3. **Alternate conformations (`altLoc`) & ligands**:
   - Keep only a single conformer (`' '` or `'A'`) and blank out the `altLoc` column.
   - Strip waters (`HOH`), ions, cofactors, and any native bound peptide/ligand you want to replace with a *de novo* binder.
4. **Partial diffusion chain & atom ordering**:
   - Chain `A` (the chain being partially diffused) must appear **before** Chain `B` (the fixed target/partner) in the PDB file, with strictly sequential atom serial numbers.
   - Keep track of the exact residue count of Chain `A` so the contig (`[N-N/0 B...]`) matches it exactly.

## Using `scripts/prepare_pdb.py`

All checks and fixes above are automated in [../scripts/prepare_pdb.py](../scripts/prepare_pdb.py):

```bash
# 1. Inspect chains, residue ranges, numbering gaps, max C-N distance, and HETATMs
python3 scripts/prepare_pdb.py inspect raw.pdb

# 2. Clean for binder design (e.g., extract Chain E, rename to B, convert PTMs, renumber atoms)
python3 scripts/prepare_pdb.py clean raw.pdb --chains E:B --output target_B.pdb

# 3. Clean for multi-chain binder target (Chain E -> B, Chain F -> C)
python3 scripts/prepare_pdb.py clean raw.pdb --chains E:B,F:C --output target_BC.pdb

# 4. Clean for partial diffusion (ensure Chain A comes before Chain B, sequential atom IDs)
python3 scripts/prepare_pdb.py clean complex.pdb --chains A:A,B:B --output partial_in.pdb

# 5. Find native interface residues to use as RFdiffusion ppi.hotspot_res
python3 scripts/prepare_pdb.py hotspots raw.pdb --target-chain E --partner-chain I --rename-target B --cutoff 4.5 --top 15
```
