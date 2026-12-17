#!/usr/bin/env python3
"""
prepare_pdb.py - Stdlib-only PDB inspection, cleaning, and hotspot discovery
utility for Prosculpt protein design jobs.

Subcommands:
  inspect   Report chains, residue ranges, numbering gaps, peptide C-N breaks, and HETATMs.
  clean     Extract/reorder/rename chains, convert common PTMs (TPO/SEP/PTR/MSE) to
            standard ATOM records, drop altLocs/ligands/waters, and verify bond continuity.
  hotspots  Identify target residues contacting a native partner chain (for ppi.hotspot_res).
"""

import argparse
import math
import sys
from collections import defaultdict

# Common modified residues stored as HETATM -> (standard_resname, atoms_to_drop, atom_renames)
PTM_MAP = {
    "TPO": ("THR", {"P", "O1P", "O2P", "O3P"}, {}),
    "SEP": ("SER", {"P", "O1P", "O2P", "O3P"}, {}),
    "PTR": ("TYR", {"P", "O1P", "O2P", "O3P"}, {}),
    "MSE": ("MET", set(), {"SE": "SD"}),
}


def parse_pdb_summary(path):
    chains_ca = defaultdict(list)
    chains_c = defaultdict(dict)
    chains_n = defaultdict(dict)
    hetatms = defaultdict(set)

    with open(path) as f:
        for line in f:
            rec = line[:6].strip()
            if rec not in ("ATOM", "HETATM"):
                continue
            altloc = line[16]
            if altloc not in (" ", "A"):
                continue
            ch = line[21]
            resname = line[17:20].strip()
            atomname = line[12:16].strip()
            resnum = int(line[22:26])
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])

            if rec == "ATOM":
                if atomname == "CA":
                    chains_ca[ch].append((resnum, resname))
                elif atomname == "C":
                    chains_c[ch][resnum] = (x, y, z)
                elif atomname == "N":
                    chains_n[ch][resnum] = (x, y, z)
            elif resname != "HOH":
                hetatms[ch].add(f"{resname}({resnum})")

    return chains_ca, chains_c, chains_n, hetatms


def cmd_inspect(args):
    chains_ca, chains_c, chains_n, hetatms = parse_pdb_summary(args.pdb)
    print(f"File: {args.pdb}")
    if not chains_ca:
        print("  No standard ATOM CA records found.")
    for ch in sorted(chains_ca):
        res = chains_ca[ch]
        nums = [r[0] for r in res]
        gaps = [f"{nums[i]}->{nums[i+1]}" for i in range(len(nums) - 1) if nums[i + 1] - nums[i] != 1]
        breaks = []
        max_cn = 0.0
        max_pair = None
        for i in range(len(nums) - 1):
            r1, r2 = nums[i], nums[i + 1]
            if r1 in chains_c[ch] and r2 in chains_n[ch]:
                d = math.dist(chains_c[ch][r1], chains_n[ch][r2])
                if d > max_cn:
                    max_cn = d
                    max_pair = (r1, r2)
                if d > args.cutoff:
                    breaks.append(f"{r1}-{r2}({d:.2f}A)")
        print(f"  Chain {ch}: {len(res)} residues ({nums[0]}-{nums[-1]})")
        print(f"    Numbering gaps: {gaps if gaps else 'none'}")
        if max_pair:
            print(f"    Max C-N bond: {max_cn:.3f} A ({ch}{max_pair[0]}-{ch}{max_pair[1]})")
        if breaks:
            print(f"    WARNING C-N breaks > {args.cutoff} A: {', '.join(breaks)}")
    if hetatms:
        print("  Non-water HETATMs:")
        for ch in sorted(hetatms):
            items = sorted(hetatms[ch])
            print(f"    Chain {ch}: {', '.join(items[:20])}" + (" ..." if len(items) > 20 else ""))


def cmd_clean(args):
    # Parse --chains mapping like "E:B" or "A:A,B:B" (preserves requested chain order!)
    chain_order = []
    chain_map = {}
    for pair in args.chains.split(","):
        pair = pair.strip()
        if not pair:
            continue
        if ":" in pair:
            src, dst = pair.split(":", 1)
        else:
            src = dst = pair
        chain_order.append((src.strip(), dst.strip()))
        chain_map[src.strip()] = dst.strip()

    if not chain_order:
        sys.exit("Error: --chains must specify at least one chain mapping (e.g. E:B).")

    # Collect lines grouped by source chain
    grouped = defaultdict(list)
    converted_ptms = set()

    with open(args.pdb) as f:
        for line in f:
            rec = line[:6].strip()
            if rec not in ("ATOM", "HETATM"):
                continue
            ch = line[21]
            if ch not in chain_map:
                continue
            altloc = line[16]
            if altloc not in (" ", "A"):
                continue
            resname = line[17:20].strip()
            atomname = line[12:16].strip()
            resnum = int(line[22:26])

            if rec == "ATOM":
                new_resname = resname
                new_atom_field = line[12:16]
            elif rec == "HETATM" and resname in PTM_MAP and not args.no_convert_ptm:
                std_res, drop_atoms, rename_atoms = PTM_MAP[resname]
                if atomname in drop_atoms:
                    continue
                new_resname = std_res
                if atomname in rename_atoms:
                    renamed = rename_atoms[atomname]
                    new_atom_field = f" {renamed:<3s}" if len(renamed) < 4 else f"{renamed:<4s}"
                else:
                    new_atom_field = line[12:16]
                converted_ptms.add(f"{ch}{resnum}:{resname}->{std_res}")
            else:
                continue

            grouped[ch].append((new_atom_field, new_resname, line[22:]))

    out_lines = []
    atom_serial = 1
    for src, dst in chain_order:
        if not grouped[src]:
            sys.exit(f"Error: no atoms found for source chain '{src}' in {args.pdb}.")
        for atom_field, resname, tail in grouped[src]:
            out_lines.append(f"ATOM  {atom_serial:5d} {atom_field} {resname:>3s} {dst}{tail}")
            atom_serial += 1
        out_lines.append("TER\n")
    out_lines.append("END\n")

    with open(args.output, "w") as f:
        f.writelines(out_lines)

    print(f"Wrote {atom_serial - 1} ATOM lines to {args.output}")
    if converted_ptms:
        print(f"Converted PTMs: {', '.join(sorted(converted_ptms))}")

    # Re-inspect cleaned file to verify zero chain breaks
    args_verify = argparse.Namespace(pdb=args.output, cutoff=args.cutoff)
    cmd_inspect(args_verify)


def cmd_hotspots(args):
    target_atoms = []
    partner_atoms = []
    with open(args.pdb) as f:
        for line in f:
            rec = line[:6].strip()
            if rec not in ("ATOM", "HETATM"):
                continue
            altloc = line[16]
            if altloc not in (" ", "A"):
                continue
            ch = line[21]
            resname = line[17:20].strip()
            if rec == "HETATM" and resname not in PTM_MAP:
                continue
            resnum = int(line[22:26])
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            if ch == args.target_chain:
                target_atoms.append((resnum, resname, x, y, z))
            elif ch == args.partner_chain:
                partner_atoms.append((resnum, resname, x, y, z))

    if not target_atoms:
        sys.exit(f"Error: no atoms found for target chain '{args.target_chain}'.")
    if not partner_atoms:
        sys.exit(f"Error: no atoms found for partner chain '{args.partner_chain}'.")

    cutoff_sq = args.cutoff ** 2
    counts = defaultdict(int)
    for r, rn, x, y, z in target_atoms:
        for _, _, px, py, pz in partner_atoms:
            if (x - px) ** 2 + (y - py) ** 2 + (z - pz) ** 2 <= cutoff_sq:
                counts[(r, rn)] += 1
                break

    out_ch = args.rename_target or args.target_chain
    top = sorted(counts.items(), key=lambda kv: -kv[1])[: args.top]
    print(f"Top {len(top)} target residues (chain {out_ch}) within {args.cutoff} A of chain {args.partner_chain}:")
    for (r, rn), cnt in top:
        print(f"  {out_ch}{r} ({rn}): {cnt} contacting atoms")
    if top:
        suggested = ",".join(f"{out_ch}{r}" for (r, _), _ in top[:4])
        print(f"\nSuggested ppi.hotspot_res (top 4): [{suggested}]")


def main():
    parser = argparse.ArgumentParser(description="Inspect and prepare PDB files for Prosculpt.")
    sub = parser.add_subparsers(dest="command", required=True)

    p_ins = sub.add_parser("inspect", help="Inspect chains, gaps, C-N breaks, and HETATMs.")
    p_ins.add_argument("pdb", help="Path to input PDB file.")
    p_ins.add_argument("--cutoff", type=float, default=2.0, help="C-N chain-break warning cutoff in A (default: 2.0).")
    p_ins.set_defaults(func=cmd_inspect)

    p_cln = sub.add_parser("clean", help="Extract/rename chains and convert PTMs for Prosculpt.")
    p_cln.add_argument("pdb", help="Path to input PDB file.")
    p_cln.add_argument("--chains", required=True, help="Comma-separated src:dst mappings in output order (e.g. E:B or A:A,B:B).")
    p_cln.add_argument("--output", "-o", required=True, help="Output cleaned PDB path.")
    p_cln.add_argument("--no-convert-ptm", action="store_true", help="Do not convert TPO/SEP/PTR/MSE HETATMs to standard amino acids.")
    p_cln.add_argument("--cutoff", type=float, default=2.0, help="C-N chain-break verification cutoff in A (default: 2.0).")
    p_cln.set_defaults(func=cmd_clean)

    p_hot = sub.add_parser("hotspots", help="Find target residues contacting a native partner chain.")
    p_hot.add_argument("pdb", help="Path to complex PDB file.")
    p_hot.add_argument("--target-chain", required=True, help="Target chain ID in input PDB.")
    p_hot.add_argument("--partner-chain", required=True, help="Native partner/ligand chain ID in input PDB.")
    p_hot.add_argument("--rename-target", default=None, help="Output chain ID label (e.g. B) for hotspot list.")
    p_hot.add_argument("--cutoff", type=float, default=4.5, help="Heavy-atom contact distance in A (default: 4.5).")
    p_hot.add_argument("--top", type=int, default=15, help="Number of top residues to display (default: 15).")
    p_hot.set_defaults(func=cmd_hotspots)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
