import os
import MDAnalysis as mda
from MDAnalysis.analysis import rms, align
import pandas as pd


def load_and_clean_trajectory(
    topology_path, trajectory_path=None, stride=10, output_dir="cleaned_data"
):
    """
    Loads an MD trajectory, strips solvent/ions, aligns C-alpha atoms to frame 0,
    and exports a lightweight protein-only trajectory to prevent cloud RAM crashes.
    """
    os.makedirs(output_dir, exist_ok=True)

    # Load topology + trajectory if provided, otherwise load single PDB
    u = (
        mda.Universe(topology_path, trajectory_path)
        if trajectory_path
        else mda.Universe(topology_path)
    )

    protein = u.select_atoms("protein")
    total_frames = len(u.trajectory)
    print(
        f"Loaded: {len(u.atoms)} total atoms | {len(protein)} protein atoms | {total_frames} frames."
    )

    clean_pdb = os.path.join(output_dir, "protein_ref.pdb")
    protein.write(clean_pdb)

    clean_xtc = os.path.join(output_dir, f"protein_stride{stride}.xtc")

    if total_frames > 1:
        with mda.Writer(clean_xtc, protein.n_atoms) as W:
            for ts in u.trajectory[::stride]:
                W.write(protein)

        clean_u = mda.Universe(clean_pdb, clean_xtc)
        ref_u = mda.Universe(clean_pdb)  # Separate reference object for frame 0

        # Superimpose all frames onto frame 0 using alpha-carbons (CA)
        align.AlignTraj(
            clean_u, ref_u, select="protein and name CA", in_memory=True
        ).run()

        print(
            f"Saved aligned protein trajectory ({len(clean_u.trajectory)} frames) -> {clean_xtc}"
        )
        return clean_u

    print("Single frame PDB loaded.")
    return mda.Universe(clean_pdb)


def compute_baseline_dynamics(universe):
    """
    Computes backbone RMSD over time (vs. frame 0) and per-residue C-alpha RMSF
    (aligned to the average structure).
    """
    if len(universe.trajectory) < 2:
        raise ValueError(
            "Trajectory requires at least 2 frames for RMSD/RMSF analysis."
        )

    # 1. Calculate backbone RMSD relative to frame 0
    R = rms.RMSD(universe, universe, select="backbone", ref_frame=0).run()
    rmsd_df = pd.DataFrame(
        {
            "Frame": R.results.rmsd[:, 0],
            "Time_ps": R.results.rmsd[:, 1],
            "RMSD_A": R.results.rmsd[:, 2],
        }
    )

    # 2. Align to the average structure before computing RMSF (standard MD best practice)
    avg_coords = align.AverageStructure(
        universe, universe, select="protein and name CA", ref_frame=0
    ).run()
    ref_avg = avg_coords.results.universe
    align.AlignTraj(
        universe, ref_avg, select="protein and name CA", in_memory=True
    ).run()

    # 3. Calculate per-residue C-alpha RMSF
    ca_atoms = universe.select_atoms("protein and name CA")
    rmsf_calc = rms.RMSF(ca_atoms).run()
    rmsf_df = pd.DataFrame(
        {
            "ResID": ca_atoms.resids,
            "ResName": ca_atoms.resnames,
            "RMSF_A": rmsf_calc.results.rmsf,
        }
    )

    return rmsd_df, rmsf_df
