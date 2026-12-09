"""Compare occupancy using explicit atom selections for one lipid species."""

from collections.abc import Mapping

import mdtraj as md
import numpy as np
import pandas as pd

from .api import LipidInteraction


def compare_lipid_atom_groups(trajfile_list, atom_groups, *, topfile_list=None,
                              lipid="CHOL", num_cpus=None, **interaction_options):
    """Return per-residue occupancy for each named lipid atom group.

    Parameters
    ----------
    trajfile_list : str or sequence of str
        Trajectories of the same protein, in repeat order.
    atom_groups : mapping of str to sequence of str
        Group names and exact atom or bead names for the selected lipid.
        Use the names and mapping from your simulation topology.
    topfile_list : str or sequence of str, optional
        One shared topology or one per trajectory, as for LipidInteraction.
    lipid : str, default="CHOL"
        Lipid residue name in the topology.
    num_cpus : int, optional
        Number of CPUs for contact collection for each group.
    **interaction_options
        Options for LipidInteraction, such as cutoffs, stride, nprot and
        save_dir. Every group uses the same options.

    Returns
    -------
    pandas.DataFrame
        One row per atom group, residue, trajectory and protein copy.
        Occupancy is the percent of frames with any selected atom of that
        lipid in contact using the lower cutoff. Multiple groups can contact
        the protein in one frame, so their occupancies are not additive.
    """
    if not isinstance(atom_groups, Mapping) or not atom_groups:
        raise ValueError("atom_groups must map group names to non-empty atom selections.")
    if "lipid_atoms" in interaction_options:
        raise TypeError("Specify lipid atom names in atom_groups instead of lipid_atoms.")
    groups = {}
    for label, selection in atom_groups.items():
        if not isinstance(label, str) or not label.strip() or isinstance(selection, (str, bytes)):
            raise ValueError("Each atom group needs a name and a sequence of atom names.")
        try:
            atoms = tuple(selection)
        except TypeError as error:
            raise ValueError(f"Atom group {label!r} needs a non-empty atom selection.") from error
        if not atoms or any(not isinstance(atom, str) or not atom.strip() for atom in atoms):
            raise ValueError(f"Atom group {label!r} needs a non-empty atom selection.")
        groups[label] = list(dict.fromkeys(atoms))

    trajectories = list(np.atleast_1d(trajfile_list))
    topologies = list(np.atleast_1d(topfile_list))
    if not trajectories:
        raise ValueError("Provide at least one trajectory.")
    if len(topologies) == 1:
        topologies *= len(trajectories)
    if len(topologies) != len(trajectories):
        raise ValueError("Provide one shared topology or one topology per trajectory.")

    # Check the selections before computing contacts, so typos cannot appear as zero occupancy.
    requested = set().union(*groups.values())
    protein_signature = None
    for trajectory, topology in zip(trajectories, topologies):
        frame = md.load_frame(trajectory, 0, top=topology)
        signature = tuple((residue.resSeq, residue.name, tuple(atom.name for atom in residue.atoms))
                          for residue in frame.topology.residues if residue.is_protein)
        if not signature:
            raise ValueError(f"No protein residues found in {trajectory!s}.")
        if protein_signature is not None and signature != protein_signature:
            raise ValueError(f"Protein residue or atom ordering differs in {trajectory!s}.")
        protein_signature = signature
        lipid_residues = [residue for residue in frame.topology.residues if residue.name == lipid]
        if not lipid_residues:
            raise ValueError(f"Lipid {lipid!r} is absent from {trajectory!s}.")
        for residue in lipid_residues:
            missing = requested.difference(atom.name for atom in residue.atoms)
            if missing:
                raise ValueError(f"Lipid {lipid!r} in {trajectory!s} is missing atom names: "
                                 f"{', '.join(sorted(missing))}.")

    tables = []
    for label, atoms in groups.items():
        analysis = LipidInteraction(
            trajectories, topfile_list=topologies, lipid=lipid, lipid_atoms=atoms, **interaction_options)
        analysis.collect_residue_contacts(num_cpus=num_cpus)
        table = analysis.occupancy_table()
        table.insert(0, "Atom Group", label)
        tables.append(table)
    return pd.concat(tables, ignore_index=True)
