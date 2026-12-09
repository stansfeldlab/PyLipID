import mdtraj as md
import numpy as np
import pytest

from pylipid.api import LipidInteraction, compare_lipid_atom_groups


@pytest.fixture
def aligned_repeats(tmp_path):
    """Two repeats, with two protein copies and known head and tail contacts."""
    topology = md.Topology()
    for _ in range(2):
        chain = topology.add_chain()
        for _ in range(2):
            residue = topology.add_residue("ALA", chain)
            topology.add_atom("CA", md.element.carbon, residue)
    cholesterol = topology.add_residue("CHOL", topology.add_chain())
    topology.add_atom("O1", md.element.oxygen, cholesterol)
    topology.add_atom("C1", md.element.carbon, cholesterol)

    paths = []
    topology_path = tmp_path / "reference.gro"
    for repeat, lipid_x in enumerate((
        [(1.1, 3.1), (1.8, 5), (3.1, 3.8), (5, 3.1)],
        [(3.1, 1.1), (3.1, 1.8), (5, 1.1), (5, 3.1)],
    )):
        xyz = np.ones((4, 6, 3), dtype=np.float32)
        xyz[:, :4, 0] = [1, 1.8, 3, 3.8]
        xyz[:, 4:, 0] = lipid_x
        trajectory = md.Trajectory(
            xyz, topology, unitcell_lengths=np.full((4, 3), 8.0), unitcell_angles=np.full((4, 3), 90.0))
        if repeat == 0:
            trajectory[0].save_gro(str(topology_path))
        path = tmp_path / f"repeat-{repeat}.xtc"
        trajectory.save_xtc(str(path))
        paths.append(str(path))
    return paths, str(topology_path)


def test_occupancy_table_preserves_trajectory_and_copy(aligned_repeats, tmp_path):
    paths, topology = aligned_repeats
    analysis = LipidInteraction(paths, topfile_list=topology, nprot=2, cutoffs=[.3, .55], save_dir=tmp_path)
    analysis.collect_residue_contacts(num_cpus=1)
    table = analysis.occupancy_table()
    residue = table[table["Residue ID"] == 0]
    assert residue["Trajectory"].tolist() == [paths[0], paths[0], paths[1], paths[1]]
    assert residue["Trajectory Index"].tolist() == [0, 0, 1, 1]
    assert residue["Protein Copy"].tolist() == [0, 1, 0, 1]
    assert residue["Occupancy (%)"].tolist() == [25, 75, 50, 75]
    assert analysis.dataset.loc[0, "Occupancy"] == residue["Occupancy (%)"].mean()

    # Use a fixed site with two members, so each frame is counted once.
    analysis._node_list = [[0, 1]]
    analysis._occupancy_BS = {}
    analysis.dataset["Binding Site ID"] = 0
    sites = analysis.occupancy_table(level="site")
    assert sites["Residue IDs"].tolist() == [(0, 1)] * 4
    assert sites["Occupancy (%)"].tolist() == [50, 75, 75, 75]


def test_compare_lipid_atom_groups(aligned_repeats, tmp_path):
    paths, topology = aligned_repeats
    table = compare_lipid_atom_groups(
        paths, {"Head": ["O1"], "Tail": ["C1"]}, topfile_list=[topology],
        nprot=2, cutoffs=[.3, .55], num_cpus=1, save_dir=tmp_path)
    residue = table[table["Residue ID"] == 0]
    assert residue[residue["Atom Group"] == "Head"]["Occupancy (%)"].tolist() == [25, 25, 0, 50]
    assert residue[residue["Atom Group"] == "Tail"]["Occupancy (%)"].tolist() == [0, 50, 50, 25]


def test_compare_lipid_atom_groups_rejects_missing_names(aligned_repeats, tmp_path):
    paths, topology = aligned_repeats
    with pytest.raises(ValueError, match="missing atom names: UNKNOWN"):
        compare_lipid_atom_groups(paths, {"Head": ["O1"], "Tail": ["UNKNOWN"]},
                                  topfile_list=topology, num_cpus=1, save_dir=tmp_path)


def test_compare_lipid_atom_groups_rejects_different_residue_order(aligned_repeats, tmp_path):
    paths, topology = aligned_repeats
    alternative = tmp_path / "different-residue.gro"
    with open(topology) as handle:
        lines = handle.readlines()
    lines[2] = lines[2][:5] + "GLY  " + lines[2][10:]
    alternative.write_text("".join(lines))
    with pytest.raises(ValueError, match="Protein residue or atom ordering differs"):
        compare_lipid_atom_groups(paths, {"Head": ["O1"]},
                                  topfile_list=[topology, str(alternative)], save_dir=tmp_path)
