import mdtraj as md
import numpy as np
import pytest

from pylipid.api import LipidInteraction, api, contact_search


@pytest.mark.parametrize("chunk_size, stride", [(None, 1), (1, 1), (2, 2)])
def test_triclinic_neighbour_search_matches_exhaustive_contacts(tmp_path, monkeypatch, chunk_size, stride):
    topology = md.Topology()
    for _ in range(2):
        protein = topology.add_chain()
        for _ in range(2):
            alanine = topology.add_residue("ALA", protein)
            topology.add_atom("CA", md.element.carbon, alanine)
            topology.add_atom("CB", md.element.carbon, alanine)
    lipids = topology.add_chain()
    for _ in range(4):
        cholesterol = topology.add_residue("CHOL", lipids)
        topology.add_atom("O1", md.element.oxygen, cholesterol)
        topology.add_atom("C1", md.element.carbon, cholesterol)

    boxes = np.repeat([[[8., 0, 0], [3., 7., 0], [-1., 2., 8.]]], 5, axis=0)
    fractional = np.full((5, 8, 3), 0.5)
    fractional[:, :, 1] = [0.01, 0.03, 0.5, 0.52, 0.97, 0.99, 0.51, 0.55]
    fractional[:, 4:6, 1] = [[0.97, 0.99], [1.03, 1.07], [1.07, 1.10], [1.15, 1.20], [1.5, 1.5]]
    other_copy = fractional.copy()
    other_copy[:, :, 0] += 0.4
    coords = np.concatenate((fractional[:, :4], other_copy[:, :4],
                             fractional[:, 4:], other_copy[:, 4:]), axis=1)
    trajectory = md.Trajectory(coords @ boxes, topology, time=np.arange(5) * 1000.)
    trajectory.unitcell_vectors = boxes
    top_path, traj_path = tmp_path / "test.gro", tmp_path / "test.xtc"
    trajectory[0].save_gro(str(top_path))
    trajectory.save_xtc(str(traj_path))

    monkeypatch.setattr(contact_search, "_MIN_ATOM_PAIRS", 0)
    args = dict(topfile_list=str(top_path), cutoffs=[.30, .60], save_dir=tmp_path, nprot=2, stride=stride)
    paths = [str(traj_path), str(traj_path)]
    analysis = LipidInteraction(paths, **args)
    tree = contact_search.cKDTree
    tree_sizes = []

    def record_tree(points, **kwargs):
        tree_sizes.append(len(points))
        return tree(points, **kwargs)
    with monkeypatch.context() as fast:
        def reject_exhaustive(*args):
            raise AssertionError("Expected the periodic search to run")

        fast.setattr(api, "_batch_contacts", reject_exhaustive)
        fast.setattr(contact_search, "cKDTree", record_tree)
        analysis.collect_residue_contacts(num_cpus=1, chunk_size=chunk_size)
        analysis.compute_residue_duration()

    monkeypatch.setattr(api, "periodic_contacts", lambda *args: None)
    reference = LipidInteraction(paths, **args)
    reference.collect_residue_contacts(num_cpus=1)
    reference.compute_residue_duration()

    frames = len(range(0, trajectory.n_frames, stride))
    assert tree_sizes == [8, 8] * frames * len(paths)
    assert analysis._timesteps == reference._timesteps
    assert analysis._T_total == reference._T_total
    if stride == 1:
        assert analysis._contact_residues_low[0][0][:4] == [[0], [0], [], []]
        assert analysis._contact_residues_high[0][0][:4] == [[0], [0], [0], []]
    assert analysis._contact_residues_low == reference._contact_residues_low
    assert analysis._contact_residues_high == reference._contact_residues_high
    np.testing.assert_array_equal(analysis.interaction_corrcoef, reference.interaction_corrcoef)
    for residue_id in analysis._duration:
        np.testing.assert_array_equal(analysis._duration[residue_id], reference._duration[residue_id])
