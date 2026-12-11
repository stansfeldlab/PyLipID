import mdtraj as md
import numpy as np

from pylipid.api import LipidInteraction, api, contact_search


def test_triclinic_neighbour_search_matches_exhaustive_contacts(tmp_path, monkeypatch):
    topology = md.Topology()
    protein = topology.add_chain()
    for _ in range(2):
        alanine = topology.add_residue("ALA", protein)
        topology.add_atom("CA", md.element.carbon, alanine)
        topology.add_atom("CB", md.element.carbon, alanine)
    lipids = topology.add_chain()
    for _ in range(2):
        cholesterol = topology.add_residue("CHOL", lipids)
        topology.add_atom("O1", md.element.oxygen, cholesterol)
        topology.add_atom("C1", md.element.carbon, cholesterol)

    boxes = np.repeat([[[8., 0, 0], [3., 7., 0], [-1., 2., 8.]]], 5, axis=0)
    fractional = np.full((5, 8, 3), 0.5)
    fractional[:, :, 1] = [0.01, 0.03, 0.5, 0.52, 0.97, 0.99, 0.51, 0.55]
    fractional[:, 4:6, 1] = [[0.97, 0.99], [1.03, 1.07], [1.07, 1.10], [1.15, 1.20], [1.5, 1.5]]
    trajectory = md.Trajectory(fractional @ boxes, topology, time=np.arange(5) * 1000.)
    trajectory.unitcell_vectors = boxes
    top_path, traj_path = tmp_path / "test.gro", tmp_path / "test.xtc"
    trajectory[0].save_gro(str(top_path))
    trajectory.save_xtc(str(traj_path))

    monkeypatch.setattr(contact_search, "_MIN_ATOM_PAIRS", 0)
    analysis = LipidInteraction(str(traj_path), topfile_list=str(top_path), cutoffs=[.30, .60], save_dir=tmp_path)
    with monkeypatch.context() as fast:
        def reject_exhaustive(*args):
            raise AssertionError("Expected the periodic search to run")

        fast.setattr(api, "_batch_contacts", reject_exhaustive)
        analysis.collect_residue_contacts(num_cpus=1)
        analysis.compute_residue_duration()

    monkeypatch.setattr(api, "periodic_contacts", lambda *args: None)
    reference = LipidInteraction(str(traj_path), topfile_list=str(top_path), cutoffs=[.30, .60], save_dir=tmp_path)
    reference.collect_residue_contacts(num_cpus=1)
    reference.compute_residue_duration()

    assert analysis._contact_residues_low[0][0][:4] == [[0], [0], [], []]
    assert analysis._contact_residues_high[0][0][:4] == [[0], [0], [0], []]
    assert analysis._contact_residues_low == reference._contact_residues_low
    assert analysis._contact_residues_high == reference._contact_residues_high
    np.testing.assert_array_equal(analysis.interaction_corrcoef, reference.interaction_corrcoef)
    for residue_id in analysis._duration:
        np.testing.assert_array_equal(analysis._duration[residue_id], reference._duration[residue_id])
