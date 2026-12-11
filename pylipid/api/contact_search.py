"""Periodic neighbour search for residue–lipid contacts."""

import mdtraj as md
import numpy as np
from scipy.spatial import cKDTree


# Below this many atom pairs per frame, tree construction can cost more than exhaustive distances.
_MIN_ATOM_PAIRS = 100_000
_MAX_CANDIDATES = 1_000_000


def periodic_contacts(traj, residue_atoms, lipid_atoms, lipid_boundaries, cutoffs):
    """Return the same contact records as _batch_contacts, or None to use exhaustive distances."""
    residue_sizes = [len(atoms) for atoms in residue_atoms]
    n_protein_atoms = sum(residue_sizes)
    n_pairs = n_protein_atoms * len(lipid_atoms)
    if (n_pairs < _MIN_ATOM_PAIRS or not all(residue_sizes) or not traj.n_frames
            or not np.all(np.isfinite(cutoffs)) or cutoffs[0] < 0):
        return None
    boxes = traj.unitcell_vectors
    if boxes is None or not np.all(np.isfinite(boxes)):
        return None
    boxes = boxes.astype(np.float64)
    # MDTraj selects its orthogonal kernel for the entire trajectory. Fall back near its angle
    # tolerance and for mixed boxes, where a single-frame call could use a different kernel.
    tilted = np.any(np.tril(boxes, k=-1) != 0, axis=(1, 2))
    clearly_tilted = np.any(np.abs(traj.unitcell_angles - 90) > 0.01, axis=1)
    if np.any(tilted) and not np.all(clearly_tilted):
        return None
    singular_values = np.linalg.svd(boxes, compute_uv=False)
    if np.any(singular_values[:, 0] > 8 * singular_values[:, -1]) or np.any(singular_values[:, -1] <= 0):
        return None

    n_lipids = len(lipid_boundaries) - 1
    atom_ids = np.concatenate([*residue_atoms, lipid_atoms])
    residue_ids = np.repeat(np.arange(len(residue_atoms)), residue_sizes)
    lipid_ids = np.repeat(np.arange(n_lipids), np.diff(lipid_boundaries))
    inverses = np.linalg.inv(boxes)
    keys_by_frame, distances_by_frame = [], []
    for frame_id, (inverse, scales) in enumerate(zip(inverses, singular_values)):
        coordinates = traj.xyz[frame_id, atom_ids].astype(np.float64)
        if not np.all(np.isfinite(coordinates)):
            return None
        fractional = coordinates @ inverse
        # Leave unusually far unwrapped coordinates to the original float32 distance calculation.
        if np.max(np.abs(fractional)) > 32:
            return None
        # A Cartesian separation r has fractional norm <= r / s_min. Wrapping on the unit torus
        # can only shorten the fractional separation. Pad the radius for MDTraj's float32 arithmetic.
        scale = max(np.max(np.abs(coordinates)), scales[0])
        padding = 64 * np.finfo(np.float32).eps * scale
        radius = (cutoffs[1] + padding) / scales[-1]
        if radius >= 0.25:
            return None
        points = np.minimum(fractional % 1, np.nextafter(1.0, 0.0))
        protein = cKDTree(points[:n_protein_atoms], boxsize=1)
        lipids = cKDTree(points[n_protein_atoms:], boxsize=1)
        if n_pairs > _MAX_CANDIDATES and protein.count_neighbors(lipids, radius) > _MAX_CANDIDATES:
            return None
        neighbours = protein.query_ball_tree(lipids, radius)
        protein_indices = np.repeat(np.arange(n_protein_atoms), [len(ids) for ids in neighbours])
        if not len(protein_indices):
            continue
        lipid_indices = np.fromiter((idx for ids in neighbours for idx in ids), dtype=np.intp,
                                    count=len(protein_indices))
        pairs = np.column_stack((atom_ids[protein_indices], lipid_atoms[lipid_indices]))
        frame = traj.slice(slice(frame_id, frame_id + 1), copy=False)
        distances = md.compute_distances(frame, pairs, periodic=True, opt=True)[0]
        within_cutoff = distances <= cutoffs[1]
        residue_lipid_ids = (residue_ids[protein_indices[within_cutoff]] * n_lipids
                             + lipid_ids[lipid_indices[within_cutoff]])
        unique_ids, groups = np.unique(residue_lipid_ids, return_inverse=True)
        minima = np.full(len(unique_ids), np.inf, dtype=distances.dtype)
        np.minimum.at(minima, groups, distances[within_cutoff])
        keys_by_frame.append(unique_ids * traj.n_frames + frame_id)
        distances_by_frame.append(minima)

    if keys_by_frame:
        keys = np.concatenate(keys_by_frame)
        order = keys.argsort()
        keys = keys[order]
        distances = np.concatenate(distances_by_frame)[order]
    else:
        keys = np.empty(0, dtype=np.intp)
        distances = np.empty(0, dtype=np.float32)

    # Match the exhaustive path's residue, lipid and frame ordering without a dense matrix.
    per_residue = np.searchsorted(keys, np.arange(len(residue_atoms) + 1) * n_lipids * traj.n_frames)
    results = []
    for start, end in zip(per_residue[:-1], per_residue[1:]):
        lipid, frame = np.divmod(keys[start:end], traj.n_frames)
        lipid %= n_lipids
        dist = distances[start:end]
        low = dist <= cutoffs[0]
        contact_high = [[] for _ in range(traj.n_frames)]
        contact_low = [[] for _ in range(traj.n_frames)]
        for frame_id, lipid_id in zip(frame, lipid):
            contact_high[frame_id].append(lipid_id)
        for frame_id, lipid_id in zip(frame[low], lipid[low]):
            contact_low[frame_id].append(lipid_id)
        results.append((contact_low, contact_high, frame[low], lipid[low], dist[low]))
    return results
