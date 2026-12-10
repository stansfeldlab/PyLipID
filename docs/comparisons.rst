Comparing repeats and lipid atom groups
=======================================

The interactive example in the :doc:`gallery` shows these comparisons
on a shared sequence from the two bundled cholesterol trajectories.

Sequence-logo colours
---------------------

Use the MemProtMD amino-acid palette for sequence logos:

.. code-block:: python

   analysis.plot_logo("Occupancy", color_scheme="memprotmd")

Colour identifies the amino-acid group. Letter height shows occupancy.

Repeat-level occupancy
----------------------

Pass the trajectories for a set of repeats to one PyLipID analysis. They
must use the same protein residue order. The occupancy table retains each
trajectory and each protein copy in separate rows. Occupancy is expressed as
a percentage of the sampled frames.

.. code-block:: python

   from pylipid.api import LipidInteraction

   trajectories = ["repeat_1.xtc", "repeat_2.xtc"]
   topology = "system.gro"
   cutoffs = [0.5, 0.8]  # nm
   analysis = LipidInteraction(
       trajectories, topfile_list=topology, lipid="CHOL", cutoffs=cutoffs
   )
   residues = analysis.occupancy_table()
   residues.to_csv("cholesterol-repeat-occupancy.csv", index=False)

If a trajectory contains multiple copies of the same protein, average
copies within each trajectory before calculating between-repeat spread:

.. code-block:: python

   repeat_means = residues.groupby(["Residue ID", "Trajectory Index"])["Occupancy (%)"].mean()
   summary = repeat_means.groupby(level="Residue ID").agg(["mean", "std", "size"])

For site occupancy, use the sites from the same analysis across all
repeats. Each site row includes its member residue IDs. The site value is
the percentage of frames with contact at any member residue. When comparing
sites from different analyses, match their member residues on a common
residue map before comparing occupancy.

.. code-block:: python

   sites = analysis.occupancy_table(level="site")
   sites.to_csv("cholesterol-site-occupancy.csv", index=False)

To rank sites by mean occupancy across repeats, add a separate display rank.
This preserves the site IDs used in saved results and pose files.

.. code-block:: python

   site_repeats = sites.groupby(["Binding Site ID", "Trajectory Index"])["Occupancy (%)"].mean()
   ranking = (site_repeats.groupby(level="Binding Site ID").mean()
              .sort_values(ascending=False, kind="stable")
              .rename("Mean Occupancy (%)").reset_index())
   ranking.insert(0, "Rank", range(1, len(ranking) + 1))

Headgroup and tail contacts
---------------------------

Give the atom or bead names from your topology. In this Martini cholesterol
example, compare the hydroxyl bead with the two tail beads. PyLipID
calculates each group's occupancy with the same trajectories, frame stride
and distance cutoffs.

.. code-block:: python

   from pylipid.api import compare_lipid_atom_groups

   groups = compare_lipid_atom_groups(
       trajectories,
       {"Hydroxyl": ["ROH"], "Tail": ["C1", "C2"]},
       topfile_list=topology,
       lipid="CHOL",
       cutoffs=cutoffs,
       num_cpus=1,
   )
   groups.to_csv("cholesterol-atom-group-occupancy.csv", index=False)

A residue can contact both groups in the same frame. Keep the occupancies
as separate measurements, and use residue IDs from the same protein
mapping to relate them to a binding site.
