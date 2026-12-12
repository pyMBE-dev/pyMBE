#
# Copyright (C) 2026 pyMBE-dev team
#
# This file is part of pyMBE.
#
# pyMBE is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# pyMBE is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.

# Import pyMBE and other libraries
import pyMBE
from pyMBE.lib.lattice import DiamondLattice
import numpy as np
import unittest as ut
import espressomd
import itertools

# Create an instance of the ESPResSo system
box_l=[10]*3
espresso_system = espressomd.System(box_l=box_l)
espresso_system.time_step = 0.002
espresso_system.cell_system.skin = 0.4


class Test(ut.TestCase):
    def setUp(self):
        espresso_system.part.clear()
        espresso_system.bonded_inter.clear()

    def define_templates(self, pmb):
        for name in ('A', 'B', 'C', 'D'):
            pmb.define_particle(name=name,
                z=0,
                sigma=0.4*pmb.units.nm,
                epsilon=1*pmb.units('reduced_energy'))

        self.periodic_dihedral_params = {
            'k': 5 * pmb.units('reduced_energy'),
            'phi_0': np.pi * pmb.units(''),
            'mult': 1,
        }

        self.periodic_dihedral_params_alt = {
            'k': 3 * pmb.units('reduced_energy'),
            'phi_0': np.pi / 2 * pmb.units(''),
            'mult': 2,
        }

        self.multi_term_dihedral_params = [
            {'k': 4 * pmb.units('reduced_energy'), 'phi_0': 0.0 * pmb.units(''), 'mult': 1},
            {'k': 2 * pmb.units('reduced_energy'), 'phi_0': np.pi * pmb.units(''), 'mult': 3},
        ]

        self.harmonic_bond_params = {
            'r_0': 0.4 * pmb.units.nm,
            'k': 400 * pmb.units('reduced_energy / reduced_length**2'),
        }

    def get_dihedral_objects(self, particle_id2):
        """
        Returns the list of dihedral interaction objects stored in ESPResSo for a
        given second particle. Dihedral bonds are added to the second particle of
        the quadruplet in ESPResSo and carry three partner particles (tuple arity 4).
        """
        bonds = espresso_system.part.by_id(particle_id2).bonds
        dihedral_objects = []
        for bond_tuple in bonds:
            if len(bond_tuple) == 4:
                dihedral_objects.append(bond_tuple[0])
        return dihedral_objects

    def check_dihedral_setup(self, dihedral_objects, input_terms):
        """
        Checks that pyMBE sets up the dihedral interaction objects correctly.
        pyMBE takes GROMACS type 1 parameters; the ESPResSo phase is phi_0 + pi.

        Args:
            dihedral_objects: list of ESPResSo dihedral interaction objects.
            input_terms('list[dict]'): list of the term dictionaries passed to pyMBE.
        """
        self.assertEqual(len(dihedral_objects), len(input_terms),
                         msg="pyMBE did not register one ESPResSo Dihedral object per term")
        for dihedral_object in dihedral_objects:
            self.assertIn("dihedral", str(type(dihedral_object)).lower(),
                          msg="pyMBE does not store the correct type of dihedral interaction")
        actual = sorted((d.get_params()['bend'],
                         d.get_params()['mult'],
                         round(d.get_params()['phase'], 10)) for d in dihedral_objects)
        expected = sorted((term['k'].m_as('reduced_energy'),
                           int(term['mult']),
                           round(float(term["phi_0"].magnitude) + np.pi, 10)) for term in input_terms)
        for (b_a, m_a, p_a), (b_e, m_e, p_e) in zip(actual, expected):
            np.testing.assert_almost_equal(actual=b_a, desired=b_e)
            self.assertEqual(m_a, m_e)
            np.testing.assert_almost_equal(actual=p_a, desired=p_e)

    def build_linear_chain(self, pmb):
        """Create particles A-B-C-D and the three backbone bonds."""
        pids = []
        for name in ('A', 'B', 'C', 'D'):
            pids.append(pmb.create_particle(name=name,
                                            box_l=box_l,
                                            number_of_particles=1)[0])
        pmb.create_bond(particle_id1=pids[0], particle_id2=pids[1])
        pmb.create_bond(particle_id1=pids[1], particle_id2=pids[2])
        pmb.create_bond(particle_id1=pids[2], particle_id2=pids[3])
        return pids

    def test_dihedral_setup_periodic(self):
        """
        Unit test to check the setup of a periodic dihedral potential in pyMBE.
        """
        pmb = pyMBE.pymbe_library(seed=42)
        self.define_templates(pmb)

        pmb.define_bond(bond_type="harmonic",
                        bond_parameters=self.harmonic_bond_params,
                        particle_pairs=[['A', 'B'], ['B', 'C'], ['C', 'D']])
        pmb.define_dihedral_potential(dihedral_type="periodic",
                                     dihedral_parameters=self.periodic_dihedral_params,
                                     particle_quadruplets=[('A', 'B', 'C', 'D')])

        pids = self.build_linear_chain(pmb)
        pmb.create_dihedral_potential(particle_id1=pids[0],
                                      particle_id2=pids[1],
                                      particle_id3=pids[2],
                                      particle_id4=pids[3])
        pmb.set_simulation_engine(espresso_system)
        pmb.add_instances_to_engine()

        dihedral_objects = self.get_dihedral_objects(particle_id2=pids[1])
        self.assertEqual(len(dihedral_objects), 1, "No dihedral object found on the first particle")
        self.check_dihedral_setup(dihedral_objects=dihedral_objects,
                                  input_terms=[self.periodic_dihedral_params])

        for inst_id in pids:
            pmb.delete_instances_in_system(instance_id=inst_id,
                                           pmb_type="particle")
        pmb.db.delete_templates(pmb_type="dihedral")
        pmb.db.delete_templates(pmb_type="bond")

    def test_multi_term_dihedral(self):
        """
        Unit test to check that a multi-term dihedral registers one ESPResSo
        Dihedral object per term, all attached to the same quadruplet.
        """
        pmb = pyMBE.pymbe_library(seed=42)
        self.define_templates(pmb)

        pmb.define_bond(bond_type="harmonic",
                        bond_parameters=self.harmonic_bond_params,
                        particle_pairs=[['A', 'B'], ['B', 'C'], ['C', 'D']])
        pmb.define_dihedral_potential(dihedral_type="periodic",
                                     dihedral_parameters=self.multi_term_dihedral_params,
                                     particle_quadruplets=[('A', 'B', 'C', 'D')])

        pids = self.build_linear_chain(pmb)
        pmb.create_dihedral_potential(particle_id1=pids[0],
                                      particle_id2=pids[1],
                                      particle_id3=pids[2],
                                      particle_id4=pids[3])
        pmb.set_simulation_engine(espresso_system)
        pmb.add_instances_to_engine()

        dihedral_objects = self.get_dihedral_objects(particle_id2=pids[1])
        self.assertEqual(len(dihedral_objects), 2, "Expected two Dihedral objects for a two-term dihedral")
        self.check_dihedral_setup(dihedral_objects=dihedral_objects,
                                  input_terms=self.multi_term_dihedral_params)
        self.assertEqual(len(pmb.get_instances_df(pmb_type="dihedral")), 1)

        for inst_id in pids:
            pmb.delete_instances_in_system(instance_id=inst_id,
                                           pmb_type="particle")
        pmb.db.delete_templates(pmb_type="dihedral")
        pmb.db.delete_templates(pmb_type="bond")

    def test_dihedral_instance_reuses_cached_object(self):
        """
        Test that cached ESPResSo dihedral interactions are reused for the same template.
        """
        pmb = pyMBE.pymbe_library(seed=42)
        self.define_templates(pmb)

        pmb.define_dihedral_potential(dihedral_type="periodic",
                                     dihedral_parameters=self.periodic_dihedral_params,
                                     particle_quadruplets=[('A', 'B', 'C', 'D')])
        dihedral_template = pmb.get_dihedral_template(name1="A", name2="B", name3="C", name4="D")

        pmb.set_simulation_engine(espresso_system)
        first = pmb.simulation_engine._get_dihedral_instance(dihedral_template=dihedral_template)
        second = pmb.simulation_engine._get_dihedral_instance(dihedral_template=dihedral_template)

        self.assertIs(first, second)
        self.assertEqual(len(pmb.db.espresso_dihedral_instances), 1)

        pmb.db.delete_templates(pmb_type="dihedral")

    def test_default_dihedral(self):
        """
        Unit test to check the setup of a default dihedral potential.
        """
        pmb = pyMBE.pymbe_library(seed=42)
        self.define_templates(pmb)

        pmb.define_bond(bond_type="harmonic",
                        bond_parameters=self.harmonic_bond_params,
                        particle_pairs=[['A', 'B'], ['B', 'C'], ['C', 'D']])
        pmb.define_default_dihedral_potential(dihedral_type="periodic",
                                             dihedral_parameters=self.periodic_dihedral_params)

        pids = self.build_linear_chain(pmb)
        pmb.create_dihedral_potential(particle_id1=pids[0],
                                      particle_id2=pids[1],
                                      particle_id3=pids[2],
                                      particle_id4=pids[3],
                                      use_default_dihedral=True)
        pmb.set_simulation_engine(espresso_system)
        pmb.add_instances_to_engine()

        dihedral_objects = self.get_dihedral_objects(particle_id2=pids[1])
        self.assertEqual(len(dihedral_objects), 1)
        self.check_dihedral_setup(dihedral_objects=dihedral_objects,
                                  input_terms=[self.periodic_dihedral_params])

        for inst_id in pids:
            pmb.delete_instances_in_system(instance_id=inst_id,
                                           pmb_type="particle")
        pmb.db.delete_templates(pmb_type="dihedral")
        pmb.db.delete_templates(pmb_type="bond")

    def test_specific_dihedral_over_default(self):
        """
        Test that a specific dihedral template is preferred over the default.
        """
        pmb = pyMBE.pymbe_library(seed=42)
        self.define_templates(pmb)

        pmb.define_bond(bond_type="harmonic",
                        bond_parameters=self.harmonic_bond_params,
                        particle_pairs=[['A', 'B'], ['B', 'C'], ['C', 'D']])
        pmb.define_default_dihedral_potential(dihedral_type="periodic",
                                             dihedral_parameters=self.periodic_dihedral_params_alt)
        pmb.define_dihedral_potential(dihedral_type="periodic",
                                     dihedral_parameters=self.periodic_dihedral_params,
                                     particle_quadruplets=[('A', 'B', 'C', 'D')])

        pids = self.build_linear_chain(pmb)
        pmb.create_dihedral_potential(particle_id1=pids[0],
                                      particle_id2=pids[1],
                                      particle_id3=pids[2],
                                      particle_id4=pids[3],
                                      use_default_dihedral=True)
        pmb.set_simulation_engine(espresso_system)
        pmb.add_instances_to_engine()

        dihedral_objects = self.get_dihedral_objects(particle_id2=pids[1])
        self.check_dihedral_setup(dihedral_objects=dihedral_objects,
                                  input_terms=[self.periodic_dihedral_params])

        for inst_id in pids:
            pmb.delete_instances_in_system(instance_id=inst_id,
                                           pmb_type="particle")
        pmb.db.delete_templates(pmb_type="dihedral")
        pmb.db.delete_templates(pmb_type="bond")

    def test_dihedral_raised_exceptions(self):
        """
        Unit test to check that dihedral-related methods raise the correct exceptions.
        """
        pmb = pyMBE.pymbe_library(seed=42)
        self.define_templates(pmb)

        for callback in [pmb.define_dihedral_potential, pmb.define_default_dihedral_potential]:
            with self.subTest(msg=f'using method {callback.__qualname__}()'):
                self.check_dihedral_exceptions(callback, pmb)

    def check_dihedral_exceptions(self, callback, pmb):
        good_term = {'k': 5 * pmb.units('reduced_energy'),
                     'phi_0': np.pi * pmb.units(''),
                     'mult': 1}

        def call(dihedral_type, dihedral_parameters):
            kwargs = {"dihedral_type": dihedral_type,
                      "dihedral_parameters": dihedral_parameters}
            if callback == pmb.define_dihedral_potential:
                kwargs["particle_quadruplets"] = [('A', 'B', 'C', 'D')]
            return kwargs

        # unknown dihedral type
        np.testing.assert_raises(NotImplementedError, callback,
                                 **call('quartic', good_term))
        # tabulated is reserved but not implemented yet
        np.testing.assert_raises(NotImplementedError, callback,
                                 **call('tabulated', good_term))
        # missing k
        np.testing.assert_raises(ValueError, callback,
                                 **call('periodic', {'phi_0': np.pi * pmb.units(''), 'mult': 1}))
        # missing phi_0
        np.testing.assert_raises(ValueError, callback,
                                 **call('periodic', {'k': 5 * pmb.units('reduced_energy'), 'mult': 1}))
        # missing mult
        np.testing.assert_raises(ValueError, callback,
                                 **call('periodic', {'k': 5 * pmb.units('reduced_energy'),
                                                     'phi_0': np.pi * pmb.units('')}))
        # mult must be a positive integer
        for bad_mult in (0, -1, 1.5):
            np.testing.assert_raises(ValueError, callback,
                                     **call('periodic', {'k': 5 * pmb.units('reduced_energy'),
                                                         'phi_0': np.pi * pmb.units(''),
                                                         'mult': bad_mult}))
        # duplicate quadruplet in define_dihedral_potential
        if callback == pmb.define_dihedral_potential:
            np.testing.assert_raises(RuntimeError,
                                     pmb.define_dihedral_potential,
                                     dihedral_type="periodic",
                                     dihedral_parameters=good_term,
                                     particle_quadruplets=[('A', 'B', 'C', 'D'),
                                                           ('D', 'C', 'B', 'A')])

    def test_sanity_get_dihedral_template(self):
        """
        Tests that get_dihedral_template raises ValueError when no template is found.
        """
        pmb = pyMBE.pymbe_library(seed=51)
        np.testing.assert_raises(ValueError,
                                 pmb.get_dihedral_template,
                                 name1="W", name2="X", name3="Y", name4="Z")

    def test_canonical_dihedral_name(self):
        """
        Test that dihedral names are canonical (invariant under full reversal).
        """
        pmb = pyMBE.pymbe_library(seed=42)
        self.define_templates(pmb)

        pmb.define_dihedral_potential(dihedral_type="periodic",
                                     dihedral_parameters=self.periodic_dihedral_params,
                                     particle_quadruplets=[('D', 'C', 'B', 'A')])

        tpl = pmb.get_dihedral_template(name1="A", name2="B", name3="C", name4="D")
        self.assertEqual(tpl.name, "A-B-C-D")
        tpl2 = pmb.get_dihedral_template(name1="D", name2="C", name3="B", name4="A")
        self.assertEqual(tpl2.name, "A-B-C-D")

        pmb.db.delete_templates(pmb_type="dihedral")

    def test_dihedral_without_bonds_raises_error(self):
        """
        Test that creating a dihedral without bonds between the particles raises a ValueError.
        """
        pmb = pyMBE.pymbe_library(seed=42)
        self.define_templates(pmb)

        pmb.define_dihedral_potential(dihedral_type="periodic",
                                     dihedral_parameters=self.periodic_dihedral_params,
                                     particle_quadruplets=[('A', 'B', 'C', 'D')])

        pids = []
        for name in ('A', 'B', 'C', 'D'):
            pids.append(pmb.create_particle(name=name,
                                            box_l=box_l,
                                            number_of_particles=1)[0])
        pmb.set_simulation_engine(espresso_system)
        pmb.add_instances_to_engine()
        with self.assertRaises(ValueError):
            pmb.create_dihedral_potential(particle_id1=pids[0],
                                          particle_id2=pids[1],
                                          particle_id3=pids[2],
                                          particle_id4=pids[3])

        for inst_id in pids:
            pmb.delete_instances_in_system(instance_id=inst_id,
                                           pmb_type="particle")
        pmb.db.delete_templates(pmb_type="dihedral")

    def test_dihedral_with_partial_bonds_raises_error(self):
        """
        Test that creating a dihedral with a missing bond in the i-j-k-l chain raises a ValueError.
        """
        pmb = pyMBE.pymbe_library(seed=42)
        self.define_templates(pmb)

        pmb.define_bond(bond_type="harmonic",
                        bond_parameters=self.harmonic_bond_params,
                        particle_pairs=[['A', 'B'], ['B', 'C']])
        pmb.define_dihedral_potential(dihedral_type="periodic",
                                     dihedral_parameters=self.periodic_dihedral_params,
                                     particle_quadruplets=[('A', 'B', 'C', 'D')])

        pids = []
        for name in ('A', 'B', 'C', 'D'):
            pids.append(pmb.create_particle(name=name,
                                            box_l=box_l,
                                            number_of_particles=1)[0])
        pmb.create_bond(particle_id1=pids[0], particle_id2=pids[1])
        pmb.create_bond(particle_id1=pids[1], particle_id2=pids[2])
        pmb.set_simulation_engine(espresso_system)
        pmb.add_instances_to_engine()
        with self.assertRaises(ValueError):
            pmb.create_dihedral_potential(particle_id1=pids[0],
                                          particle_id2=pids[1],
                                          particle_id3=pids[2],
                                          particle_id4=pids[3])

        for inst_id in pids:
            pmb.delete_instances_in_system(instance_id=inst_id,
                                           pmb_type="particle")
        pmb.db.delete_templates(pmb_type="dihedral")
        pmb.db.delete_templates(pmb_type="bond")

    def test_generate_dihedrals_for_entity_without_particles_returns(self):
        """
        Test that auto-generating dihedrals for an empty entity returns without changes.
        """
        pmb = pyMBE.pymbe_library(seed=42)
        self.define_templates(pmb)

        pmb._generate_dihedrals_for_entity(entity_id=999,
                                           entity_id_col="residue_id")
        self.assertEqual(len(pmb.get_instances_df(pmb_type="dihedral")), 0)

    def test_generate_dihedrals_for_entity_creates_dihedral_from_bonds(self):
        """
        Test that auto-generating dihedrals creates one dihedral from a bonded quadruplet.
        """
        pmb = pyMBE.pymbe_library(seed=42)
        self.define_templates(pmb)

        pmb.define_bond(bond_type="harmonic",
                        bond_parameters=self.harmonic_bond_params,
                        particle_pairs=[['A', 'B'], ['B', 'C'], ['C', 'D']])
        pmb.define_dihedral_potential(dihedral_type="periodic",
                                     dihedral_parameters=self.periodic_dihedral_params,
                                     particle_quadruplets=[('A', 'B', 'C', 'D')])

        pids = self.build_linear_chain(pmb)
        for particle_id in pids:
            pmb.db._update_instance(instance_id=particle_id,
                                    pmb_type="particle",
                                    attribute="residue_id",
                                    value=0)

        pmb._generate_dihedrals_for_entity(entity_id=0,
                                           entity_id_col="residue_id")
        pmb.set_simulation_engine(espresso_system)
        pmb.add_instances_to_engine()

        dihedral_objects = self.get_dihedral_objects(particle_id2=pids[1])
        self.assertEqual(len(dihedral_objects), 1)
        self.assertEqual(len(pmb.get_instances_df(pmb_type="dihedral")), 1)

        for inst_id in pids:
            pmb.delete_instances_in_system(instance_id=inst_id,
                                           pmb_type="particle")
        pmb.db.delete_templates(pmb_type="dihedral")
        pmb.db.delete_templates(pmb_type="bond")

    def test_generate_dihedrals_for_entity_skips_missing_templates(self):
        """
        Test that auto-generating dihedrals skips bonded quadruplets without a matching template.
        """
        pmb = pyMBE.pymbe_library(seed=42)
        self.define_templates(pmb)

        pmb.define_bond(bond_type="harmonic",
                        bond_parameters=self.harmonic_bond_params,
                        particle_pairs=[['A', 'B'], ['B', 'C'], ['C', 'D']])

        pids = self.build_linear_chain(pmb)
        for particle_id in pids:
            pmb.db._update_instance(instance_id=particle_id,
                                    pmb_type="particle",
                                    attribute="residue_id",
                                    value=0)
        pmb.set_simulation_engine(espresso_system)
        pmb.add_instances_to_engine()
        pmb._generate_dihedrals_for_entity(entity_id=0,
                                           entity_id_col="residue_id")

        self.assertEqual(len(self.get_dihedral_objects(particle_id2=pids[1])), 0)
        self.assertEqual(len(pmb.get_instances_df(pmb_type="dihedral")), 0)

        for inst_id in pids:
            pmb.delete_instances_in_system(instance_id=inst_id,
                                           pmb_type="particle")
        pmb.db.delete_templates(pmb_type="bond")

    def test_create_molecule_with_gen_dihedral_generates_dihedrals(self):
        """
        Test that create_molecule generates backbone dihedrals automatically when gen_dihedral is enabled.
        """
        pmb = pyMBE.pymbe_library(seed=42)
        self.define_templates(pmb)

        pmb.define_bond(bond_type="harmonic",
                        bond_parameters=self.harmonic_bond_params,
                        particle_pairs=[['A', 'B'], ['B', 'C'], ['C', 'D']])
        pmb.define_dihedral_potential(dihedral_type="periodic",
                                     dihedral_parameters=self.periodic_dihedral_params,
                                     particle_quadruplets=[('A', 'B', 'C', 'D')])
        pmb.define_residue(name="R_A", central_bead="A", side_chains=[])
        pmb.define_residue(name="R_B", central_bead="B", side_chains=[])
        pmb.define_residue(name="R_C", central_bead="C", side_chains=[])
        pmb.define_residue(name="R_D", central_bead="D", side_chains=[])
        pmb.define_molecule(name="M_dihedral",
                            residue_list=["R_A", "R_B", "R_C", "R_D"])

        molecule_ids = pmb.create_molecule(name="M_dihedral",
                                           number_of_molecules=1,
                                           box_l=box_l,
                                           backbone_vector=[1.0, 0.0, 0.0],
                                           gen_dihedral=True)
        pmb.set_simulation_engine(espresso_system)
        pmb.add_instances_to_engine()

        self.assertEqual(len(pmb.get_instances_df(pmb_type="dihedral")), 1)

        pmb.delete_instances_in_system(instance_id=molecule_ids[0],
                                       pmb_type="molecule")
        pmb.db.delete_templates(pmb_type="dihedral")
        pmb.db.delete_templates(pmb_type="bond")

    def test_create_nested_residue_with_gen_dihedral_generates_dihedrals(self):
        """
        Test that create_residue generates the dihedral of a chain A-B-C-D formed by nested residues.
        """
        pmb = pyMBE.pymbe_library(seed=42)
        self.define_templates(pmb)

        pmb.define_bond(bond_type="harmonic",
                        bond_parameters=self.harmonic_bond_params,
                        particle_pairs=[['A', 'B'], ['B', 'C'], ['C', 'D']])
        pmb.define_default_dihedral_potential(dihedral_type="periodic",
                                              dihedral_parameters=self.periodic_dihedral_params)
        pmb.define_residue(name="R3", central_bead="C", side_chains=["D"])
        pmb.define_residue(name="R2", central_bead="B", side_chains=["R3"])
        pmb.define_residue(name="R1", central_bead="A", side_chains=["R2"])

        residue_ids = pmb.create_residue(name="R1",
                                         box_l=box_l,
                                         gen_dihedral=True)
        pmb.set_simulation_engine(espresso_system)
        pmb.add_instances_to_engine()

        self.assertEqual(len(pmb.get_instances_df(pmb_type="dihedral")), 1)
        n_engine_dihedrals = sum(1 for particle in espresso_system.part.all()
                                 for bond in particle.bonds if len(bond) == 4)
        self.assertEqual(n_engine_dihedrals, 1)

        pmb.delete_instances_in_system(instance_id=residue_ids,
                                       pmb_type="residue")
        pmb.db.delete_templates(pmb_type="dihedral")
        pmb.db.delete_templates(pmb_type="bond")

    def build_hydrogel(self, mpc, junction_quadruplets):
        """
        Builds a diamond hydrogel with chains of C beads and N crosslinkers using gen_dihedral=True.
        A default dihedral is always defined; junction_quadruplets get explicit templates.
        Returns (pmb, names of the particles of every generated dihedral, number of chains).
        """
        pmb = pyMBE.pymbe_library(seed=42)
        bond_length = 0.355 * pmb.units.nm
        pmb.define_particle(name="N", sigma=bond_length, epsilon=1 * pmb.units("reduced_energy"))
        pmb.define_particle(name="C", sigma=bond_length, epsilon=1 * pmb.units("reduced_energy"))
        pmb.define_residue(name="Res", central_bead="C", side_chains=[])
        pmb.define_molecule(name="chain", residue_list=["Res"] * mpc)
        pmb.define_bond(bond_type="harmonic",
                        bond_parameters={"r_0": bond_length,
                                         "k": 400 * pmb.units("reduced_energy / reduced_length**2")},
                        particle_pairs=[["C", "C"], ["C", "N"]])
        parameters = {'k': 5 * pmb.units('reduced_energy'),
                      'phi_0': np.pi * pmb.units(''),
                      'mult': 1}
        pmb.define_default_dihedral_potential(dihedral_type="periodic",
                                              dihedral_parameters=parameters)
        if junction_quadruplets:
            pmb.define_dihedral_potential(dihedral_type="periodic",
                                          dihedral_parameters=parameters,
                                          particle_quadruplets=junction_quadruplets)
        lattice = DiamondLattice(mpc, bond_length)
        hydrogel_box_l = [lattice.box_l] * 3
        espresso_system.box_l = hydrogel_box_l
        pmb.initialize_lattice_builder(lattice)
        node_topology = [{"particle_name": "N", "lattice_index": index} for index in lattice.indices]
        chain_topology = [{"node_start": str(lattice.indices[connectivity[0]]),
                           "node_end": str(lattice.indices[connectivity[1]]),
                           "molecule_name": "chain"} for connectivity in lattice.connectivity]
        pmb.define_hydrogel("gel", node_topology, chain_topology)
        pmb.create_hydrogel("gel", hydrogel_box_l, gen_dihedral=True)
        particle_names = {pid: inst.name for pid, inst in pmb.db.get_instances(pmb_type="particle").items()}
        names = [tuple(particle_names[getattr(dihedral, f"particle_id{i}")] for i in (1, 2, 3, 4))
                 for dihedral in pmb.db.get_instances(pmb_type="dihedral").values()]
        return pmb, names, len(lattice.connectivity)

    def test_create_hydrogel_without_crosslinker_templates_generates_chain_dihedrals(self):
        """
        Without explicit crosslinker templates, only the mpc-3 dihedrals internal to every chain are
        generated, even if a default dihedral is defined.
        """
        mpc = 5
        try:
            with self.assertLogs(level="WARNING"):
                _, names, n_chains = self.build_hydrogel(mpc, junction_quadruplets=[])
            self.assertEqual(names, [("C", "C", "C", "C")] * (n_chains * (mpc - 3)))
        finally:
            espresso_system.box_l = box_l

    def test_create_hydrogel_with_crosslinker_templates_generates_all_dihedrals(self):
        """
        With templates for every crosslinker quadruplet of the diamond lattice (8 crosslinkers of
        functionality 4, 16 chains), all of them are generated and added to ESPResSo:
        NCCC: 2 per chain; CNCC: each of the 6 chain pairs of a crosslinker, extended on either side.
        """
        mpc = 5
        try:
            pmb, names, n_chains = self.build_hydrogel(mpc, junction_quadruplets=[('N', 'C', 'C', 'C'),
                                                                                  ('C', 'N', 'C', 'C')])
            n_nodes = n_chains // 2
            self.assertEqual(names.count(("C", "C", "C", "C")), n_chains * (mpc - 3))
            self.assertEqual(sum("N" in quad and quad.index("N") in (0, 3) for quad in names), 2 * n_chains)
            self.assertEqual(sum("N" in quad and quad.index("N") in (1, 2) for quad in names), 12 * n_nodes)
            self.assertEqual(len(names), n_chains * (mpc - 1) + 12 * n_nodes)
            pmb.set_simulation_engine(espresso_system)
            pmb.add_instances_to_engine()
            n_engine_dihedrals = sum(1 for particle in espresso_system.part.all()
                                     for bond in particle.bonds if len(bond) == 4)
            self.assertEqual(n_engine_dihedrals, len(names))
        finally:
            espresso_system.part.clear()
            espresso_system.bonded_inter.clear()
            espresso_system.box_l = box_l

    def test_create_hydrogel_with_partial_crosslinker_templates_raises_error(self):
        """Defining only some of the crosslinker dihedrals is an error."""
        try:
            with self.assertRaisesRegex(ValueError, "Missing definitions"):
                self.build_hydrogel(5, junction_quadruplets=[('N', 'C', 'C', 'C')])
        finally:
            espresso_system.box_l = box_l


def iupac_dihedral(p1, p2, p3, p4):
    """
    Independent reference for the dihedral angle of the quadruplet p1-p2-p3-p4
    in the IUPAC/GROMACS convention: phi = 0 for cis, |phi| = pi for trans, and phi > 0
    when, looking along p2 -> p3, the p1 side must be rotated clockwise to eclipse p4.

    Returns:
        ('float'): The dihedral angle in (-pi, pi].
    """
    b1, b2, b3 = p2 - p1, p3 - p2, p4 - p3
    n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
    m1 = np.cross(n1, b2 / np.linalg.norm(b2))
    return np.arctan2(-np.dot(m1, n2), np.dot(n1, n2))


class DihedralPhysicsTest(ut.TestCase):
    """
    Checks that the periodic dihedral that pyMBE sets up in ESPResSo reproduces the
    GROMACS proper dihedral V = k*[1 + cos(n*phi - phi_0)], including its sign
    convention. Forces, momentum conservation, integration and periodic images
    are tested by ESPResSo itself and are not repeated here.
    """
    K = 5.0
    TERMS = [(1, 0.0), (1, np.pi / 3), (2, np.pi / 6), (3, 2 * np.pi / 3), (3, np.pi)]  # (mult, phi_0)
    THETAS = np.pi * np.array([-5/6, -2/3, -1/2, -1/3, -1/6, 0, 1/6, 1/3, 1/2, 2/3, 5/6])

    def setUp(self):
        espresso_system.part.clear()
        espresso_system.bonded_inter.clear()

    def build(self, n, phi_0):
        """
        Builds A-B-C-D with harmonic backbone bonds and a one-term dihedral
        and returns (pmb, pids, r_0 in reduced units).
        """
        pmb = pyMBE.pymbe_library(seed=42)
        for name in ('A', 'B', 'C', 'D'):
            pmb.define_particle(name=name, z=0, sigma=0.4 * pmb.units.nm,
                                epsilon=1 * pmb.units('reduced_energy'))
        r_0 = 0.4 * pmb.units.nm
        pmb.define_bond(bond_type="harmonic",
                        bond_parameters={'r_0': r_0,
                                         'k': 400 * pmb.units('reduced_energy / reduced_length**2')},
                        particle_pairs=[['A', 'B'], ['B', 'C'], ['C', 'D']])
        pmb.define_dihedral_potential(
            dihedral_type="periodic",
            dihedral_parameters={'k': self.K * pmb.units('reduced_energy'),
                                 'phi_0': phi_0 * pmb.units(''),
                                 'mult': n},
            particle_quadruplets=[('A', 'B', 'C', 'D')])
        pids = [pmb.create_particle(name=name, box_l=box_l, number_of_particles=1)[0]
                for name in ('A', 'B', 'C', 'D')]
        for i in range(3):
            pmb.create_bond(particle_id1=pids[i], particle_id2=pids[i + 1])
        pmb.create_dihedral_potential(particle_id1=pids[0], particle_id2=pids[1],
                                      particle_id3=pids[2], particle_id4=pids[3])
        pmb.set_simulation_engine(espresso_system)
        pmb.add_instances_to_engine()
        return pmb, pids, r_0.m_as('reduced_length')

    @staticmethod
    def geometry(r_0, theta, alpha=0.55 * np.pi, beta=0.6 * np.pi, center=(5., 5., 5.)):
        """
        Positions of A, B, C, D with all three bond lengths exactly r_0 (so the harmonic
        bonds contribute no energy), built so that the IUPAC dihedral angle of A-B-C-D is theta.

        Args:
            r_0 ('float'): Bond length.
            theta ('float'): Dihedral angle of A-B-C-D in the IUPAC convention, i.e. the rotation of
                the C-D bond about the B->C axis relative to the cis arrangement (theta = 0).
                Range: (-pi, pi).
            alpha ('float'): Polar angle of the B->A bond with respect to the B->C axis, in (0, pi)
                exclusive so that A is not collinear with B-C (the bond angle A-B-C is pi - alpha).
            beta ('float'): Polar angle of the C->D bond with respect to the B->C axis, in (0, pi) exclusive
                so that D is not collinear with B-C.
            center ('tuple[float]'): Position of particle B.
        """
        B = np.array(center, dtype=float)
        C = B + r_0 * np.array([0., 0., 1.])
        A = B + r_0 * np.array([np.sin(alpha), 0., np.cos(alpha)])
        D = C + r_0 * np.array([np.sin(beta) * np.cos(theta), np.sin(beta) * np.sin(theta), np.cos(beta)])
        return np.array([A, B, C, D])

    def test_energy_matches_analytic_formula(self):
        """
        ESPResSo energy equals the GROMACS expression k*[1 + cos(n*theta - phi_0)] for several
        (n, phi_0) and dihedral angles theta. Since theta is imposed by construction (and checked
        against an independent IUPAC reference), this also tests the sign convention.
        """
        for n, phi_0 in self.TERMS:
            pmb, pids, r_0 = self.build(n, phi_0)
            for theta in self.THETAS:
                pos = self.geometry(r_0, theta)
                np.testing.assert_allclose(iupac_dihedral(*pos), theta, atol=1e-10)
                for pid, p in zip(pids, pos):
                    espresso_system.part.by_id(pid).pos = p
                espresso_system.integrator.run(0, recalc_forces=True)
                energy = espresso_system.analysis.energy()['bonded']
                np.testing.assert_allclose(energy, self.K * (1 + np.cos(n * theta - phi_0)),
                                           atol=1e-8, err_msg=f"n={n}, phi_0={phi_0}, theta={theta}")
            for pid in pids:
                pmb.delete_instances_in_system(instance_id=pid, pmb_type="particle")
            pmb.db.delete_templates(pmb_type="dihedral")
            pmb.db.delete_templates(pmb_type="bond")


class DihedralGenerationTest(ut.TestCase):
    """Checks that the automatic generation of dihedrals finds the torsions of a bond graph."""

    def count_generated_dihedrals(self, n_particles, bonds):
        """Builds a bonded graph with a default dihedral and returns the generated dihedral quadruplets."""
        pmb = pyMBE.pymbe_library(seed=42)
        pmb.define_particle(name='A', z=0, sigma=0.4 * pmb.units.nm, epsilon=1 * pmb.units('reduced_energy'))
        pmb.define_default_bond(bond_type="harmonic",
                                bond_parameters={'r_0': 0.4 * pmb.units.nm,
                                                 'k': 400 * pmb.units('reduced_energy / reduced_length**2')})
        pmb.define_default_dihedral_potential(dihedral_type="periodic",
                                              dihedral_parameters={'k': 5 * pmb.units('reduced_energy'),
                                                                   'phi_0': np.pi * pmb.units(''),
                                                                   'mult': 1})
        pids = pmb.create_particle(name='A', box_l=box_l, number_of_particles=n_particles)
        for i, j in bonds:
            pmb.create_bond(particle_id1=pids[i], particle_id2=pids[j], use_default_bond=True)
            pmb.db._update_instance(instance_id=pids[i], pmb_type="particle", attribute="residue_id", value=0)
            pmb.db._update_instance(instance_id=pids[j], pmb_type="particle", attribute="residue_id", value=0)
        pmb._generate_dihedrals_for_entity(entity_id=0, entity_id_col="residue_id")
        index = {pid: i for i, pid in enumerate(pids)}
        return [tuple(index[getattr(d, f"particle_id{k}")] for k in (1, 2, 3, 4))
                for d in pmb.db.get_instances(pmb_type="dihedral").values()]

    @staticmethod
    def reference_torsions(n_particles, bonds):
        """Independent count: simple 4-vertex paths over the bond graph, a path and its reverse being one torsion."""
        edges = {frozenset(b) for b in bonds}
        paths = {p for p in itertools.permutations(range(n_particles), 4)
                 if all(frozenset(p[i:i + 2]) in edges for i in range(3))}
        return {min(p, p[::-1]) for p in paths}

    def test_gen_dihedral_matches_graph_enumeration(self):
        """Auto-generation finds exactly the torsions of the bond graph: chain, branch, rings, K4."""
        topologies = {"linear chain of 6": (6, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5)]),
                      "branched": (5, [(0, 1), (1, 2), (2, 3), (2, 4)]),
                      "4-ring": (4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
                      "triangle (no torsion)": (3, [(0, 1), (1, 2), (2, 0)]),
                      "K4": (4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)])}
        for label, (n_particles, bonds) in topologies.items():
            found = self.count_generated_dihedrals(n_particles, bonds)
            reference = self.reference_torsions(n_particles, bonds)
            self.assertEqual(len(found), len(reference), msg=f"{label}: number of dihedrals")
            self.assertEqual({min(q, q[::-1]) for q in found}, reference, msg=f"{label}: quadruplets")


if __name__ == '__main__':
    ut.main()
