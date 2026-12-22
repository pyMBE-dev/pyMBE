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

import unittest as ut
import numpy as np
import tempfile, pydantic, pyMBE

# SPC/E water partial charges (elementary charge units)
# https://doi.org/10.1021/j100308a038
Z_OW = -0.8476 ## [e]
Z_HW = +0.4238 ## [e]


def get_z(pmb, particle_name):
    """
    Returns the charge stored in the database
    for the initial state of 'particle_name'.
    """
    tpl = pmb.db.get_template(pmb_type="particle", name=particle_name)
    state = pmb.db.get_template(pmb_type="particle_state", name=tpl.initial_state)
    return state.z

class Test(ut.TestCase):

    def setUp(self):
        """
        Generates a fresh pyMBE library before
        every test, for this test the values of
        sigma and epsilon are not importtant.
        """
        self.pmb = pyMBE.pymbe_library(seed=42)
        self.sigma = 1.0 * self.pmb.units.reduced_length
        self.epsilon = 1.0 * self.pmb.units.reduced_energy

    def define(self, name, z):
        self.pmb.define_particle(name=name, z=z,
                        sigma=self.sigma, epsilon=self.epsilon)

    def define_molecules(self):
        """
        Defines SPC/E water, (molecule)
        a charged polyampholyte
        monovalent counterions.
        """
        self.define("OW", Z_OW)
        self.define("HW", Z_HW)

        self.define("P1",  1)
        self.define("M1", -1)

        self.define("Na",  1)
        self.define("Cl", -1)

        self.pmb.define_residue(name="W", central_bead="OW", side_chains=["HW", "HW"])
        self.pmb.define_residue(name="Rp", central_bead="P1", side_chains=[])
        self.pmb.define_residue(name="Rm", central_bead="M1", side_chains=[])

        self.pmb.define_molecule(name="water", residue_list=["W"])
        self.pmb.define_molecule(name="polyampholyte", residue_list=["Rp"]*3 + ["Rm"]*2)

        k = 400 * self.pmb.units("reduced_energy / reduced_length**2") ## epsilon . sigma^{-2}
        r0 = 0.1 * self.pmb.units.reduced_length ## sigma
        self.pmb.define_default_bond(bond_type="harmonic", bond_parameters={"r_0": r0, "k": k})
        ## pyMBE now knows water and polyampholyte entities

    def define_half_charged_molecule(self):
        """
        Defines a molecule with charges +0.5, +0.5, -0.5, -0.5
        """
        self.define_molecules()
        self.define("Q+", 0.5)
        self.define("Q-", -0.5)
        self.pmb.define_residue(name="RQ",
                                central_bead="Q+",
                                side_chains=["Q+", "Q-", "Q-"])
        self.pmb.define_molecule(name="half_charged", residue_list=["RQ"])

    ## helper methods -------------------------------------
    def create(self, molecule_name, number_of_molecules=2):
        return self.pmb.create_molecule(name=molecule_name,
                                 number_of_molecules=number_of_molecules,
                                 box_l=[10, 10, 10], use_default_bond=True)

    def counterions(self, molecule_name, **kwargs):
        return self.pmb.create_counterions(object_name=molecule_name,
                                           cation_name="Na", anion_name="Cl",
                                           box_l=[10, 10, 10], **kwargs)
    def count(self, particle_name):
        return len(self.pmb.get_particle_id_map(object_name=particle_name)["all"])

    ## tests ----------------------------------------------
    def test_fractional_charge_is_stored(self):
        """
        A fractional charge is accepted
        and stored without rounding.
        """
        self.define("OW", Z_OW)
        self.define("HW", Z_HW)
        self.assertAlmostEqual(get_z(self.pmb, "OW"), Z_OW, places=12)
        self.assertAlmostEqual(get_z(self.pmb, "HW"), Z_HW, places=12)
        # SPC/E water is neutral: O + 2 H = 0
        net = get_z(self.pmb, "OW") + 2 * get_z(self.pmb, "HW")
        self.assertTrue(np.isclose(net, 0.0, rtol=0, atol=1e-12))

    def test_integer_charge_unchanged(self):
        """
        Integer charges keep their value,
        so existing workflows are not affected.
        """
        self.define("Na", 1)
        self.define("Cl", -1)
        self.assertEqual(get_z(self.pmb, "Na"), 1)
        self.assertEqual(get_z(self.pmb, "Cl"), -1)

    def test_non_finite_charge_rejected(self):
        """
        NaN and infinite charges are
        rejected by FiniteFloat.
        Pydantic's action
        """
        for i, bad in enumerate([float("nan"), float("inf"), float("-inf")]):
            with self.assertRaises(pydantic.ValidationError):
                self.define(f"bad{i}", bad)

    def test_database_round_trip(self):
        """
        Fractional charges survive
        saving and loading the database.
        """
        self.define("OW", Z_OW)
        with tempfile.TemporaryDirectory() as tmp:
            self.pmb.save_database(folder=tmp)
            pmb_new = pyMBE.pymbe_library(seed=42)
            pmb_new.load_database(folder=tmp)
        self.assertAlmostEqual(get_z(pmb_new, "OW"), Z_OW, places=12)

    def test_counterions_neutral_water(self):
        """
        With neutralize_net_charge=True,
        neutral water (molecule) with partial charges gets no counterions.
        """
        self.define_molecules()
        self.create("water", number_of_molecules=3)
        numbers = self.counterions("water", neutralize_net_charge=True)
        ## we expect getting no ion information.
        self.assertEqual(numbers, {"Na": 0, "Cl": 0})

    def test_counterions_partial_charges_default_raises(self):
        """
        By default, partial charges that are
        not a multiple of the counterion charge raise an error.
        """
        self.define_molecules()
        self.create("water", number_of_molecules=3)
        with self.assertRaises(ValueError):
            self.counterions("water")

    def test_counterions_integer_behavior_unchanged(self):
        """
        Default mode keeps the previous behavior; backward compatibility,
        net-charge mode only neutralizes the net charge.
        """
        self.define_molecules()
        # 2 molecules x (3 positive, 2 negative): +6 and -4 => net_cahrge +2
        self.create("polyampholyte")
        self.assertEqual(self.counterions("polyampholyte"), {"Na": 4, "Cl": 6})
        pmb_net = pyMBE.pymbe_library(seed=42)
        self.pmb = pmb_net
        self.define_molecules()
        self.create("polyampholyte")
        # net charge +2: only 2 anions
        self.assertEqual(
            self.counterions("polyampholyte", neutralize_net_charge=True), {"Na": 0, "Cl": 2})

    def test_added_salt_fractional_ions(self):
        """
        create_added_salt() creates whole numbers of fractional ions
        with zero total charge: 50 ion pairs of +0.5 and -1
        give 50 cations and 25 anions.
        """
        self.define("Na_half", 0.5)
        self.define("Cl", -1)
        c_salt = 0.05 * self.pmb.units("reduced_length**-3")  # 50 ion pairs in a 10x10x10 box
        self.pmb.create_added_salt(box_l=[10, 10, 10], cation_name="Na_half",
                                   anion_name="Cl", c_salt=c_salt)
        self.assertEqual(self.count("Na_half"), 50)
        self.assertEqual(self.count("Cl"), 25)

    def test_added_salt_no_neutral_combination_raises(self):
        """
        create_added_salt() raises an error if the ions cannot be
        combined into a neutral salt: 5 ion pairs of +0.5 and -1
        would need 2.5 anions.
        """
        self.define("Na_half", 0.5)
        self.define("Cl", -1)
        c_salt = 0.005 * self.pmb.units("reduced_length**-3")  # 5 ion pairs in a 10x10x10 box
        with self.assertRaises(ValueError):
            self.pmb.create_added_salt(box_l=[10, 10, 10], cation_name="Na_half",
                                       anion_name="Cl", c_salt=c_salt)

    def test_counterions_half_charges_separate_signs(self):
        """
        By default, fractional charges whose positive and negative sums are
        whole numbers get counterions: +0.5+0.5 -> 1 anion, -0.5-0.5 -> 1 cation.
        """
        self.define_half_charged_molecule()
        self.create("half_charged", number_of_molecules=1)
        self.assertEqual(self.counterions("half_charged"), {"Na": 1, "Cl": 1})

    def test_counterions_half_charges_net_charge(self):
        """
        With neutralize_net_charge=True, the same molecule
        (net charge 0) gets no counterions.
        """
        self.define_half_charged_molecule()
        self.create("half_charged", number_of_molecules=1)
        self.assertEqual(self.counterions("half_charged", neutralize_net_charge=True), {"Na": 0, "Cl": 0})

    def test_added_salt_calculated_concentration(self):
        """
        Checks that create_added_salt() returns the actual salt
        concentration after rounding the number of fractional ions.
        """
        self.define("Na_half", 0.5)
        self.define("Cl_half", -0.5)

        box_l = [10, 10, 10]
        volume = np.prod(box_l) * self.pmb.units("reduced_length**3")
        c_salt = 3.25 / volume

        c_salt_calculated = self.pmb.create_added_salt(
            box_l=box_l,
            cation_name="Na_half",
            anion_name="Cl_half",
            c_salt=c_salt
        )

        self.assertEqual(self.count("Na_half"), 2)
        self.assertEqual(self.count("Cl_half"), 2)

        expected_c_salt = 4 / volume

        self.assertAlmostEqual(
            c_salt_calculated.to("reduced_length**-3").magnitude,
            expected_c_salt.to("reduced_length**-3").magnitude
        )

if __name__ == "__main__":
    ut.main()
