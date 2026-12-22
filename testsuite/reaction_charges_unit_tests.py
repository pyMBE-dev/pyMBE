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

import re
import espressomd
import unittest as ut
import pyMBE

espresso_system = espressomd.System(box_l=[10, 10, 10])
ION_CHARGES = [("H", 1), ("OH", -1),
                 ("Na", 1), ("Cl", -1),
                 ("Ca", 2), ("SO4", -2),
                 ("Q+", 0.5), ("Q-", -0.5)]

class DummyReactionMethod:
    def __init__(self) -> None:
        self.reactions = []

    def add_reaction(self, **kwargs):
        self.reactions.append(kwargs)

class Test(ut.TestCase):
    def setUp(self) -> None:
        self.pmb = pyMBE.pymbe_library(seed=42)
        self.pmb.set_simulation_engine(espresso_system)
        self.c_salt = 0.1 * self.pmb.units.mol / self.pmb.units.L

        sigma = 1.0 * self.pmb.units("reduced_length")
        epsilon = 1.0 * self.pmb.units("reduced_energy")

        self.pmb.define_particle(name="A",
                                 sigma=sigma, epsilon=epsilon,
                                 acidity="acidic", pka=4)

        for name, charge in ION_CHARGES:
            self.pmb.define_particle(name=name, z=charge,
                                     sigma=sigma,epsilon=epsilon)

    def assert_charge_error(self, label, method, **kwargs):
        with self.assertRaisesRegex(ValueError, re.escape(f"{label} charge must be")):
            method(**kwargs)
    # tests
    def test_cpH_requires_monovalent_counter_ion(self):
        """
        setup_cpH() raises an error if the counter ion is not +1,
        before any reaction is registered.
        """
        for counter_ion in ["Ca", "Q+"]:
            # Ca and Q+ are +2 and +0.5 in local_charges
            self.assert_charge_error(label="counter ion",
                                     method=self.pmb.setup_cpH,
                                     counter_ion=counter_ion,
                                     constant_pH=7)
            # the acid-base reaction was not modified
            reactions = self.pmb.get_reactions_df()
            self.assertEqual(reactions["stoichiometry"][0], {"AH": -1, "A": 1})
            self.assertIsNone(reactions["simulation_method"][0])

    def test_gcmc_requires_charge_neutral_salt(self):
        """
        setup_gcmc() raises an error if the salt ions
        do not form a charge-neutral 1:1 pair.
        """
        for cation, anion in [
            ("Ca", "Cl"),
            ("Na", "SO4"),
            ("Q+", "Cl")
        ]:
            with self.subTest(cation=cation, anion=anion):
                with self.assertRaisesRegex(
                    ValueError, "does not conserve charge"
                ):
                    self.pmb.setup_gcmc(
                        c_salt_res=self.c_salt,
                        salt_cation_name=cation,
                        salt_anion_name=anion,
                        activity_coefficient=lambda x: 1.0
                    )

    def test_grxmc_reactions_requires_monovalent_ions(self):
        """
        setup_grxmc_reactions() raises an error if the proton, hydroxide
        or salt ions are not +1 and -1.
        """
        valid_terms = {"proton_name": "H", "hydroxide_name": "OH",
                        "salt_cation_name": "Na", "salt_anion_name": "Cl"}

        test_terms = [("proton_name", "Q+", "proton"),
                    ("hydroxide_name", "SO4", "hydroxide"),
                    ("salt_cation_name", "Ca", "salt cation"),
                    ("salt_anion_name", "Q-", "salt anion")]

        for key, ion, label in test_terms:
            names = dict(valid_terms, **{key: ion})
            self.assert_charge_error(label=label,
                                     method=self.pmb.setup_grxmc_reactions,
                                     pH_res=7, c_salt_res=self.c_salt,
                                     activity_coefficient=lambda x: 1.0, **names)

    def test_grxmc_unified_requires_monovalent_ions(self):
        """
        setup_grxmc_unified() raises an error if the cation or anion
        are not +1 and -1.
        """
        for cation, anion, label in [("Ca", "Cl", "cation"),
                                     ("Na", "Q-", "anion")]:
            self.assert_charge_error(label=label,
                                     method=self.pmb.setup_grxmc_unified,
                                     pH_res=7,
                                     c_salt_res=self.c_salt,
                                     cation_name=cation,
                                     anion_name=anion,
                                     activity_coefficient=lambda x: 1.0)

    def test_reactions_conserve_charge(self):
        """
        Reactions are only added to ESPResSo if they conserve charge.
        """
        engine = self.pmb.simulation_engine
        RE = DummyReactionMethod()
        # HA -> A- + H+
        engine._add_reaction(RE, gamma=1.0,
                             reactant_types=[0],
                             product_types=[1, 2],
                             default_charges={0: 0, 1: -1, 2: 1})
        # 0 -> X+ + X- with fractional charges and explicit coefficients
        engine._add_reaction(RE,
                             gamma=1.0,
                             reactant_types=[],
                             reactant_coefficients=[],
                             product_types=[3, 4],
                             product_coefficients=[2, 1],
                             default_charges={3: 0.4238, 4: -0.8476})
        self.assertEqual(len(RE.reactions), 2)
        # 0 -> Ca2+ + Cl- does not conserve charge and is not added
        with self.assertRaisesRegex(ValueError, "does not conserve charge"):
            engine._add_reaction(RE,
                                 gamma=1.0,
                                 reactant_types=[],
                                 reactant_coefficients=[],
                                 product_types=[5, 6],
                                 product_coefficients=[1, 1],
                                 default_charges={5: 2, 6: -1})
        self.assertEqual(len(RE.reactions), 2)

if __name__ == "__main__":
    ut.main()