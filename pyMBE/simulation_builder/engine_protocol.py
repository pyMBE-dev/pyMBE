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

from typing import Protocol,runtime_checkable


@runtime_checkable
class LammpsProtocol(Protocol):
    """ Class that emulates the structure of the methods employed by Pymbe from the Lammps class
        . The decorator @runtime_checkable allows to only check for the structure not the types"""
    def display_commands(self): # pragma: no cover
        return
    def setup_lj_interactions(self): # pragma: no cover
        return
    def setup_langevin(self): # pragma: no cover
        return
    def setup_cpH(self): # pragma: no cover
        return
    def run_simulation(self): # pragma: no cover
        return

def is_engine_available(simulation_engine, requirement=">=0"):
    import packaging.specifiers
    if simulation_engine == "ESPResSo":
        import importlib.util
        if importlib.util.find_spec("espressomd") is None:
            return False
        import espressomd.version
        version = espressomd.version.friendly()
        assert version not in ["4.0", "4.1", "4.2"]
        return packaging.specifiers.SpecifierSet(requirement).contains(version)
    if simulation_engine == "LAMMPS":
        import subprocess
        try:
            help_text = subprocess.check_output(["lmp", "-h"])
        except:
            return False
        first_line = help_text.lstrip().split(b"\n", 1)[0].decode()
        assert "Large-scale Atomic/Molecular Massively Parallel Simulator" in first_line
        import datetime
        version = datetime.datetime.strptime(first_line.split(" - ")[1], '%d %b %Y').strftime('%Y%m%d')
        assert int(version) >= 20210101
        return packaging.specifiers.SpecifierSet(requirement).contains(version)
    raise NotImplementedError(f'Engine "{simulation_engine}" is not supported')
