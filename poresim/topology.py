################################################################################
# Topology Class                                                               #
#                                                                              #
"""Process topology files."""

################################################################################

import re

import poresim.utils as utils


class Topology:
    """This class reads and extract all information from topology files of the
    molecules specified in the simulation box. The aim was creating an
    independent class for editing and updating the topologies if necessary.

    Further editing functions should be easy to add.

    Parameters
    ----------
    link : string
        Simulation box link
    topol : dictionary
        Topology dictionary
    """

    def __init__(self, link, topol):
        # Initialize
        self._link = link + "_top/"
        self._topol = topol

        # Create folder
        utils.mkdirp(self._link)

    ###################
    # Private Methods #
    ###################
    def _read(self, link):
        """This function reads a topology file and saves all information and
        data in a dictionary, accessible with the section's header.

        Parameters
        ----------
        link : string
            Topology-file link

        Returns
        -------
        data : dictionary
            Dictionary containing all data of the topology file
        """
        # Initialize
        data = {}

        # Read data
        is_new = False
        block = ""
        with open(link) as file_in:
            for line in file_in:
                dat = line.split()

                if is_new:
                    if len(dat) > 0:
                        data[block].append(line)
                    else:
                        is_new = False

                elif len(dat) > 0 and dat[0] == "[":
                    # A section can appear more than once, e.g. a second
                    # [ dihedrals ] block for the impropers; append its lines
                    # to the first one instead of dropping them
                    block = dat[1]
                    is_new = True
                    data.setdefault(block, [])

        return data

    def _itp(self, link, charge):
        """Create an itp file from a GROMACS topology contain everything except

        * defaults
        * atomtypes
        * system
        * molecules

        Parameters
        ----------
        link : string
            Topology file link
        charge : None, float
            Silicon charge for pore grid molecules
        """
        # Initialize
        data = self._read(link)
        dont = ["defaults", "atomtypes", "system", "molecules"]

        itp_link = self._link + link.split("/")[-1].split(".")[0] + ".itp"

        # Create itp
        with open(itp_link, "w") as file_out:
            for param in data:
                if param not in dont:
                    file_out.write("[ " + param + " ]\n")
                    for line in data[param]:
                        file_out.write(line)
                    file_out.write("\n")

        # Replace charges in itp files
        if charge is not None:
            utils.replace(itp_link, "CHARGESI", "%8.6f" % charge)

        return itp_link.split("/")[-1], data.get("atomtypes", [])

    @staticmethod
    def _fields(line):
        """Return the data fields of a topology line without its comment."""
        return line.split(";")[0].split()

    @staticmethod
    def _same(fields_a, fields_b):
        """Check whether two atomtype definitions are equal, comparing numbers
        by value so that e.g. ``0.71128`` and ``0.7112800`` match."""
        if len(fields_a) != len(fields_b):
            return False
        for a, b in zip(fields_a, fields_b, strict=True):
            try:
                if float(a) != float(b):
                    return False
            except ValueError:
                if a != b:
                    return False
        return True

    def _update_master(self, atomtypes, includes):
        """Add atomtypes and include statements to the master topology.

        Atomtypes are appended to the ``[ atomtypes ]`` section of the master
        topology, unless a type of the same name is already defined there. If
        the definitions differ, the one in the master topology is kept and a
        warning is printed. Include statements are inserted after the last
        existing include, or before the ``[ system ]`` section, unless the
        master topology already includes a file of the same name. The name
        comparison ignores case, since e.g. ``TMS.itp`` and ``tms.itp`` are the
        same file on case-insensitive file systems.

        Parameters
        ----------
        atomtypes : list
            Atomtype lines of the molecule topologies
        includes : list
            File names of the generated itp files
        """
        master_link = self._link + "topol.top"
        with open(master_link) as file_in:
            lines = file_in.readlines()

        def header(line):
            dat = self._fields(line)
            return dat[1] if len(dat) > 2 and dat[0] == "[" else None

        # Existing atomtypes and includes
        known = {}
        section = None
        for line in lines:
            section = header(line) or section
            dat = self._fields(line)
            if section == "atomtypes" and dat and not header(line):
                known[dat[0]] = dat
        included = {
            re.findall(r'"(.*)"', line)[0].split("/")[-1].lower()
            for line in lines
            if line.strip().startswith("#include") and '"' in line
        }

        # New atomtypes
        new_types = []
        for line in atomtypes:
            dat = self._fields(line)
            if not dat:
                continue
            if dat[0] in known:
                if not self._same(dat, known[dat[0]]):
                    print(
                        "Topology - Atomtype "
                        + dat[0]
                        + " is defined differently, keeping the one of the "
                        + "master topology..."
                    )
                continue
            known[dat[0]] = dat
            new_types.append(line if line.endswith("\n") else line + "\n")

        # New includes
        new_includes = []
        for name in includes:
            if name.lower() not in included:
                included.add(name.lower())
                new_includes.append('#include "' + name + '"\n')

        # Insert atomtypes at the end of the atomtypes section
        if new_types:
            start = next(
                (i for i, line in enumerate(lines) if header(line) == "atomtypes"),
                None,
            )
            if start is None:
                # Create the section after defaults, else after the first
                # include (usually the force field), else at the top
                pos = 0
                defaults = next(
                    (i for i, line in enumerate(lines) if header(line) == "defaults"),
                    None,
                )
                first_include = next(
                    (
                        i
                        for i, line in enumerate(lines)
                        if line.strip().startswith("#include")
                    ),
                    None,
                )
                if defaults is not None:
                    pos = defaults + 1
                    while pos < len(lines) and lines[pos].strip():
                        pos += 1
                elif first_include is not None:
                    pos = first_include + 1
                block = ["[ atomtypes ]\n", *new_types]
                block = ["\n", *block] if pos > 0 else [*block, "\n"]
                lines[pos:pos] = block
            else:
                pos = start + 1
                while pos < len(lines) and lines[pos].strip():
                    if header(lines[pos]) or lines[pos].lstrip().startswith("#"):
                        break
                    pos += 1
                lines[pos:pos] = new_types

        # Insert includes
        if new_includes:
            last = [
                i for i, line in enumerate(lines) if line.strip().startswith("#include")
            ]
            if last:
                pos = last[-1] + 1
                lines[pos:pos] = new_includes
            else:
                system = next(
                    (i for i, line in enumerate(lines) if header(line) == "system"),
                    len(lines),
                )
                lines[system:system] = [*new_includes, "\n"]

        # Write master and backup
        for name in ["topol.top", "topolBackup.top"]:
            with open(self._link + name, "w") as file_out:
                file_out.writelines(lines)

    ##################
    # Public Methods #
    ##################
    def generate_files(self):
        """Generate topology files.

        The master topology is copied to ``topol.top`` and ``topolBackup.top``,
        files of type ``top`` are copied unchanged, and for files of type
        ``itp`` an itp file is created. If a master topology is given, the
        atomtypes of the itp-type topologies are added to it and the created
        itp files are included.
        """
        # Get silicon charge if existent
        charge = self._topol.get("charge")

        # Master topology
        for file_link in self._topol.get("master", []):
            utils.copy(file_link, self._link + "topol.top")
            utils.copy(file_link, self._link + "topolBackup.top")

        # Copy topologies
        for file_link in self._topol.get("top", []):
            utils.copy(file_link, self._link + file_link.split("/")[-1])

        # Create itp files
        atomtypes = []
        includes = []
        for file_link in self._topol.get("itp", []):
            itp_name, itp_types = self._itp(file_link, charge)
            includes.append(itp_name)
            atomtypes.extend(itp_types)

        # Update master topology
        if self._topol.get("master") and includes:
            self._update_master(atomtypes, includes)
