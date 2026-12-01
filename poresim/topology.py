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

    def _itp(self, link, charge, data=None):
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
        data : None, dictionary, optional
            Already read and edited topology data, read from the link if None

        Returns
        -------
        itp_name : string
            File name of the created itp file
        """
        # Initialize
        data = self._read(link) if data is None else data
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

        return itp_link.split("/")[-1]

    @staticmethod
    def _fields(line):
        """Return the data fields of a topology line without its comment."""
        return line.split(";")[0].split()

    @classmethod
    def _header(cls, line):
        """Return the section name if the line is a section header."""
        dat = cls._fields(line)
        return dat[1] if len(dat) > 2 and dat[0] == "[" else None

    @staticmethod
    def _same(fields_a, fields_b):
        """Check whether two atomtype definitions are equal, ignoring the name
        and comparing numbers by value so that e.g. ``0.71128`` and
        ``0.7112800`` match."""
        if len(fields_a) != len(fields_b):
            return False
        for a, b in zip(fields_a[1:], fields_b[1:], strict=True):
            try:
                if float(a) != float(b):
                    return False
            except ValueError:
                if a != b:
                    return False
        return True

    def _master_atomtypes(self):
        """Read the atomtypes defined in the master topology.

        Returns
        -------
        known : dictionary
            Fields of each atomtype line, keyed by the atomtype name
        """
        known = {}
        section = None
        with open(self._link + "topol.top") as file_in:
            for line in file_in:
                header = self._header(line)
                section = header or section
                dat = self._fields(line)
                if section == "atomtypes" and dat and not header:
                    known[dat[0]] = dat
        return known

    def _merge_atomtypes(self, atomtypes, known):
        """Match the atomtypes of a molecule topology against the known ones.

        A type that is not known yet is added under its name. A type of the
        same name and definition is reused. A type of the same name but a
        different definition gets a number appended, the first one that is
        free or already holds the same definition, e.g. ``os`` becomes
        ``os1``.

        Parameters
        ----------
        atomtypes : list
            Atomtype lines of the molecule topology
        known : dictionary
            Fields of the known atomtypes keyed by name, extended in place

        Returns
        -------
        new_types : list
            Atomtype lines to add to the master topology
        rename : dictionary
            New name for each renamed atomtype of the molecule topology
        """
        new_types = []
        rename = {}
        for line in atomtypes:
            dat = self._fields(line)
            if not dat:
                continue
            name = dat[0]
            candidate = name
            num = 0
            while candidate in known and not self._same(dat, known[candidate]):
                num += 1
                candidate = name + str(num)
            if candidate != name:
                rename[name] = candidate
                print(
                    "Topology - Atomtype "
                    + name
                    + " is already defined differently, renamed to "
                    + candidate
                    + "..."
                )
            if candidate not in known:
                known[candidate] = [candidate, *dat[1:]]
                line = re.sub(
                    r"^(\s*)" + re.escape(name) + r"(?=\s)",
                    lambda m, c=candidate: m.group(1) + c,
                    line,
                    count=1,
                )
                new_types.append(line if line.endswith("\n") else line + "\n")
        return new_types, rename

    @staticmethod
    def _rename_line(line, columns, rename):
        """Rename atomtypes in the given data columns of a topology line,
        keeping the whitespace and the comment of the line."""
        data, sep, comment = line.partition(";")
        parts = re.split(r"(\s+)", data)
        col = 0
        for i, part in enumerate(parts):
            if not part or part.isspace():
                continue
            if col in columns and part in rename:
                parts[i] = rename[part]
            col += 1
        return "".join(parts) + sep + comment

    def _rename_types(self, data, rename):
        """Rename atomtypes in all sections of a topology that refer to them.

        These are the type and typeB column of ``[ atoms ]`` and the atomtype
        columns of the parameter sections such as ``[ bondtypes ]``.

        Parameters
        ----------
        data : dictionary
            Topology data, edited in place
        rename : dictionary
            New name for each renamed atomtype
        """
        columns = {
            "atoms": {1, 8},
            "bondtypes": {0, 1},
            "constrainttypes": {0, 1},
            "pairtypes": {0, 1},
            "nonbond_params": {0, 1},
            "angletypes": {0, 1, 2},
            "dihedraltypes": {0, 1, 2, 3},
            "cmaptypes": {0, 1, 2, 3, 4},
        }
        for section, cols in columns.items():
            if section in data:
                data[section] = [
                    self._rename_line(line, cols, rename) for line in data[section]
                ]

    def _update_master(self, atomtypes, includes):
        """Add atomtypes and include statements to the master topology.

        Atomtypes are appended to the ``[ atomtypes ]`` section of the master
        topology. Include statements are inserted after the last existing
        include, or before the ``[ system ]`` section, unless the master
        topology already includes a file of the same name. The name comparison
        ignores case, since e.g. ``TMS.itp`` and ``tms.itp`` are the same file
        on case-insensitive file systems.

        Parameters
        ----------
        atomtypes : list
            New atomtype lines, see :meth:`_merge_atomtypes`
        includes : list
            File names of the generated itp files
        """
        master_link = self._link + "topol.top"
        with open(master_link) as file_in:
            lines = file_in.readlines()

        header = self._header

        # Existing includes
        included = {
            re.findall(r'"(.*)"', line)[0].split("/")[-1].lower()
            for line in lines
            if line.strip().startswith("#include") and '"' in line
        }
        new_types = atomtypes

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
        itp files are included. Atomtypes whose name is already taken by a
        different definition are renamed with an appended number, in the
        master topology as well as in the itp file, see
        :meth:`_merge_atomtypes`.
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

        # Create itp files, merging the atomtypes into the master topology
        has_master = bool(self._topol.get("master"))
        known = self._master_atomtypes() if has_master else {}
        atomtypes = []
        includes = []
        for file_link in self._topol.get("itp", []):
            data = self._read(file_link)
            if has_master:
                new_types, rename = self._merge_atomtypes(
                    data.get("atomtypes", []), known
                )
                self._rename_types(data, rename)
                atomtypes.extend(new_types)
            includes.append(self._itp(file_link, charge, data))

        # Update master topology
        if has_master and includes:
            self._update_master(atomtypes, includes)
