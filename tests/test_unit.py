import os
import tempfile

import numpy as np
import pytest

import poresim as ps
from poresim.construct import Construct
from poresim.topology import Topology


def test_utils():
    assert round(ps.utils.mumol_m2_to_mols(3, 100), 4) == 180.66
    assert round(ps.utils.mols_to_mumol_m2(180, 100), 4) == 2.989
    assert round(ps.utils.mmol_g_to_mumol_m2(0.072, 512), 2) == 0.14
    assert round(ps.utils.mmol_l_to_mols(30, 1000), 4) == 18.066
    assert round(ps.utils.mols_to_mmol_l(18, 1000), 4) == 29.8904


def test_box_api():
    """Test Box getter/setter round-trips."""
    box = ps.Box("mybox", "mylabel")
    assert box.get_name() == "mybox"
    assert box.get_label() == "mylabel"
    assert box.get_job() is None
    assert box.get_param() is None
    assert box.get_mols() == {}
    assert box.get_struct() == {}
    assert box.get_topol() == {"master": [], "top": [], "itp": []}

    box.set_name("newname")
    assert box.get_name() == "newname"

    box.set_label("newlabel")
    assert box.get_label() == "newlabel"

    job = {
        "run": {
            "file": "data/forhlr.sh",
            "nodes": 1,
            "np": 4,
            "wall": "1:00:00",
            "runs": 2,
        }
    }
    box.set_job(job)
    assert box.get_job() == job

    param = {"run": {"file": "data/pore_run.mdp"}}
    box.set_param(param)
    assert box.get_param() == param

    # sim_dict round-trip
    sd = box.get_sim_dict()
    box2 = ps.Box()
    box2.set_sim_dict(sd)
    assert box2.get_name() == "newname"
    assert box2.get_label() == "newlabel"


def test_box_add_mol_validation():
    """Test that add_mol rejects invalid inputs."""
    box = ps.Box()
    # float inp
    assert box.add_mol("X", "data/benzene.gro", 0.5) is None
    # bad num_atoms
    assert box.add_mol("X", "data/benzene.gro", 10, num_atoms="DOTA") is None
    # bad auto_dens
    assert box.add_mol("X", "data/benzene.gro", 10, auto_dens="heavy") is None
    # fill without mass
    assert box.add_mol("X", "data/benzene.gro", "fill", auto_dens=500) is None
    # fill without target density
    assert box.add_mol("X", "data/benzene.gro", "fill", mass=78.11) is None
    assert box.get_mols() == {}


def test_box_topol():
    """Test add_topol for all three types."""
    box = ps.Box()
    box.add_topol("data/pore.top", "master")
    box.add_topol(["data/educt.top", "data/benzene.top"])
    box.add_topol("data/grid.itp", "top")
    topol = box.get_topol()
    assert "data/pore.top" in topol["master"]
    assert "data/educt.top" in topol["itp"]
    assert "data/benzene.top" in topol["itp"]
    assert "data/grid.itp" in topol["top"]


def test_construct_write_positions():
    """Test that _write_positions writes correct x y z lines."""
    struct = {"MOL": "data/benzene.gro"}
    mols = {"MOL": [10, 12, None, None, "both", [], [], {}]}
    c = Construct("output/", "output/", mols, struct)

    positions = np.array([[1.5, 2.5, 3.5], [4.0, 5.0, 6.0], [0.1, 0.2, 0.3]])
    with tempfile.NamedTemporaryFile(mode="r", suffix=".dat", delete=False) as f:
        path = f.name

    try:
        c._write_positions(path, positions)
        with open(path) as f:
            lines = f.readlines()
        assert len(lines) == 3
        parts0 = lines[0].strip().split()
        assert len(parts0) == 3
        assert float(parts0[0]) == pytest.approx(1.5)
        assert float(parts0[1]) == pytest.approx(2.5)
        assert float(parts0[2]) == pytest.approx(3.5)
        parts2 = lines[2].strip().split()
        assert float(parts2[0]) == pytest.approx(0.1)
    finally:
        os.unlink(path)


def test_construct_gmx_insert_cmd():
    """Test that _gmx_insert_cmd builds correct GROMACS commands."""
    struct = {"MOL": "data/benzene.gro"}
    mols = {"MOL": [10, 12, None, None, "both", [], [], {}]}
    c = Construct("output/", "output/", mols, struct)

    # Basic command
    cmd = c._gmx_insert_cmd("../_gro/", "box.gro", "MOL", 100)
    assert "gmx_mpi insert-molecules" in cmd
    assert "-f ../_gro/box.gro" in cmd
    assert "-o ../_gro/box.gro" in cmd
    assert "-ci ../_gro/benzene.gro" in cmd
    assert "-nmol 100" in cmd
    assert ">> logging.log 2>&1" in cmd
    assert "-dr" not in cmd
    assert "-ip" not in cmd

    # With dr
    cmd_dr = c._gmx_insert_cmd("../_gro/", "box.gro", "MOL", 50, dr=[1.0, 2.0, 3.0])
    assert "-dr 1.0 2.0 3.0" in cmd_dr

    # With pos_file
    cmd_ip = c._gmx_insert_cmd("../_gro/", "box.gro", "MOL", 50, pos_file="pos.dat")
    assert "-ip pos.dat" in cmd_ip

    # With both
    cmd_both = c._gmx_insert_cmd(
        "../_gro/", "box.gro", "MOL", 50, dr=[0.5, 0.5, 5.0], pos_file="pos.dat"
    )
    assert "-dr 0.5 0.5 5.0" in cmd_both
    assert "-ip pos.dat" in cmd_both

    # With kwargs_gmx
    struct2 = {"MOL": "data/benzene.gro"}
    mols2 = {"MOL": [10, 12, None, None, "both", [], [], {"-try": 500, "-scale": 0.5}]}
    c2 = Construct("output/", "output/", mols2, struct2)
    cmd_kw = c2._gmx_insert_cmd("../_gro/", "box.gro", "MOL", 10)
    assert "-try 500" in cmd_kw
    assert "-scale 0.5" in cmd_kw


def test_box_add_mol_with_given_atom_number():
    box = ps.Box()
    box.add_mol("X", "data/benzene.gro", 10, num_atoms=12)
    assert box.get_mols()["X"][1] == 12


def _write(path, text):
    with open(path, "w") as f:
        f.write(text)
    return str(path)


def test_topology_itp_without_charge(tmp_path):
    """Without a silicon charge the CHARGESI placeholder stays in the itp."""
    top = _write(
        tmp_path / "mol.top",
        "[ defaults ]\n1 2 yes 0.5 0.8333\n\n"
        "[ moleculetype ]\nMOL 3\n\n"
        "[ atoms ]\n1 SI 1 MOL SI1 1 CHARGESI 28.0855\n\n"
        "[ system ]\nMOL\n",
    )
    Topology(str(tmp_path) + "/", {"itp": [top]}).generate_files()
    itp = (tmp_path / "_top" / "mol.itp").read_text()
    assert "[ defaults ]" not in itp
    assert "[ system ]" not in itp
    assert "[ moleculetype ]" in itp
    assert "CHARGESI" in itp


def test_topology_itp_with_charge(tmp_path):
    top = _write(
        tmp_path / "grid.top", "[ atoms ]\n1 SI 1 MOL SI1 1 CHARGESI 28.0855\n\n"
    )
    Topology(str(tmp_path) + "/", {"itp": [top], "charge": 1.28}).generate_files()
    assert "1.280000" in (tmp_path / "_top" / "grid.itp").read_text()


def test_topology_keeps_repeated_sections(tmp_path):
    top = _write(
        tmp_path / "mol.top",
        "[ dihedrals ] ; propers\n1 2 3 4 9\n\n"
        "[ dihedrals ] ; impropers\n1 2 3 5 4\n\n",
    )
    Topology(str(tmp_path) + "/", {"itp": [top]}).generate_files()
    itp = (tmp_path / "_top" / "mol.itp").read_text()
    # GROMACS accepts mixed function types in one section, so both blocks are
    # written below a single header
    assert itp.count("[ dihedrals ]") == 1
    assert "1 2 3 4 9" in itp
    assert "1 2 3 5 4" in itp


def test_topology_master_gets_atomtypes_and_includes(tmp_path, capsys):
    """Atomtypes of itp-type topologies end up in the master, and the created
    itp files are included before [ system ]."""
    master = _write(
        tmp_path / "master.top",
        "[ defaults ]\n1 2 yes 0.5 0.8333\n\n"
        "[ atomtypes ]\n; name at.num mass charge ptype sigma epsilon\n"
        "SI 14 28.086 0.0 A 0.25 0.0004184\n\n"
        '#include "grid.itp"\n#include "TMS.itp"\n\n'
        "[ system ]\nPore\n\n[ molecules ]\nSI 10\n",
    )
    mol_a = _write(
        tmp_path / "mola.top",
        "[ defaults ]\n1 2 yes 0.5 0.8333\n\n"
        "[ atomtypes ]\n; comment\n"
        "c3 6 12.01 0.0 A 0.339967 0.45773\n"
        "os 8 16.00 0.0 A 0.300001 0.71128\n\n"
        "[ moleculetype ]\nMOLA 3\n\n"
        "[ system ]\nMOLA\n\n[ molecules ]\nMOLA 1\n",
    )
    mol_b = _write(
        tmp_path / "molb.top",
        "[ atomtypes ]\n"
        "os 8 16.0000 0.0 A 0.300001 0.7112800\n"  # same as in mola
        "SI 14 28.086 0.0 A 0.30 0.0004184\n"  # differs from the master
        "hc 1 1.008 0.0 A 0.264953 0.0656888\n\n"
        "[ moleculetype ]\nMOLB 3\n\n"
        "[ atoms ]\n"
        "  1  SI  1  MOLB  SI1  1  1.28  28.086  ; silicon\n"
        "  2  os  1  MOLB  O1   2 -0.64  16.000\n\n"
        "[ bondtypes ]\nSI os 1 0.165 300000\n",
    )
    tms = _write(tmp_path / "tms.top", "[ moleculetype ]\nTMS 3\n")
    topol = {"master": [master], "top": [], "itp": [mol_a, mol_b, tms]}
    Topology(str(tmp_path) + "/", topol).generate_files()

    for name in ["topol.top", "topolBackup.top"]:
        text = (tmp_path / "_top" / name).read_text()
        lines = text.splitlines()

        # Every atomtype once, inside the atomtypes section, before includes;
        # the differing SI of molb is added as SI1
        start = lines.index("[ atomtypes ]") + 1
        atomtypes = lines[start : lines.index("", start)]
        names = [line.split()[0] for line in atomtypes if not line.startswith(";")]
        assert names == ["SI", "c3", "os", "SI1", "hc"]
        assert "0.25" in atomtypes[1]
        assert atomtypes[4] == "SI1 14 28.086 0.0 A 0.30 0.0004184"

        # New includes after the existing ones, TMS.itp not included twice
        includes = [line for line in lines if line.startswith("#include")]
        assert includes == [
            '#include "grid.itp"',
            '#include "TMS.itp"',
            '#include "mola.itp"',
            '#include "molb.itp"',
        ]
        assert lines.index('#include "molb.itp"') < lines.index("[ system ]")
        assert text.endswith("[ molecules ]\nSI 10\n")

    # The itp of molb refers to SI1, the one of mola is unchanged
    itp_b = (tmp_path / "_top" / "molb.itp").read_text()
    assert "  1  SI1  1  MOLB  SI1  1  1.28  28.086  ; silicon\n" in itp_b
    assert "  2  os  1  MOLB  O1   2 -0.64  16.000\n" in itp_b
    assert "SI1 os 1 0.165 300000\n" in itp_b
    assert "[ atomtypes ]" not in itp_b

    out = capsys.readouterr().out
    assert "Atomtype SI is already defined differently, renamed to SI1" in out
    assert "Atomtype os" not in out


def test_topology_renames_with_next_free_number(tmp_path):
    """A third definition of a name gets the next number, a repeated one
    reuses the number of its first occurrence, also in typeB."""
    master = _write(
        tmp_path / "master.top",
        "[ atomtypes ]\nos 8 16.0 0.0 A 0.30 0.71\n\n[ system ]\nBox\n",
    )
    mol_a = _write(
        tmp_path / "a.top",
        "[ atomtypes ]\nos 8 16.0 0.0 A 0.31 0.71\n\n"
        "[ atoms ]\n1 os 1 A O1 1 -0.5 16.0 os -0.4 16.0\n",
    )
    mol_b = _write(
        tmp_path / "b.top",
        "[ atomtypes ]\nos 8 16.0 0.0 A 0.32 0.71\n\n"
        "[ atoms ]\n1 os 1 B O1 1 -0.5 16.0\n",
    )
    mol_c = _write(
        tmp_path / "c.top",
        "[ atomtypes ]\nos 8 16.000 0.0 A 0.310 0.710\n\n"
        "[ atoms ]\n1 os 1 C O1 1 -0.5 16.0\n",
    )
    topol = {"master": [master], "itp": [mol_a, mol_b, mol_c]}
    Topology(str(tmp_path) + "/", topol).generate_files()

    top = (tmp_path / "_top" / "topol.top").read_text()
    assert top.startswith(
        "[ atomtypes ]\n"
        "os 8 16.0 0.0 A 0.30 0.71\n"
        "os1 8 16.0 0.0 A 0.31 0.71\n"
        "os2 8 16.0 0.0 A 0.32 0.71\n\n"
    )
    itp = {n: (tmp_path / "_top" / f"{n}.itp").read_text() for n in "abc"}
    assert "1 os1 1 A O1 1 -0.5 16.0 os1 -0.4 16.0\n" in itp["a"]
    assert "1 os2 1 B O1 1 -0.5 16.0\n" in itp["b"]
    assert "1 os1 1 C O1 1 -0.5 16.0\n" in itp["c"]


def test_topology_master_without_atomtypes_and_includes(tmp_path):
    """A master without atomtypes or includes gets both sections created."""
    master = _write(
        tmp_path / "master.top",
        "[ defaults ]\n1 2 yes 0.5 0.8333\n\n[ system ]\nBox\n\n[ molecules ]\n",
    )
    mol = _write(
        tmp_path / "mol.top",
        "[ atomtypes ]\nca 6 12.01 0.0 A 0.339967 0.359824\n\n"
        "[ moleculetype ]\nBEN 3\n",
    )
    Topology(str(tmp_path) + "/", {"master": [master], "itp": [mol]}).generate_files()
    assert (tmp_path / "_top" / "topol.top").read_text() == (
        "[ defaults ]\n1 2 yes 0.5 0.8333\n\n"
        "[ atomtypes ]\nca 6 12.01 0.0 A 0.339967 0.359824\n\n"
        '#include "mol.itp"\n\n'
        "[ system ]\nBox\n\n[ molecules ]\n"
    )


def test_topology_same_atomtype():
    """Atomtypes are equal by value, a different field count or a differing
    non-numeric field makes them different."""
    a = ["os", "8", "16.00", "0.0", "A", "0.300001", "0.71128"]
    assert Topology._same(a, ["os1", "8", "16.0", "0", "A", "0.300001", "0.7112800"])
    assert not Topology._same(a, a[:-1])
    assert not Topology._same(a, [*a[:4], "D", *a[5:]])


def test_topology_master_with_include_but_without_defaults(tmp_path):
    """Without defaults and atomtypes the new atomtypes section is created
    after the first include, an itp included already is not added again."""
    master = _write(
        tmp_path / "master.top",
        '#include "ff.itp"\n#include "mol.itp"\n\n[ system ]\nBox\n',
    )
    mol = _write(
        tmp_path / "mol.top",
        "[ atomtypes ]\nca 6 12.01 0.0 A 0.339967 0.359824\n\n"
        "[ moleculetype ]\nBEN 3\n",
    )
    Topology(str(tmp_path) + "/", {"master": [master], "itp": [mol]}).generate_files()
    assert (tmp_path / "_top" / "topol.top").read_text() == (
        '#include "ff.itp"\n\n'
        "[ atomtypes ]\nca 6 12.01 0.0 A 0.339967 0.359824\n"
        '#include "mol.itp"\n\n'
        "[ system ]\nBox\n"
    )


def test_topology_master_atomtypes_without_blank_line(tmp_path):
    """New atomtypes are inserted before a directive that directly follows
    the atomtypes section."""
    master = _write(
        tmp_path / "master.top",
        "[ atomtypes ]\nos 8 16.0 0.0 A 0.30 0.71\n"
        '#include "ff.itp"\n[ system ]\nBox\n',
    )
    mol = _write(tmp_path / "mol.top", "[ atomtypes ]\nhc 1 1.008 0.0 A 0.26 0.07\n")
    Topology(str(tmp_path) + "/", {"master": [master], "itp": [mol]}).generate_files()
    assert (tmp_path / "_top" / "topol.top").read_text() == (
        "[ atomtypes ]\nos 8 16.0 0.0 A 0.30 0.71\nhc 1 1.008 0.0 A 0.26 0.07\n"
        '#include "ff.itp"\n#include "mol.itp"\n[ system ]\nBox\n'
    )


def test_topology_master_without_directives(tmp_path):
    """Without defaults or includes the atomtypes go to the top; without new
    atomtypes only the include is added."""
    for sub, types in [
        ("a", "[ atomtypes ]\nca 6 12.01 0.0 A 0.34 0.36\n\n"),
        ("b", ""),
    ]:
        path = tmp_path / sub
        path.mkdir()
        master = _write(path / "master.top", "[ system ]\nBox\n")
        mol = _write(path / "mol.top", types + "[ moleculetype ]\nBEN 3\n")
        Topology(str(path) + "/", {"master": [master], "itp": [mol]}).generate_files()
        top = (path / "_top" / "topol.top").read_text()
        assert top == types + '#include "mol.itp"\n\n[ system ]\nBox\n'


def test_topology_without_master(tmp_path):
    """Without a master topology only the itp file is written."""
    mol = _write(tmp_path / "mol.top", "[ moleculetype ]\nMOL 3\n")
    Topology(str(tmp_path) + "/", {"master": [], "itp": [mol]}).generate_files()
    assert sorted(p.name for p in (tmp_path / "_top").iterdir()) == ["mol.itp"]


def test_benchmark_without_npt(tmp_path):
    """Without an npt step the benchmark only adjusts min and nvt."""
    shell = "data/forhlr.sh"
    step = {"file": shell, "nodes": 1, "np": 4, "wall": "1:00:00"}
    job = {"min": dict(step), "nvt": dict(step), "run": {**step, "maxh": 1, "runs": 2}}
    param = {
        "min": {"file": "data/pore_min.mdp"},
        "nvt": {
            "file": "data/pore_nvt.mdp",
            "param": {"NUMBEROFSTEPS": 10, "TEMPERATURE_VAL": 298},
        },
        "run": {
            "file": "data/pore_run.mdp",
            "param": {"NUMBEROFSTEPS": 10, "TEMPERATURE_VAL": 298},
        },
    }
    box = ps.Box("box")
    box.add_box("data/box.gro")
    box.add_mol("BEN", "data/benzene.gro", 5, box=[3, 3, 3])
    box.add_topol("data/benzene.top", "master")
    box.set_job(job)
    box.set_param(param)

    link = str(tmp_path / "bench")
    bench = ps.Benchmark(box, [4], [1, 2], link)
    bench.set_job(job)
    bench.set_param(param)
    bench.generate()

    shell_text = (tmp_path / "bench" / "benchmark.sh").read_text()
    assert "cp -r X/_gro 01/_gro" in shell_text
    assert "cp -r X/_gro 02/_gro" in shell_text
    assert not (tmp_path / "bench" / "01" / "npt").exists()


def test_benchmark_rejects_an_unknown_iterator(tmp_path):
    link = tmp_path / "bench"
    with pytest.raises(ValueError, match="'nodes' or 'np'"):
        ps.Benchmark(ps.Box(), [4], [1], str(link), iterator="cores")
    # Nothing is written before the input is checked
    assert not link.exists()


@pytest.mark.parametrize(
    ("iterator", "expected"),
    [("nodes", [(4, 1), (4, 2)]), ("np", [(1, 1), (2, 1)])],
)
def test_benchmark_varies_only_the_iterator(tmp_path, iterator, expected):
    """With equal np and nodes lists only the chosen one may vary."""
    shell = "data/forhlr.sh"
    step = {"file": shell, "nodes": 1, "np": 4, "wall": "1:00:00"}
    job = {"min": dict(step), "nvt": dict(step), "run": {**step, "maxh": 1, "runs": 2}}
    nvt = {"NUMBEROFSTEPS": 10, "TEMPERATURE_VAL": 298}
    param = {
        "min": {"file": "data/pore_min.mdp"},
        "nvt": {"file": "data/pore_nvt.mdp", "param": dict(nvt)},
        "run": {"file": "data/pore_run.mdp", "param": dict(nvt)},
    }
    box = ps.Box("box")
    box.add_box("data/box.gro")
    box.add_mol("BEN", "data/benzene.gro", 5, box=[3, 3, 3])
    box.add_topol("data/benzene.top", "master")

    values = [1, 2] if iterator == "np" else [4]
    bench = ps.Benchmark(box, values, [1, 2], str(tmp_path / "b"), iterator=iterator)
    bench.set_job(job)
    bench.set_param(param)
    bench.generate()

    for folder, (np_, nodes) in zip(("01", "02"), expected, strict=True):
        text = (tmp_path / "b" / folder / "nvt" / "nvt.job").read_text()
        assert f"--nodes={nodes}" in text
        assert f"--ntasks-per-node={np_}" in text
