"""Tests that run without network access.

Two things are worth testing offline:
  1. the UniProt -> author-numbering mapping (pure logic, and the easiest place
     to introduce a silent off-by-one that corrupts every measurement);
  2. the geometry/SASA code, on a synthetic structure with known distances.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from cys_ensemble import measure, rcsb


def _atom_line(serial, name, resname, chain, resseq, xyz, hetatm=False, element=None):
    rec = "HETATM" if hetatm else "ATOM  "
    element = element or name[0]
    return (f"{rec}{serial:5d} {name:<4s}{'':1s}{resname:>3s} {chain:1s}{resseq:4d}"
            f"{'':1s}   {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}"
            f"{1.00:6.2f}{20.00:6.2f}          {element:>2s}")


def _synthetic_pdb(path: Path):
    """Cys SG at the origin; neighbours placed at distances we control."""
    lines, serial = [], 1

    def add(name, resname, resseq, xyz, het=False):
        nonlocal serial
        lines.append(_atom_line(serial, name, resname, "A", resseq, xyz, het))
        serial += 1

    # target cysteine, SG at (0,0,0)
    add("N", "CYS", 100, (-3.0, 1.0, 0.0))
    add("CA", "CYS", 100, (-2.0, 0.0, 0.0))
    add("C", "CYS", 100, (-2.5, -1.4, 0.0))
    add("O", "CYS", 100, (-3.7, -1.6, 0.0))
    add("CB", "CYS", 100, (-1.0, 0.3, 0.9))
    add("SG", "CYS", 100, (0.0, 0.0, 0.0))

    # PHE 5.0 A from SG  -> inside the 6 A aromatic shell
    for i, nm in enumerate(["CA", "CB", "CG"]):
        add(nm, "PHE", 101, (5.0 + i * 0.4, 0.0, 0.0))
    # TRP 5.5 A          -> inside
    for i, nm in enumerate(["CA", "CB", "CG"]):
        add(nm, "TRP", 102, (0.0, 5.5 + i * 0.4, 0.0))
    # TYR 10 A           -> outside the aromatic shell
    for i, nm in enumerate(["CA", "CB", "CG"]):
        add(nm, "TYR", 103, (0.0, 0.0, 10.0 + i * 0.4))
    # ARG 7 A            -> inside the 8 A basic shell
    for i, nm in enumerate(["CA", "CB", "CG"]):
        add(nm, "ARG", 104, (-7.0 - i * 0.4, 0.0, 0.0))
    # LYS 12 A           -> outside
    for i, nm in enumerate(["CA", "CB", "CG"]):
        add(nm, "LYS", 105, (0.0, -12.0 - i * 0.4, 0.0))

    # a 3-atom ligand 4 A away, plus a water and a lone ion that must be ignored
    for i, nm in enumerate(["C1", "C2", "C3"]):
        add(nm, "LIG", 201, (4.0, 0.0, 1.0 + i * 0.5), het=True)
    add("O", "HOH", 301, (2.0, 2.0, 0.0), het=True)
    add("ZN", "ZN", 302, (3.0, 0.0, 0.0), het=True)

    lines.append("END")
    path.write_text("\n".join(lines) + "\n")


def test_uniprot_to_auth_mapping():
    # entity residue 1 == UniProt 390; so UniProt 488 is entity index 99
    regions = [{"ref_beg_seq_id": 390, "entity_beg_seq_id": 1, "length": 300}]
    ent = rcsb.uniprot_to_entity_seq_id(regions, 488)
    assert ent == 99, ent
    assert rcsb.uniprot_to_entity_seq_id(regions, 389) is None   # before the region
    assert rcsb.uniprot_to_entity_seq_id(regions, 690) is None   # past the end

    # author numbering restarts at 462 in this hypothetical construct
    mapping = [str(462 + i) for i in range(300)]
    auth = rcsb.entity_seq_id_to_auth(mapping, ent)
    assert auth == 560, auth
    assert rcsb.entity_seq_id_to_auth(mapping, 0) is None
    assert rcsb.entity_seq_id_to_auth(mapping, 10_000) is None
    print("mapping:      UniProt 488 -> entity 99 -> auth 560  OK")


def test_measure_site(tmp_path: Path):
    pdb = tmp_path / "synthetic.pdb"
    _synthetic_pdb(pdb)
    st = measure.load_structure(pdb)
    out = measure.measure_site(st, "A", 100)

    assert out["status"] == "ok", out
    assert out["resname"] == "CYS"
    assert out["n_aromatic_6A"] == 2, out            # PHE + TRP, not TYR
    assert out["n_basic_8A"] == 1, out               # ARG, not LYS
    assert out["ligand_within_5A"] == "LIG", out     # not HOH, not ZN
    assert out["sg_sasa_complex"] > 0, out
    assert out["sg_rel_exposure"] > 0, out
    print(f"measurement:  {out}")

    # a residue that exists but is not a cysteine
    assert measure.measure_site(st, "A", 101)["status"].startswith("not_cysteine")
    # a residue that is simply absent
    assert measure.measure_site(st, "A", 999)["status"] == "residue_absent"
    print("sentinels:    not_cysteine / residue_absent handled OK")


def test_chain_scope(tmp_path: Path):
    """Neighbour counts must not silently absorb residues from other chains.

    The deposited asymmetric unit is an arbitrary crystallographic choice. Two
    cysteines compared across structures with different chain content are not
    comparable on complex-wide counts, so the chain-only columns exist and this
    test pins the difference.
    """
    def write(path: Path, with_chain_b: bool):
        lines, serial = [], 1

        def add(name, resname, chain, resseq, xyz):
            nonlocal serial
            lines.append(_atom_line(serial, name, resname, chain, resseq, xyz))
            serial += 1

        for nm, xyz in [("N", (-3, 1, 0)), ("CA", (-2, 0, 0)), ("C", (-2.5, -1.4, 0)),
                        ("O", (-3.7, -1.6, 0)), ("CB", (-1, 0.3, 0.9)), ("SG", (0, 0, 0))]:
            add(nm, "CYS", "A", 100, xyz)
        for i, nm in enumerate(["CA", "CB", "CG"]):          # own-chain PHE at 5 A
            add(nm, "PHE", "A", 101, (5.0 + i * 0.4, 0, 0))
        if with_chain_b:                                      # contacting second chain
            for i, nm in enumerate(["CA", "CB", "CG"]):
                add(nm, "TRP", "B", 200, (0, 4.5 + i * 0.3, 0))
            for i, nm in enumerate(["CA", "CB", "CG"]):
                add(nm, "TYR", "B", 201, (0, 0, 4.0 + i * 0.3))
            for i, nm in enumerate(["CA", "CB", "CG"]):
                add(nm, "ARG", "B", 202, (0, -7.0 - i * 0.3, 0))
        lines.append("END")
        path.write_text("\n".join(lines) + "\n")

    solo, pair = tmp_path / "solo.pdb", tmp_path / "pair.pdb"
    write(solo, False)
    write(pair, True)
    a = measure.measure_site(measure.load_structure(solo), "A", 100)
    b = measure.measure_site(measure.load_structure(pair), "A", 100)

    # complex-wide counts move when a second chain is added...
    assert a["n_aromatic_6A"] == 1, a
    assert b["n_aromatic_6A"] == 3, b
    assert b["n_basic_8A"] == 1 and a["n_basic_8A"] == 0, (a, b)
    assert b["n_heavy_atoms_8A"] > a["n_heavy_atoms_8A"]
    assert b["sg_rel_exposure"] < a["sg_rel_exposure"]

    # ...and the chain-only counts do not. This is the whole point.
    for field in ("n_aromatic_6A_chain", "n_basic_8A_chain",
                  "n_heavy_atoms_8A_chain", "sg_rel_exposure_chain"):
        assert a[field] == b[field], (field, a[field], b[field])

    assert a["n_chains_in_8A_shell"] == 1 and b["n_chains_in_8A_shell"] == 2
    print("chain scope:  complex counts 1->3 aromatic, chain-only counts stable  OK")


def test_sasa_cache(tmp_path: Path):
    """A caller-supplied cache must not change any measured value."""
    pdb = tmp_path / "cache.pdb"
    _synthetic_pdb(pdb)
    st = measure.load_structure(pdb)
    cache: dict = {}
    first = measure.measure_site(st, "A", 100, sasa_cache=cache)
    second = measure.measure_site(st, "A", 100, sasa_cache=cache)
    uncached = measure.measure_site(st, "A", 100)
    assert first == second == uncached, (first, second, uncached)
    print("sasa cache:   cached and uncached measurements identical  OK")





# --- AlphaFold helpers -------------------------------------------------------

from cys_ensemble import alphafold


def test_is_isoform():
    assert alphafold.is_isoform("Q8WXH0-2")
    assert not alphafold.is_isoform("Q8WXH0")


def test_model_url():
    assert alphafold.model_url("P04637", version=6) == (
        "https://alphafold.ebi.ac.uk/files/AF-P04637-F1-model_v6.cif")


if __name__ == "__main__":
    import tempfile

    test_uniprot_to_auth_mapping()
    with tempfile.TemporaryDirectory() as d:
        test_measure_site(Path(d))
        test_chain_scope(Path(d))
        test_sasa_cache(Path(d))
    test_is_isoform()
    test_model_url()
    print("\nall tests passed")
