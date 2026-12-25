"""Structural measurements around a target cysteine.

Everything here is deliberately model-free: these are physical descriptions of
the site, computed consistently across every target and structure.

Each descriptor is reported twice, because the answer depends on what you count
as "the environment":

  *_complex / no suffix   the whole deposited asymmetric unit, every chain
  *_chain                 the cysteine's own chain only

The two differ whenever another chain packs against the site. In the PDB that
happens for both biological reasons (a genuine dimer interface) and
crystallographic ones (lattice contacts in an arbitrarily chosen asymmetric
unit), and the deposited file does not distinguish them. Any comparison between
two cysteines that are crystallised in different oligomeric states will be
confounded unless the chain-only columns are used, so both are written out and
the choice is left to the analysis step.
"""
from __future__ import annotations

import copy
import warnings
from pathlib import Path

from Bio.PDB import MMCIFParser, NeighborSearch, PDBParser
from Bio.PDB.PDBExceptions import PDBConstructionWarning
from Bio.PDB.Structure import Structure as BioStructure

import freesasa

# freesasa warns once per atom that it is guessing an element from the atom
# name. That is expected for every structure we read, and over a proteome-
# scale run it is millions of lines of stderr, so silence it.
freesasa.setVerbosity(freesasa.silent)

AROMATIC = {"PHE", "TRP", "TYR"}
BASIC = {"ARG", "LYS", "HIS"}
# Normalisation constant for SG exposure. Roughly the solvent-accessible area of
# the SG atom in a fully exposed Gly-Cys-Gly tripeptide; used only to put raw
# areas on a 0-1-ish scale, so treat it as a convention, not a physical limit.
SG_REF_SASA = 46.0

_SASA_OPTS = {"hetatm": False, "hydrogen": False, "skip-unknown": True}


def load_structure(path: str | Path):
    path = Path(path)
    parser = MMCIFParser(QUIET=True) if path.suffix.lower() in {".cif", ".mmcif"} else PDBParser(QUIET=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", PDBConstructionWarning)
        return parser.get_structure(path.stem, str(path))


def _first_model(structure):
    return next(structure.get_models())


def _is_water_or_ion(residue) -> bool:
    name = residue.get_resname().strip()
    if residue.id[0] == "W" or name in {"HOH", "DOD"}:
        return True
    # single-atom heteros are ions / lone atoms, not ligands of interest
    return residue.id[0] != " " and len(list(residue.get_atoms())) <= 1


def _as_structure(model) -> BioStructure:
    """freesasa's BioPDB bridge wants a Structure, not a Model."""
    m = copy.deepcopy(model)
    m.detach_parent()
    wrapper = BioStructure("tmp")
    wrapper.add(m)
    return wrapper


def _sasa_by_atom(model) -> dict[tuple[str, str, str], float]:
    """{(chain, residue_number, atom_name): area} for protein atoms.

    NOTE: the residue key is the author number only; a structure using insertion
    codes (100 and 100A) collapses both onto one key. Upstream numbering skips
    insertion-code residues, so this is latent rather than active, but it is the
    reason to treat a missing SG as `sg_not_in_sasa` rather than assume zero.
    """
    s = freesasa.structureFromBioPDB(_as_structure(model), options=_SASA_OPTS)
    result = freesasa.calc(s)
    areas: dict[tuple[str, str, str], float] = {}
    for i in range(s.nAtoms()):
        key = (s.chainLabel(i).strip(), s.residueNumber(i).strip(), s.atomName(i).strip())
        areas[key] = result.atomArea(i)
    return areas


def _chain_only(model, chain_id: str):
    """A copy of the model containing just one chain (for isolated-chain SASA)."""
    solo = copy.deepcopy(model)
    for chain in list(solo):
        if chain.id != chain_id:
            solo.detach_child(chain.id)
    return solo


def measure_site(structure, chain_id: str, auth_resseq: int,
                 aromatic_radius: float = 6.0, basic_radius: float = 8.0,
                 sasa_cache: dict | None = None) -> dict | None:
    """Measure the environment of one cysteine. Returns None if it isn't there.

    Neighbour counts and sulfur exposure are each returned twice: once over the
    whole asymmetric unit, once over the cysteine's own chain alone (see the
    module docstring).

    `sasa_cache` is an optional dict owned by the caller, reused across the
    chains of one structure. The whole-complex SASA is identical for every chain
    of a given file, so caching it turns N freesasa runs per entry into one.
    """
    model = _first_model(structure)
    if chain_id not in [c.id for c in model]:
        return None
    chain = model[chain_id]

    residue = None
    for res in chain:
        if res.id[1] == auth_resseq and res.id[0] == " ":
            residue = res
            break
    if residue is None:
        return {"status": "residue_absent"}

    resname = residue.get_resname().strip()
    if "SG" not in residue:
        if resname == "CYS":
            # The cysteine IS there; its side chain was too disordered to model.
            # Not the same thing as a different residue, and counting it as one
            # would understate how often the site is present.
            return {"status": "cys_sg_unmodelled", "resname": resname}
        # Residue exists but isn't a cysteine (wild-type where the drug needs a
        # mutant, or an engineered Cys->Ser) — a real finding, not an error.
        return {"status": f"not_cysteine:{resname}", "resname": resname}

    sg = residue["SG"]

    # --- solvent exposure of the reactive sulfur -------------------------
    cache = sasa_cache if sasa_cache is not None else {}
    try:
        if "complex" not in cache:                # identical for every chain here
            cache["complex"] = _sasa_by_atom(model)
        complex_areas = cache["complex"]
        ckey = ("chain", chain_id)
        if ckey not in cache:
            cache[ckey] = _sasa_by_atom(_chain_only(model, chain_id))
        chain_areas = cache[ckey]
    except Exception as exc:                      # freesasa chokes on odd files
        return {"status": f"sasa_failed:{type(exc).__name__}", "resname": resname}

    key = (chain_id, str(auth_resseq), "SG")
    sg_sasa_complex = complex_areas.get(key)
    sg_sasa_chain = chain_areas.get(key)
    if sg_sasa_complex is None or sg_sasa_chain is None:
        return {"status": "sg_not_in_sasa", "resname": resname}

    # --- who is packed around the sulfur ---------------------------------
    protein_atoms = [a for a in model.get_atoms()
                     if a.get_parent().id[0] == " " and a.element != "H"]
    ns = NeighborSearch(protein_atoms)

    def residues_within(radius: float, names: set[str], own_chain_only: bool) -> int:
        found = set()
        for atom in ns.search(sg.coord, radius):
            res = atom.get_parent()
            if res is residue:
                continue
            if own_chain_only and res.get_parent().id != chain_id:
                continue
            if res.get_resname().strip() in names:
                found.add((res.get_parent().id, res.id[1]))
        return len(found)

    def heavy_within(radius: float, own_chain_only: bool) -> int:
        return len([a for a in ns.search(sg.coord, radius)
                    if a.get_parent() is not residue
                    and not (own_chain_only and a.get_parent().get_parent().id != chain_id)])

    n_aromatic = residues_within(aromatic_radius, AROMATIC, False)
    n_basic = residues_within(basic_radius, BASIC, False)
    n_heavy_8 = heavy_within(8.0, False)

    n_aromatic_own = residues_within(aromatic_radius, AROMATIC, True)
    n_basic_own = residues_within(basic_radius, BASIC, True)
    n_heavy_8_own = heavy_within(8.0, True)

    # How much of this site is contributed by other chains. 0 means the whole
    # environment is intrachain and the two scopes agree.
    n_chains_in_shell = len({a.get_parent().get_parent().id
                             for a in ns.search(sg.coord, 8.0)})

    # --- is anything bound in this site? (outlier hunting) ----------------
    ligand_name, ligand_dist = None, None
    het_atoms = [a for a in model.get_atoms()
                 if a.get_parent().id[0] != " " and not _is_water_or_ion(a.get_parent())
                 and a.element != "H"]
    if het_atoms:
        ns_het = NeighborSearch(het_atoms)
        close = ns_het.search(sg.coord, 5.0)
        if close:
            nearest = min(close, key=lambda a: a - sg)
            ligand_name = nearest.get_parent().get_resname().strip()
            ligand_dist = round(float(nearest - sg), 2)

    return {
        "status": "ok",
        "resname": resname,
        "sg_sasa_complex": round(sg_sasa_complex, 2),
        "sg_sasa_chain": round(sg_sasa_chain, 2),
        "sg_rel_exposure": round(sg_sasa_complex / SG_REF_SASA, 4),
        "sg_rel_exposure_chain": round(sg_sasa_chain / SG_REF_SASA, 4),
        "n_aromatic_6A": n_aromatic,
        "n_basic_8A": n_basic,
        "n_heavy_atoms_8A": n_heavy_8,
        "n_aromatic_6A_chain": n_aromatic_own,
        "n_basic_8A_chain": n_basic_own,
        "n_heavy_atoms_8A_chain": n_heavy_8_own,
        "n_chains_in_8A_shell": n_chains_in_shell,
        "ligand_within_5A": ligand_name,
        "ligand_min_dist": ligand_dist,
    }
