"""MOLECULAR INTELLIGENCE AGENT — what a compound is, computed and looked up.

Two kinds of number live here and they are kept apart on purpose:

  * **Computed** — RDKit derives these from the structure you gave it. They are
    deterministic and exactly reproducible, and they are not measurements. A
    computed logP is a model of lipophilicity, not a measured one.
  * **Looked up** — PubChem's curated record for a named compound.

Mixing them is how "cLogP 3.2" ends up being read as an experimental value. The
record states which is which, and the agent is graded PREDICTED rather than
MEASURED for exactly that reason.
"""
from __future__ import annotations

import time

from . import sources
from .evidence import Evidence, Grade, Source, Status, new

AGENT = "molecular-intelligence"

# Lipinski's rule of five, as the thresholds he published. Stated as a
# historical generalisation about ORAL drugs, never as a filter: the platform
# already found, in its own property-profile work, that applying oral
# drug-likeness to every class marks down approved antibacterials.
LIPINSKI = {"mw": 500, "logp": 5, "hbd": 5, "hba": 10}


def _rdkit():
    try:
        from rdkit import Chem, RDLogger
        from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors
        RDLogger.DisableLog("rdApp.*")
        return Chem, Descriptors, Crippen, rdMolDescriptors
    except Exception:                                  # noqa: BLE001
        return None


def available() -> tuple[bool, str]:
    return (True, "RDKit available") if _rdkit() else \
        (False, "RDKit is not installed; computed properties are unavailable")


def describe(smiles: str | None = None, *, name: str | None = None,
             refresh: bool = False) -> Evidence:
    """Characterise one compound, from a SMILES, a name, or both."""
    t0 = time.time()
    ev = new(AGENT, f"what is {name or smiles}?")
    value: dict = {"input_smiles": smiles, "input_name": name}

    # ---- looked up ---------------------------------------------------------
    if name:
        try:
            rec = sources.pubchem_compound(name, refresh=refresh)
        except sources.SourceError as exc:
            ev.limitations.append(f"PubChem lookup failed ({exc}); only computed "
                                  f"properties are shown")
            rec = None
        if rec is None and not smiles:
            ev.empty(f"PubChem has no compound named {name!r}")
            ev.seconds = round(time.time() - t0, 2)
            return ev
        if rec:
            value["pubchem"] = {
                "cid": rec.get("CID"), "formula": rec.get("MolecularFormula"),
                "mw": rec.get("MolecularWeight"), "iupac": rec.get("IUPACName"),
                "inchikey": rec.get("InChIKey"), "smiles": rec.get("SMILES"),
                "xlogp": rec.get("XLogP"), "tpsa": rec.get("TPSA"),
            }
            ev.sources.append(Source(
                db="PubChem", identifier=str(rec.get("CID", name)),
                url=f"https://pubchem.ncbi.nlm.nih.gov/compound/{rec.get('CID')}",
                title=rec.get("IUPACName") or name))
            smiles = smiles or rec.get("SMILES")

    if not smiles:
        ev.empty("nothing to characterise: no SMILES, and no name that resolved")
        ev.seconds = round(time.time() - t0, 2)
        return ev

    # ---- computed ----------------------------------------------------------
    kit = _rdkit()
    if kit is None:
        ev.value = value
        ev.grade = Grade.AGGREGATED
        ev.status = Status.OK
        ev.summary = "PubChem record only; RDKit is not installed here."
        ev.limitations.append(available()[1])
        ev.seconds = round(time.time() - t0, 2)
        return ev

    Chem, Descriptors, Crippen, rdMD = kit
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return ev.fail(f"RDKit could not parse the SMILES {smiles!r}")

    # If the record is a salt, characterise the PARENT and say so. Reporting a
    # counter-ion's mass as the drug's is wrong in a way that looks plausible.
    parent = strip_salt(mol)
    if parent.GetNumHeavyAtoms() < mol.GetNumHeavyAtoms():
        value["salt_form"] = salt_form(name or "") or "counter-ion in the record"
        value["salt_stripped"] = True
        ev.limitations.append(
            f"The record for {name or smiles!r} is a salt. Properties below "
            f"describe the parent molecule; the salt's formula weight is higher "
            f"and is not what a medicinal chemist means by the compound's MW.")
        mol = parent

    computed = {
        "canonical_smiles": Chem.MolToSmiles(mol),
        "formula": rdMD.CalcMolFormula(mol),
        "mw": round(Descriptors.MolWt(mol), 2),
        "heavy_atoms": mol.GetNumHeavyAtoms(),
        "clogp": round(Crippen.MolLogP(mol), 2),
        "tpsa": round(Descriptors.TPSA(mol), 1),
        "hbd": Descriptors.NumHDonors(mol),
        "hba": Descriptors.NumHAcceptors(mol),
        "rotatable_bonds": Descriptors.NumRotatableBonds(mol),
        "rings": rdMD.CalcNumRings(mol),
        "aromatic_rings": rdMD.CalcNumAromaticRings(mol),
        "fraction_csp3": round(rdMD.CalcFractionCSP3(mol), 3),
        "stereocentres": len(Chem.FindMolChiralCenters(mol, includeUnassigned=True)),
        "inchikey": Chem.MolToInchiKey(mol),
    }
    value["computed"] = computed

    breaches = [k for k, limit in (("mw", LIPINSKI["mw"]), ("clogp", LIPINSKI["logp"]),
                                   ("hbd", LIPINSKI["hbd"]), ("hba", LIPINSKI["hba"]))
                if computed[k] > limit]
    value["lipinski_breaches"] = breaches

    # cross-check the two sources rather than presenting them as one
    pc = value.get("pubchem") or {}
    if pc.get("inchikey") and pc["inchikey"] != computed["inchikey"]:
        ev.contradictions.append(
            f"PubChem's InChIKey ({pc['inchikey']}) differs from the one computed "
            f"from the supplied SMILES ({computed['inchikey']}) — these are not the "
            f"same molecule, possibly a different salt, tautomer or stereoisomer")

    ev.value = value
    ev.grade = Grade.PREDICTED       # computed descriptors are not measurements
    ev.status = Status.OK
    ev.summary = (f"{computed['formula']}, MW {computed['mw']}, cLogP "
                  f"{computed['clogp']}, TPSA {computed['tpsa']}, "
                  f"{computed['rotatable_bonds']} rotatable bonds"
                  + (f"; {len(breaches)} Lipinski breach"
                     f"{'es' if len(breaches) != 1 else ''} ({', '.join(breaches)})"
                     if breaches else "; within Lipinski's thresholds"))
    ev.uncertainty = (
        "Every property above is COMPUTED from the structure, not measured. "
        "cLogP in particular is a model of lipophilicity and routinely differs "
        "from a measured logD by a log unit or more.")
    ev.limitations.append(
        "Lipinski's rule of five is a generalisation about ORAL small molecules. "
        "Applying it as a filter marks down whole classes that work — this "
        "platform measured exactly that on approved antibacterials — so breaches "
        "are counted and reported, never used to reject a compound.")
    ev.seconds = round(time.time() - t0, 2)
    return ev


# Counter-ions and hydrates appended to a drug name. PubChem returns the SALT
# for these, so the molecular weight is the salt's: "tofacitinib citrate" is
# 504 Da while tofacitinib itself is 312. Averaging the two across a target's
# compounds produces a chemical-space summary that describes neither.
SALT_FORMERS = ("citrate", "hydrochloride", "hcl", "maleate", "mesylate",
                "tartrate", "succinate", "fumarate", "sulfate", "sulphate",
                "sodium", "potassium", "calcium", "besylate", "tosylate",
                "acetate", "phosphate", "bromide", "chloride", "hemihydrate",
                "monohydrate", "dihydrate", "hydrate")


def salt_form(name: str) -> str | None:
    """The counter-ion or hydrate in a drug name, if the name carries one."""
    low = f" {name.lower().strip()} "
    for s in SALT_FORMERS:
        if f" {s} " in low:
            return s
    return None


def strip_salt(mol):
    """Largest covalent fragment — the parent drug, not its counter-ion."""
    kit = _rdkit()
    if kit is None or mol is None:
        return mol
    Chem = kit[0]
    # sanitizeFrags=True matters: an unsanitised fragment has no ring info, and
    # every descriptor that touches rings then raises rather than returning.
    try:
        frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
    except Exception:                               # noqa: BLE001
        return mol
    if len(frags) <= 1:
        return mol
    return max(frags, key=lambda m: m.GetNumHeavyAtoms())


def similarity(a: str, b: str) -> float | None:
    """Tanimoto over Morgan fingerprints. None if either SMILES will not parse."""
    kit = _rdkit()
    if kit is None:
        return None
    Chem = kit[0]
    from rdkit.Chem import rdFingerprintGenerator
    from rdkit import DataStructs
    ma, mb = Chem.MolFromSmiles(a), Chem.MolFromSmiles(b)
    if ma is None or mb is None:
        return None
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    return round(DataStructs.TanimotoSimilarity(
        gen.GetFingerprint(ma), gen.GetFingerprint(mb)), 3)
