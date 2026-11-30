"""Declarative, exact-site molecular graph transformations."""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from hashlib import sha256
from itertools import product
from pathlib import Path

import yaml
from rdkit import Chem

from .molecules import MoleculeRecord, atom_index, parse_smiles


BOND_TYPES = {"single": Chem.BondType.SINGLE, "double": Chem.BondType.DOUBLE, "triple": Chem.BondType.TRIPLE}
MATCH_LIMIT = 10000
OPPORTUNITY_LIMIT = 100000


class UnsupportedTransformation(ValueError):
    """The graph edit requires chemistry outside the supported execution rules."""


@dataclass(frozen=True)
class ReactionTemplate:
    template_id: str
    version: int
    name: str
    description: str
    core_group: str
    modifier_group: str
    core_smarts: str
    modifier_smarts: str
    bond_edits: tuple[tuple[int, int, str | None, str | None], ...]
    leaving_atoms: tuple[int, ...]
    hydrogen_losses: tuple[int, ...]
    rationale: str
    limitations: str
    stereo_rule: str = "preserve"

    @property
    def signature(self):
        return sha256(repr(self).encode()).hexdigest()


@dataclass(frozen=True)
class Site:
    group: str
    atoms: tuple[tuple[int, int], ...]

    @property
    def ids(self):
        return tuple(atom_id for _, atom_id in self.atoms)


@dataclass(frozen=True)
class Opportunity:
    template: ReactionTemplate
    core_record: tuple[str, int, str]
    modifier_record: tuple[str, int, str]
    core_site: Site
    modifier_site: Site

    @property
    def key(self):
        return sha256(repr((self.template.signature, self.core_record, self.modifier_record,
                           self.core_site.atoms, self.modifier_site.atoms)).encode()).hexdigest()


ACID = "[CX3+0:1](=[OX1+0:2])[OX2H1+0:3]"
ALCOHOL = "[OX2H1+0;!$([O][CX3](=O)):4][#6:5]"
AMINE = "[NX3+0;H1,H2;!$(NC=[O,S,N]):4]"

TEMPLATES = (
    ReactionTemplate(
        "acid_amide", 1, "Carboxylic acid–amine amide", "Formal condensation of a carboxylic acid and a primary or secondary amine.",
        "Carboxylic acid", "Amine", ACID, AMINE, ((1, 3, "single", None), (1, 4, None, "single")),
        (3,), (4,), "Acyl substitution connectivity model.", "Neutral reactive groups only. Amide and guanidine nitrogens excluded.",
    ),
    ReactionTemplate(
        "acid_ester", 1, "Carboxylic acid–alcohol ester", "Formal esterification of a core carboxylic acid.",
        "Carboxylic acid", "Alcohol / phenol", ACID, ALCOHOL,
        ((1, 3, "single", None), (1, 4, None, "single")), (3,), (4,),
        "Acyl substitution connectivity model.", "Neutral reactive groups only. Does not assign reaction conditions.",
    ),
    ReactionTemplate(
        "alcohol_acyl", 1, "Alcohol–carboxylic acid ester", "Formal acylation of a core hydroxyl.",
        "Alcohol / phenol", "Carboxylic acid", ALCOHOL, ACID,
        ((1, 3, "single", None), (1, 4, None, "single")), (3,), (4,),
        "Acyl substitution connectivity model.", "Neutral reactive groups only. Does not assign reaction conditions.",
    ),
    ReactionTemplate(
        "amine_acyl", 1, "Amine–carboxylic acid amide", "Formal acylation of a core primary or secondary amine.",
        "Amine", "Carboxylic acid", AMINE, ACID,
        ((1, 3, "single", None), (1, 4, None, "single")), (3,), (4,),
        "Acyl substitution connectivity model.", "Neutral reactive groups only. Amide and guanidine nitrogens excluded.",
    ),
    ReactionTemplate(
        "alcohol_sulfate", 1, "Alcohol–sulfuric acid sulfate ester", "Formal sulfate esterification of a core hydroxyl.",
        "Alcohol / phenol", "Sulfuric acid", ALCOHOL, "[S+0:1](=O)(=O)([OH+0:3])[OH+0]",
        ((1, 3, "single", None), (1, 4, None, "single")), (3,), (4,),
        "Formal substitution at sulfur.", "Requires explicit sulfuric acid. Biological sulfation requires separate evidence.",
    ),
    ReactionTemplate(
        "alcohol_phosphate", 1, "Alcohol–phosphoric acid phosphate ester", "Formal phosphate esterification of a core hydroxyl.",
        "Alcohol / phenol", "Phosphoric acid", ALCOHOL, "[P+0:1](=O)([OH+0:3])([OH+0])[OH+0]",
        ((1, 3, "single", None), (1, 4, None, "single")), (3,), (4,),
        "Formal substitution at phosphorus.", "Requires explicit phosphoric acid. Biological phosphorylation requires separate evidence.",
    ),
)


@lru_cache(maxsize=256)
def _query(smarts: str):
    query = Chem.MolFromSmarts(smarts)
    if query is None or not query.GetNumAtoms():
        raise ValueError(f"Invalid reactant SMARTS: {smarts}")
    return query


def validate_template(template):
    core, modifier = _query(template.core_smarts), _query(template.modifier_smarts)
    maps = [atom.GetAtomMapNum() for query in (core, modifier) for atom in query.GetAtoms() if atom.GetAtomMapNum()]
    leaving = set(template.leaving_atoms)
    if not template.template_id or not template.name or template.version < 1 or template.stereo_rule != "preserve":
        raise ValueError("Templates need an ID, a name, a positive version, and the preserve stereo rule.")
    if not maps or len(set(maps)) != len(maps) or not leaving.issubset(maps):
        raise ValueError("Template map labels must be unique and cover the leaving atoms.")
    if not set(template.hydrogen_losses).issubset(set(maps) - leaving) or not template.bond_edits:
        raise ValueError("Template needs valid hydrogen-loss labels and at least one bond edit.")
    seen = set()
    for a, b, before, after in template.bond_edits:
        pair = frozenset((a, b))
        if a == b or a not in maps or b not in maps or pair in seen or before == after:
            raise ValueError("Invalid or repeated mapped bond edit.")
        if any(value not in BOND_TYPES for value in (before, after) if value is not None):
            raise ValueError("Supported bond orders are single, double, and triple.")
        if after is not None and pair & leaving:
            raise ValueError("A product bond cannot reference a leaving atom.")
        seen.add(pair)


def load_templates(path: Path | None = None) -> tuple[ReactionTemplate, ...]:
    templates = list(TEMPLATES)
    if path is not None:
        with path.open(encoding="utf-8-sig") as stream:
            payload = yaml.safe_load(stream)
        if not isinstance(payload, dict) or payload.get("schema_version") != 1 or not isinstance(payload.get("templates"), list):
            raise ValueError("Reaction template files require schema_version 1 and a templates list.")
        for item in payload["templates"]:
            if not isinstance(item, dict):
                raise ValueError("A reaction template must be a mapping.")
            values = dict(item)
            try:
                values["bond_edits"] = tuple(tuple(edit) for edit in values["bond_edits"])
                for key in ("leaving_atoms", "hydrogen_losses"):
                    values[key] = tuple(values[key])
                templates.append(ReactionTemplate(**values))
            except (TypeError, KeyError) as exc:
                raise ValueError(f"Invalid reaction template fields: {exc}") from exc
    keys = set()
    for template in templates:
        try:
            validate_template(template)
        except (TypeError, AttributeError) as exc:
            raise ValueError(f"Invalid reaction template {template.template_id!r}: {exc}") from exc
        key = (template.template_id, template.version)
        if key in keys:
            raise ValueError(f"Repeated reaction template: {key}")
        keys.add(key)
    return tuple(templates)


@lru_cache(maxsize=2048)
def _sites(mapped_smiles: str, smarts: str, group: str) -> tuple[Site, ...]:
    mol = parse_smiles(mapped_smiles)
    if len(Chem.GetMolFrags(mol)) != 1:
        return ()
    query = _query(smarts)
    matches = mol.GetSubstructMatches(query, uniquify=False, useChirality=True, maxMatches=MATCH_LIMIT + 1)
    if len(matches) > MATCH_LIMIT:
        raise ValueError(f"{group} matching exceeded {MATCH_LIMIT:,} matches. Use a more specific template.")
    labels = tuple(atom.GetAtomMapNum() for atom in query.GetAtoms())
    return tuple(dict.fromkeys(
        Site(group, tuple(sorted((label, mol.GetAtomWithIdx(idx).GetAtomMapNum())
                                 for label, idx in zip(labels, match) if label)))
        for match in matches
    ))


def matching_sites(record: MoleculeRecord, template: ReactionTemplate, selected=frozenset()) -> tuple[Site, ...]:
    if record.category == "core":
        sites = _sites(record.mapped_smiles, template.core_smarts, template.core_group)
    else:
        sites = _sites(record.mapped_smiles, template.modifier_smarts, template.modifier_group)
    return tuple(site for site in sites if not selected or selected.intersection(site.ids))


def record_key(record: MoleculeRecord):
    return record.molecule_id, record.version, sha256(record.mapped_smiles.encode()).hexdigest()


def discover(core, modifier, templates=TEMPLATES, core_atoms=frozenset(), modifier_atoms=frozenset()):
    if core.category != "core" or modifier.category != "modifier":
        raise ValueError("Reaction discovery requires a core and a modifier in their assigned roles.")
    results = []
    core_key, modifier_key = record_key(core), record_key(modifier)
    for template in templates:
        left = matching_sites(core, template, core_atoms)
        right = matching_sites(modifier, template, modifier_atoms)
        if len(results) + len(left) * len(right) > OPPORTUNITY_LIMIT:
            raise ValueError(f"Discovery exceeded {OPPORTUNITY_LIMIT:,} opportunities. Restrict the templates or select a site.")
        results.extend(Opportunity(template, core_key, modifier_key, a, b) for a, b in product(left, right))
    return tuple(results)


def _stereo_signature(mol):
    """Use immutable atom correspondence and local neighbor order, not CIP names."""
    signature = {}
    for atom in mol.GetAtoms():
        tag = atom.GetChiralTag()
        if tag == Chem.ChiralType.CHI_UNSPECIFIED:
            continue
        key = atom.GetIntProp("product_identity")
        neighbors = [n.GetIntProp("product_identity") for n in atom.GetNeighbors()]
        inversions = sum(a > b for i, a in enumerate(neighbors) for b in neighbors[i + 1:])
        if tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
            tag = (tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW) ^ bool(inversions % 2)
            neighbors.sort()
        signature[("atom", key)] = (tag, tuple(neighbors))
    for bond in mol.GetBonds():
        stereo = bond.GetStereo()
        if stereo in (Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY):
            continue
        begin, end = (a.GetIntProp("product_identity") for a in (bond.GetBeginAtom(), bond.GetEndAtom()))
        refs = [mol.GetAtomWithIdx(idx).GetIntProp("product_identity") for idx in bond.GetStereoAtoms()]
        if begin > end:
            begin, end = end, begin
            refs.reverse()
        same = stereo in (Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOZ)
        opposite = stereo in (Chem.BondStereo.STEREOTRANS, Chem.BondStereo.STEREOE)
        if len(refs) == 2 and (same or opposite):
            # E/Z priority can change if a remote substituent is edited.
            # Express the relation relative to the lowest stable ID at each end.
            invert = False
            for endpoint, other, reference in ((begin, end, refs[0]), (end, begin, refs[1])):
                atom = next(a for a in (bond.GetBeginAtom(), bond.GetEndAtom()) if a.GetIntProp("product_identity") == endpoint)
                choices = sorted(n.GetIntProp("product_identity") for n in atom.GetNeighbors() if n.GetIntProp("product_identity") != other)
                invert ^= bool(choices and reference != choices[0])
            signature[("bond", begin, end)] = same ^ invert
        else:
            signature[("bond", begin, end)] = (stereo, tuple(refs))
    groups = tuple(sorted(
        (str(group.GetGroupType()), tuple(sorted(a.GetIntProp("product_identity") for a in group.GetAtoms())))
        for group in mol.GetStereoGroups()
    ))
    return signature, groups


def execute(core: MoleculeRecord, modifier: MoleculeRecord, opportunity: Opportunity):
    template = opportunity.template
    validate_template(template)
    if record_key(core) != opportunity.core_record or record_key(modifier) != opportunity.modifier_record:
        raise ValueError("Approved opportunity refers to a different reactant revision.")
    if opportunity.core_site not in matching_sites(core, template) or opportunity.modifier_site not in matching_sites(modifier, template):
        raise ValueError("Approved atom IDs do not match the selected template.")
    left, right = core.mol(), modifier.mol()
    offset = left.GetNumAtoms()
    atom_refs = {
        **{label: atom_index(left)[atom_id] for label, atom_id in opportunity.core_site.atoms},
        **{label: offset + atom_index(right)[atom_id] for label, atom_id in opportunity.modifier_site.atoms},
    }
    rw = Chem.RWMol(Chem.CombineMols(left, right))
    correspondence = []
    for atom in rw.GetAtoms():
        idx = atom.GetIdx()
        product_id = idx + 1
        correspondence.append({"role": "core" if idx < offset else "modifier",
                               "reactant_atom_id": atom.GetAtomMapNum(), "product_atom_id": product_id})
        atom.SetIntProp("product_identity", product_id)
        atom.SetAtomMapNum(product_id)
    before_stereo, before_groups = _stereo_signature(rw)
    charge = Chem.GetFormalCharge(rw)
    radicals = sum(atom.GetNumRadicalElectrons() for atom in rw.GetAtoms())
    for label in template.hydrogen_losses:
        atom = rw.GetAtomWithIdx(atom_refs[label])
        implicit_or_bracket_h = atom.GetTotalNumHs()
        if implicit_or_bracket_h < 1:
            raise UnsupportedTransformation("The hydrogen-loss rule requires an implicit or bracket hydrogen.")
        atom.SetNumExplicitHs(implicit_or_bracket_h - 1)
        atom.SetNoImplicit(True)
    for a, b, before, after in template.bond_edits:
        i, j = atom_refs[a], atom_refs[b]
        bond = rw.GetBondBetweenAtoms(i, j)
        if (bond.GetBondType() if bond else None) != BOND_TYPES.get(before):
            raise ValueError("The approved reactant bond does not have the required bond order.")
        if before is not None:
            rw.RemoveBond(i, j)
        if after is not None:
            rw.AddBond(i, j, BOND_TYPES[after])
    for idx in sorted((atom_refs[label] for label in template.leaving_atoms), reverse=True):
        if rw.GetAtomWithIdx(idx).GetDegree():
            raise UnsupportedTransformation("A leaving atom still has a bond. Define its bond removals explicitly.")
        rw.RemoveAtom(idx)
        correspondence[idx]["product_atom_id"] = None
    mol = rw.GetMol()
    mol.RemoveAllConformers()
    Chem.SanitizeMol(mol)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    if len(Chem.GetMolFrags(mol)) != 1:
        raise ValueError("Transformation did not produce a single connected molecule.")
    if Chem.GetFormalCharge(mol) != charge or sum(a.GetNumRadicalElectrons() for a in mol.GetAtoms()) != radicals:
        raise ValueError("Transformation changed formal charge or radical count.")
    after_stereo, after_groups = _stereo_signature(mol)
    if after_stereo != before_stereo or after_groups != before_groups:
        raise UnsupportedTransformation("Transformation did not preserve all defined stereochemical configurations.")
    return mol, correspondence
