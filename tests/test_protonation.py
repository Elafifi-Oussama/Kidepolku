"""Compare the pH 7 rules with molecules whose pKa values are in every textbook."""

from typing import Any

import pytest

from kidepolku._protonation import adjust, undecided

Chem: Any = pytest.importorskip("rdkit.Chem")


def form(smiles: str) -> str:
    """Return the canonical SMILES at pH 7, with stereo left out."""
    mol, _ = adjust(Chem.AddHs(Chem.MolFromSmiles(smiles)))
    return str(Chem.MolToSmiles(Chem.RemoveHs(mol), isomericSmiles=False))


def plain(smiles: str) -> str:
    return str(Chem.MolToSmiles(Chem.MolFromSmiles(smiles), isomericSmiles=False))


@pytest.mark.parametrize(
    ("given", "expected"),
    [
        # Acids that lose their proton.
        ("CC(=O)Oc1ccccc1C(=O)O", "CC(=O)Oc1ccccc1C(=O)[O-]"),  # aspirin 3.5
        ("C(=O)O", "C(=O)[O-]"),  # formic acid 3.8
        ("CS(=O)(=O)O", "CS(=O)(=O)[O-]"),  # methanesulfonic acid -1.9
        ("OS(=O)(=O)O", "[O-]S(=O)(=O)[O-]"),  # sulfuric acid -3, 2.0
        ("OP(=O)(O)O", "OP(=O)([O-])O"),  # phosphoric acid 2.1, 7.2
        ("CP(=O)(O)O", "CP(=O)([O-])O"),  # methylphosphonic acid 2.4, 7.8
        ("COP(=O)(O)O", "COP(=O)([O-])[O-]"),  # methyl phosphate 1.5, 6.3
        ("COP(=O)(O)OC", "COP(=O)([O-])OC"),  # dimethyl phosphate 1.3
        ("Cc1nnn[nH]1", "Cc1nnn[n-]1"),  # 5-methyltetrazole 5.6
        ("Cc1nn[nH]n1", "Cc1nn[n-]n1"),
        ("O=C1NS(=O)(=O)c2ccccc12", "O=C1[N-]S(=O)(=O)c2ccccc12"),  # saccharin 1.6
        # Ascorbic acid 4.1 at the hydroxyl of C3, warfarin 5.0.
        ("OCC(O)C1OC(=O)C(O)=C1O", "OCC(O)C1OC(=O)C(O)=C1[O-]"),
        (
            "CC(=O)CC(c1ccccc1)c1c(O)c2ccccc2oc1=O",
            "CC(=O)CC(c1ccccc1)c1c([O-])c2ccccc2oc1=O",
        ),
        # Bases that take one.
        ("N", "[NH4+]"),  # ammonia 9.2
        ("CCNCC", "CC[NH2+]CC"),  # diethylamine 10.9
        ("CCN(CC)CC(=O)Nc1c(C)cccc1C", "CC[NH+](CC)CC(=O)Nc1c(C)cccc1C"),  # lidocaine 7.9
        ("CN1CCCC1c1cccnc1", "C[NH+]1CCCC1c1cccnc1"),  # nicotine 8.0 and 3.1
        ("CC(N)=N", "CC(N)=[NH2+]"),  # acetamidine 12.5
        ("NC(N)=N", "NC(N)=[NH2+]"),  # guanidine 13.6
        ("CN(C)C(=N)N=C(N)N", "CN(C)C(=[NH2+])N=C(N)N"),  # metformin 12.4 and 2.8
        ("CN(C)C(=N)NC(=N)N", "CN(C)C(=[NH2+])NC(=N)N"),
        # Both.
        ("C(C(=O)O)N", "[NH3+]CC(=O)[O-]"),  # glycine 2.3, 9.6
        ("NC(CCCN=C(N)N)C(=O)O", "[NH3+]C(CCC[NH+]=C(N)N)C(=O)[O-]"),  # arginine
        ("NCCS(=O)(=O)O", "[NH3+]CCS(=O)(=O)[O-]"),  # taurine
        # The second proton of close diamines binds weakly.
        ("C1CNCCN1", "C1C[NH2+]CCN1"),  # piperazine 9.7, 5.4
        ("NCCN", "[NH3+]CCN"),  # ethylenediamine 9.9, 6.9
        ("NCCCN", "[NH3+]CCC[NH3+]"),  # 1,3-diaminopropane 10.6, 8.9
        ("C1CN2CCN1CC2", "C1C[NH+]2CCN1CC2"),  # DABCO 8.8, 3.0
        ("CN1CCNCC1", "CN1CC[NH2+]CC1"),
        # Forms that carry a charge they do not have at pH 7.
        ("[O-]c1ccccc1", "Oc1ccccc1"),  # phenol 10.0
        ("CC[O-]", "CCO"),
        ("CC[S-]", "CCS"),
        ("[NH3+]c1ccccc1", "Nc1ccccc1"),  # aniline 4.6
        ("c1cc[nH+]cc1", "c1ccncc1"),  # pyridine 5.2
    ],
)
def test_common_groups_at_ph_7(given: str, expected: str) -> None:
    assert form(given) == plain(expected)
    # The result is a fixed point.
    assert form(expected) == plain(expected)


@pytest.mark.parametrize(
    "smiles",
    [
        "CC(N)=O",  # amides
        "CC(=O)Nc1ccc(O)cc1",
        "NC(N)=O",
        "Nc1ccccc1",  # anilines
        "CN(C)c1ccccc1",
        "c1ccncc1",
        "Oc1ccccc1",
        "CS(N)(=O)=O",
        "Cn1c(=O)c2c(ncn2C)n(C)c1=O",  # caffeine
        "Nc1ncnc2[nH]cnc12",  # adenine 4.2
        "NCC(F)(F)F",  # 5.7
        "NCC#N",  # 5.3
        "C1N2CN3CN1CN(C2)C3",  # hexamethylenetetramine 4.9
        "NN",
        "NO",
        "CC(=O)NC(N)=N",  # an acyl guanidine
        "CC(N)=NO",  # an amidoxime
        "COC(=O)O",  # a carbonic acid ester
        "C[N+](C)(C)CCO",
        "C[N+](=O)[O-]",
        "C[N+](C)(C)[O-]",
        "[O-]c1c([N+](=O)[O-])cc([N+](=O)[O-])cc1[N+](=O)[O-]",  # picrate 0.4
        "C[N+](C)(C)CC(=O)[O-]",
    ],
)
def test_groups_that_stay(smiles: str) -> None:
    mol, changes = adjust(Chem.AddHs(Chem.MolFromSmiles(smiles)))
    assert changes == []
    assert Chem.MolToSmiles(Chem.RemoveHs(mol)) == Chem.CanonSmiles(smiles)


def test_every_change_names_its_group_and_pka() -> None:
    mol = Chem.AddHs(Chem.MolFromSmiles("NCCCC(=O)O"))
    done, changes = adjust(mol)
    assert [(c.group, c.charge) for c in changes] == [
        ("carboxylic acid", -1),
        ("aliphatic amine", 1),
    ]
    assert all(c.pka and mol.GetAtomWithIdx(c.atom).GetSymbol() in "NO" for c in changes)
    assert Chem.GetFormalCharge(done) == 0 and done.GetNumAtoms() == mol.GetNumAtoms()


def test_new_protons_get_coordinates() -> None:
    embed: Any = pytest.importorskip("rdkit.Chem.rdDistGeom")
    mol = Chem.AddHs(Chem.MolFromSmiles("NCCCC(=O)O"))
    assert embed.EmbedMolecule(mol, randomSeed=7) == 0
    before = mol.GetConformer().GetPositions()
    done, _ = adjust(mol)
    after = done.GetConformer().GetPositions()
    heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    assert (before[heavy] == after[heavy]).all()
    n = next(a for a in done.GetAtoms() if a.GetSymbol() == "N")
    for near in n.GetNeighbors():
        if near.GetAtomicNum() == 1:
            gap = after[near.GetIdx()] - after[n.GetIdx()]
            assert 0.9 < (gap @ gap) ** 0.5 < 1.15


@pytest.mark.parametrize(
    ("smiles", "words"),
    [
        ("NCCc1c[nH]cn1", "imidazole"),  # histamine 6.0
        ("Cc1cc(NS(=O)(=O)c2ccc(N)cc2)no1", "sulfonamide"),  # sulfamethoxazole 5.7
        ("O=[N+]([O-])c1ccc(O)cc1", "nitrophenol"),  # 7.2
        ("Nc1ccncc1", "aminopyridine"),  # 9.1
        ("O=C1CC(=O)NC(=O)N1", "barbiturate"),
        ("CP(=O)([O-])O", "phosphonic"),
        ("NC(N)=Nc1nc(CSCCC(N)=NS(N)(=O)=O)cs1", "guanidine"),  # famotidine 6.8
        ("CN1C(C(=O)Nc2ccccn2)=C(O)c2ccccc2S1(=O)=O", "enol"),  # piroxicam 6.3
        ("O=c1[nH]c(=O)c2[nH]c(=O)[nH]c2[nH]1", "uric acid"),  # 5.4
    ],
)
def test_groups_near_ph_7_are_reported_but_not_decided(smiles: str, words: str) -> None:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert any(words in group for group, _ in undecided(mol))


@pytest.mark.parametrize(
    "smiles",
    [
        "Cn1c(=O)c2c(ncn2C)n(C)c1=O",  # caffeine
        "Cc1ncc([N+](=O)[O-])n1CCO",  # metronidazole 2.6
        "CC(=O)Oc1ccccc1C(=O)O",
        "O=C(O)c1ccccc1O",
    ],
)
def test_nothing_is_undecided_without_reason(smiles: str) -> None:
    assert undecided(Chem.AddHs(Chem.MolFromSmiles(smiles))) == []


def test_famotidine_is_left_to_the_researcher() -> None:
    famotidine = "NC(N)=Nc1nc(CSCCC(N)=NS(N)(=O)=O)cs1"
    assert form(famotidine) == plain(famotidine)
