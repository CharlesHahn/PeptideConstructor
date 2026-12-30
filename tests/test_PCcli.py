import pytest

from PeptideConstructor.PCcli import seq2pep


def atoms_of(residue):
    return {atom.get_id() for atom in residue}


def test_empty_sequence_raises_value_error():
    with pytest.raises(ValueError, match="must not be empty"):
        seq2pep("")


@pytest.mark.parametrize("cap", [-1, 4])
def test_invalid_cap_raises_value_error(cap):
    with pytest.raises(ValueError, match="cap must be one of"):
        seq2pep("A", cap=cap)


@pytest.mark.parametrize("ss", ["", "alpha", "A"])
def test_invalid_ss_raises_value_error(ss):
    with pytest.raises(ValueError, match="ss must be one of"):
        seq2pep("A", ss=ss)


@pytest.mark.parametrize(
    "cap, expected_names, expected_seq, expects_oxt",
    [
        (0, ["ALA"], ["A"], True),
        (1, ["ACE", "ALA", "NME"], ["ACE", "A", "NME"], False),
        (2, ["ACE", "ALA"], ["ACE", "A"], True),
        (3, ["ALA", "NME"], ["A", "NME"], False),
    ],
)
def test_cap_residue_names_and_key_atoms(
    cap, expected_names, expected_seq, expects_oxt
):
    peptide, sequence = seq2pep("A", cap=cap)
    residues = list(peptide[0]["A"])

    assert [residue.get_resname() for residue in residues] == expected_names
    assert sequence == expected_seq
    assert ("OXT" in atoms_of(residues[-1])) is expects_oxt

    if "ACE" in expected_names:
        assert atoms_of(residues[0]) == {"CH3", "C", "O"}
    if "NME" in expected_names:
        assert atoms_of(residues[-1]) == {"N", "CH3"}


def test_alpha_preset_warns_about_d_amino_acids(capsys):
    seq2pep("aA", ss="a")
    captured = capsys.readouterr()

    assert captured.out == ""
    assert "D-rich peptides" in captured.err
    assert "'la' or 'lb'" in captured.err


def test_alpha_preset_does_not_warn_for_l_amino_acids(capsys):
    seq2pep("AA", ss="a")

    captured = capsys.readouterr()
    assert "D-rich peptides" not in captured.out
    assert "D-rich peptides" not in captured.err


def test_linear_d_sequence_does_not_warn(capsys):
    seq2pep("a")

    captured = capsys.readouterr()
    assert "D-rich peptides" not in captured.out
    assert "D-rich peptides" not in captured.err
