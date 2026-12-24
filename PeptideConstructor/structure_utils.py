"""Small shared helpers for resolving Bio.PDB models and chains."""

from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:  # pragma: no cover - typing only
    from Bio.PDB.Chain import Chain
    from Bio.PDB.Structure import Structure

__all__ = ["get_chain"]


def get_chain(structure: Structure, model_id: int, chain_id: str) -> Chain:
    """Return ``structure[model_id][chain_id]`` with clear error messages.

    Raises
    ------
    ValueError
        If the requested model or chain does not exist; the message lists the
        available chain IDs for a missing chain.
    """
    try:
        model = structure[model_id]
    except KeyError as error:
        raise ValueError(
            "Model {} not found in the structure".format(model_id)
        ) from error
    try:
        return model[chain_id]
    except KeyError as error:
        available = [chain.id for chain in model.get_chains()]
        raise ValueError(
            "Chain {!r} not found in model {} (available chains: {})".format(
                chain_id, model_id, available
            )
        ) from error
