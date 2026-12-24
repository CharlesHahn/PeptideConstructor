"""Runtime hooks that preserve monkeypatch compatibility with the PCcli shim.

The historical :mod:`PeptideConstructor.PCcli` module exposed many private
helpers as module-level names, and callers/tests may monkeypatch those names.
The split implementation lives in the :mod:`PeptideConstructor.cli` package;
helpers that form a compatibility seam are invoked through the functions below,
which resolve the active attribute on the legacy shim when it is loaded and
otherwise fall back to the canonical implementation module.
"""

from __future__ import annotations

import sys
from typing import Any, Mapping

LEGACY_MODULE = "PeptideConstructor.PCcli"


def resolve_legacy(
    name: str, namespace: Mapping[str, Any], fallback: str
) -> Any:
    """Return the active legacy shim attribute or the fallback object."""
    shim = sys.modules.get(LEGACY_MODULE)
    if shim is not None:
        target = getattr(shim, name, None)
        if target is not None:
            return target
    return namespace[fallback]


def call_legacy(
    name: str,
    namespace: Mapping[str, Any],
    fallback: str,
    *args: Any,
    **kwargs: Any
) -> Any:
    """Call a legacy seam attribute, preferring a monkeypatched shim value.

    ``namespace`` is the canonical module's ``vars()`` mapping and ``fallback``
    names the canonical implementation entry point.  When the legacy
    :mod:`PeptideConstructor.PCcli` shim is loaded its attribute ``name`` is
    used instead, so monkeypatching a shim function affects CLI runtime
    behavior exactly as it did before the split.
    """
    target = resolve_legacy(name, namespace, fallback)
    return target(*args, **kwargs)
