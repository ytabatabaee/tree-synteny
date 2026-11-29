"""Compatibility imports for the former TreeSynteny package name."""

from importlib import import_module
from pathlib import Path
import sys

import tree_synteny
from tree_synteny import __version__ as __version__

__all__ = tree_synteny.__all__
for name in __all__:
    globals()[name] = getattr(tree_synteny, name)

# Alias module objects, including dataclass identities and monkeypatch targets.
for path in sorted(Path(import_module("tree_synteny").__file__).parent.glob("*.py")):
    if not path.stem.startswith("_"):
        module = import_module(f"tree_synteny.{path.stem}")
        globals()[path.stem] = module
        sys.modules[f"{__name__}.{path.stem}"] = module
