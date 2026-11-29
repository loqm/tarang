"""
tarang._compat

Names from before v0.1.0 that were removed in v0.2.0. Since v0.1.0 they worked with a
DeprecationWarning; now using one stops with an error that names its replacement, instead
of Python's bare "unexpected keyword" or "no attribute".

* ``renamed_params(old="new", ...)``: decorator for functions and methods. An old keyword
  raises TypeError naming the new one. Positional calls are unaffected.
* ``removed_params(name="what to use instead", ...)``: decorator for a keyword that has no
  one-to-one replacement. It raises TypeError with the given hint.
* ``RenamedAttributes``: mixin for classes whose attributes were renamed. Reading or
  writing an old attribute name raises AttributeError naming the new one.
* ``deprecated_module_names(module_globals, {"oldName": "NewName"})``: returns a module
  ``__getattr__`` (PEP 562), so ``from pkg import oldName`` raises ImportError naming the
  new class. (An AttributeError there would reach the user as Python's bare "cannot
  import name".)

Exposes: renamed_params, removed_params, RenamedAttributes, deprecated_module_names,
removed_message.

The pre-v0.1.0 package names (``gratingCoupler`` etc.) and the top-level package layout
are not aliased: ``python -m tarang.migrate`` rewrites old imports instead.
"""

from __future__ import annotations

import functools

RENAMED_IN = "v0.1.0"
REMOVED_IN = "v0.2.0"


def removed_message(kind: str, old: str, new: str) -> str:
    """The error text for an old name: what it is now called, and since when."""
    return (f"{kind} '{old}' was renamed '{new}' in TARANG {RENAMED_IN}, and the old name was "
            f"removed in {REMOVED_IN}; use '{new}'.")


# --------------------------------------------------------------------------- #
# Keyword arguments
# --------------------------------------------------------------------------- #
def renamed_params(**old_to_new: str):
    """Decorator: an old keyword name raises TypeError naming the new one."""

    def decorate(func):
        @functools.wraps(func)
        def wrapper(*args, **kwargs):
            for old, new in old_to_new.items():
                if old in kwargs:
                    raise TypeError(f"{func.__qualname__}(): "
                                    + removed_message("keyword argument", old, new))
            return func(*args, **kwargs)

        wrapper.__renamed_params__ = dict(old_to_new)
        return wrapper

    return decorate


def removed_params(**name_to_hint: str):
    """Decorator: a removed keyword with no one-to-one replacement raises TypeError with a
    hint on what to pass instead."""

    def decorate(func):
        @functools.wraps(func)
        def wrapper(*args, **kwargs):
            for name, hint in name_to_hint.items():
                if name in kwargs:
                    raise TypeError(f"{func.__qualname__}(): keyword argument '{name}' was "
                                    f"removed in TARANG {REMOVED_IN}; {hint}")
            return func(*args, **kwargs)

        wrapper.__removed_params__ = dict(name_to_hint)
        return wrapper

    return decorate


# --------------------------------------------------------------------------- #
# Attributes
# --------------------------------------------------------------------------- #
class RenamedAttributes:
    """Mixin: old attribute names (``_renamed_attrs``) raise AttributeError naming the new."""

    _renamed_attrs: dict = {}

    def __getattr__(self, name):            # only called when normal lookup fails
        new = type(self)._renamed_attrs.get(name)
        if new is None:
            raise AttributeError(f"{type(self).__name__!r} object has no attribute {name!r}")
        raise AttributeError(f"{type(self).__name__}: "
                             + removed_message("attribute", name, new))

    def __setattr__(self, name, value):
        new = type(self)._renamed_attrs.get(name)
        if new is not None:
            raise AttributeError(f"{type(self).__name__}: "
                                 + removed_message("attribute", name, new))
        object.__setattr__(self, name, value)


# --------------------------------------------------------------------------- #
# Module-level names (classes, functions)
# --------------------------------------------------------------------------- #
def deprecated_module_names(module_globals: dict, old_to_new: dict):
    """Return a PEP 562 module ``__getattr__``: an old name raises ImportError naming the
    new one; any other missing name raises the usual AttributeError."""
    module_name = module_globals.get("__name__", "?")

    def __getattr__(name):
        new = old_to_new.get(name)
        if new is None:
            raise AttributeError(f"module {module_name!r} has no attribute {name!r}")
        raise ImportError(removed_message("name", f"{module_name}.{name}",
                                          f"{module_name}.{new}"), name=name)

    return __getattr__
