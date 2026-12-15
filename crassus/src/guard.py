"""
Preregistration guard.
======================

Optimisation entry points call ``assert_sealed()`` before doing any work. If the
hold-out register has been loaded into the interpreter — by import, by a stray
notebook cell, by a helpful refactor — the run aborts rather than producing a
result that cannot be trusted to be blind.

This turns PREREGISTRATION.md §6 from a promise into a runtime invariant.
"""

import os
import sys

_HOLDOUT_MODULE = "holdout_register"
_UNLOCK_VAR = "CRASSUS_UNLOCK_HOLDOUT"


def assert_sealed(context: str = "optimisation") -> None:
    """Abort if hold-out values are reachable from this interpreter.

    Called at the top of every module that computes a cost surface, solves a
    cut, or selects among model variants.
    """
    if os.environ.get(_UNLOCK_VAR) == "1":
        raise RuntimeError(
            f"{_UNLOCK_VAR} is set during {context}. Hold-out values must not "
            "be reachable while the model is being computed. Unset it and "
            "rerun. If you are running out-of-sample validation, use "
            "validate_holdout.py, which is the only script permitted to unlock."
        )
    for name in list(sys.modules):
        if name == _HOLDOUT_MODULE or name.endswith("." + _HOLDOUT_MODULE):
            raise RuntimeError(
                f"{_HOLDOUT_MODULE} is loaded during {context}. This run is "
                "not blind and its output must be discarded."
            )


def assert_unlocked(context: str = "validation") -> None:
    """Assert the reverse: we are deliberately in the validation step."""
    if os.environ.get(_UNLOCK_VAR) != "1":
        raise RuntimeError(
            f"{context} requires {_UNLOCK_VAR}=1. This is the out-of-sample "
            "step and is expected to read hold-out values."
        )
