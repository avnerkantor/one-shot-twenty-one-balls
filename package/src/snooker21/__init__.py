"""
snooker21 -- the 21-ball single-stroke clearance of Model M, reproducible.

The package carries three things and nothing else:

* :mod:`snooker21.model`     the paper's event-driven Model M simulator,
                             in IEEE double arithmetic;
* :mod:`snooker21.model_mp`  the same algorithm at 80 significant digits,
                             with the model parameters as exact decimals
                             and no post-event separation nudge;
* :mod:`snooker21.witness`   the witness shot of the paper, with helpers
                             to replay it, check it and map its tolerance
                             window.

The two simulators are the paper's own files, carried over unchanged, so
that what a reader installs is what produced the published numbers.

A one-line check::

    python -m snooker21 verify --fast --log
"""

__version__ = "0.1.0"

from .witness import (  # noqa: F401
    Replay,
    Shot,
    intervals,
    load_witness,
    replay,
    scan,
    trajectories,
    verify,
    witness_metadata,
)

__all__ = [
    "__version__",
    "Shot",
    "Replay",
    "load_witness",
    "witness_metadata",
    "replay",
    "verify",
    "scan",
    "intervals",
    "trajectories",
]
