"""v1.4.0: the mixed-event pT2 moments in ``ptb3d`` and their load-time check.

Stage B fills ``ptb3d/mixed_*`` for the same pairs, at the same place, as
``spectra/n_mixed``, so ``mixed_counts`` must be the ``i_pt2`` projection of
``n_mixed``. :func:`pi0.io.check_ptb_mixed` enforces that. A stand-in object
carries only what the check reads (no ROOT file needed).
"""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

from pi0.io import SchemaError, check_ptb_mixed

N3D, NMGG = 6, 5


def _data(mixed_counts, s2=True, s4=True):
    rng = np.random.default_rng(3)
    proj = rng.integers(0, 50, size=(N3D, NMGG))
    return SimpleNamespace(
        mixed_3d=lambda: proj,
        ptb_mixed_counts=None if mixed_counts is None else mixed_counts(proj),
        ptb_mixed_sum_pt2=rng.random((N3D, NMGG)) if s2 else None,
        ptb_mixed_sum_pt4=rng.random((N3D, NMGG)) if s4 else None,
    )


def test_pre_v140_file_passes() -> None:
    """A file with none of the mixed columns (written before v1.4.0) is accepted."""
    check_ptb_mixed(_data(None, s2=False, s4=False))


def test_consistent_mixed_counts_pass() -> None:
    """mixed_counts equal to the i_pt2 projection of n_mixed is accepted."""
    check_ptb_mixed(_data(lambda p: p.copy()))


def test_inconsistent_mixed_counts_refused() -> None:
    """One count off anywhere makes the moments a different sample: refused."""
    def off_by_one(p):
        q = p.copy()
        q[2, 3] += 1
        return q

    with pytest.raises(SchemaError, match="i_pt2 projection of spectra/n_mixed"):
        check_ptb_mixed(_data(off_by_one))


def test_partial_columns_refused() -> None:
    """Some but not all of the three mixed columns: refused."""
    with pytest.raises(SchemaError, match="only some"):
        check_ptb_mixed(_data(lambda p: p.copy(), s4=False))
