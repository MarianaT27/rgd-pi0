"""Reading Stage B's output, and refusing to use it when it says not to.

Stage B writes four flat TTrees plus two blocks of ``TNamed`` provenance
(its own under ``/provenance``, Stage A's propagated verbatim under
``/provenance_stageA``). Everything here is uproot-only: no ROOT, no
dictionary.

The provenance is not decoration. :func:`check_provenance` reads it and turns
it into blockers -- a file skimmed with an RGA-trained GBT fallback, or binned
on placeholder grids, cannot produce a quotable physics number, and this module
will not let one out silently. That refusal is the entire reason Stage B writes
provenance at all.
"""

from __future__ import annotations

import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import uproot
from numpy.typing import NDArray

from .config import Binning, Config, ConfigError, cuts_for_polarity

__all__ = [
    "ProvenanceError",
    "SchemaError",
    "Provenance",
    "StageBData",
    "Blocker",
    "check_provenance",
    "load",
    "preliminary_label",
    "preliminary_label_from_text",
]


class ProvenanceError(RuntimeError):
    """The file's provenance says its contents are not fit to quote."""


class SchemaError(RuntimeError):
    """The file's trees do not match the configured binning."""


@dataclass(frozen=True)
class Provenance:
    """One block of ``TNamed`` provenance, read as name -> title.

    Attributes
    ----------
    directory : str
        The ROOT directory the block was read from.
    entries : dict of str to str
        ``fName -> fTitle`` for every ``TNamed`` in the directory.
    """

    directory: str
    entries: dict[str, str]

    def get(self, key: str, default: str | None = None) -> str | None:
        """Return one provenance value, or ``default`` if absent."""
        return self.entries.get(key, default)

    def require(self, key: str) -> str:
        """Return one provenance value, raising if it is absent.

        Raises
        ------
        ProvenanceError
            If ``key`` is not in the block. A provenance key that the analysis
            depends on and that the file does not carry is a hard error: the
            file was written by a Stage B that did not make the promise this
            code is checking.
        """
        if key not in self.entries:
            raise ProvenanceError(
                f"{self.directory}/{key} is absent. This file was not written by a Stage B "
                f"that records it, so the check that depends on it cannot be performed."
            )
        return self.entries[key]

    def starts_true(self, key: str) -> bool:
        """True if a provenance value begins with ``TRUE``/``true``/``yes``.

        Stage B writes booleans as prose (``"TRUE -- photons scored by a model
        trained on OTHER data"``), so the leading token is the machine-readable
        part and the rest is for the human reading the file.
        """
        val = self.require(key).strip().lower()
        return val.startswith(("true", "yes"))

    def summary(self, keys: tuple[str, ...] = ()) -> str:
        """A compact one-line stamp for plots and CSV headers."""
        picked = keys or tuple(self.entries)
        return "; ".join(f"{k}={self.entries[k]}" for k in picked if k in self.entries)


@dataclass
class Blocker:
    """One reason the file's contents must not be quoted as physics.

    Attributes
    ----------
    key : str
        The provenance key (or config comparison) that raised it.
    message : str
        Human-readable explanation, quoting the file.
    fatal : bool
        ``True`` if this alone disqualifies every physics number in the file.
        ``False`` marks a serious caveat that does not by itself invalidate the
        extraction machinery.
    """

    key: str
    message: str
    fatal: bool = True

    def __str__(self) -> str:
        return f"[{'BLOCKER' if self.fatal else 'WARNING'}] {self.key}: {self.message}"


@dataclass
class StageBData:
    """Stage B's four trees, densified onto the configured binning.

    Attributes
    ----------
    path : pathlib.Path
        The file read.
    binning : Binning
        The binning the arrays are indexed on.
    n_same, n_mixed : numpy.ndarray
        Shape ``(n_4d, n_mgg)``, integer. Same- and mixed-event gamma-gamma
        pair counts.
    sum_q2, sum_xb, sum_z, sum_pt2 : numpy.ndarray
        Shape ``(n_4d, n_mgg)``, float. **Same-event only** kinematic sums,
        weighted by ``n_same`` in the same cell. No mixed pair contributes to
        any of these -- a mixed pair is not a pi0 and its kinematics describe
        nothing (``provenance/abscissa.mixed_excluded``).
    ptb_counts, ptb_sum_pt2, ptb_sum_pt4 : numpy.ndarray
        Shape ``(n_3d, n_mgg)``. Same-event only, as above.
    ptb_mixed_counts, ptb_mixed_sum_pt2, ptb_mixed_sum_pt4 : numpy.ndarray or None
        Shape ``(n_3d, n_mgg)``. The MIXED-EVENT pairs' pT2 moments (Stage B
        v1.4.0+), filled where and when ``n_mixed`` is, with the mixed pair's
        own pT2: the combinatorial background's moments, never an abscissa.
        ``ptb_mixed_counts`` is checked on load to be the ``i_pt2`` projection
        of ``n_mixed``. ``None`` for a file written before v1.4.0.
    n_dis : numpy.ndarray
        Shape ``(n_a,)``, integer. Inclusive DIS events per Grid A cell, filled
        once per event. The normalisation denominator.
    bsa : numpy.ndarray
        Shape ``(n_4d, n_mgg, n_phi, 2)``, integer, with the last axis
        ``[helicity +1, helicity -1]``. Densified from the sparse tree **via
        its index columns** -- a positional read of that tree is silently wrong.
    bsa_pol : numpy.ndarray or None
        Shape ``(n_4d, n_periods)``, integer: BSA entries per beam-polarization
        period (``cuts.json /bsa/polarization/periods``). ``None`` for a file
        written before v0.2.1, which has no ``bsa_pol`` tree.
    runs : dict or None
        ``{"run", "period", "P", "events"}`` arrays from the ``runs`` tree, or
        ``None`` for a file written before v0.2.1.
    prov, prov_stage_a : Provenance
        Stage B's own provenance and Stage A's, propagated verbatim.
    blockers : list of Blocker
        What :func:`check_provenance` found.
    """

    path: Path
    binning: Binning
    n_same: NDArray[np.int64]
    n_mixed: NDArray[np.int64]
    sum_q2: NDArray[np.float64]
    sum_xb: NDArray[np.float64]
    sum_z: NDArray[np.float64]
    sum_pt2: NDArray[np.float64]
    ptb_counts: NDArray[np.int64]
    ptb_sum_pt2: NDArray[np.float64]
    ptb_sum_pt4: NDArray[np.float64]
    n_dis: NDArray[np.int64]
    bsa: NDArray[np.int64]
    prov: Provenance
    prov_stage_a: Provenance
    blockers: list[Blocker] = field(default_factory=list)
    bsa_pol: NDArray[np.int64] | None = None
    runs: dict[str, NDArray] | None = None
    ptb_mixed_counts: NDArray[np.int64] | None = None
    ptb_mixed_sum_pt2: NDArray[np.float64] | None = None
    ptb_mixed_sum_pt4: NDArray[np.float64] | None = None

    @property
    def target(self) -> str:
        """str : The target this file was skimmed for (from Stage A's provenance)."""
        return self.prov_stage_a.require("target").strip()

    @property
    def sums(self) -> dict[str, NDArray[np.float64]]:
        """dict : The four same-event kinematic sums, keyed by axis name."""
        return {"q2": self.sum_q2, "xb": self.sum_xb, "z": self.sum_z, "pt2": self.sum_pt2}

    def stamp(self) -> str:
        """A provenance stamp to print on every plot and CSV this data produces."""
        a, b = self.prov_stage_a, self.prov
        bits = [
            f"target={a.get('target', '?')}",
            f"run={a.get('run', '?')}",
            f"pol={a.get('polarity', '?')}",
            f"events={b.get('events.read', '?')}",
            f"binning_hash={b.get('binning.provenance_hash', '?')}",
            f"stageA={a.get('stageA_skim.created_utc', '?')}",
            f"stageB={b.get('stageB_bin.created_utc', '?')}",
        ]
        if self.blockers:
            n_fatal = sum(1 for x in self.blockers if x.fatal)
            bits.append(f"NOT PUBLISHABLE ({n_fatal} blockers)")
        return " | ".join(bits)

    def mixed_3d(self) -> NDArray[np.int64]:
        """Project the 4D mixed spectrum onto the 3D (Q2, xB, z) bins.

        ``ptb3d`` carries mixed-event pT2 MOMENTS since v1.4.0 (``mixed_*``),
        but its 3D mixed spectrum is taken from here either way. ``ptb3d`` is
        exactly the ``i_pt2`` projection of ``spectra`` (verified: its
        ``counts`` equal ``n_same`` summed over ``i_pt2``, and its ``sum_pt2``
        likewise). So the mixed background for a 3D bin is the 4D mixed
        spectrum summed over ``i_pt2``, and the moments can be sideband-
        subtracted like the yield.

        Returns
        -------
        numpy.ndarray
            Shape ``(n_3d, n_mgg)``.
        """
        b = self.binning
        shaped = self.n_mixed.reshape(b.n_a, b.n_z, b.n_pt2, -1)
        return shaped.sum(axis=2).reshape(b.n_3d, -1)


def _read_dir_entries(f: uproot.ReadOnlyDirectory, name: str) -> dict[str, str]:
    """The ``fName -> fTitle`` map of every ``TNamed`` in directory ``name``."""
    entries: dict[str, str] = {}
    for key in f[name].keys(recursive=False):
        obj = f[name][key]
        members = getattr(obj, "all_members", {})
        if "fName" in members and "fTitle" in members:
            entries[str(members["fName"])] = str(members["fTitle"])
    return entries


def _read_provenance(f: uproot.ReadOnlyDirectory, name: str) -> Provenance:
    """Read a directory of ``TNamed`` provenance into name -> title."""
    if name not in {k.rstrip(";1234567890").split(";")[0] for k in f.keys(recursive=False)}:
        raise ProvenanceError(
            f"{f.file_path} has no /{name} block. Every file this stage reads must carry "
            f"its provenance; one that does not cannot be checked and is not usable."
        )
    return Provenance(directory=name, entries=_read_dir_entries(f, name))


#: Stage B writes one ``provenance_stageA_NNN`` directory per input file, in
#: canonical order, VERBATIM and UNMERGED (stageB_bin main.cxx: "ONE
#: /provenance_stageA_NNN PER INPUT ... they are not merged either"). There is
#: no single ``provenance_stageA`` -- reading one is what :func:`_read_stage_a`
#: fixes.
_STAGE_A_RE = re.compile(r"provenance_stageA_\d+")


def _tripped(block: Provenance, key: str) -> bool:
    """``starts_true`` without raising on an absent key (a missing flag is not set)."""
    val = block.get(key)
    return bool(val) and val.strip().lower().startswith(("true", "yes"))


def _read_stage_a(f: uproot.ReadOnlyDirectory) -> Provenance:
    """Aggregate the per-input ``provenance_stageA_NNN`` blocks into one.

    Stage B keeps them unmerged, one per input, so a file holding several runs
    cannot pass one run's provenance off as the whole. For the publish guard,
    though, the file is only as clean as its dirtiest input: a fallback or a
    truncation in ANY input taints every number. So ``gbt.fallback_used`` and
    the ``events.max_events_requested`` truncation marker are carried over from
    any input that trips them; the rest is taken from the first input as
    representative (all inputs of one Stage B run share a skim config).
    """
    names = sorted(
        n for n in {k.split(";")[0] for k in f.keys(recursive=False)} if _STAGE_A_RE.fullmatch(n)
    )
    if not names:
        raise ProvenanceError(
            f"{f.file_path} has no /provenance_stageA_NNN block. Every file this stage reads "
            f"must carry its Stage A provenance (one per input); one that does not cannot be "
            f"checked and is not usable."
        )
    blocks = [Provenance(directory=n, entries=_read_dir_entries(f, n)) for n in names]

    merged: dict[str, str] = dict(blocks[0].entries)
    fallback = next((b for b in blocks if _tripped(b, "gbt.fallback_used")), None)
    if fallback is not None:
        merged["gbt.fallback_used"] = fallback.require("gbt.fallback_used")
        model = fallback.get("gbt.model")
        if model:
            merged["gbt.model"] = model
    truncated = next(
        (b for b in blocks if "TRUNCATED" in (b.get("events.max_events_requested") or "").upper()),
        None,
    )
    if truncated is not None:
        merged["events.max_events_requested"] = truncated.require("events.max_events_requested")
    # Every Stage A code version among the inputs, for the Preliminary label: only the
    # x.y.z number. The stamp itself is the meson string
    # "0.2.1 (meson project version; source tree is not under VCS, so no commit is recorded)"
    # (v0.2.6: v0.2.3 kept the whole string, commas included).
    versions = sorted({v for b in blocks for v in _VERSION_RE.findall(b.get("stageA_skim.code_version") or "")},
                      key=_version_key)
    merged["stageA_skim.code_versions"] = ", ".join(versions)

    return Provenance(directory=f"provenance_stageA_[{len(names)} input(s)]", entries=merged)


def _fallback_setting(cfg: Config, polarity: str) -> object:
    """photon.allow_rga_fallback of the cuts.json block the data was skimmed with (v1.0.0).

    For a message only, so an unknown or missing polarity reads as '?' rather
    than raising: the blocker it decorates is raised either way.
    """
    try:
        return cuts_for_polarity(cfg.raw, polarity)["photon"].get("allow_rga_fallback")
    except ConfigError:
        return "?"


def check_provenance(prov: Provenance, prov_a: Provenance, cfg: Config) -> list[Blocker]:
    """Decide whether this file's numbers may be quoted as physics.

    Parameters
    ----------
    prov : Provenance
        Stage B's provenance block.
    prov_a : Provenance
        Stage A's propagated provenance block.
    cfg : Config
        The configuration this stage loaded, for the hash comparison.

    Returns
    -------
    list of Blocker
        Empty if the file is clean. Callers pass this to :func:`load` via
        ``allow_unpublishable`` to decide between refusing and proceeding.

    Notes
    -----
    The checks, and why each one exists:

    * ``gbt.fallback_used`` -- the photons were scored by a GBT model trained
      on *other* data (RGA rather than RG-D). The photon sample is then not the
      one the cuts describe.
    * placeholder grids -- the bin edges are hand-authored product edges, not
      equal-statistics edges fitted to data. Stage B says it directly: "No
      result may be quoted from a placeholder grid."
    * ``config.sha256_matches_stageA`` -- the skim and the binning ran against
      different ``cuts.json`` files, so the electron and photon selections are
      not this run's.
    * config hash drift -- the ``cuts.json`` on disk now is not the one Stage B
      recorded. Not fatal (a comment edit changes the hash), but it means the
      cut values in play here are not provably the ones that made the file.
    * truncated run -- ``--max-events`` was given, so no yield or normalisation
      in the file is complete.
    """
    blockers: list[Blocker] = []

    if prov_a.starts_true("gbt.fallback_used"):
        blockers.append(
            Blocker(
                "provenance_stageA/gbt.fallback_used",
                f"the photon sample was built with a FALLBACK GBT model "
                f"(gbt.model={prov_a.get('gbt.model', '?')!r}): "
                f"{prov_a.require('gbt.fallback_used')}. "
                f"cuts.json sets photon.allow_rga_fallback = "
                f"{_fallback_setting(cfg, prov_a.get('polarity', ''))!r} "
                f"({prov_a.get('polarity', '?')} block). "
                f"The photon selection is not the one the cuts describe.",
            )
        )

    for label, grid in (("grid_a", cfg.binning.grid_a), ("grid_b", cfg.binning.grid_b)):
        if grid.is_placeholder:
            blockers.append(
                Blocker(
                    f"{label}.provenance.source",
                    f"{grid.path.name} carries source={grid.source!r} with n_events="
                    f"{grid.n_events}: these are hand-authored product edges, NOT "
                    f"equal-statistics edges fitted to data. Stage B's own provenance says: "
                    f"'No result may be quoted from a placeholder grid.'",
                )
            )

    matches = prov.get("config.sha256_matches_stageA", "")
    if matches and matches.strip().lower().startswith(("false", "no")):
        blockers.append(Blocker("provenance/config.sha256_matches_stageA", matches))

    file_cfg_hash = prov.get("config.sha256", "")
    if file_cfg_hash and file_cfg_hash.strip() != cfg.cuts_sha256:
        blockers.append(
            Blocker(
                "config.sha256",
                f"the cuts.json loaded here ({cfg.cuts_path}, sha256 "
                f"{cfg.cuts_sha256[:16]}...) is NOT the one Stage B ran against "
                f"({file_cfg_hash[:16]}...). The cut values applied to this data are not "
                f"provably the ones in play now.",
                fatal=False,
            )
        )

    max_ev = prov_a.get("events.max_events_requested", "")
    if "TRUNCATED" in max_ev.upper():
        blockers.append(Blocker("provenance_stageA/events.max_events_requested", max_ev))

    # v0.2.4: a file binned with stageB_bin --xf-min holds only the pairs above an x_F
    # cut (HERMES comparison). A warning, not a blocker: the numbers are right for that
    # population, but it is not the production one. Absent key = made before v0.2.4 = no cut.
    xf_min = (prov.get("pairs.xf_min") or "").strip()
    if xf_min and not xf_min.lower().startswith("none"):
        blockers.append(Blocker("provenance/pairs.xf_min", xf_min, fatal=False))

    return blockers


def load(
    path: str | Path,
    cfg: Config,
    *,
    allow_unpublishable: bool = False,
    stream: object = None,
) -> StageBData:
    """Read a Stage B file, checking its provenance before returning it.

    Parameters
    ----------
    path : str or pathlib.Path
        The Stage B ROOT file.
    cfg : Config
        Configuration, which fixes the binning the trees are densified onto.
    allow_unpublishable : bool, default False
        If ``False`` and the provenance carries any fatal blocker, raise
        :class:`ProvenanceError`. If ``True``, print every blocker loudly to
        stderr and proceed anyway -- for QA and debugging, never for a number
        that leaves the building.
    stream : file-like, optional
        Where to print warnings. Defaults to ``sys.stderr``.

    Returns
    -------
    StageBData
        The densified trees plus both provenance blocks.

    Raises
    ------
    ProvenanceError
        If the file is not fit to quote and ``allow_unpublishable`` is False.
    SchemaError
        If a tree's length or index column disagrees with the configured
        binning.
    """
    stream = stream if stream is not None else sys.stderr
    path = Path(path)
    b = cfg.binning
    n_mgg = cfg.mgg.n

    with uproot.open(path) as f:
        prov = _read_provenance(f, "provenance")
        prov_a = _read_stage_a(f)
        blockers = check_provenance(prov, prov_a, cfg)

        fatal = [x for x in blockers if x.fatal]
        if blockers:
            print("\n" + "=" * 78, file=stream)
            print(f"PROVENANCE CHECK FAILED for {path}", file=stream)
            print("=" * 78, file=stream)
            for x in blockers:
                print(f"  {x}\n", file=stream)
            if fatal and not allow_unpublishable:
                raise ProvenanceError(
                    f"{path} carries {len(fatal)} fatal provenance blocker(s); refusing to "
                    f"produce physics from it. Pass allow_unpublishable=True (or "
                    f"--allow-unpublishable) to proceed anyway -- the results are then labelled "
                    f"Preliminary, with the blockers listed above."
                )
            if fatal:
                print(
                    "PROCEEDING ANYWAY because allow_unpublishable=True.\n"
                    "EVERY NUMBER BELOW IS PRELIMINARY (blockers listed above).\n"
                    + "=" * 78 + "\n",
                    file=stream,
                )

        spectra = f["spectra"].arrays(library="np")
        ptb = f["ptb3d"].arrays(library="np")
        ndis_t = f["n_dis"].arrays(library="np")
        bsa_t = f["bsa"].arrays(library="np")
        bsa_pol_t = f["bsa_pol"].arrays(library="np") if "bsa_pol" in f else None
        runs_t = f["runs"].arrays(library="np") if "runs" in f else None

    # --- spectra: dense, n_4d * n_mgg rows in index order. Verify, do not assume.
    want = b.n_4d * n_mgg
    if len(spectra["bin4d"]) != want:
        raise SchemaError(
            f"{path}: spectra has {len(spectra['bin4d'])} rows, but the configured binning "
            f"({b.n_4d} 4D bins x {n_mgg} mgg bins) implies {want}. The file and the config "
            f"describe different binnings."
        )
    if not (
        np.array_equal(spectra["bin4d"], np.repeat(np.arange(b.n_4d), n_mgg))
        and np.array_equal(spectra["imgg"], np.tile(np.arange(n_mgg), b.n_4d))
    ):
        raise SchemaError(
            f"{path}: spectra's index columns are not in dense (bin4d, imgg) order. "
            f"Stage B promises they are; refusing to reshape positionally."
        )

    def _sq(name: str, dtype: type) -> NDArray:
        return spectra[name].astype(dtype).reshape(b.n_4d, n_mgg)

    want3 = b.n_3d * n_mgg
    if len(ptb["bin3d"]) != want3:
        raise SchemaError(
            f"{path}: ptb3d has {len(ptb['bin3d'])} rows, expected {want3} "
            f"({b.n_3d} 3D bins x {n_mgg} mgg bins)."
        )
    if not (
        np.array_equal(ptb["bin3d"], np.repeat(np.arange(b.n_3d), n_mgg))
        and np.array_equal(ptb["imgg"], np.tile(np.arange(n_mgg), b.n_3d))
    ):
        raise SchemaError(f"{path}: ptb3d's index columns are not in dense order.")

    # --- n_dis: dense over Grid A cells, but scatter by cell_a rather than trust order.
    n_dis = np.zeros(b.n_a, dtype=np.int64)
    cell_a = ndis_t["cell_a"].astype(np.int64)
    if np.any((cell_a < 0) | (cell_a >= b.n_a)):
        raise SchemaError(f"{path}: n_dis has cell_a outside [0, {b.n_a}).")
    np.add.at(n_dis, cell_a, ndis_t["n_dis"].astype(np.int64))

    # --- bsa: SPARSE. Decode via index columns; a positional read is silently wrong.
    bsa = np.zeros((b.n_4d, n_mgg, cfg.bsa.phi.n, 2), dtype=np.int64)
    if len(bsa_t["counts"]):
        i4 = bsa_t["bin4d"].astype(np.int64)
        im = bsa_t["imgg"].astype(np.int64)
        ip = bsa_t["iphi"].astype(np.int64)
        hel = bsa_t["helicity"].astype(np.int64)
        bad = np.unique(hel[(hel != 1) & (hel != -1)])
        if len(bad):
            raise SchemaError(
                f"{path}: bsa carries helicity values {bad.tolist()}; only +1/-1 are allowed "
                f"(helicity == 0 is undefined and must be dropped by Stage B)."
            )
        for arr, hi, nm in ((i4, b.n_4d, "bin4d"), (im, n_mgg, "imgg"), (ip, cfg.bsa.phi.n, "iphi")):
            if np.any((arr < 0) | (arr >= hi)):
                raise SchemaError(f"{path}: bsa has {nm} outside [0, {hi}).")
        # ihel = 0 for helicity +1, 1 for helicity -1 (provenance/binning.index_formula_bsa)
        ihel = np.where(hel == 1, 0, 1)
        np.add.at(bsa, (i4, im, ip, ihel), bsa_t["counts"].astype(np.int64))

    # --- bsa_pol: SPARSE (bin4d, period, counts). Absent before v0.2.1.
    bsa_pol = None
    if bsa_pol_t is not None:
        n_per = len(cfg.bsa.polarization_periods)
        bsa_pol = np.zeros((b.n_4d, n_per), dtype=np.int64)
        if len(bsa_pol_t["counts"]):
            i4 = bsa_pol_t["bin4d"].astype(np.int64)
            k = bsa_pol_t["period"].astype(np.int64)
            if np.any((i4 < 0) | (i4 >= b.n_4d)) or np.any((k < 0) | (k >= n_per)):
                raise SchemaError(
                    f"{path}: bsa_pol has a bin4d or period index outside the configured binning / "
                    f"polarization table ({n_per} periods). Was it made with a different cuts.json?"
                )
            np.add.at(bsa_pol, (i4, k), bsa_pol_t["counts"].astype(np.int64))

    data = StageBData(
        path=path,
        binning=b,
        n_same=_sq("n_same", np.int64),
        n_mixed=_sq("n_mixed", np.int64),
        sum_q2=_sq("sum_q2", np.float64),
        sum_xb=_sq("sum_xb", np.float64),
        sum_z=_sq("sum_z", np.float64),
        sum_pt2=_sq("sum_pt2", np.float64),
        ptb_counts=ptb["counts"].astype(np.int64).reshape(b.n_3d, n_mgg),
        ptb_sum_pt2=ptb["sum_pt2"].astype(np.float64).reshape(b.n_3d, n_mgg),
        ptb_sum_pt4=ptb["sum_pt4"].astype(np.float64).reshape(b.n_3d, n_mgg),
        ptb_mixed_counts=_ptb_opt(ptb, "mixed_counts", np.int64, b.n_3d, n_mgg),
        ptb_mixed_sum_pt2=_ptb_opt(ptb, "mixed_sum_pt2", np.float64, b.n_3d, n_mgg),
        ptb_mixed_sum_pt4=_ptb_opt(ptb, "mixed_sum_pt4", np.float64, b.n_3d, n_mgg),
        n_dis=n_dis,
        bsa=bsa,
        bsa_pol=bsa_pol,
        runs=runs_t,
        prov=prov,
        prov_stage_a=prov_a,
        blockers=blockers,
    )

    # ptb3d must be the i_pt2 projection of spectra. broadening() relies on it to
    # borrow the mixed spectrum; if it is ever untrue, that borrowing is invalid.
    proj = data.n_same.reshape(b.n_a, b.n_z, b.n_pt2, n_mgg).sum(axis=2).reshape(b.n_3d, n_mgg)
    if not np.array_equal(proj, data.ptb_counts):
        raise SchemaError(
            f"{path}: ptb3d/counts is NOT the i_pt2 projection of spectra/n_same. The 3D and 4D "
            f"trees describe different samples, so the 3D bins cannot borrow the 4D mixed "
            f"spectrum and the pT2 moments cannot be sideband-subtracted."
        )
    check_ptb_mixed(data, path)

    return data


def _ptb_opt(ptb: dict, name: str, dtype: type, n_3d: int, n_mgg: int) -> NDArray | None:
    """A v1.4.0 ``ptb3d`` column reshaped to ``(n_3d, n_mgg)``, or ``None`` if the file predates it."""
    if name not in ptb:
        return None
    return ptb[name].astype(dtype).reshape(n_3d, n_mgg)


def check_ptb_mixed(data: "StageBData", path: str | Path = "") -> None:
    """Refuse a file whose mixed-event pT2 moments do not match its mixed spectrum.

    Stage B (v1.4.0+) fills ``ptb3d/mixed_*`` at the same place, and for the same
    pairs, as ``spectra/n_mixed``, so ``mixed_counts`` must equal ``n_mixed``
    summed over ``i_pt2``. If it does not, the mixed moments describe a different
    sample from the mixed spectrum that normalises them (alpha), and subtracting
    one with the other is invalid. The three columns are all present or all
    absent. A file written before v1.4.0 (all absent) passes.
    """
    cols = (data.ptb_mixed_counts, data.ptb_mixed_sum_pt2, data.ptb_mixed_sum_pt4)
    present = [c is not None for c in cols]
    if not any(present):
        return
    if not all(present):
        raise SchemaError(f"{path}: ptb3d has only some of mixed_counts/mixed_sum_pt2/mixed_sum_pt4.")
    if not np.array_equal(data.mixed_3d(), data.ptb_mixed_counts):
        raise SchemaError(
            f"{path}: ptb3d/mixed_counts is NOT the i_pt2 projection of spectra/n_mixed. The mixed "
            f"pT2 moments and the mixed spectrum describe different samples, so the moments cannot be "
            f"background-subtracted with them."
        )


_VERSION_RE = re.compile(r"(?<![\d.])\d+\.\d+\.\d+(?![\d.])")  # also matches "v0.2.1"


def _version_key(v: str) -> tuple[int, ...]:
    return tuple(int(x) for x in v.split("."))


def _format_preliminary(versions: set[str], rga: bool) -> str:
    """``Preliminary (v<oldest>, RG-A photon ID)``; the oldest version is the production's."""
    bits = [f"v{min(versions, key=_version_key)}"] if versions else []
    if rga:
        bits.append("RG-A photon ID")
    return f"Preliminary ({', '.join(bits)})" if bits else "Preliminary"


def preliminary_label(*datas: "StageBData") -> str:
    """The label on every figure, CSV and log line made from blocked data (v0.2.3, fixed v0.2.6).

    ``Preliminary (v0.2.1, RG-A photon ID)``: the OLDEST Stage A version among the
    inputs, which is the version of the production (a run re-skimmed later with
    newer code does not rename the production), then ``RG-A photon ID`` if any
    input was scored by the RG-A GBT fallback. Only the x.y.z number is taken from
    the stamp, which is the full meson string
    ``0.2.1 (meson project version; source tree is not under VCS, so no commit is recorded)``.
    It replaces the old "DIAGNOSTIC ONLY / DO NOT QUOTE" wording; the provenance
    checks and the blocker list behind it are unchanged.
    """
    versions: set[str] = set()
    rga = False
    for d in datas:
        a = d.prov_stage_a
        v = a.get("stageA_skim.code_versions") or a.get("stageA_skim.code_version") or ""
        versions |= set(_VERSION_RE.findall(v))
        rga = rga or _tripped(a, "gbt.fallback_used")
    return _format_preliminary(versions, rga)


def preliminary_label_from_text(text: str) -> str:
    """The same label rebuilt from a CSV header line written by v0.2.3 to v0.2.5.

    Those lines carry the garbled label (the whole meson string, split at its
    commas); the x.y.z numbers and "RG-A photon ID" in it are enough to rebuild it,
    so the CSVs do not have to be remade. "" if the line has no "Preliminary".
    """
    if "Preliminary" not in text:
        return ""
    return _format_preliminary(set(_VERSION_RE.findall(text)), "RG-A photon ID" in text)
