"""Reference distribution of analyte-free (negative) samples and p-values for new samples.

Each sample is summarised by the mean of the natural logarithms of its replicate
wells (the log of the geometric mean). For a reference set of n negative samples
with log mean m and standard deviation s, a new negative sample with summary y
satisfies, under normality of the log values,

    (y - m) / (s * sqrt(1 + 1/n))  ~  Student t with n - 1 degrees of freedom,

so the model p-value P(T >= observed) is exactly uniform for a new negative and
the decision cut-off exp(m + t[1-alpha, n-1] * s * sqrt(1 + 1/n)) holds the
per-sample false-positive rate at alpha for any n >= 3 (a prediction limit as in
Frey et al. 1998, on the log scale).

The conformal p-value (1 + #{reference >= y}) / (n + 1) needs no distributional
assumption, only exchangeability, but cannot fall below 1/(n + 1).

Decision rule: when the reference is large enough for the conformal p-value to reach
alpha (n + 1 >= 1/alpha, for example n >= 99 at alpha = 0.01), calls use the conformal
p-value, which holds the false-positive rate at alpha whatever the shape of the negative
distribution. With fewer negatives no rule can do that, and calls use the t model, whose
false-positive rate is alpha only if the ln values are normal.

Scale and direction: all of the above works on a score, the per-sample summary on the
chosen scale (mean of ln values, or the arithmetic mean on the linear scale for
measurements that can be 0 or negative, such as blank-corrected absorbance), with the
sign reversed for assays in which a lower signal means detection (competitive or
inhibition formats). The conformal rule depends only on ranks, so it is the same on
either scale.
"""

from __future__ import annotations

import csv
import json
import math
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np
from scipy import stats

DEFAULT_MATRIX = "default"
SCALES = ("log", "linear")
VALUE_PREFIXES = ("rlu", "od", "signal", "value")
DIRECTIONS = ("higher", "lower")


@dataclass
class MatrixReference:
    """Reference negatives of one matrix.

    ``log_values`` holds the mean of ln over the wells of each negative (NaN when a well
    reads 0 or below) and ``raw_values`` the arithmetic mean. ``scale`` and ``direction``
    select the score on which cut-offs and p-values are computed.
    """

    name: str
    log_values: np.ndarray
    raw_values: np.ndarray
    sample_ids: list[str] = field(default_factory=list)
    scale: str = "log"
    direction: str = "higher"

    def __post_init__(self) -> None:
        self.log_values = np.asarray(self.log_values, dtype=float)
        self.raw_values = np.asarray(self.raw_values, dtype=float)
        if self.scale not in SCALES:
            raise ValueError(f"scale must be one of {SCALES}, got {self.scale!r}")
        if self.direction not in DIRECTIONS:
            raise ValueError(f"direction must be one of {DIRECTIONS}, got {self.direction!r}")
        if self.log_values.shape != self.raw_values.shape:
            raise ValueError("log_values and raw_values differ in length")
        if self.n < 3:
            raise ValueError(f"matrix {self.name!r}: at least 3 negative samples are needed, got {self.n}")
        if not np.all(np.isfinite(self.raw_values)):
            raise ValueError(f"matrix {self.name!r}: non-finite reference values")
        if self.scale == "log" and not np.all(np.isfinite(self.log_values)):
            raise ValueError(
                f"matrix {self.name!r}: a reference value is 0 or below, so the log scale cannot be used; "
                "use the linear scale (--scale linear)"
            )
        if self.sd_score <= 0:
            raise ValueError(f"matrix {self.name!r}: reference values have zero spread")
        self._sorted = np.sort(self.scores)

    def with_settings(self, scale: str = "log", direction: str = "higher") -> "MatrixReference":
        """The same negatives with another scale or direction."""
        return replace(self, scale=scale, direction=direction)

    @property
    def sign(self) -> float:
        return 1.0 if self.direction == "higher" else -1.0

    @property
    def scores(self) -> np.ndarray:
        """Per-sample scores: larger means further towards detection."""
        base = self.log_values if self.scale == "log" else self.raw_values
        return self.sign * base

    def to_score(self, log_mean, raw_mean):
        """Score of samples summarised by the mean of ln and the arithmetic mean of their wells."""
        base = np.asarray(log_mean if self.scale == "log" else raw_mean, dtype=float)
        return self.sign * base

    def to_signal(self, score: float) -> float:
        """Signal (geometric mean on the log scale, mean on the linear scale) of a score."""
        v = self.sign * score
        return float(math.exp(v)) if self.scale == "log" else float(v)

    def beyond(self, signal, cut: float):
        """True where a raw signal lies on the detected side of a cut-off in signal units."""
        v = np.asarray(signal, dtype=float)
        return v > cut if self.direction == "higher" else v < cut

    @property
    def n(self) -> int:
        return int(self.raw_values.size)

    @property
    def mean_score(self) -> float:
        return float(self.scores.mean())

    @property
    def sd_score(self) -> float:
        return float(self.scores.std(ddof=1))

    @property
    def mean_log(self) -> float:
        return float(self.log_values.mean())

    @property
    def sd_log(self) -> float:
        return float(self.log_values.std(ddof=1))

    def multiplier(self, alpha: float) -> float:
        """SD multiplier of the one-sided prediction limit on the log scale."""
        _check_alpha(alpha)
        return float(stats.t.ppf(1 - alpha, self.n - 1) * math.sqrt(1 + 1 / self.n))

    def distribution_free(self, alpha: float) -> bool:
        """True when the conformal p-value can reach alpha, so calls need no distributional assumption."""
        _check_alpha(alpha)
        return (self.n + 1) * alpha >= 1 - 1e-9

    @staticmethod
    def min_n_distribution_free(alpha: float) -> int:
        _check_alpha(alpha)
        return math.ceil(1 / alpha - 1 - 1e-9)

    @property
    def model_name(self) -> str:
        return "log-normal model" if self.scale == "log" else "normal model"

    def rule(self, alpha: float) -> str:
        return "distribution-free" if self.distribution_free(alpha) else self.model_name

    def model_log_cutoff(self, alpha: float) -> float:
        """Cut-off of the t model on the score scale (the ln scale for the default settings)."""
        return self.mean_score + self.multiplier(alpha) * self.sd_score

    def conformal_log_cutoff(self, alpha: float) -> float:
        """Largest score that the conformal rule still calls not detected; detected means strictly above it.

        p_conformal(y) <= alpha  <=>  #{reference >= y} <= k  with k = floor(alpha (n + 1) - 1)
                                 <=>  y > the (n - k)-th smallest reference value.
        """
        if not self.distribution_free(alpha):
            raise ValueError(f"{self.n} negatives are too few for a conformal cut-off at alpha {alpha}")
        k = math.floor(alpha * (self.n + 1) - 1 + 1e-9)
        return float(self._sorted[self.n - k - 1])

    def log_cutoff(self, alpha: float) -> float:
        """Decision cut-off on the score scale (conformal when distribution-free, else the t model)."""
        return self.conformal_log_cutoff(alpha) if self.distribution_free(alpha) else self.model_log_cutoff(alpha)

    def cutoff(self, alpha: float) -> float:
        """Decision cut-off in signal units (geometric mean of the wells on the log scale, mean on the linear scale)."""
        return self.to_signal(self.log_cutoff(alpha))

    def p_decision(self, y_log, alpha: float) -> np.ndarray:
        """p-value used for calls: conformal when distribution-free, else the t model."""
        return self.p_conformal(y_log) if self.distribution_free(alpha) else self.p_model(y_log)

    def p_model(self, y_log) -> np.ndarray:
        """One-sided p-value of the t prediction model for scores y."""
        y = np.asarray(y_log, dtype=float)
        z = (y - self.mean_score) / (self.sd_score * math.sqrt(1 + 1 / self.n))
        return stats.t.sf(z, self.n - 1)

    def p_conformal(self, y_log) -> np.ndarray:
        """Distribution-free conformal p-value (1 + #{reference >= y}) / (n + 1)."""
        y = np.asarray(y_log, dtype=float)
        n_ge = self.n - np.searchsorted(self._sorted, y, side="left")
        p = (1.0 + n_ge) / (self.n + 1.0)
        return np.where(np.isnan(y), np.nan, p)

    @property
    def conformal_floor(self) -> float:
        return 1.0 / (self.n + 1)

    # Conventional rule kept for comparison: arithmetic mean + 3 SD of the raw sample means
    # (mean - 3 SD when a lower signal means detection).
    @property
    def protocol_cutoff(self) -> float:
        return float(self.raw_values.mean() + self.sign * 3 * self.raw_values.std(ddof=1))

    def diagnostics(self) -> dict:
        has_log = bool(np.all(np.isfinite(self.log_values)))
        nan = float("nan")
        d = {
            "n": self.n,
            "scale": self.scale,
            "direction": self.direction,
            "mean_score": self.mean_score,
            "sd_score": self.sd_score,
            "mean_log": self.mean_log if has_log else nan,
            "sd_log": self.sd_log if has_log else nan,
            "mean_raw": float(self.raw_values.mean()),
            "sd_raw": float(self.raw_values.std(ddof=1)),
            "geometric_mean_rlu": float(math.exp(self.mean_log)) if has_log else nan,
            "skewness_raw": float(stats.skew(self.raw_values, bias=False)),
            "skewness_log": float(stats.skew(self.log_values, bias=False)) if has_log else nan,
            "protocol_cutoff_mean_plus_3sd": self.protocol_cutoff,
            "conformal_floor": self.conformal_floor,
        }
        d["shapiro_p_raw"] = float(stats.shapiro(self.raw_values).pvalue)
        d["shapiro_p_log"] = float(stats.shapiro(self.log_values).pvalue) if has_log else nan
        return d

    def fingerprint(self) -> str:
        """SHA-256 of the reference values, so a report names exactly which reference set was used."""
        import hashlib

        payload = json.dumps(self.to_dict(), sort_keys=True, separators=(",", ":")).encode()
        return hashlib.sha256(payload).hexdigest()

    def to_dict(self) -> dict:
        return {
            "name": self.name,
            "sample_ids": list(self.sample_ids),
            "log_values": [float(v) if np.isfinite(v) else None for v in self.log_values],
            "raw_values": [float(v) for v in self.raw_values],
        }

    @classmethod
    def from_dict(cls, d: dict) -> "MatrixReference":
        lv = np.array([np.nan if v is None else v for v in d["log_values"]], dtype=float)
        return _matrix(d["name"], lv, np.array(d["raw_values"], dtype=float), list(d.get("sample_ids", [])))


def _matrix(name: str, log_values, raw_values, ids) -> MatrixReference:
    """A matrix reference on the log scale, or on the linear scale when some negative reads 0 or below."""
    lv = np.asarray(log_values, dtype=float)
    return MatrixReference(name, lv, np.asarray(raw_values, dtype=float), ids, scale="log" if np.all(np.isfinite(lv)) else "linear")


@dataclass
class Reference:
    """Reference negatives for one or more matrices."""

    matrices: dict[str, MatrixReference]

    def get(self, name: str | None) -> MatrixReference:
        if name is None:
            if len(self.matrices) == 1:
                return next(iter(self.matrices.values()))
            raise ValueError(f"reference holds several matrices {sorted(self.matrices)}; choose one with --matrix")
        if name not in self.matrices:
            raise ValueError(f"matrix {name!r} not in reference; available: {sorted(self.matrices)}")
        return self.matrices[name]

    def save(self, path: str | Path) -> None:
        from . import __version__

        doc = {
            "format": "lumicall-reference",
            "lumicall_version": __version__,
            "summary": "per-sample mean of ln(signal) over replicate wells (null if a well reads 0 or below); raw = arithmetic mean of wells",
            "matrices": [m.to_dict() for m in self.matrices.values()],
        }
        Path(path).write_text(json.dumps(doc, indent=2), encoding="utf-8")

    @classmethod
    def load(cls, path: str | Path) -> "Reference":
        doc = json.loads(Path(path).read_text(encoding="utf-8"))
        if doc.get("format") != "lumicall-reference":
            raise ValueError(f"{path}: not a lumicall reference file")
        mats = [MatrixReference.from_dict(d) for d in doc["matrices"]]
        return cls({m.name: m for m in mats})


def summarise_wells(values) -> tuple[float, float]:
    """Return (mean of ln, arithmetic mean) of the finite replicate wells of one sample.

    The mean of ln is NaN when a well reads 0 or below; such data need the linear scale.
    """
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    if v.size == 0:
        return float("nan"), float("nan")
    if np.any(v <= 0):
        return float("nan"), float(v.mean())
    return float(np.log(v).mean()), float(v.mean())


def read_negatives(path: str | Path) -> Reference:
    """Read reference negatives.

    Accepted forms: a table with one or more columns whose names start with ``rlu``,
    ``od``, ``signal`` or ``value`` (replicate wells) and optional ``sample_id`` and
    ``matrix`` columns; or a plain
    list with one value per line (one well per sample), as pasted into the protocol
    calculator.
    """
    path = Path(path)
    text = path.read_text(encoding="utf-8-sig", errors="replace")
    lines = [ln for ln in text.splitlines() if ln.strip()]
    if not lines:
        raise ValueError(f"{path.name}: empty file")
    from .plate import sniff_delimiter

    rows = list(csv.reader(lines, delimiter=sniff_delimiter(text)))
    header = [h.strip().lower() for h in rows[0]]
    rlu_cols = [i for i, h in enumerate(header) if h.startswith(VALUE_PREFIXES)]
    groups: dict[str, tuple[list[str], list[float], list[float]]] = {}

    def add(matrix: str, sid: str, wells: list[float], line_no: int) -> None:
        try:
            lg, raw = summarise_wells(wells)
        except ValueError as exc:
            raise ValueError(f"{path.name}, line {line_no}: {exc}") from None
        if not math.isfinite(raw):
            return
        ids, lv, rv = groups.setdefault(matrix, ([], [], []))
        ids.append(sid)
        lv.append(lg)
        rv.append(raw)

    if rlu_cols and len(header) > 1:
        i_sid = header.index("sample_id") if "sample_id" in header else None
        i_mat = header.index("matrix") if "matrix" in header else None
        for k, r in enumerate(rows[1:], start=2):
            wells = [_to_float(r[i]) if i < len(r) else float("nan") for i in rlu_cols]
            mat = (r[i_mat].strip() if i_mat is not None and i_mat < len(r) else "") or DEFAULT_MATRIX
            sid = (r[i_sid].strip() if i_sid is not None and i_sid < len(r) else "") or f"N{k - 1}"
            add(mat, sid, wells, k)
    else:
        # one value per line: read the whole line, so a decimal comma ("22,5") is not taken as a separator
        for k, ln in enumerate(lines, start=1):
            v = _to_float(ln)
            if not math.isfinite(v):
                if k == 1:
                    continue  # header line
                raise ValueError(f"{path.name}, line {k}: not a number: {ln.strip()!r}")
            add(DEFAULT_MATRIX, f"N{k}", [v], k)
    if not groups:
        raise ValueError(f"{path.name}: no reference values found")
    return Reference({m: _matrix(m, lv, rv, ids) for m, (ids, lv, rv) in groups.items()})


def _to_float(token: str) -> float:
    t = str(token).strip().replace(" ", "")
    if "," in t and "." not in t:
        t = t.replace(",", ".")
    try:
        return float(t)
    except ValueError:
        return float("nan")


def _check_alpha(alpha: float) -> None:
    if not 0 < alpha < 0.5:
        raise ValueError(f"alpha must be in (0, 0.5), got {alpha}")
