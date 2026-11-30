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
"""

from __future__ import annotations

import csv
import json
import math
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from scipy import stats

DEFAULT_MATRIX = "default"


@dataclass
class MatrixReference:
    """Reference negatives of one matrix."""

    name: str
    log_values: np.ndarray
    raw_values: np.ndarray
    sample_ids: list[str] = field(default_factory=list)

    def __post_init__(self) -> None:
        self.log_values = np.asarray(self.log_values, dtype=float)
        self.raw_values = np.asarray(self.raw_values, dtype=float)
        if self.log_values.shape != self.raw_values.shape:
            raise ValueError("log_values and raw_values differ in length")
        if self.n < 3:
            raise ValueError(f"matrix {self.name!r}: at least 3 negative samples are needed, got {self.n}")
        if not np.all(np.isfinite(self.log_values)):
            raise ValueError(f"matrix {self.name!r}: non-finite reference values")
        if self.sd_log <= 0:
            raise ValueError(f"matrix {self.name!r}: reference values have zero spread")
        self._sorted = np.sort(self.log_values)

    @property
    def n(self) -> int:
        return int(self.log_values.size)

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

    def rule(self, alpha: float) -> str:
        return "distribution-free" if self.distribution_free(alpha) else "log-normal model"

    def model_log_cutoff(self, alpha: float) -> float:
        return self.mean_log + self.multiplier(alpha) * self.sd_log

    def conformal_log_cutoff(self, alpha: float) -> float:
        """Largest ln value that the conformal rule still calls not detected; detected means strictly above it.

        p_conformal(y) <= alpha  <=>  #{reference >= y} <= k  with k = floor(alpha (n + 1) - 1)
                                 <=>  y > the (n - k)-th smallest reference value.
        """
        if not self.distribution_free(alpha):
            raise ValueError(f"{self.n} negatives are too few for a conformal cut-off at alpha {alpha}")
        k = math.floor(alpha * (self.n + 1) - 1 + 1e-9)
        return float(self._sorted[self.n - k - 1])

    def log_cutoff(self, alpha: float) -> float:
        """Decision cut-off on the ln scale (conformal when distribution-free, else the t model)."""
        return self.conformal_log_cutoff(alpha) if self.distribution_free(alpha) else self.model_log_cutoff(alpha)

    def cutoff(self, alpha: float) -> float:
        """Decision cut-off in RLU (geometric mean of the replicate wells)."""
        return float(math.exp(self.log_cutoff(alpha)))

    def p_decision(self, y_log, alpha: float) -> np.ndarray:
        """p-value used for calls: conformal when distribution-free, else the t model."""
        return self.p_conformal(y_log) if self.distribution_free(alpha) else self.p_model(y_log)

    def p_model(self, y_log) -> np.ndarray:
        """One-sided p-value of the t prediction model for log summaries y."""
        y = np.asarray(y_log, dtype=float)
        z = (y - self.mean_log) / (self.sd_log * math.sqrt(1 + 1 / self.n))
        return stats.t.sf(z, self.n - 1)

    def p_conformal(self, y_log) -> np.ndarray:
        """Distribution-free conformal p-value (1 + #{reference >= y}) / (n + 1)."""
        y = np.asarray(y_log, dtype=float)
        n_ge = self.n - np.searchsorted(self._sorted, y, side="left")
        p = (1.0 + n_ge) / (self.n + 1.0)
        return np.where(np.isfinite(y), p, np.nan)

    @property
    def conformal_floor(self) -> float:
        return 1.0 / (self.n + 1)

    # Protocol rule kept for comparison: arithmetic mean + 3 SD of the raw sample means.
    @property
    def protocol_cutoff(self) -> float:
        return float(self.raw_values.mean() + 3 * self.raw_values.std(ddof=1))

    def diagnostics(self) -> dict:
        d = {
            "n": self.n,
            "mean_log": self.mean_log,
            "sd_log": self.sd_log,
            "geometric_mean_rlu": float(math.exp(self.mean_log)),
            "skewness_raw": float(stats.skew(self.raw_values, bias=False)),
            "skewness_log": float(stats.skew(self.log_values, bias=False)),
            "protocol_cutoff_mean_plus_3sd": self.protocol_cutoff,
            "conformal_floor": self.conformal_floor,
        }
        if self.n >= 3:
            d["shapiro_p_raw"] = float(stats.shapiro(self.raw_values).pvalue)
            d["shapiro_p_log"] = float(stats.shapiro(self.log_values).pvalue)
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
            "log_values": [float(v) for v in self.log_values],
            "raw_values": [float(v) for v in self.raw_values],
        }

    @classmethod
    def from_dict(cls, d: dict) -> "MatrixReference":
        return cls(d["name"], np.array(d["log_values"]), np.array(d["raw_values"]), list(d.get("sample_ids", [])))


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
            "summary": "per-sample mean of ln(RLU) over replicate wells; raw = arithmetic mean of wells",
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
    """Return (mean of ln, arithmetic mean) of the finite replicate wells of one sample."""
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    if v.size == 0:
        return float("nan"), float("nan")
    if np.any(v <= 0):
        raise ValueError(
            "a well reads 0 or below; values at or below the reader floor are censored, "
            "which lumicall 0.1 does not model yet (planned for 0.2)"
        )
    return float(np.log(v).mean()), float(v.mean())


def read_negatives(path: str | Path) -> Reference:
    """Read reference negatives.

    Accepted forms: a table with one or more columns whose names start with ``rlu``
    (replicate wells) and optional ``sample_id`` and ``matrix`` columns; or a plain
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
    rlu_cols = [i for i, h in enumerate(header) if h.startswith("rlu")]
    groups: dict[str, tuple[list[str], list[float], list[float]]] = {}

    def add(matrix: str, sid: str, wells: list[float], line_no: int) -> None:
        try:
            lg, raw = summarise_wells(wells)
        except ValueError as exc:
            raise ValueError(f"{path.name}, line {line_no}: {exc}") from None
        if not math.isfinite(lg):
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
    return Reference({m: MatrixReference(m, np.array(lv), np.array(rv), ids) for m, (ids, lv, rv) in groups.items()})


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
