"""Exact Loewner complete-monotonicity certificates for observed block kernels.

Project B studies the following general obstruction.  Consider a hidden block
``D`` with a finite phase-type realization

    H_{ac}(t) = v_a exp(t Q) r_c,        a, c in {1, ..., r},

where ``Q`` is an ``m x m`` Metzler sub-generator (its diagonal includes all
exits from the block), ``V`` collects the entry distributions ``v_a`` and
``R`` collects the exit-rate vectors ``r_c``.  If a sequence of finite hidden
lifts has conditional residual tending to zero, the symmetric-tilt argument of
Theorem A19 forces the limiting matrix

    M_{aa}(t) = H_{aa}(t),
    M_{ac}(t) = sqrt(H_{ac}(t) H_{ca}(t))  (a != c)

to be completely monotone in Loewner order.  Consequently, if

    (-1)^k M^{(k)}(0)  is not positive semidefinite for some k >= 0,

or if a block Hankel matrix of derivatives is not positive semidefinite, then
the observed law admits a uniform positive gap above R_obs.

This module provides exact rational (SymPy) arithmetic for phase-type kernels
with rational data whenever the required initial square roots are rational.
For non-square initial products the same algebra is performed symbolically and
signs are reported as numerical witnesses rather than exact certificates.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
from typing import Any, Iterable, Sequence

import sympy as sp


class SymmetricTiltError(ValueError):
    """Raised for invalid phase-type data or unsupported boundary cases."""


def _rational(value: Any) -> sp.Rational:
    if isinstance(value, sp.Rational):
        return value
    if isinstance(value, Fraction):
        return sp.Rational(value.numerator, value.denominator)
    if isinstance(value, bool):
        raise TypeError("boolean is not a rational matrix entry")
    if isinstance(value, int):
        return sp.Rational(value)
    if isinstance(value, str):
        return sp.Rational(value)
    if isinstance(value, float):
        # Interpret decimal input literally; use Fraction/str for exact values.
        return sp.Rational(str(value))
    if isinstance(value, sp.Basic):
        return value
    raise TypeError(f"cannot convert {type(value).__name__} to an exact scalar")


def _matrix(rows: Sequence[Sequence[Any]], name: str) -> sp.Matrix:
    if not rows:
        raise SymmetricTiltError(f"{name} must not be empty")
    width = len(rows[0])
    if width == 0 or any(len(row) != width for row in rows):
        raise SymmetricTiltError(f"{name} must be a nonempty rectangular matrix")
    return sp.Matrix([[_rational(x) for x in row] for row in rows])


def _check_shapes(Q: sp.Matrix, V: sp.Matrix, R: sp.Matrix) -> tuple[int, int]:
    m = Q.rows
    if Q.cols != m:
        raise SymmetricTiltError("Q must be square")
    if V.cols != m:
        raise SymmetricTiltError("V must have one column per hidden state")
    if R.rows != m:
        raise SymmetricTiltError("R must have one row per hidden state")
    if V.rows != R.cols:
        raise SymmetricTiltError("V and R must have the same number of ports")
    if V.rows == 0:
        raise SymmetricTiltError("at least one port is required")
    return m, V.rows


def observed_kernel_derivatives(
    Q: Sequence[Sequence[Any]],
    V: Sequence[Sequence[Any]],
    R: Sequence[Sequence[Any]],
    max_order: int,
) -> list[sp.Matrix]:
    """Return derivatives ``H^(k)(0) = V Q^k R`` for ``0 <= k <= max_order``."""
    if max_order < 0:
        raise SymmetricTiltError("max_order must be non-negative")
    Qm = _matrix(Q, "Q")
    Vm = _matrix(V, "V")
    Rm = _matrix(R, "R")
    _check_shapes(Qm, Vm, Rm)
    out: list[sp.Matrix] = []
    cur = Vm
    for _ in range(max_order + 1):
        out.append(cur * Rm)
        cur = cur * Qm
    return out


def _sqrt_derivatives(g: Sequence[sp.Expr]) -> list[sp.Expr]:
    """Derivatives at zero of ``sqrt(g(t))`` from derivatives of ``g``.

    The recurrence is obtained from ``2 s(t) s'(t) = g'(t)`` in exponential
    generating function (derivative) form.
    """
    if not g:
        return []
    if g[0] == 0:
        raise SymmetricTiltError(
            "zero initial geometric mean: sqrt boundary is not supported"
        )
    if g[0] < 0:
        raise SymmetricTiltError("negative initial geometric mean")
    s0 = sp.sqrt(g[0])
    out = [s0]
    for k in range(1, len(g)):
        rest = sum(
            (sp.binomial(k, j) * out[j] * out[k - j] for j in range(1, k)),
            sp.Integer(0),
        )
        out.append(sp.simplify((g[k] - rest) / (2 * s0)))
    return out


def symmetric_tilt_derivatives(
    Q: Sequence[Sequence[Any]],
    V: Sequence[Sequence[Any]],
    R: Sequence[Sequence[Any]],
    max_order: int,
) -> list[list[list[sp.Expr]]]:
    """Return derivatives at zero of the limiting symmetric-tilt matrix ``M``.

    ``M_{aa} = H_{aa}`` and ``M_{ac} = sqrt(H_{ac} H_{ca})`` for ``a != c``.
    The result is a list of ``max_order + 1`` symmetric matrices of SymPy
    expressions.
    """
    H = observed_kernel_derivatives(Q, V, R, max_order)
    r = H[0].rows
    M: list[list[list[sp.Expr]]] = []
    for k in range(max_order + 1):
        mat = [[sp.Integer(0) for _ in range(r)] for _ in range(r)]
        for i in range(r):
            mat[i][i] = H[k][i, i]
        for i in range(r):
            for j in range(i + 1, r):
                g = [
                    sum(
                        (
                            sp.binomial(ell, p) * H[p][i, j] * H[ell - p][j, i]
                            for p in range(ell + 1)
                        ),
                        sp.Integer(0),
                    )
                    for ell in range(max_order + 1)
                ]
                s = _sqrt_derivatives(g)
                mat[i][j] = s[k]
                mat[j][i] = s[k]
        M.append(mat)
    return M


def _sign_of_expression(expr: sp.Expr) -> tuple[int | None, sp.Expr, bool]:
    """Return ``(sign, simplified_expression, exact)`` for a real expression."""
    simplified = sp.simplify(expr)
    if simplified == 0:
        return 0, simplified, True
    if simplified.is_Rational:
        return (1 if simplified > 0 else -1), simplified, True
    if simplified.is_real is False:
        raise SymmetricTiltError(f"non-real principal minor: {simplified}")
    value = sp.N(simplified, 80)
    if value.is_real is False:
        raise SymmetricTiltError(f"non-real numerical principal minor: {simplified}")
    val = float(value)
    if abs(val) < 1e-60:
        return None, simplified, False
    return (1 if val > 0 else -1), simplified, False


@dataclass
class PSDCheck:
    """Result of a positive-semidefiniteness check for a symmetric matrix."""

    psd: bool | None
    exact: bool
    witness_indices: tuple[int, ...] | None = None
    witness_minor: sp.Expr | None = None
    witness_float: float | None = None

    def as_dict(self) -> dict[str, Any]:
        out: dict[str, Any] = {"psd": self.psd, "exact": self.exact}
        if self.psd is False:
            out["witness"] = {
                "principal_indices": list(self.witness_indices or ()),
                "minor": str(self.witness_minor),
                "minor_float": self.witness_float,
            }
        return out


def principal_minor_psd_check(matrix: Sequence[Sequence[sp.Expr]]) -> PSDCheck:
    """Check PSD of a symmetric matrix by all principal minors.

    A real symmetric matrix is positive semidefinite iff all its principal
    minors are non-negative.
    """
    n = len(matrix)
    if n == 0 or any(len(row) != n for row in matrix):
        raise SymmetricTiltError("PSD check requires a nonempty square matrix")
    for i in range(n):
        for j in range(i + 1, n):
            if sp.simplify(matrix[i][j] - matrix[j][i]) != 0:
                raise SymmetricTiltError("PSD check requires a symmetric matrix")
    all_exact = True
    for size in range(1, n + 1):
        for subset in combinations(range(n), size):
            sub = sp.Matrix([[matrix[i][j] for j in subset] for i in subset])
            minor = sp.simplify(sub.det())
            sign, simplified, exact = _sign_of_expression(minor)
            if sign is None:
                return PSDCheck(psd=None, exact=False)
            if not exact:
                all_exact = False
            if sign < 0:
                return PSDCheck(
                    psd=False,
                    exact=exact,
                    witness_indices=subset,
                    witness_minor=simplified,
                    witness_float=float(sp.N(simplified, 40)),
                )
    return PSDCheck(psd=True, exact=all_exact)


def scalar_hankel_matrix(
    derivatives: Sequence[sp.Expr], order: int
) -> list[list[sp.Expr]]:
    """Return the scalar Hankel matrix ``(-1)^(i+j) f^(i+j)(0)``.

    Complete monotonicity of a scalar kernel ``f`` implies that this matrix is
    positive semidefinite for every order.
    """
    if order < 0:
        raise SymmetricTiltError("order must be non-negative")
    if 2 * order >= len(derivatives):
        raise SymmetricTiltError(
            "derivative list is too short for the requested Hankel order"
        )
    return [
        [
            (-1 if (i + j) % 2 else 1) * derivatives[i + j]
            for j in range(order + 1)
        ]
        for i in range(order + 1)
    ]


def derivative_matrix(
    M_derivatives: Sequence[Sequence[Sequence[sp.Expr]]], order: int
) -> list[list[sp.Expr]]:
    """Return ``(-1)^order M^(order)(0)``."""
    sign = -1 if order % 2 else 1
    return [
        [sign * entry for entry in row] for row in M_derivatives[order]
    ]


def block_hankel_matrix(
    M_derivatives: Sequence[Sequence[Sequence[sp.Expr]]], block_order: int
) -> list[list[sp.Expr]]:
    """Return the block Hankel matrix of derivatives through ``block_order``."""
    if block_order < 0:
        raise SymmetricTiltError("block_order must be non-negative")
    needed = 2 * block_order
    if needed >= len(M_derivatives):
        raise SymmetricTiltError(
            "max_order must be at least twice the block Hankel order"
        )
    r = len(M_derivatives[0])
    size = r * (block_order + 1)
    out = [[sp.Integer(0) for _ in range(size)] for _ in range(size)]
    for i in range(block_order + 1):
        for j in range(block_order + 1):
            sign = -1 if (i + j) % 2 else 1
            for a in range(r):
                for b in range(r):
                    out[i * r + a][j * r + b] = (
                        sign * M_derivatives[i + j][a][b]
                    )
    return out


def _expr_to_str(expr: sp.Expr) -> str:
    return str(sp.simplify(expr))


def matrix_to_strings(matrix: Sequence[Sequence[sp.Expr]]) -> list[list[str]]:
    return [[_expr_to_str(entry) for entry in row] for row in matrix]


def build_symmetric_tilt_certificate(
    Q: Sequence[Sequence[Any]],
    V: Sequence[Sequence[Any]],
    R: Sequence[Sequence[Any]],
    max_order: int = 6,
    block_order: int | None = 2,
    include_derivatives: bool = False,
) -> dict[str, Any]:
    """Build a JSON-serializable Loewner obstruction certificate.

    The returned dictionary records ``(-1)^k M^(k)(0)`` checks for
    ``k = 0, ..., max_order`` and block Hankel checks through ``block_order``.
    A negative principal minor yields ``certified_uniform_gap = True``.
    """
    if block_order is not None and 2 * block_order > max_order:
        raise SymmetricTiltError(
            "max_order must be at least twice block_order"
        )
    Qm = _matrix(Q, "Q")
    Vm = _matrix(V, "V")
    Rm = _matrix(R, "R")
    m, r = _check_shapes(Qm, Vm, Rm)
    M = symmetric_tilt_derivatives(Q, V, R, max_order)
    all_exact = all(
        entry.is_Rational
        for matrix in M
        for row in matrix
        for entry in row
    )
    derivative_checks: list[dict[str, Any]] = []
    witnesses: list[dict[str, Any]] = []
    for k in range(max_order + 1):
        Dk = derivative_matrix(M, k)
        check = principal_minor_psd_check(Dk)
        record: dict[str, Any] = {"order": k, **check.as_dict()}
        derivative_checks.append(record)
        if check.psd is False:
            witnesses.append(
                {
                    "kind": "derivative_psd",
                    "order": k,
                    "exact": check.exact,
                    "principal_indices": list(check.witness_indices or ()),
                    "minor": _expr_to_str(check.witness_minor),
                    "minor_float": check.witness_float,
                }
            )
    hankel_checks: list[dict[str, Any]] = []
    if block_order is not None:
        for n in range(block_order + 1):
            Hn = block_hankel_matrix(M, n)
            check = principal_minor_psd_check(Hn)
            record = {"order": n, **check.as_dict()}
            hankel_checks.append(record)
            if check.psd is False:
                witnesses.append(
                    {
                        "kind": "block_hankel_psd",
                        "order": n,
                        "exact": check.exact,
                        "principal_indices": list(check.witness_indices or ()),
                        "minor": _expr_to_str(check.witness_minor),
                        "minor_float": check.witness_float,
                    }
                )
    exact_witnesses = [w for w in witnesses if w["exact"]]
    if exact_witnesses:
        exact_witnesses.sort(
            key=lambda w: (
                w["order"],
                0 if w["kind"] == "block_hankel_psd" else 1,
            )
        )
        witness = exact_witnesses[0]
        status = "exact_negative_witness"
        certified = True
    elif witnesses:
        witness = witnesses[0]
        status = "numerical_negative_witness"
        certified = True
    else:
        witness = None
        status = "no_obstruction_through_tested_orders"
        certified = False
    result: dict[str, Any] = {
        "dimensions": {"hidden": m, "ports": r},
        "max_derivative_order": max_order,
        "block_hankel_order": block_order,
        "exact_arithmetic": all_exact,
        "certified_uniform_gap": certified,
        "status": status,
        "witness": witness,
        "witnesses": witnesses,
        "derivative_checks": derivative_checks,
        "block_hankel_checks": hankel_checks,
    }
    if include_derivatives:
        result["symmetric_tilt_derivatives"] = [
            matrix_to_strings(matrix) for matrix in M
        ]
    return result


def canonical_affinity_matrix_from_kernel(
    Q: Sequence[Sequence[Any]],
    V: Sequence[Sequence[Any]],
    R: Sequence[Sequence[Any]],
    order: int,
    signed: bool = True,
) -> list[list[sp.Expr]]:
    """Return ``(-1)^order M^(order)(0)`` (or unsigned) for inspection."""
    M = symmetric_tilt_derivatives(Q, V, R, order)
    return derivative_matrix(M, order) if signed else M[order]


def matrix_determinant(matrix: Sequence[Sequence[Any]]) -> sp.Expr:
    """Exact determinant of a small matrix."""
    return sp.simplify(sp.Matrix(matrix).det())
