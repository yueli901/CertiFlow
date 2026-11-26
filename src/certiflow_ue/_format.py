"""Decimal text for computed values, rounded so that printed results keep their guarantees: a printed interval is
never narrower than the computed one, and a printed error bound holds for the estimate as printed."""
from __future__ import annotations

from decimal import ROUND_CEILING, ROUND_FLOOR, ROUND_HALF_EVEN, Context, Decimal

_CONTEXT = Context(prec=40)
_UPWARDS = Context(prec=40, rounding=ROUND_CEILING)


def down(x, digits):
    """``x`` rounded down to ``digits`` significant digits."""
    return _text(x, digits, ROUND_FLOOR)


def up(x, digits):
    """``x`` rounded up to ``digits`` significant digits."""
    return _text(x, digits, ROUND_CEILING)


def near(x, digits):
    """``x`` rounded to the nearest number with ``digits`` significant digits."""
    return _text(x, digits, ROUND_HALF_EVEN)


def error_bound(estimate, lower, upper, digits):
    """The distance from the printed ``estimate`` to the farther end of ``[lower, upper]``, rounded up to ``digits``
    significant digits, which bounds the error of the estimate as printed."""
    e = Decimal(estimate)
    return up(max(_UPWARDS.subtract(e, Decimal(lower)), _UPWARDS.subtract(Decimal(upper), e)), digits)


def _text(x, digits, rounding):
    exact = x if isinstance(x, Decimal) else Decimal(float(x))
    if not exact.is_finite():
        return str(float(exact))
    if exact == 0:
        return "0"
    step = Decimal(1).scaleb(exact.adjusted() - digits + 1, _CONTEXT)
    q = exact.quantize(step, rounding=rounding, context=_CONTEXT).normalize(_CONTEXT)
    return f"{q:f}" if -5 <= q.adjusted() < 15 else f"{q:e}"
