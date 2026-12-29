"""Generate two planar reference states close to parabolic escape, in SI units."""

from decimal import Decimal, localcontext


def state(sign, precision, terms):
    """Return x, y, vx and vy at t = 4/3 for the specified speed perturbation."""
    with localcontext() as context:
        context.prec = precision
        speed = 2 * (1 + sign * Decimal(2) ** -20)
        q = 4 / speed**2 - 1
        eccentricity = speed**2 / 2 - 1

        def elapsed(d):
            # Integrate the series for (2/w) (1 + u²) / (1 + q u²)² from 0 to d.
            return 2 / speed * sum(
                (-q) ** n * (n + 1) * (
                    d ** (2 * n + 1) / (2 * n + 1)
                    + d ** (2 * n + 3) / (2 * n + 3)
                )
                for n in range(terms)
            )

        target = Decimal(4) / 3
        d = Decimal(1)  # Exact parabolic solution at the target time.
        for _ in range(7):
            dt_dd = 2 / speed * (1 + d**2) / (1 + q * d**2) ** 2
            d -= (elapsed(d) - target) / dt_dd
        if abs(elapsed(d) - target) >= Decimal("1e-36"):
            raise ArithmeticError("Time residual exceeds the reference budget")

        denominator = 1 + q * d**2
        return (
            (1 - d**2) / denominator,
            2 * d / denominator,
            -4 * d / (speed * (1 + d**2)),
            2 / speed * (eccentricity + (1 - d**2) / (1 + d**2)),
        )


def main():
    for sign in (-1, 1):
        coarse = state(sign, precision=52, terms=10)
        refined = state(sign, precision=80, terms=17)
        if max(abs(a - b) for a, b in zip(coarse, refined)) >= Decimal("1e-48"):
            raise ArithmeticError("Reference values differ under refinement")
        print(sign, *(format(value, ".19f") for value in refined))


if __name__ == "__main__":
    main()
