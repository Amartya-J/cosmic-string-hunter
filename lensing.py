"""Image splitting for an ideal straight, static cosmic string."""

from math import degrees, isfinite, pi, radians, sin


def splitting_arcsec(tension, distance_ratio, inclination_deg=90):
    """Use G mu / c², D_ls / D_s and angle to the line of sight."""
    if not isfinite(tension) or tension < 0:
        raise ValueError("Expected finite nonnegative dimensionless tension")
    if not 0 <= distance_ratio <= 1 or not 0 <= inclination_deg <= 90:
        raise ValueError("Use a ratio in [0, 1] and inclination in [0, 90]")
    angle = 8 * pi * tension * distance_ratio * sin(radians(inclination_deg))
    return degrees(angle) * 3600


if __name__ == "__main__":
    split = splitting_arcsec(1e-7, 0.5)
    print(f"Model separation: {split:.4f} arcsec ({split / 0.03:.2f} pixels at 0.03 arcsec/pixel)")
