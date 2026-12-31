"""
author: Per Helge Aarnes
email: per.helge.aarnes@gmail.com
"""

from decimal import Decimal, getcontext
from .round_to_significant_digits import round_to_significant_digits

# Set precision for Decimal operations
getcontext().prec = 15

def deg2dms(deg: float, sig_figs: int = 9) -> tuple:
    """
    Convert from decimal degrees to degrees, minutes, and seconds (DMS).

    Parameters
    ----------
    deg : float. Angle in decimal degrees.
    sig_figs : int. Number of significant figures to round seconds to (default is 9).

    Returns
    -------
    A tuple (degrees, minutes, seconds) where:
        - degrees (int or float): Whole degrees, using -0.0 for negative
          angles with magnitude less than one degree.
        - minutes (int): Integer minutes (0 to 59).
        - seconds (float): Fractional seconds (0 to 59.999...).
    """
    # Use Decimal for precise calculations
    deg = Decimal(deg)

    # Take absolute value for calculation
    abs_deg = abs(deg)

    # Calculate degrees, minutes, and seconds
    degrees = int(abs_deg)  # Integer part of degrees
    fractional_degrees = abs_deg - degrees
    minutes = int(fractional_degrees * 60)
    seconds = (fractional_degrees * 60 - minutes) * 60
    seconds = round_to_significant_digits(seconds, sig_figs=sig_figs)

    # Rounding just below a minute can produce 60 seconds.
    if seconds == 60:
        seconds = 0.0
        minutes += 1
    if minutes == 60:
        minutes = 0
        degrees += 1

    # Integer zero cannot carry the direction of a sub-degree angle.
    if deg.is_signed():
        degrees = -degrees if degrees else -0.0
    return degrees, minutes, seconds


if __name__ == "__main__":
    print(deg2dms(30.2638888889))  # (30, 15, 50.0)
    print(deg2dms(-45.5))        # (-45, 30, 0.0)
    print(deg2dms(0.0))          # (0, 0, 0.0)
