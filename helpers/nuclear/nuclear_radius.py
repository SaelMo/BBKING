"""Return empirical or tabulated nuclear charge radii in MeV^-1."""

from helpers.constants import fmMeV


def empirical_rn(A: int) -> float:
    """Calculate the empirical radius ``1.2 * A**(1/3)`` and convert to MeV^-1.

    Parameters
    ----------
    A : int
        Nuclear mass number.

    Returns
    -------
    float
        Radius in MeV^-1.
    """
    return 1.2 * A ** (1 / 3) / fmMeV


def measured_rn(Z: int, A: int) -> float:
    """Return a tabulated rms charge radius converted to MeV^-1.

    Parameters
    ----------
    Z : int
        Proton number.
    A : int
        Mass number.

    Returns
    -------
    float
        Tabulated rms charge radius in MeV^-1.

    Raises
    ------
    ValueError
        If ``(Z, A)`` is not in the internal radius table.

    References
    ----------
    I. Angeli, measured nuclear charge radii,
    https://discovery.phys.virginia.edu/research/groups/ncd/rms.html
    """
    radii = {
        (20, 48): 3.4738,
        (32, 76): 4.0812,
        (34, 82): 4.1399,
        (40, 96): 4.3498,
        (42, 100): 4.4458,
        (48, 116): 4.6284,
        (52, 130): 4.7426,
        (54, 136): 4.7991,
    }
    try:
        return radii[(Z, A)] / fmMeV
    except KeyError:
        raise ValueError(f"Unknown isotope (Z={Z}, A={A})")
