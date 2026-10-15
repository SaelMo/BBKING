from helpers.constants import fmMeV


def empirical_rn(A: int) -> float:
    """
    Compute the nuclear radius using empirical mass-number scaling.

    Parameters
    ----------
    A : int
        Mass number of the nucleus.

    Returns
    -------
    float
        Nuclear radius in MeV^-1, calculated as
        ``1.2 * A**(1/3) / fmMeV``. The empirical radius before conversion
        is ``1.2 * A**(1/3)`` fm.
    """
    return 1.2 * A ** (1 / 3) / fmMeV


def measured_rn(Z: int, A: int) -> float:
    """
    Return the measured nuclear root-mean-square charge radius for a
    supported isotope.

    Parameters
    ----------
    Z : int
        Proton number of the isotope.
    A : int
        Mass number of the isotope.

    Returns
    -------
    float
        Nuclear root-mean-square charge radius in MeV^-1.

    Raises
    ------
    ValueError
        If the isotope is not available in the tabulated dataset.

    References
    ----------
    I. Angeli, measured nuclear charge radii:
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
