from helpers.constants import fmMeV


def empirical_rn(A: int) -> float:
    """
    Goal:
        Compute nuclear radius using empirical A^(1/3) scaling
    Input:
        A (int) -> nucleon number
    Output:
        rN (float) -> nuclear radius in MeV^-1
    """
    return 1.2 * A ** (1 / 3) / fmMeV


def measured_rn(Z: int, A: int) -> float:
    """
    Goal:
        Return measured nuclear rms charge radius for a given isotope.
    Input:
        Z (int) -> proton number
        A (int) -> nucleon number
    Output:
        rN (float) -> nuclear radius in MeV^-1
    Source:
        Title: A consistent set of nuclear rms charge radii: properties of the radius surface R(N,Z)
        Author: I. Angeli
        Link: https://discovery.phys.virginia.edu/research/groups/ncd/rms.html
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
