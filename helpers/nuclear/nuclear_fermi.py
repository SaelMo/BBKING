def pnQRPA_suhon_2015_fermi(Z: int, A: int, mode: str) -> dict:
    """
    Return the vector coupling constant and leading Fermi nuclear matrix
    element for a supported isotope.

    Parameters
    ----------
    Z : int
        Proton number of the parent isotope.
    A : int
        Mass number of the parent isotope.
    mode : str
        Decay interaction. Only ``"2nbb"`` is supported.

    Returns
    -------
    dict
        Dictionary containing:

        * ``"gV"``: vector coupling constant.
        * ``"M_VV"``: vector-vector nuclear matrix element.

    Raises
    ------
    ValueError
        If ``mode`` is unsupported or if the isotope is not available in the
        dataset.
    """

    if mode != "2nbb":
        raise ValueError(f"Unsupported mode {mode}")

    if (Z, A) == (54, 136):
        return {"gV": 1, "M_VV": 0.894}

    raise ValueError(f"Unknown isotope (Z={Z}, A={A})")
