def pnQRPA_suhon_2015_fermi(Z: int, A: int, mode: str) -> dict:
    """Return the tabulated vector coupling and Fermi NME for an isotope.

    Parameters
    ----------
    Z : int
        Parent proton number.
    A : int
        Parent mass number.
    mode : str
        Interaction; only ``"2nbb"`` is supported.

    Returns
    -------
    dict
        ``gV`` and ``M_VV`` for Xe-136.

    Raises
    ------
    ValueError
        If the mode or isotope is unsupported.
    """

    if mode != "2nbb":
        raise ValueError(f"Unsupported mode {mode}")

    if (Z, A) == (54, 136):
        return {"gV": 1, "M_VV": 0.894}

    raise ValueError(f"Unknown isotope (Z={Z}, A={A})")
