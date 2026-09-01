def pnQRPA_suhon_2015_fermi(Z: int, A: int, mode: str) -> dict:
    """
    Goal:
        Return the nuclear matrix elements (NMEs) for a given isotope and decay mode.

    Input:
        Z (int) -> proton number
        A (int) -> nucleon number
        mode (str) -> decay mode ("0nbb" or "2nbb")

    Output:
        dict containing:
        - gV: vector coupling constant

        Nuclear Matrix Elements:
        - M_VV  : vector-vector contribution

    Source:
        QRPA nuclear matrix element dataset consistent with Šimkovic et al. framework.
    """

    if mode != "2nbb": 
        raise ValueError(f"Unsupported mode {mode}")

    if (Z, A) == (54, 136): 
        return {"gV":1, "M_VV":0.894}

    raise ValueError(f"Unknown isotope (Z={Z}, A={A})")