import numpy as np

from helpers.constants import me


def QRPA_simko_2018(Z: int, A: int, mode: str, order: int) -> dict:
    """
    Return QRPA parameters for a supported isotope and decay mode.

    Parameters
    ----------
    Z : int
        Proton number of the isotope.
    A : int
        Mass number of the isotope.
    mode : str
        Double-beta decay mode. Currently, only ``"2nbb"`` is supported.
    order : int
        Order of the nuclear-matrix-element expansion:

        * ``0``: leading-order parameters.
        * ``1``: leading- and third-order parameters.
        * ``2``: leading-, third-, and fifth-order parameters.

    Returns
    -------
    dict
        Dictionary containing the requested QRPA parameters:

        * ``"gA"``: axial-vector coupling constant.
        * ``"MGT1"``: Gamow-Teller nuclear matrix element.
        * ``"xi31"``: ratio associated with the third-order contribution,
          returned for ``order >= 1``.
        * ``"xi51"``: ratio associated with the fifth-order contribution,
          returned for ``order >= 2``.
        * ``"Q"``: decay energy release in MeV.

    Raises
    ------
    ValueError
        If ``mode`` or ``order`` is unsupported, or if the isotope is not
        available in the dataset.

    References
    ----------
    F. Šimkovic, R. Dvornický, D. Štefánik, and A. Faessler,
    *Improved description of the 2vββ-decay and a possibility to determine
    the effective axial-vector coupling constant*,
    https://arxiv.org/pdf/1804.04227

    O. Niţescu, R. Dvornický, S. Stoica, and F. Šimkovic,
    *Angular distributions of emitted electrons in the two-neutrino ββ decay*,
    https://www.mdpi.com/2218-1997/7/5/147
    """
    if mode != "2nbb":
        raise ValueError(f"Unsupported mode {mode}")


    if (Z, A) == (20, 48): # Ca
        par = {"gA": 1.269, "MGT1": 0.0214, "xi31": 0.2514, "xi51": 0.0295, "Q": 4.268121}

    elif (Z, A) == (32, 76): # Ge
        par = {"gA": 1.269, "MGT1": 0.689, "xi31": 0.1040, "xi51": 0.0170, "Q": 2.039061}

    elif (Z, A) == (34, 82): # Se
        par = {"gA": 1.269, "MGT1": 0.0498, "xi31": 0.1290, "xi51": 0.0272, "Q": 2.9979}

    elif (Z, A) == (40, 96): # Zr
        par = {"gA": 1.269, "MGT1": 0.0431, "xi31": 0.5101, "xi51": 0.1309, "Q": 3.356097}

    elif (Z, A) == (42, 100): # Mo
        par = {"gA": 1.269, "MGT1": 0.112, "xi31": 0.5646, "xi51": 0.2075, "Q": 3.0344}

    elif (Z, A) == (48, 116): # Cd
        par = {"gA": 1.269, "MGT1": 0.0651, "xi31": 0.3370, "xi51": 0.1000, "Q": 2.8135} 

    elif (Z, A) == (48, 130): # Te
        par = {"gA": 1.269, "MGT1": 0.0185, "xi31": 0.2015, "xi51": 0.0420, "Q": 2.527518}         

    elif (Z, A) == (54, 136): # Xe
        par = {"gA": 1.269, "MGT1": 0.01040, "xi31": 0.3867, "xi51": 0.1207, "Q": 2.457830}

    else:
        raise ValueError(f"Unknown isotope (Z={Z}, A={A})")

    if order == 0:
        return {"gA": par["gA"], "MGT1": par["MGT1"], "Q": par["Q"]}
    elif order == 1:
        return {"gA": par["gA"], "MGT1": par["MGT1"], "xi31": par["xi31"], "Q": par["Q"]}
    elif order == 2:
        return {
            "gA": par["gA"],
            "MGT1": par["MGT1"],
            "xi31": par["xi31"],
            "xi51": par["xi51"],
            "Q": par["Q"],
        }
    else:
        raise ValueError(f"Unsupported nuclear_order: {order}")


def NSM_menen_2018(Z: int, A: int, mode: str, order: int) -> dict:
    """
    Compute nuclear-shell-model parameters for a supported isotope.

    Parameters
    ----------
    Z : int
        Proton number of the isotope.
    A : int
        Mass number of the isotope.
    mode : str
        Double-beta decay mode. The model parameters are intended for
        two-neutrino and neutrinoless double-beta decay modes.

    Returns
    -------
    dict
        Dictionary containing the nuclear-shell-model parameters:

        * ``"gA"``: axial-vector coupling constant.
        * ``"MGT1"``: Gamow-Teller nuclear matrix element.
        * ``"xi31"``: ratio associated with the third-order contribution.
        * ``"xi51"``: ratio associated with the fifth-order contribution.
        * ``"Q"``: decay energy release in MeV.

    Raises
    ------
    ValueError
        If ``mode`` is unsupported or if the isotope is not available in the
        dataset.

    Notes
    -----
    The matrix elements are computed from tabulated intermediate-state
    energies and nuclear matrix elements for the supported isotopes.

    References
    ----------
    W. Dekens, J. de Vries, D. Castillo, J. Menéndez, E. Mereghetti,
    V. Plakkot, P. Soriano, and G. Zhou,
    *A consistent set of nuclear rms charge radii: properties of the radius
    surface R(N,Z)*,
    https://arxiv.org/pdf/2402.07993
    """
    if (mode != "2nbb") or (mode != "0nbb"):
        raise ValueError(f"Unsupported mode {mode}")
    if (Z, A) == (20, 48):
        Q = 4.268121

        E_n = np.array(
            [
                0.17,
                0.63,
                0.89,
                1.02,
                1.05,
                1.1,
                1.2,
                1.3,
                1.4,
                1.5,
                1.6,
                1.7,
                1.9,
                2.0,
                2.2,
                2.3,
                2.6,
                2.7,
                2.9,
                3.1,
                3.3,
                3.6,
                3.8,
                4.0,
                4.3,
                4.6,
                4.8,
                5.1,
                5.4,
                5.7,
                6.1,
                6.3,
                6.7,
                7.0,
                7.3,
                7.5,
                7.7,
                8.1,
                8.4,
                8.8,
                9.1,
                9.4,
                9.8,
                10.1,
                10.5,
                10.9,
                11.3,
                11.7,
                12.0,
                12.4,
                12.8,
                13.1,
                13.5,
                13.9,
                14.2,
                14.6,
                15.1,
                16.2,
                17.3,
                17.7,
            ]
        )

        nme_i = np.array(
            [
                1.0,
                -0.19,
                -0.25,
                0.3,
                0.23,
                -0.13,
                0.12,
                0.16,
                -0.23,
                0.2,
                -0.36,
                -0.24,
                0.22,
                0.34,
                0.35,
                -0.49,
                0.62,
                -0.91,
                0.37,
                0.3,
                0.39,
                0.39,
                0.45,
                -0.44,
                -0.35,
                -0.36,
                0.44,
                0.44,
                -0.55,
                0.63,
                0.85,
                -1.2,
                -1.3,
                -1.9,
                3.1,
                -4.0,
                2.6,
                1.4,
                -1.0,
                -0.93,
                0.8,
                0.59,
                -0.5,
                0.35,
                0.26,
                -0.22,
                0.17,
                -0.16,
                -0.16,
                0.14,
                0.12,
                0.092,
                -0.079,
                0.071,
                -0.07,
                -0.035,
                -0.051,
                -0.039,
                -0.043,
                0.11,
            ]
        )

        nme_f = np.array(
            [
                0.13,
                -0.0063,
                -0.016,
                0.036,
                0.025,
                -0.00076,
                -0.0052,
                -0.0028,
                -0.0098,
                -0.012,
                0.0084,
                0.00058,
                0.011,
                0.007,
                0.006,
                -0.0086,
                0.021,
                -0.024,
                0.0064,
                0.0013,
                -0.0013,
                0.0021,
                -0.013,
                -0.0032,
                -0.0038,
                -0.0067,
                0.0083,
                0.0066,
                -0.0093,
                0.012,
                0.013,
                -0.016,
                -0.014,
                -0.016,
                0.023,
                -0.028,
                0.017,
                0.0091,
                -0.0057,
                -0.0064,
                0.0038,
                0.0014,
                0.0027,
                -0.0027,
                -0.00053,
                -0.00021,
                -0.00037,
                -0.00054,
                -0.001,
                0.00092,
                -0.00014,
                -0.0004,
                -0.00019,
                -0.00026,
                0.000031,
                0.00021,
                -0.00015,
                0.00011,
                -0.000091,
                -0.000029,
            ]
        )

    elif (Z, A) == (32, 76):
        Q = 2.039061

        E_n = np.array(
            [
                0.5,
                0.7,
                0.8,
                0.8,
                1.2,
                1.3,
                1.5,
                1.8,
                2.1,
                2.3,
                2.8,
                3.0,
                3.3,
                3.7,
                4.0,
                4.4,
                4.9,
                5.4,
                5.9,
                6.3,
                6.9,
                7.4,
                8.0,
                8.6,
                9.3,
                9.9,
                10.6,
                11.3,
                12.1,
                12.9,
                13.6,
                14.4,
                15.2,
                16.0,
                16.9,
                17.7,
                18.6,
                19.5,
                20.4,
                21.3,
                22.2,
                23.1,
                24.1,
                25.1,
                26.0,
                27.0,
                28.0,
                29.0,
                29.9,
                31.0,
                32.0,
                33.0,
                34.0,
                35.1,
                36.1,
                37.1,
                38.2,
                39.2,
                40.3,
                41.3,
                42.4,
                43.4,
                44.5,
                45.5,
            ]
        )

        nme_i = np.array(
            [
                -0.33,
                0.67,
                -0.024,
                -0.5,
                0.075,
                -0.14,
                0.55,
                0.18,
                -0.28,
                0.35,
                0.65,
                1.12,
                0.9,
                1.059,
                1.005,
                1.19,
                1.29,
                1.4,
                1.45,
                1.25,
                1.09,
                0.92,
                0.81,
                0.71,
                0.6,
                0.52,
                0.46,
                0.41,
                0.34,
                0.32,
                0.28,
                0.24,
                0.2,
                0.17,
                0.15,
                0.14,
                0.12,
                0.1,
                0.086,
                0.07,
                0.058,
                0.049,
                0.037,
                0.031,
                0.025,
                0.022,
                0.017,
                0.014,
                0.0099,
                0.0073,
                0.0057,
                0.0044,
                0.0032,
                -0.0024,
                -0.0018,
                -0.0013,
                -0.00096,
                0.00071,
                0.00052,
                0.00038,
                -0.00028,
                0.00021,
                -0.00017,
                0.00014,
            ]
        )

        nme_f = np.array(
            [
                -0.11,
                0.29,
                -0.052,
                -0.14,
                0.017,
                -0.22,
                0.18,
                0.016,
                -0.088,
                0.019,
                0.11,
                0.091,
                0.098,
                0.078,
                0.075,
                0.078,
                0.055,
                0.05,
                0.023,
                0.0065,
                -0.0026,
                -0.0089,
                -0.011,
                -0.0075,
                -0.0075,
                -0.0046,
                -0.0059,
                -0.0032,
                -0.0033,
                -0.000093,
                -0.0017,
                -0.0002,
                -0.0004,
                0.00021,
                -0.00016,
                0.00022,
                -0.00019,
                0.00018,
                -0.00024,
                0.00017,
                -0.0002,
                0.00017,
                -0.00018,
                0.00016,
                -0.00017,
                0.00014,
                -0.00015,
                0.00014,
                -0.00015,
                0.00014,
                -0.00013,
                0.000125,
                -0.00013,
                -0.00012,
                0.00011,
                -0.00011,
                0.00011,
                0.000105,
                -0.0001,
                0.0001,
                0.000097,
                0.000094,
                0.00009,
                0.000088,
            ]
        )

    elif (Z, A) == (54, 136):
        Q = 2.457830

        E_n = np.array(
            [
                0.17, 0.63, 0.89, 1.02, 1.05, 1.1, 1.2, 1.3, 1.4, 1.5,
                1.6, 1.7, 1.9, 2.0, 2.2, 2.3, 2.6, 2.7, 2.9, 3.1,
                3.3, 3.6, 3.8, 4.0, 4.3, 4.6, 4.8, 5.1, 5.4, 5.7,
                6.1, 6.3, 6.7, 7.0, 7.3, 7.5, 7.7, 8.1, 8.4, 8.8,
                9.1, 9.4, 9.8, 10.1, 10.5, 10.9, 11.3, 11.7, 12.0, 12.4,
                12.8, 13.1, 13.5, 13.9, 14.2, 14.6, 15.1, 16.2, 17.3, 17.7,
            ]
        )

        nme_i = np.array(
            [
                1., -0.19, -0.25, 0.3, 0.23, -0.13, 0.12, 0.16, -0.23, 0.2,
                -0.36, -0.24, 0.22, 0.34, 0.35, -0.49, 0.62, -0.91, 0.37, 0.3,
                0.39, 0.39, 0.45, -0.44, -0.35, -0.36, 0.44, 0.44, -0.55, 0.63,
                0.85, -1.2, -1.3, -1.9, 3.1, -4., 2.6, 1.4, -1., -0.93,
                0.8, 0.59, -0.5, 0.35, 0.26, -0.22, 0.17, -0.16, -0.16, 0.14,
                0.12, 0.092, -0.079, 0.071, -0.07, -0.035, -0.051, -0.039, -0.043, 0.11,
            ]
        )

        nme_f = np.array(
        [
            0.13, -0.0063, -0.016, 0.036, 0.025, -0.00076, -0.0052, -0.0028, -0.0098, -0.012,
            0.0084, 0.00058, 0.011, 0.007, 0.006, -0.0086, 0.021, -0.024, 0.0064, 0.0013,
            -0.0013, 0.0021, -0.013, -0.0032, -0.0038, -0.0067, 0.0083, 0.0066, -0.0093, 0.012,
            0.013, -0.016, -0.014, -0.016, 0.023, -0.028, 0.017, 0.0091, -0.0057, -0.0064,
            0.0038, 0.0014, 0.0027, -0.0027, -0.00053, -0.00021, -0.00037, -0.00054, -0.001, 0.00092,
            -0.00014, -0.0004, -0.00019, -0.00026, 0.000031, 0.00021, -0.00015, 0.00011, -0.000091, -0.000029,
        ]
    )

    else:
        raise ValueError(f"Unknown isotope (Z={Z}, A={A})")

    gA = 1.269
    Etilden, Gn = me + Q / 2 + E_n, nme_i * nme_f

    MGT1 = me * np.sum(Gn) / np.sum(Etilden)
    xi31 = 4 * me**3 * np.sum(Gn / Etilden**3) / MGT1
    xi51 = 16 * me**5 * np.sum(Gn / Etilden**5) / MGT1

    return {"gA": gA, "MGT1": MGT1, "xi31": xi31, "xi51": xi51, "Q": Q}


def pnQRPA_suhon_2015(Z: int, A: int, mode: str, order: int) -> dict:
    """
    Return QRPA nuclear matrix elements for a supported isotope and decay
    mode.

    Parameters
    ----------
    Z : int
        Proton number of the isotope.
    A : int
        Mass number of the isotope.
    mode : str
        Double-beta decay mode. Currently, only ``"2nbb"`` is supported.

    Returns
    -------
    dict
        Dictionary containing:

        * ``"gA"``: axial-vector coupling constant.
        * ``"MGT1"``: Gamow-Teller nuclear matrix element.

    Raises
    ------
    ValueError
        If ``mode`` is unsupported or if the isotope is not available in the
        dataset.

    Notes
    -----
    The matrix elements are taken from a QRPA nuclear-matrix-element dataset
    consistent with the framework of Šimkovic et al.
    """

    if mode != "2nbb":
        raise ValueError(f"Unsupported mode {mode}")

    if (Z, A) == (54, 136):
        return {"gA": 1.26, "MGT1": 3.165}

    raise ValueError(f"Unknown isotope (Z={Z}, A={A})")


def IBM_kotil_2013(Z: int, A: int, mode: str, order: int) -> dict:
    """
    Return interacting-boson-model parameters for a supported isotope and
    decay mode.

    Parameters
    ----------
    Z : int
        Proton number of the isotope.
    A : int
        Mass number of the isotope.
    mode : str
        Double-beta decay mode. Currently, only ``"2nbb"`` for Xe-136 is
        supported.

    Returns
    -------
    dict
        Dictionary containing:

        * ``"gA"``: quenched axial-vector coupling constant.
        * ``"MGT1"``: Gamow-Teller nuclear matrix element.
        * ``"xi31"``: ratio associated with the third-order contribution.
        * ``"xi51"``: ratio associated with the fifth-order contribution.
        * ``"Q"``: decay energy release in MeV.

    Raises
    ------
    ValueError
        If the isotope or decay mode is not available in the dataset.

    Notes
    -----
    The Gamow-Teller matrix element includes the convention factor

    .. math::

       c_f = \\frac{m_e}{1.12}\\sqrt{A}.

    The axial coupling uses the IBM-2 maximal-quenching prescription

    .. math::

       g_A = 1.269 A^{-0.18}.

    References
    ----------
    J. Barea, J. Kotila, and F. Iachello,
    *Nuclear matrix elements for double-β decay*,
    
    """
    # convention factor
    cf = me / 1.12 * np.sqrt(A)
    gA = 1.269 * A ** (-0.18)  # assumption of maximal quenching of gA in IBM-2
    if (Z, A, mode) == (54, 136, "2nbb"):
        return {"gA": gA, "MGT1": 2.76 / cf, "xi31": 0, "xi51": 0, "Q": 2.45783}
    if (Z, A, mode) == (32, 76, "2nbb"):
        return {"gA": gA, "MGT1": 4.34 / cf, "xi31": 0, "xi51": 0, "Q": 2.039061}
    raise ValueError(f"Unknown isotope (Z={Z}, A={A})")
