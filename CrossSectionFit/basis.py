"""Exact coupling basis and elementary width checks for gg -> h eta0."""
import math

import numpy as np


def vector(sintheta, lambda112, lambda122, normalization=100.0):
    if not -1.0 <= sintheta <= 1.0 or normalization <= 0:
        raise ValueError("Invalid mixing angle or coupling normalization")
    c = math.sqrt(1.0 - sintheta * sintheta)
    return np.array([sintheta * c, c * lambda112 / normalization,
                     sintheta * lambda122 / normalization])


def row(sintheta, lambda112, lambda122, normalization=100.0):
    a, b, c = vector(sintheta, lambda112, lambda122, normalization)
    return np.array([a*a, b*b, c*c, 2*a*b, 2*a*c, 2*b*c])


def matrix(entries):
    a, b, c, d, e, f = entries
    return np.array([[a, d, e], [d, b, f], [e, f, c]])


def extract(points, values, errors, normalization=100.0):
    """Weighted least squares for independent runs; errors are absolute pb.

    Returns the unconstrained estimate and its covariance. An indefinite result
    is reported, never silently projected onto a positive matrix.
    """
    x = np.array([row(*point, normalization) for point in points])
    y = np.asarray(values, dtype=float)
    err = np.asarray(errors, dtype=float)
    if x.shape[0] < 6 or y.shape != err.shape or len(y) != len(x):
        raise ValueError("Need at least six matching coefficient-extraction runs")
    if not (np.all(np.isfinite(y)) and np.all(np.isfinite(err)) and np.all(err > 0)):
        raise ValueError("Cross sections and positive uncertainties must be finite")
    xw = x / err[:, None]
    yw = y / err
    scale = np.linalg.norm(xw, axis=0)
    if np.any(scale == 0):
        raise ValueError("The design does not span the six coupling terms")
    u, singular, vt = np.linalg.svd(xw / scale, full_matrices=False)
    rank = int(np.sum(singular > singular[0] * max(xw.shape) * np.finfo(float).eps))
    if rank != 6:
        raise ValueError("The design does not span the six coupling terms")
    coeff = (vt.T @ ((u.T @ yw) / singular)) / scale
    inv = vt.T / singular
    cov = (inv @ inv.T) / np.outer(scale, scale)
    pulls = (x @ coeff - y) / err
    gram = matrix(coeff)
    eigenvalues = np.linalg.eigvalsh(gram)
    return {
        "entries_pb": coeff.tolist(), "matrix_pb": gram.tolist(),
        "covariance_pb2": cov.tolist(), "chi2": float(pulls @ pulls),
        "ndof": len(y) - 6, "eigenvalues_pb": eigenvalues.tolist(),
        "positive_semidefinite": bool(eigenvalues.min() >= -1e-12 * max(np.linalg.norm(gram), 1e-30)),
        "scaled_design_condition": float(singular[0] / singular[-1]),
        "error_model": "independent Monte Carlo runs; covariance from stated integration errors",
    }


def identical_scalar_width(parent_mass, daughter_mass, coupling):
    """Tree partial width for a vertex -2 i coupling, including 1/2!."""
    if parent_mass <= 0 or daughter_mass < 0:
        raise ValueError("Invalid masses")
    if parent_mass <= 2 * daughter_mass:
        return 0.0
    return coupling**2 / (8 * math.pi * parent_mass) * math.sqrt(
        1 - 4 * daughter_mass**2 / parent_mass**2)


def width_checks(mass, sintheta, lambda112, lambda122, width_h, width_eta, mh=125.0):
    h_exotic = identical_scalar_width(mh, mass, lambda122)
    eta_hh = identical_scalar_width(mass, mh, lambda112)
    # The 4.1 MeV number is an SM reference, not a precision prediction for this UFO.
    h_estimate = (1 - sintheta**2) * 0.0041 + h_exotic
    flags = []
    if h_exotic > width_h * (1 + 1e-10):
        flags.append("h_to_eta_eta_partial_width_exceeds_input_total")
    if eta_hh > width_eta * (1 + 1e-10):
        flags.append("eta_to_hh_partial_width_exceeds_input_total")
    if h_estimate > width_h * (1 + 1e-6):
        flags.append("SM_reference_plus_h_to_eta_eta_exceeds_input_total")
    return {"h_to_eta_eta_gev": h_exotic, "eta_to_hh_gev": eta_hh,
            "h_total_SM_reference_plus_exotic_gev": h_estimate,
            "gamma_h_over_mh": width_h / mh,
            "gamma_eta_over_meta": width_eta / mass, "flags": flags,
            "scope": "necessary partial-width checks only; eta SM decays and potential constraints are not evaluated"}
