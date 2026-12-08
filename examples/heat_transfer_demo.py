"""Solve the adapted copper microchannel wall case."""

from fdm_bvp.heat_transfer import compute_heat_study

study = compute_heat_study()
print(f"Midpoint {study['midpoint_k']:.8f} K; maximum analytical comparison error {study['max_error']:.3e} K")
