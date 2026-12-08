"""Print the six-grid benchmark errors and observed convergence orders."""

from fdm_bvp.convergence import run_convergence

for row in run_convergence():
    order = "—" if row["order"] is None else f"{row['order']:.5f}"
    print(f"{row['intervals']:3d}  h={row['h']:.6f}  error={row['error']:.6e}  order={order}")
