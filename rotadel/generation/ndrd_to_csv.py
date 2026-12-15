"""
Save the probability data from NDRD library into a CSV file.
"""

import numpy as np
import pandas as pd

from rotadel.common.config import NDRD_PATH, ROOT_DIR

lib_file = ROOT_DIR / "data" / "Dunbrack_libraries" / "ndrd" / "NDRD_TCBIG.txt"

column_names = [
    "res",
    "neighbour_pos",
    "neighbour_res",
    "phi",
    "psi",
    "prob",
    "log_prob",
    "cum_sum",
]
lib_df = pd.read_csv(
    lib_file,
    sep=r"\s+",
    comment="#",
    names=column_names,
    low_memory=False,
)
lib_df.drop(["cum_sum"], axis="columns", inplace=True)

# Sum the probabilities into phi/psi cells of 10° (increment of 10° in rotamer library while 5° in NDRD).
# Each NDRD probability is that of the 5°x5° region centred on its (phi, psi), so it is distributed over the 10°x10°
# cells it overlaps: a region centred on a cell belongs to it entirely, a region shifted by 5° in one angle is shared
# by the two cells it spans, and a region shifted by 5° in both angles by the four cells it spans. The weights of the
# neighbouring regions are therefore 1/2 along the edges and 1/4 on the corners of each cell
phi_vals = np.sort(lib_df["phi"].unique())
psi_vals = np.sort(lib_df["psi"].unique())
cell_weights = np.outer([0.5, 1.0, 0.5], [0.5, 1.0, 0.5])
phis, psis = np.meshgrid(phi_vals[::2], psi_vals[::2], indexing="ij")

maps_step_10 = []
for (res, pos, neigh), group in lib_df.groupby(
    ["res", "neighbour_pos", "neighbour_res"], sort=False
):
    probs = (
        group.pivot(index="phi", columns="psi", values="prob")
        .reindex(index=phi_vals, columns=psi_vals)
        .to_numpy()
    )
    # Periodic grid: the regions at the edges of the map are shared with the cells on its opposite side
    cell_probs = sum(
        cell_weights[i, j] * np.roll(probs, (1 - i, 1 - j), axis=(0, 1))
        for i in range(3)
        for j in range(3)
    )[::2, ::2]
    maps_step_10.append(
        pd.DataFrame(
            {
                "res": res,
                "neighbour_pos": pos,
                "neighbour_res": neigh,
                "phi": phis.ravel(),
                "psi": psis.ravel(),
                "prob": cell_probs.ravel(),
                "log_prob": -np.log(cell_probs.ravel()),
            }
        )
    )
lib_df_step_10 = pd.concat(maps_step_10, ignore_index=True)

NDRD_PATH.parent.mkdir(parents=True, exist_ok=True)
lib_df_step_10.to_csv(NDRD_PATH, index=False, float_format="%.6g")
print(f"NDRD csv written to: {NDRD_PATH}")
