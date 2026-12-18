"""
Two-fluid SWI with the ZERO_ZONE_THICKNESS option of the SWI-SWI Exchange: the
freshwater head of a cell that holds no freshwater, below a cell that does,
follows the cell above.

A confined cross section, 40 columns of 25 m, has a sea floor over the right
half of its top layer (GHB in both models) and recharge over the left half.
Freshwater discharges through the sea floor near the coast, and the
interface rises from the bottom of the aquifer to the sea floor within a few
columns of the coast. Below the interface the cells hold no freshwater, and
in the columns where it crosses a layer such a cell lies below a cell that
holds freshwater, with saltwater at the face between them.

A cell without freshwater has no freshwater balance of its own; its
freshwater head is the hydrostatic continuation of the head above it, which
keeps the cell empty and carries no flow. The vertical freshwater connection
into such a cell therefore stays open for downward flow as well as upward
flow. Shut downward (open only by the residual conductance), the head is held
only by the residual conductances and the minimum horizontal conductance and
settles centimeters below the head of the cell above, which also slows the
outer iterations on thin layers.

Cases: 20 layers of 1 m (fresh-below) and 10 layers of 2 m (fresh-below2),
each steady, with vertical hydraulic conductivity a hundredth of the
horizontal.

Each case checks that:

  * the run converges (500 outer iterations are allowed: the checks are on
    the heads and the interface, not on how fast the run converges);
  * cells without freshwater lie below cells that hold freshwater;
  * in every cell without freshwater the freshwater head is not more than
    1 mm below the freshwater head of the cell above;
  * the freshwater zone has the cross-section area of a converged run in
    which those heads are held only by the residual conductances, to within
    0.01%: the heads of empty cells do not change the interface;
  * zeta is the same in both models, and both budgets conserve mass.
"""

import pathlib as pl

import flopy
import numpy as np
import pandas as pd
import pytest
from framework import TestFramework

cases = ["swi-zzt-fresh-below", "swi-zzt-fresh-below2"]
layers = [(20, 1.0), (10, 2.0)]  # number of layers, layer thickness (m)
# freshwater-zone cross-section area (m2) of the run that holds the heads of
# empty cells only by the residual conductances (500 outer iterations allowed)
area_ref = [12189.864, 11848.900]
closure = 1.0e-7
outer_maximum = 500

nrow, ncol = 1, 40
delr, delc, top = 25.0, 1.0, -10.0
kh, kv = 10.0, 0.1
jcoast = ncol // 2  # first offshore column
recharge = 2.0e-3
cfloor = 10.0  # sea-floor GHB conductance
drho = 0.025  # the default RELATIVE_DENSITY_DIFFERENCE
alphaf = 1.0 / drho
alphas = alphaf + 1.0
zetatol = 10.0 * (alphas + alphaf) * closure  # zeta error from the closure
headtol = 1.0e-3  # the minimum zone thickness, ZONE_MINIMUM_THICKNESS


def geometry(idx):
    nlay, dz = layers[idx]
    botm = [top - dz * (k + 1) for k in range(nlay)]
    return nlay, dz, botm


def build_gwf_model(idx, sim, name, is_saltwater):
    nlay, dz, botm = geometry(idx)
    gwf = flopy.mf6.ModflowGwf(
        sim, modelname=name, save_flows=True, newtonoptions="NEWTON"
    )
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=nlay, nrow=nrow, ncol=ncol, delr=delr, delc=delc, top=top, botm=botm
    )
    flopy.mf6.ModflowGwfic(gwf, strt=0.0 if is_saltwater else 1.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=kh, k33=kv)
    flopy.mf6.ModflowGwfswi(gwf, zeta_filerecord=f"{name}.zta")
    # the sea floor: sea level in the saltwater model, and its equivalent
    # freshwater head at the top of the aquifer in the freshwater model
    hsea = 0.0 if is_saltwater else -top * drho
    flopy.mf6.ModflowGwfghb(
        gwf,
        stress_period_data=[[(0, 0, j), hsea, cfloor] for j in range(jcoast, ncol)],
    )
    if not is_saltwater:
        flopy.mf6.ModflowGwfrch(
            gwf, stress_period_data=[[(0, 0, j), recharge] for j in range(jcoast)]
        )
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord=f"{name}.hds",
        budget_filerecord=f"{name}.bud",
        budgetcsv_filerecord=f"{name}.bud.csv",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    return gwf


def build_models(idx, test):
    sim = flopy.mf6.MFSimulation(
        sim_name="freshbelow", sim_ws=test.workspace, exe_name="mf6"
    )
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    # the solver setup recommended for ZERO_ZONE_THICKNESS
    ims = flopy.mf6.ModflowIms(
        sim,
        print_option="summary",
        no_ptcrecord=["ALL"],
        outer_dvclose=closure,
        outer_maximum=outer_maximum,
        inner_maximum=300,
        inner_dvclose=1.0e-9,
        rcloserecord=[closure, "strict"],
        linear_acceleration="bicgstab",
        preconditioner_levels=5,
        preconditioner_drop_tolerance=1.0e-4,
        reordering_method="rcm",
        backtracking_number=20,
        backtracking_tolerance=1.05,
        backtracking_reduction_factor=0.1,
        backtracking_residual_limit=0.002,
    )
    build_gwf_model(idx, sim, "freshwater", False)
    build_gwf_model(idx, sim, "saltwater", True)
    flopy.mf6.ModflowSwiswi(
        sim,
        exgtype="SWI6-SWI6",
        exgmnamea="freshwater",
        exgmnameb="saltwater",
        zero_zone_thickness=True,
    )
    sim.register_ims_package(ims, ["freshwater", "saltwater"])
    return sim, None


def check_output(idx, test):
    ws = pl.Path(test.workspace)
    nlay, dz, botm = geometry(idx)
    zf = flopy.utils.HeadFile(ws / "freshwater.zta", text="zeta").get_data()
    zs = flopy.utils.HeadFile(ws / "saltwater.zta", text="zeta").get_data()
    assert np.allclose(zf, zs), "freshwater and saltwater zeta differ"
    hf = flopy.utils.HeadFile(ws / "freshwater.hds").get_data()[:, 0]

    for nam in ("freshwater", "saltwater"):
        df = pd.read_csv(ws / f"{nam}.bud.csv")
        imbalance = (df["TOTAL_IN"] - df["TOTAL_OUT"]).abs().max()
        peak = max(df["TOTAL_IN"].max(), df["TOTAL_OUT"].max())
        # the saltwater model is static: its flows are at the closure level
        assert imbalance < 1.0e-6 + 1.0e-4 * peak, (
            f"{nam} budget does not conserve mass (imbalance={imbalance:.3e})"
        )

    ztop = np.array([top, *botm[:-1]])[:, None]
    zbot = np.array(botm)[:, None]
    zeta = zf[:, 0]
    fresh = np.clip(ztop - np.clip(zeta, zbot, ztop), 0.0, dz)  # zone thickness
    empty = zeta >= ztop - zetatol

    # cells without freshwater below cells that hold freshwater
    below = empty[1:] & ~empty[:-1]
    print(f"{below.sum()} empty cells below cells with freshwater")
    assert below.any(), "no cell without freshwater below one with freshwater"
    assert not empty[:, :jcoast].any(), "freshwater zone empty inland of the coast"

    # the freshwater head of an empty cell follows the cell above
    gap = np.where(empty[1:], hf[:-1] - hf[1:], -np.inf)
    k, j = np.unravel_index(np.argmax(gap), gap.shape)
    print(
        f"largest drop of the freshwater head into an empty cell: "
        f"{gap[k, j]:.2e} m (layer {k + 2}, column {j + 1})"
    )
    assert gap[k, j] < headtol, (
        f"freshwater head in layer {k + 2}, column {j + 1}, which holds no "
        f"freshwater, is {gap[k, j]:.4f} m below the cell above"
    )

    # the interface is that of the run with the heads held by the residuals
    area = fresh.sum() * delr
    print(f"freshwater zone area {area:.3f} m2")
    assert np.isclose(area, area_ref[idx], rtol=1.0e-4), (
        f"freshwater zone area {area:.3f} m2, not {area_ref[idx]:.3f} m2"
    )


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        targets=targets,
    )
    test.run()
