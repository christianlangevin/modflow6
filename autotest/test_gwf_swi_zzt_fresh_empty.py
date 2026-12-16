"""
Two-fluid SWI with the ZERO_ZONE_THICKNESS option of the SWI-SWI Exchange: the
freshwater zone of a cell may empty, as the saltwater zone may.

A 4-layer, 40-column confined cross section has a sea floor over the right
half of its top layer (GHB in both models) and recharge over the left half.
Freshwater discharges through the sea floor near the coast; farther offshore
the interface reaches the top of the aquifer and the freshwater zones of the
top layer are empty. A saltwater GHB at the bottom of the right edge, at a
head above sea level, drives saltwater up through the sea floor, so the
saltwater head in the empty cells is above sea level and the freshwater head
that holds the interface at the cell top is above the head of the freshwater
GHB there: a freshwater GHB without the limit on its outflow would remove
freshwater those cells do not hold.

A cell whose freshwater zone is empty has its freshwater row replaced by the
condition that holds the interface at the cell top, alphas hs - alphaf hf =
top, so its freshwater head follows from the saltwater head.

Case fresh-empty checks that:

  * some top-layer cells have empty freshwater zones, and some do not;
  * in those cells zeta is at the cell top, and the freshwater head is
    (alphas hs - top) / alphaf;
  * the freshwater GHB carries no outflow from them;
  * no freshwater flows horizontally between two of them;
  * zeta is the same in both models, and both budgets conserve mass.

Case fresh-mover adds a freshwater DRN with the MOVER option, which the
outflow limit does not support; the run must stop with an error.
"""

import pathlib as pl

import flopy
import numpy as np
import pandas as pd
import pytest
from framework import TestFramework

cases = ["swi-zzt-fresh-empty", "swi-zzt-fresh-mover"]
closure = 1.0e-7

nlay, nrow, ncol = 4, 1, 40
delr, delc, top = 25.0, 1.0, -10.0
botm = [-20.0, -30.0, -40.0, -50.0]
kh, kv = 10.0, 1.0
jcoast = ncol // 2  # first offshore column
recharge = 2.0e-3
cfloor = 10.0  # sea-floor GHB conductance
hsalt_edge, cedge = 0.1, 1.0  # saltwater GHB at the bottom of the right edge
drho = 0.025  # the default RELATIVE_DENSITY_DIFFERENCE
alphaf = 1.0 / drho
alphas = alphaf + 1.0
zetatol = 10.0 * (alphas + alphaf) * closure  # zeta error from the closure


def build_gwf_model(idx, sim, name, is_saltwater):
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
    if is_saltwater:
        flopy.mf6.ModflowGwfghb(
            gwf,
            pname="edge",
            filename=f"{name}.edge.ghb",
            stress_period_data=[[(nlay - 1, 0, ncol - 1), hsalt_edge, cedge]],
        )
    else:
        flopy.mf6.ModflowGwfrch(
            gwf, stress_period_data=[[(0, 0, j), recharge] for j in range(jcoast)]
        )
        if cases[idx] == "swi-zzt-fresh-mover":
            flopy.mf6.ModflowGwfdrn(
                gwf,
                pname="drnmvr",
                filename=f"{name}.mvr.drn",
                mover=True,
                stress_period_data=[[(0, 0, 0), 0.5, 10.0]],
            )
            flopy.mf6.ModflowGwfmvr(gwf, maxmvr=1, maxpackages=1, packages=[["drnmvr"]])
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
        sim_name="freshempty", sim_ws=test.workspace, exe_name="mf6"
    )
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    # the solver setup recommended for ZERO_ZONE_THICKNESS
    ims = flopy.mf6.ModflowIms(
        sim,
        print_option="summary",
        no_ptcrecord=["ALL"],
        outer_dvclose=closure,
        outer_maximum=500,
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
    if cases[idx] == "swi-zzt-fresh-mover":
        lst = (ws / "mfsim.lst").read_text()
        assert "The MOVER option of package DRNMVR" in lst, (
            "freshwater DRN with MOVER did not stop with the expected error"
        )
        return

    zf = flopy.utils.HeadFile(ws / "freshwater.zta", text="zeta").get_data()
    zs = flopy.utils.HeadFile(ws / "saltwater.zta", text="zeta").get_data()
    assert np.allclose(zf, zs), "freshwater and saltwater zeta differ"
    hf = flopy.utils.HeadFile(ws / "freshwater.hds").get_data()
    hs = flopy.utils.HeadFile(ws / "saltwater.hds").get_data()

    for nam in ("freshwater", "saltwater"):
        df = pd.read_csv(ws / f"{nam}.bud.csv")
        imbalance = (df["TOTAL_IN"] - df["TOTAL_OUT"]).abs().max()
        peak = max(df["TOTAL_IN"].max(), df["TOTAL_OUT"].max())
        assert imbalance < 1.0e-4 * peak, (
            f"{nam} budget does not conserve mass (imbalance={imbalance:.3e})"
        )

    # top-layer cells whose freshwater zone is empty
    empty = zf[0, 0] >= top - zetatol
    print(f"freshwater zone empty in top-layer columns {np.nonzero(empty)[0] + 1}")
    assert empty.any() and not empty.all(), "no mix of empty and present zones"
    assert not empty[:jcoast].any(), "freshwater zone empty inland of the coast"

    # the interface is at the cell top: alphas hs - alphaf hf = top
    zraw = alphas * hs[0, 0] - alphaf * hf[0, 0]
    err = np.abs(zraw - top)[empty].max()
    assert err < zetatol, f"interface {err:.2e} m from the top of an empty cell"
    assert (hs[0, 0][empty] > 0.0).all(), "saltwater head not above sea level"

    # the sea-floor GHB carries no freshwater out of empty cells
    cbc = flopy.utils.CellBudgetFile(ws / "freshwater.bud", precision="double")
    ghb = cbc.get_data(text="GHB")[0]
    for node, q in zip(ghb["node"], ghb["q"]):
        j = (node - 1) % ncol
        if empty[j]:
            assert q > -1.0e-7, f"freshwater GHB outflow {q:.2e} in column {j + 1}"

    # no freshwater flows horizontally between two empty cells
    grb = flopy.mf6.utils.MfGrdFile(ws / "freshwater.dis.grb")
    ia, ja = grb.ia, grb.ja
    flowja = cbc.get_data(text="FLOW-JA-FACE")[0].ravel()
    for n in np.nonzero(empty)[0]:
        for ipos in range(ia[n] + 1, ia[n + 1]):
            m = ja[ipos]
            if m < ncol and empty[m]:
                assert abs(flowja[ipos]) < 1.0e-7, (
                    f"freshwater flows between empty cells {n + 1} and {m + 1}"
                )


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        targets=targets,
        xfail=cases[idx] == "swi-zzt-fresh-mover",
    )
    test.run()
