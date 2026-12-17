"""
Two-fluid SWI with the ZERO_ZONE_THICKNESS option of the SWI-SWI Exchange:
convertible top-layer cells that go dry, and rewet.

A 3-layer, 30-column cross section (50 m columns) has a convertible top layer
(top 2, bottom -1) over two confined layers, a sea GHB at sea level on the
right edge of every layer in both models, and freshwater recharge. Period 1
is steady; period 2 is 2 years of pumping from layer 2, during which inland
top-layer cells drain below their bottom.

  * dry-fresh: the well is 1250 m from the sea and freshwater EVT, with an
    extinction depth below the layer bottom, acts over the inland cells. The
    cells that dry hold only freshwater.
  * dry-saline: the well is in column 15, without EVT, below a saltwater GHB
    in the top layer (a saline creek), so the cells that dry hold saltwater.
  * dry-rewet: dry-fresh followed by a year without the well or EVT and with
    a recharge pulse, so the dry cells rewet.

A cell drained to its bottom must not be held there with both zones treated
as empty while freshwater still leaves it through its bottom face; that
creates water. Each case checks that:

  * top-layer cells do go dry (and, in dry-rewet, rewet);
  * both budgets conserve mass in every time step.
"""

import pathlib as pl

import flopy
import numpy as np
import pandas as pd
import pytest
from framework import TestFramework

cases = ["swi-zzt-dry-fresh", "swi-zzt-dry-saline", "swi-zzt-dry-rewet"]
closure = 1.0e-7

nlay, nrow, ncol = 3, 1, 30
delr, delc, top = 50.0, 1.0, 2.0
botm = [-1.0, -20.0, -40.0]
kh, kv = 10.0, 1.0
nstp = 24  # time steps in the pumping period
recharge, rch_pulse = 2.0e-4, 5.0e-3
qwell = -3.0


def build_gwf_model(idx, sim, name, is_saltwater):
    case = cases[idx]
    gwf = flopy.mf6.ModflowGwf(
        sim, modelname=name, save_flows=True, newtonoptions="NEWTON"
    )
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=nlay, nrow=nrow, ncol=ncol, delr=delr, delc=delc, top=top, botm=botm
    )
    flopy.mf6.ModflowGwfic(gwf, strt=0.0 if is_saltwater else 1.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0], k=kh, k33=kv)
    flopy.mf6.ModflowGwfsto(
        gwf,
        sy=0.2,
        ss=1.0e-5,
        iconvert=[1, 0, 0],
        steady_state={0: True},
        transient={1: True},
    )
    flopy.mf6.ModflowGwfswi(gwf, zeta_filerecord=f"{name}.zta")
    spd = [[(k, 0, ncol - 1), 0.0, 100.0] for k in range(nlay)]
    if is_saltwater and case == "swi-zzt-dry-saline":
        spd.append([(0, 0, 14), -0.5, 1.0])  # the saline creek
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=spd)
    if not is_saltwater:
        rch = {0: [[(0, 0, j), recharge] for j in range(ncol - 1)]}
        wcell = (1, 0, 14) if case == "swi-zzt-dry-saline" else (1, 0, 5)
        wel = {0: [], 1: [[wcell, qwell]]}
        evt = {0: [], 1: [[(0, 0, j), top, 5.0e-3, 5.0] for j in range(12)]}
        if case == "swi-zzt-dry-rewet":
            rch[2] = [[(0, 0, j), rch_pulse] for j in range(ncol - 1)]
            wel[2] = []
            evt[2] = []
        flopy.mf6.ModflowGwfrch(gwf, stress_period_data=rch)
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel)
        if case != "swi-zzt-dry-saline":
            flopy.mf6.ModflowGwfevt(gwf, stress_period_data=evt)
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
        sim_name="drycell", sim_ws=test.workspace, exe_name="mf6"
    )
    perioddata = [(1.0, 1, 1.0), (2 * 365.0, nstp, 1.1)]
    if cases[idx] == "swi-zzt-dry-rewet":
        perioddata.append((365.0, 12, 1.0))
    flopy.mf6.ModflowTdis(sim, nper=len(perioddata), perioddata=perioddata)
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
    case = cases[idx]

    for nam in ("freshwater", "saltwater"):
        df = pd.read_csv(ws / f"{nam}.bud.csv")
        imbalance = (df["TOTAL_IN"] - df["TOTAL_OUT"]).abs()
        peak = max(df["TOTAL_IN"].max(), df["TOTAL_OUT"].max())
        worst = int(imbalance.idxmax())
        assert imbalance.max() < 1.0e-4 * peak, (
            f"{nam} budget does not conserve mass: imbalance "
            f"{imbalance.max():.3e} at time {df['time'][worst]}"
        )

    hds = flopy.utils.HeadFile(ws / "freshwater.hds")
    kstpkper = hds.get_kstpkper()
    end_pumping = [k for k in kstpkper if k[1] == 1][-1]
    hf = hds.get_data(kstpkper=end_pumping)[0, 0]
    dry = np.nonzero(hf < botm[0])[0] + 1
    print(f"top-layer columns dry at the end of pumping: {dry}")
    assert dry.size > 0, "no top-layer cell went dry"

    if case == "swi-zzt-dry-rewet":
        hf = hds.get_data(kstpkper=kstpkper[-1])[0, 0]
        assert (hf > botm[0]).all(), "top-layer cells did not rewet"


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
