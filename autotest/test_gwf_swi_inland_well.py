"""
Two-fluid SWI test: a pumping well far inland of the saltwater wedge must not
draw saltwater into its cell until saltwater reaches it through the aquifer.

A 3-layer, 40-column cross section has the sea on its left edge (GHB at sea
level in every layer of both models) and recharge on the freshwater model. The
first stress period is a steady pre-development period, which places the wedge
toe in the fourth column of layer 3. The second period pumps a well in layer 3,
26 columns inland of the toe, for 50 years. The drawdown lowers the freshwater
head in the well cell to about 0.4 m, so a single-fluid interface (about 40
times the freshwater head below sea level) would rise well into the cell.

In the two-fluid model saltwater can reach the well cell only by flowing
through the aquifer, and the wedge, though it advances, stays far short of
the well. Two things used to put saltwater in the well cell while every cell
around it held none:

  * a conductance floor that carries flow lets the saltwater-head gradient
    that pumping induces in the cells without saltwater carry saltwater
    through them and deposit it in the well cell;
  * nothing determines the saltwater head of a cell without saltwater, so
    as pumping lowers the freshwater head the interface computed from the
    two heads rises to the cell bottom, where it is held only to within the
    solver tolerance. With a closure of 1e-3 that left about 1 cm of
    saltwater in the well cell that had not flowed in.

The cases are the problem above with a tight closure, the same with a closure
of 1e-3, and a well in layer 1 instead, where cells without saltwater in
layers 1 and 2 lie over cells of layer 3 that hold saltwater. Each checks
that:

  * the well cell holds no saltwater during 50 years of pumping, and the
    saltwater budget shows none flowing into it;
  * no saltwater flows horizontally between two cells that both hold none;
  * every cell that holds saltwater has a neighbour that holds saltwater or is
    connected to the sea (no isolated saltwater);
  * the wedge advances during pumping, stays short of the well, and matches
    the reference cross-section area;
  * zeta is the same in both models, and both model budgets conserve mass.

A fourth case runs without Newton. The fix applies only with Newton (without
it the conductance floor still carries flow), so this case checks only that
the non-Newton path still converges at a tight closure and conserves mass.

Seven more cases put the first problem under conditions in which the head of
a cell without saltwater is not free to follow the freshwater head, or in
which one iteration has to take it a long way:

  * a saltwater GHB in a cell of layer 1 far inland, with a head 5 m below
    sea level. The GHB determines the saltwater head of its cell, which
    holds no saltwater, so it carries no flow. (At sea level it would be a
    source: once pumping has lowered the freshwater head, saltwater from it
    sinks to layer 3 and flows to the well.);
  * the 50 years of pumping in a single time step;
  * a saltwater well that injects a little saltwater into the well cell.
    Here the well cell does gain saltwater, and the check is that it holds
    what the well injected, less what fills the storage band below the cell
    bottom, and that no other cell holds isolated saltwater. The interface
    of the well cell starts far below the band, where the storage does not
    change with the saltwater head, so the first time step takes more than
    the default 100 outer iterations to bring it into the band;
  * a saltwater DRN in every cell of layer 3 from the eleventh column inland,
    1.2 m below sea level. A drain determines the saltwater head of its cell
    only while that head is above the drain, so the heads of the cells
    without saltwater come to rest at the drain elevation. The drains there
    carry no flow, and the wedge stops at the first drain, which removes the
    saltwater that reaches it;
  * saltwater evapotranspiration from the well cell, with its surface 1 m
    below sea level and an extinction depth of 3 m. The cell holds no
    saltwater, so the saltwater head falls below the extinction elevation
    and the evapotranspiration carries no flow;
  * a fourth layer, 2 m thick, between the confining layer and the layer of
    the wedge, with the well in it, at a closure of 1e-5;
  * five rows instead of one, with the well in the middle row.

Three more cases have more than one stress period after the steady
pre-development period:

  * 20 years of pumping, a steady period of one day without pumping, and 20
    more years of pumping. A steady-state period has no storage, so the
    storage band does not hold the saltwater heads of the cells without
    saltwater there. The conductance floor therefore stays a conductance in
    a steady-state period, and those heads stay within about a metre of sea
    level. With the floor deferred there as well, the steady period left
    them 328 m below sea level, and the time step in which the wedge reached
    the first of those cells did not converge;
  * pumping in 10-year periods, on, off, on, off and on. Each time the
    pumping stops the wedge retreats, and cells that held saltwater hold
    none again. With the whole conductance floor deferred, the first time
    step of the second pumping period did not converge: a toe cell that held
    half a millimetre of saltwater tied the heads of the cells without
    saltwater next to it too weakly;
  * a pumping rate that rises in four steps of 5 years, falls in two and
    stops. This case needs the rule that a cell gives up the saltwater of
    the storage band when its interface leaves the band downward
    (salt_sto_fraction_old in gwf-swi.f90): without it the first time step
    of the period in which the rate first falls does not converge.

The last case is the on-and-off case on a DISV grid of the same cells, which
must give the same wedge.
"""

import itertools
import pathlib as pl

import flopy
import numpy as np
import pandas as pd
import pytest
from flopy.utils.gridutil import get_disv_kwargs
from framework import TestFramework

cases = [
    "swi-inland-well",
    "swi-inland-well-loose",
    "swi-inland-well-l1",
    "swi-inland-well-picard",
    "swi-inland-well-ghb",
    "swi-inland-well-1step",
    "swi-inland-well-inject",
    "swi-inland-well-drn",
    "swi-inland-well-evt",
    "swi-inland-well-4lay",
    "swi-inland-well-rows",
    "swi-inland-well-ss",
    "swi-inland-well-cycle",
    "swi-inland-well-ramp",
    "swi-inland-well-disv",
]
# solver closure (OUTER_DVCLOSE and INNER_RCLOSE), well layer, well rate and
# Newton
closure = [1.0e-7, 1.0e-3] + [1.0e-7] * 7 + [1.0e-5] + [1.0e-7] * 5
kwell = [2, 2, 0] + [2] * 12
qwell = [-1.3, -1.3, -0.8, -0.3] + [-1.3] * 6 + [-4.0] + [-1.3] * 4
newton = [True, True, True, False] + [True] * 11
# time steps in the pumping period, a saltwater GHB in an inland cell of
# layer 1, the rate of a saltwater well in the well cell (m3/d), saltwater
# drains in layer 3, and saltwater evapotranspiration from the well cell
nstp = [50, 50, 50, 50, 50, 1] + [50] * 9
# the stress periods after the steady pre-development period, each as (length
# in days, time steps, steady, well rate). None for the one pumping period of
# tpump days in nstp time steps at the rate qwell
year = 365.25
on_and_off = [(10 * year, 10, False, q) for q in (-1.3, 0.0, -1.3, 0.0, -1.3)]
periods = [None] * 11 + [
    [
        (20 * year, 20, False, -1.3),
        (1.0, 1, True, 0.0),
        (20 * year, 20, False, -1.3),
    ],
    on_and_off,
    [(5 * year, 5, False, q) for q in (-0.3, -0.6, -0.9, -1.2, -1.4, -1.2, -0.6, 0.0)],
    on_and_off,
]
salt_ghb = [idx == 4 for idx in range(len(cases))]
qsalt = [1.0e-4 if idx == 6 else 0.0 for idx in range(len(cases))]
salt_drn = [idx == 7 for idx in range(len(cases))]
salt_evt = [idx == 8 for idx in range(len(cases))]
# thickness of a fourth layer between the confining layer and the layer of
# the wedge (0 for none), and the number of rows
thin = [2.0 if idx == 9 else 0.0 for idx in range(len(cases))]
nrows = [5 if idx == 10 else 1 for idx in range(len(cases))]
# a DISV grid of the same cells instead of the DIS grid
disv = [idx == 14 for idx in range(len(cases))]
# outer iterations: Picard needs many more here than Newton, and so does the
# first time step of the saltwater well (see above)
outer_maximum = [None, None, None, 3000, None, None, 500, None, None, None, None]
# and so does the steady period that follows a pumping period: 93, where the
# build before this fix takes 42
outer_maximum += [200, None, None, None]
# wedge cross-section area (m2) at the first and the last time step, from the
# build before this fix: a conductance floor that carries flow, and no storage
# band below the cell bottom. That build needs OUTER_MAXIMUM 2000 to converge
# in the four-layer and the on-and-off cases (474 and 208 outer iterations in
# one time step). None where it does not converge at all (five rows), and
# for the saltwater well, which has a check of its own
area_ref = [
    (10025.773, 17808.823),
    (10024.947, 17810.076),
    (10025.773, 12348.312),
    (8896.804, 9499.574),
    (10025.773, 17806.585),
    (10025.773, 15706.216),
    None,
    (10025.773, 17418.230),
    (10025.773, 17806.369),
    (10063.361, 17751.302),
    None,
    (10025.773, 15071.253),
    (10025.773, 13450.103),
    (10025.773, 12420.298),
    (10025.773, 13450.103),
]

ncol = 40
delr = 100.0
delc = 1.0
top = 10.0
recharge = 0.0006
sy = 0.2
tpump = 18262.5
jwell = 30
jghb = 37
hghb = -5.0
jdrn = 10  # first column with a saltwater drain in layer 3
hdrn = -1.2
evt_surface, evt_rate, evt_depth = -1.0, 1.0e-3, 3.0
thktol = 1.0e-4  # saltwater thickness (m) below which a cell is taken to hold none
# The storage band below the bottom of a cell without saltwater, as a
# fraction of the storage of the cell: the parameters EMPTY_STORAGE_FACTOR
# (3.0d-3) times VRESTRICT_SMOOTH_FRACTION (1.0d-1) of
# src/Model/GroundWaterFlow/gwf-swi.f90. Change it with them.
band_fraction = 3.0e-3 * 1.0e-1


def grid(idx):
    """Layer bottoms, conductivities and cell types of case idx."""
    if thin[idx] == 0.0:
        return [-30.0, -34.0, -60.0], [10.0, 0.01, 20.0], [1.0, 0.001, 2.0], [1, 0, 0]
    return (
        [-30.0, -34.0, -34.0 - thin[idx], -60.0],
        [10.0, 0.01, 20.0, 20.0],
        [1.0, 0.001, 2.0, 2.0],
        [1, 0, 0, 0],
    )


def stress_periods(idx):
    """Stress periods of case idx as (length, time steps, steady, well rate)."""
    after = periods[idx]
    if after is None:
        after = [(tpump, nstp[idx], False, qwell[idx])]
    return [(1.0, 1, True, 0.0), *after]


def cellid(idx, k, i, j):
    """Cell id of layer k, row i and column j on the grid of case idx."""
    if disv[idx]:
        return (k, i * ncol + j)
    return (k, i, j)


def build_gwf_model(idx, sim, name, is_saltwater):
    botm, kh, kv, icelltype = grid(idx)
    nlay, nrow = len(botm), nrows[idx]
    iwell = nrow // 2
    steady = [per[2] for per in stress_periods(idx)]
    gwf = flopy.mf6.ModflowGwf(
        sim,
        modelname=name,
        save_flows=True,
        newtonoptions="NEWTON" if newton[idx] else None,
    )
    if disv[idx]:
        flopy.mf6.ModflowGwfdisv(
            gwf,
            **get_disv_kwargs(
                nlay,
                nrow,
                ncol,
                np.full(ncol, delr),
                np.full(nrow, delc),
                np.full((nrow, ncol), top),
                np.array([np.full((nrow, ncol), b) for b in botm]),
            ),
        )
    else:
        flopy.mf6.ModflowGwfdis(
            gwf,
            nlay=nlay,
            nrow=nrow,
            ncol=ncol,
            delr=delr,
            delc=delc,
            top=top,
            botm=botm,
        )
    flopy.mf6.ModflowGwfic(gwf, strt=0.0 if is_saltwater else 1.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=icelltype, k=kh, k33=kv)
    flopy.mf6.ModflowGwfsto(
        gwf,
        iconvert=icelltype,
        ss=1.0e-5,
        sy=sy,
        steady_state={kper: True for kper, ss in enumerate(steady) if ss},
        transient={kper: True for kper, ss in enumerate(steady) if not ss},
    )
    flopy.mf6.ModflowGwfswi(gwf, zeta_filerecord=f"{name}.zta")
    # the sea on the left edge of every layer: the seawater head and the
    # equivalent freshwater head are both sea level (0 m)
    flopy.mf6.ModflowGwfghb(
        gwf,
        stress_period_data=[
            [cellid(idx, k, i, 0), 0.0, 100.0] for k in range(nlay) for i in range(nrow)
        ],
    )
    if not is_saltwater:
        flopy.mf6.ModflowGwfrcha(gwf, recharge=recharge)
        flopy.mf6.ModflowGwfwel(
            gwf,
            stress_period_data={
                kper: [[cellid(idx, kwell[idx], iwell, jwell), per[3]]]
                for kper, per in enumerate(stress_periods(idx))
                if kper > 0
            },
        )
    if is_saltwater and salt_ghb[idx]:
        # the GHB head is below the saltwater head of every cell around it,
        # so the GHB can only take saltwater out, and its cell holds none
        flopy.mf6.ModflowGwfghb(
            gwf,
            pname="inland",
            filename=f"{name}.inland.ghb",
            stress_period_data={1: [[(0, 0, jghb), hghb, 1.0]]},
        )
    if is_saltwater and salt_drn[idx]:
        flopy.mf6.ModflowGwfdrn(
            gwf,
            pname="inland",
            filename=f"{name}.inland.drn",
            stress_period_data={1: [[(2, 0, j), hdrn, 1.0] for j in range(jdrn, ncol)]},
        )
    if is_saltwater and qsalt[idx] != 0.0:
        flopy.mf6.ModflowGwfwel(
            gwf, stress_period_data={1: [[(kwell[idx], iwell, jwell), qsalt[idx]]]}
        )
    if is_saltwater and salt_evt[idx]:
        flopy.mf6.ModflowGwfevt(
            gwf,
            stress_period_data={
                1: [[(kwell[idx], iwell, jwell), evt_surface, evt_rate, evt_depth]]
            },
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
        sim_name="inland", sim_ws=test.workspace, exe_name="mf6"
    )
    perioddata = [(per[0], per[1], 1.0) for per in stress_periods(idx)]
    flopy.mf6.ModflowTdis(sim, nper=len(perioddata), perioddata=perioddata)
    ims = flopy.mf6.ModflowIms(
        sim,
        print_option="summary",
        complexity="complex",
        no_ptcrecord=["ALL"],
        outer_dvclose=closure[idx],
        outer_maximum=outer_maximum[idx],
        rcloserecord=[closure[idx], "strict"],
    )
    build_gwf_model(idx, sim, "freshwater", False)
    build_gwf_model(idx, sim, "saltwater", True)
    flopy.mf6.ModflowSwiswi(
        sim,
        exgtype="SWI6-SWI6",
        exgmnamea="freshwater",
        exgmnameb="saltwater",
    )
    sim.register_ims_package(ims, ["freshwater", "saltwater"])
    return sim, None


def salt_thickness(idx, zeta):
    """Saltwater-zone thickness of each cell, (nlay, nrow, ncol)."""
    botm = grid(idx)[0]
    bot = np.array(botm)[:, None, None]
    thk = (np.array([top] + botm[:-1]) - np.array(botm))[:, None, None]
    return np.clip(zeta - bot, 0.0, thk)


def name_is(idx, name):
    return cases[idx] == name


def steady_times(idx):
    """Simulation times at the end of the steady-state stress periods."""
    ends = np.cumsum([per[0] for per in stress_periods(idx)])
    return {
        float(t) for t, per in zip(ends, stress_periods(idx), strict=True) if per[2]
    }


def check_budgets(ws, loose):
    """Both model budgets conserve mass to about the solver closure."""
    for nam in ("freshwater", "saltwater"):
        df = pd.read_csv(ws / f"{nam}.bud.csv")
        imbalance = (df["TOTAL_IN"] - df["TOTAL_OUT"]).abs().max()
        peak = max(df["TOTAL_IN"].max(), df["TOTAL_OUT"].max())
        tol = 1.0e-6 * loose + 1.0e-4 * peak
        assert imbalance < tol, (
            f"{nam} budget does not conserve mass (imbalance={imbalance:.3e})"
        )


def check_area(idx, thk0, thk):
    """The wedge's cross-section area is that of the build before the fix."""
    if area_ref[idx] is None:
        return
    area0 = thk0.sum() * delr
    area = thk.sum() * delr
    print(
        f"wedge area {area0:.3f} m2 at the first time step, {area:.3f} m2 at the last"
    )
    # the pre-development period is steady, and a steady-state period is
    # solved as before the fix, so the first area is the same
    assert np.isclose(area0, area_ref[idx][0], rtol=1.0e-5), (
        f"wedge area {area0:.3f} m2"
    )
    if not newton[idx]:
        # the fix applies only with Newton, so nothing changes without it
        assert np.isclose(area, area_ref[idx][1], rtol=1.0e-6), (
            f"wedge area {area:.3f} m2"
        )
        return
    # the last area is smaller by the saltwater that fills the storage band
    # of the cells the wedge enters, 0.03% of their storage, and by what the
    # floor carried inland; it must stay within 0.05%
    assert np.isclose(area, area_ref[idx][1], rtol=5.0e-4), f"wedge area {area:.3f} m2"
    if salt_drn[idx]:
        # the inland drains of the build before the fix carry flow, so there
        # the wedge is smaller in that build
        return
    assert area < area_ref[idx][1] * (1.0 + 1.0e-6), f"wedge area {area:.3f} m2"


def check_output(idx, test):
    ws = pl.Path(test.workspace)
    botm = grid(idx)[0]
    nrow = nrows[idx]
    iwell = nrow // 2
    zf = flopy.utils.HeadFile(ws / "freshwater.zta", text="zeta")
    zs = flopy.utils.HeadFile(ws / "saltwater.zta", text="zeta")
    times = zf.get_times()
    thk0 = salt_thickness(idx, zf.get_data(totim=times[0]))
    thk = salt_thickness(idx, zf.get_data(totim=times[-1]))
    print("wedge layer saltwater thickness, pre-development:", np.round(thk0[-1], 4))
    print("wedge layer saltwater thickness, after pumping:  ", np.round(thk[-1], 4))
    # flows and volumes are resolved to about the solver closure
    loose = closure[idx] / 1.0e-7

    # zeta is the same in both models
    for t in times:
        assert np.allclose(zf.get_data(totim=t), zs.get_data(totim=t)), (
            f"freshwater and saltwater zeta differ at time {t}"
        )
    check_budgets(ws, loose)
    if not newton[idx]:
        check_area(idx, thk0, thk)
        return

    # the well cell holds no saltwater at any time. This is the firm check.
    # The storage band below the cell bottom keeps the interface of a cell
    # without saltwater a tenth of the cell thickness below the bottom, or
    # lower, so the saved zeta is the cell bottom. It stays there as long as the
    # residual that the solver leaves in the cell's equation, over a time
    # step, moves less saltwater than the band holds (0.16 m3 in the well
    # cell of layer 3). That is so at both closures used here; it is not
    # guaranteed at any closure and time step.
    grb = flopy.mf6.utils.MfGrdFile(
        ws / f"saltwater.{'disv' if disv[idx] else 'dis'}.grb"
    )
    ia, ja = grb.ia, grb.ja
    cbc = flopy.utils.CellBudgetFile(ws / "saltwater.bud", precision="double")
    nwell = kwell[idx] * nrow * ncol + iwell * ncol + jwell
    cbc_times = cbc.get_times()
    if qsalt[idx] == 0.0:
        for t in times:
            thkw = salt_thickness(idx, zf.get_data(totim=t))[kwell[idx], iwell, jwell]
            assert thkw < 1.0e-9, (
                f"well cell holds {thkw:.2e} m of saltwater at time {t}"
            )

        # and the saltwater budget shows none flowing into it, or out of
        # it. FLOW-JA-FACE leaves out the flow of the deferred conductance
        # floor, which is zero at convergence and otherwise within the
        # solver tolerance, so this checks the reported flows and not the
        # equation of the well cell. A floor that carries flow delivers
        # about 0.2 m3 over the run.
        inflow = 0.0
        for t0, t in itertools.pairwise(cbc_times):
            flowja = cbc.get_data(totim=t, text="FLOW-JA-FACE")[0].ravel()
            inflow += flowja[ia[nwell] + 1 : ia[nwell + 1]].sum() * (t - t0)
        assert abs(inflow) < 1.0e-6 * loose, (
            f"{inflow:.2e} m3 of saltwater flowed into the well cell"
        )
    else:
        # the well cell holds the saltwater that the saltwater well injected,
        # less the volume of the storage band below the cell bottom
        # (band_fraction of the storage of the cell), which fills first
        cell = sy * delr * delc
        thkc = ([top] + botm)[kwell[idx]] - botm[kwell[idx]]
        expected = (qsalt[idx] * tpump - band_fraction * thkc * cell) / cell
        thkw = thk[kwell[idx], iwell, jwell]
        print(f"well cell holds {thkw:.5f} m of saltwater, expected {expected:.5f}")
        assert np.isclose(thkw, expected, rtol=1.0e-2), (
            f"well cell holds {thkw:.5f} m of saltwater, not {expected:.5f}"
        )
    if salt_ghb[idx]:
        # the saltwater GHB holds its cell at the GHB head and carries no flow
        ghb = cbc.get_data(text="GHB", paknam2="INLAND")
        rate = max(abs(r["q"]).max() for r in ghb if len(r) > 0)
        assert rate < 1.0e-7, f"the inland saltwater GHB carries {rate:.2e} m3/d"
        hs = flopy.utils.HeadFile(ws / "saltwater.hds").get_data(totim=times[-1])
        assert abs(hs[0, 0, jghb] - hghb) < 1.0e-6, (
            f"saltwater head in the GHB cell is {hs[0, 0, jghb]:.6f}"
        )

    if salt_drn[idx]:
        # a drain carries no flow where its cell and the cell seaward of it
        # hold no saltwater, and the saltwater head there is at or below the
        # drain; the first drain removes the saltwater that reaches it
        hds = flopy.utils.HeadFile(ws / "saltwater.hds")
        for t in cbc_times[1:]:  # the drains begin with the pumping period
            salty = salt_thickness(idx, zf.get_data(totim=t))[2, 0] > thktol
            q = cbc.get_data(totim=t, text="DRN")[0]["q"]
            hs = hds.get_data(totim=t)[2, 0]
            for i, j in enumerate(range(jdrn, ncol)):
                if salty[j] or salty[j - 1]:
                    continue
                assert abs(q[i]) < 1.0e-7, (
                    f"the drain in column {j + 1} carries {q[i]:.2e} m3/d at time {t}"
                )
                assert hs[j] < hdrn + 1.0e-6, (
                    f"saltwater head in the drain cell of column {j + 1} "
                    f"is {hs[j]:.6f} at time {t}"
                )
        assert q[0] < -1.0e-2, f"the first drain carries {q[0]:.2e} m3/d"
        assert (thk[2, 0, jdrn:] <= thktol).all(), "saltwater inland of the first drain"

    if salt_evt[idx]:
        # the evapotranspiration cell holds no saltwater, so its saltwater
        # head is below the extinction elevation and it carries no flow. A
        # floor that carries flow feeds it about 1 m3 over the run.
        hds = flopy.utils.HeadFile(ws / "saltwater.hds")
        for t in cbc_times[1:]:  # it begins with the pumping period
            q = cbc.get_data(totim=t, text="EVT")[0]["q"]
            assert abs(q).max() < 1.0e-7, (
                f"saltwater evapotranspiration of {q[0]:.2e} m3/d at time {t}"
            )
            hs = hds.get_data(totim=t)[kwell[idx], iwell, jwell]
            assert hs < evt_surface - evt_depth + 1.0e-6, (
                f"saltwater head in the evapotranspiration cell is {hs:.6f}"
            )

    if name_is(idx, "swi-inland-well-ss"):
        # the saltwater heads stay near sea level through the steady period
        # and after it (the lowest is that of the well cell, about -1.1 m)
        hds = flopy.utils.HeadFile(ws / "saltwater.hds")
        hsmin = min(hds.get_data(totim=t).min() for t in times)
        print(f"lowest saltwater head {hsmin:.3f} m")
        assert hsmin > -3.0, f"saltwater head of {hsmin:.1f} m"

    # no saltwater flows horizontally between two cells that both hold none
    # (a flow-carrying conductance floor would carry it through such cells).
    # Vertical connections are excluded: downward saltwater flow is not
    # restricted by the saltwater in the upper cell, so the advancing wedge
    # passes saltwater down through the cells just ahead of its front.
    # Steady-state periods are excluded: the floor is a conductance there.
    for t in cbc_times:
        if t in steady_times(idx):
            continue
        flowja = cbc.get_data(totim=t, text="FLOW-JA-FACE")[0].ravel()
        empty = (salt_thickness(idx, zf.get_data(totim=t)) <= thktol).ravel()
        for n in np.nonzero(empty)[0]:
            for ipos in range(ia[n] + 1, ia[n + 1]):
                m = ja[ipos]
                if m // (nrow * ncol) != n // (nrow * ncol):
                    continue  # vertical connection
                if empty[m]:
                    assert abs(flowja[ipos]) < 1.0e-7 * loose, (
                        f"saltwater flows between empty cells {n + 1} and "
                        f"{m + 1} ({flowja[ipos]:.2e}) at time {t}"
                    )

    # no isolated saltwater: every salty cell touches a salty cell or the
    # sea, or has a saltwater well in it
    for t in times:
        salty = (salt_thickness(idx, zf.get_data(totim=t)) > thktol).ravel()
        for n in np.nonzero(salty)[0]:
            if n % ncol == 0:
                continue
            if qsalt[idx] != 0.0 and n == nwell:
                continue
            assert salty[ja[ia[n] + 1 : ia[n + 1]]].any(), (
                f"isolated saltwater in cell {n + 1} at time {t}"
            )

    if qsalt[idx] != 0.0:
        return

    # the wedge advances but stays well short of the well
    toe0 = int(np.nonzero(thk0[-1, iwell] > thktol)[0].max())
    toe = int(np.nonzero(thk[-1, iwell] > thktol)[0].max())
    assert toe0 < toe < jwell - 5, f"wedge toe moved from {toe0} to {toe}"
    check_area(idx, thk0, thk)


@pytest.mark.developmode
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
