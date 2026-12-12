"""bayesboot(): the draws of the Python version (the cases with Stata's own replicate weights
are in test_results.py)."""
import numpy as np
import pandas as pd

import common
import seldecomp as sd


def test_bca_rescreens_support_on_deletion():
    """Compare the internal jackknife with actual refits on the retained rows."""
    def check(df, spec, cluster=False):
        units = df["cl"] if cluster else df.index
        bs = "reps(20) rseed(123) nodots bca" + (" cluster(cl)" if cluster else "")
        res = sd.seldecomp(df, spec, by="g", insupport=True, bayesboot=bs)
        refits = [sd.seldecomp(df[units != u], spec, by="g", insupport=True).b
                  for u in units.unique()]
        jk = np.vstack(refits)
        d = jk.mean(axis=0) - jk
        expected = (d ** 3).sum(axis=0) / (6 * (d ** 2).sum(axis=0) ** 1.5)
        assert res.e["N_jkfail"] == 0
        np.testing.assert_allclose(res.accel.iloc[0], expected, atol=1e-12)

    # Only row 9 in the reference group supports the four high focal outcomes.
    df = pd.DataFrame({"g": [0] * 8 + [1] * 6, "x": [0] * 4 + [1] * 5 + [0] * 5,
                       "y": [3] * 4 + [100] * 4 + [3] + [1] * 5})
    check(df, "y x")

    # Removing a cluster of two eliminates a category in the second pair.
    # The middle group's rows are still required in the first pair.
    i = np.arange(22)
    df = pd.DataFrame({"g": [0] * 8 + [1] * 8 + [2] * 6,
                       "x": ([0] * 4 + [1] * 4) * 2 + [1, 1, 0, 0, 0, 0],
                       "y": (i + 1) ** 2, "den": (i + 1) % 4 + 1, "cl": np.where(i == 17, 16, i)})
    check(df, "y x, chain ratio(den)", cluster=True)


def test_bca_recut_requires_enough_reference_rows():
    i = np.arange(1, 13)
    df = pd.DataFrame({"g": (i > 8).astype(int), "x": i % 4, "y": i})
    res = sd.seldecomp(df, "y c.x", by="g", contvars="x 4, refgroup recut",
                       bayesboot="reps(10) rseed(123) nodots bca")
    # Each reference deletion leaves only three observations for four bins.
    assert res.e["N_jkfail"] == 4


def test_seed_reproduces():
    df = common.load_data()
    df = df[df["id"] <= 400].copy()
    a = sd.seldecomp(df, "y x1 x2", by="group", weights="wt", bayesboot="reps(30) rseed(7)")
    b = sd.seldecomp(df, "y x1 x2", by="group", weights="wt", bayesboot="reps(30) rseed(7)")
    c = sd.seldecomp(df, "y x1 x2", by="group", weights="wt", bayesboot="reps(30) rseed(8)")
    assert np.array_equal(a.bsdraws.to_numpy(), b.bsdraws.to_numpy())
    assert not np.array_equal(a.bsdraws.to_numpy(), c.bsdraws.to_numpy())
    assert a.e["seed"] == 7 and a.e["N_reps"] == 30


def test_replicate_weights():
    """Each replicate multiplies the weights by Gamma((m - 2)/m, 1) draws, one per observation
    or per cluster, and keeps their total."""
    df = common.load_data()
    df = df[df["id"] <= 600].copy()
    res = sd.seldecomp(df, "y x1 x2", by="group", weights="wt", bayesboot="reps(200) rseed(3) generate(bw)")
    w = df["wt"].to_numpy()
    bw = res.bsweights.to_numpy()
    assert bw.shape == (600, 200) and "bw_200" in df.columns
    assert np.allclose(bw.sum(axis=0), w.sum())
    assert (bw > 0).all()
    g = bw / w[:, None]
    g = g / g.mean(axis=0)
    m = 600
    shape = (m - 2) / m
    # a Gamma(shape, 1) draw divided by its mean has variance 1/shape
    assert abs(g.var() - 1 / shape) < 0.08
    res = sd.seldecomp(df, "y x1 x2", by="group", weights="wt",
                       bayesboot="reps(50) rseed(4) cluster(cluster) generate(bc)")
    f = res.bsweights.to_numpy() / w[:, None]
    for c in np.unique(df["cluster"].to_numpy())[:10]:
        rows = (df["cluster"] == c).to_numpy()
        assert np.allclose(f[rows], f[rows][0])
    assert res.e["N_clust"] == df["cluster"].nunique() and res.e["df_bs"] == res.e["N_clust"] - 1
    # the replicate weights are kept only when generate() asks for them
    res = sd.seldecomp(df, "y x1 x2", by="group", weights="wt", bayesboot="reps(20) rseed(4)")
    assert res.bsweights is None


def test_standard_errors_near_stata():
    """With 1,000 replications of its own, the standard errors are those of Stata's 1,000
    replications up to simulation error (each has a relative error of about 2 percent)."""
    for name in common.case_names("long"):
        case = common.load_case(name)
        df = common.load_data()
        res = sd.seldecomp(df, case["cmd"].replace("rseed(77)", "rseed(1001)").replace("rseed(78)", "rseed(1002)"))
        se = res.matrices["se"].iloc[0].to_numpy(float)
        stata = np.array(case["matrices"]["se"]["data"][0])
        assert list(res.matrices["se"].columns) == case["matrices"]["se"]["cols"]
        ratio = se / stata
        assert ratio.min() > 0.87 and ratio.max() < 1.13, (name, ratio)
        assert np.allclose(res.b.to_numpy(float), np.array(case["matrices"]["b"]["data"][0]), rtol=1e-6)
