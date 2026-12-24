import numpy as np
import pytest

from yield_curve_analysis import (DATE, GRID, PAR_YIELDS, bond_price, bootstrap, cash_flows, convexity, dv01, fit_curve,
                                  forward_rate, interpolate_par_curve, load_par_yields, loadings, modified_duration,
                                  spot_rates, yield_to_maturity)


@pytest.fixture(scope="module")
def curve():
    par_grid = interpolate_par_curve(load_par_yields(PAR_YIELDS, DATE))
    return par_grid, bootstrap(par_grid)


def test_bond_at_par_when_coupon_equals_yield():
    assert abs(bond_price(100, 0.05, 0.05, 5) - 100) < 1e-9


def test_yield_to_maturity_recovers_input_yield():
    price = bond_price(100, 0.05, 0.06, 5)
    assert abs(yield_to_maturity(price, 100, 0.05, 5) - 0.06) < 1e-8


def test_dv01_matches_modified_duration():
    price = bond_price(100, 0.05, 0.06, 5)
    approx = modified_duration(100, 0.05, 0.06, 5) * price * 0.0001
    assert abs(dv01(100, 0.05, 0.06, 5) - approx) < 1e-4


def test_duration_and_convexity_explain_a_large_move():
    p0, p1 = bond_price(100, 0.05, 0.05, 10), bond_price(100, 0.05, 0.06, 10)
    estimate = -modified_duration(100, 0.05, 0.05, 10) * 0.01 + 0.5 * convexity(100, 0.05, 0.05, 10) * 0.01 ** 2
    assert abs((p1 / p0 - 1) - estimate) < 5e-4


def test_bootstrapped_curve_reprices_every_par_bond(curve):
    par_grid, discount = curve
    for i, coupon in enumerate(par_grid):
        flows = cash_flows(100, coupon, GRID[i])
        assert abs(np.sum(flows * discount[:len(flows)]) - 100) < 1e-9


def test_published_par_yields_are_kept_by_the_interpolation():
    par = load_par_yields(PAR_YIELDS, DATE)
    par_grid = interpolate_par_curve(par)
    for years, value in par.items():
        assert abs(par_grid[int(2 * years) - 1] - value) < 1e-12


def test_flat_curve_has_flat_spot_and_forward_rates():
    discount = bootstrap(np.full(60, 0.04))
    flat = 2 * np.log(1 + 0.04 / 2)
    assert np.allclose(spot_rates(discount), flat)
    assert abs(forward_rate(discount, 5, 10) - flat) < 1e-12


def test_fit_recovers_a_known_nelson_siegel_curve():
    rates = loadings(GRID, (3.0,)) @ np.array([0.05, -0.02, 0.01])
    fit = fit_curve(GRID, rates)
    assert fit["taus"][0] == 3.0
    assert np.allclose(fit["betas"], [0.05, -0.02, 0.01])
