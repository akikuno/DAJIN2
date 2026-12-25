from __future__ import annotations

import pytest

from DAJIN2.core.clustering.homopolymer_error_handler import (
    MAX_LOSS_RATE,
    calc_loss_rates,
    estimate_loss_rate,
    is_explained_by_errors,
)


def test_calc_loss_rates():
    count_control = {"=": [100, 98, 97, 90, 0], "+": [0] * 5, "-": [0, 2, 3, 10, 0], "*": [0] * 5}
    assert calc_loss_rates(count_control, "ACCGT") == {("A", 1): [0.0], ("C", 2): [0.05], ("G", 1): [0.1]}


def test_estimate_loss_rate():
    loss_rates = {("G", 2): [0.01] * 8 + [0.04] * 2, ("C", 2): [0.03] * 10, ("T", 3): [0.02] * 3, ("T", 4): [0.5] * 10}
    assert estimate_loss_rate(loss_rates, "G", 2) == pytest.approx(0.04)
    # The other bases are used when the control does not have enough homopolymers of the base
    assert estimate_loss_rate(loss_rates, "A", 2) == pytest.approx(0.03, abs=0.002)
    assert estimate_loss_rate(loss_rates, "T", 3) == MAX_LOSS_RATE


def test_loss_rates_are_not_overestimated_when_the_control_has_few_homopolymers():
    loss_rates = {("A", 1): [0.001] * 50, ("C", 4): [0.02] * 9, ("G", 5): [0.06]}
    # Shorter homopolymers are used until there are enough of them
    assert estimate_loss_rate(loss_rates, "T", 5) == pytest.approx(0.02, abs=0.005)
    assert estimate_loss_rate({("A", 1): [0.001] * 50}, "T", 18) == pytest.approx(0.001)
    assert estimate_loss_rate({("A", 1): [0.5] * 9}, "A", 1) == estimate_loss_rate({}, "A", 1) == 0


@pytest.mark.parametrize("num_errors, expected", [(0, True), (10, True), (15, True), (20, False)])
def test_is_explained_by_errors(num_errors, expected):
    assert is_explained_by_errors(num_errors, 1000, 0.01) is expected
