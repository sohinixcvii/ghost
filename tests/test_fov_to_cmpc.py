#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Tests for ``src/FOV_to_cMpc.py`` — the survey-geometry converter (TODO.md P2.1)."""

from __future__ import annotations

import sys

import astropy.units as u
import numpy as np
import pytest
from astropy.cosmology import Planck18

from src.FOV_to_cMpc import (
    main,
    survey_volume_from_area,
    transverse_comoving_size_from_area,
)


def test_volume_matches_the_closed_form_shell() -> None:
    """In a flat cosmology V = Ω/3 [D_c(z_max)³ − D_c(z_min)³] exactly."""
    area_deg2, z_min, z_max = 10.0, 6.5, 7.5
    volume, area_sr, _ = survey_volume_from_area(area_deg2, z_min, z_max)

    d_min = Planck18.comoving_distance(z_min).to_value(u.Mpc)
    d_max = Planck18.comoving_distance(z_max).to_value(u.Mpc)
    expected = area_sr.value / 3.0 * (d_max ** 3 - d_min ** 3)

    assert volume.unit == u.Mpc ** 3
    assert volume.value == pytest.approx(expected, rel=1e-6)


def test_volume_is_linear_in_area() -> None:
    """Doubling the footprint doubles the volume; the per-sr volume is unchanged."""
    v1, _, per_sr_1 = survey_volume_from_area(5.0, 6.0, 7.0)
    v2, _, per_sr_2 = survey_volume_from_area(10.0, 6.0, 7.0)

    assert v2.value == pytest.approx(2.0 * v1.value, rel=1e-12)
    assert per_sr_2.value == pytest.approx(per_sr_1.value, rel=1e-12)


def test_solid_angle_conversion() -> None:
    """One square degree is (π/180)² sr."""
    _, area_sr, _ = survey_volume_from_area(1.0, 6.0, 7.0)
    assert area_sr.to_value(u.sr) == pytest.approx((np.pi / 180.0) ** 2, rel=1e-12)


def test_too_few_redshift_samples_raises() -> None:
    with pytest.raises(ValueError, match="n_z"):
        survey_volume_from_area(1.0, 6.0, 7.0, n_z=1)


def test_transverse_size_is_the_square_root_of_the_area() -> None:
    """Side² equals the transverse area, and that area is Ω D_M²."""
    area_deg2, z = 10.0, 7.0
    side, area = transverse_comoving_size_from_area(area_deg2, z)

    d_m = Planck18.comoving_transverse_distance(z).to_value(u.Mpc)
    omega = (area_deg2 * u.deg ** 2).to_value(u.sr)

    assert side.unit == u.Mpc and area.unit == u.Mpc ** 2
    assert side.value ** 2 == pytest.approx(area.value, rel=1e-12)
    assert area.value == pytest.approx(omega * d_m ** 2, rel=1e-12)


def test_cli_rejects_an_inverted_redshift_range(monkeypatch) -> None:
    monkeypatch.setattr(
        sys, "argv", ["FOV_to_cMpc", "--area-deg2", "1", "--z-min", "7", "--z-max", "6"]
    )
    with pytest.raises(ValueError, match="z_max"):
        main()


def test_cli_prints_the_geometry(monkeypatch, capsys) -> None:
    monkeypatch.setattr(
        sys, "argv", ["FOV_to_cMpc", "--area-deg2", "10", "--z-min", "6.5", "--z-max", "7.5"]
    )
    main()
    out = capsys.readouterr().out
    assert "Survey volume" in out and "Equivalent square side" in out
