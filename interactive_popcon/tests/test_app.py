"""Quick checks that the website still serves pages and correct numbers.

Run from interactive_popcon/ with:  python -m pytest -q tests
"""
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from app import app  # noqa: E402

client = app.test_client()


def test_pages_load():
    for url in ("/", "/fire-comparison", "/static/js/app.js", "/vendor/plotly.min.js", "/api/defaults", "/api/fire-comparison"):
        assert client.get(url).status_code == 200, url


def test_iter_reference_point():
    # ITER-like reference at 1e20 m^-3 and 10 keV.
    fields = client.post("/api/point", json={}).json["fields"]
    assert fields["fusion_W"] / 1e6 == pytest.approx(666.553479582679, rel=1e-12)
    assert fields["auxiliary_W"] / 1e6 == pytest.approx(60.105826338787064, rel=1e-12)
    assert fields["Q"] == pytest.approx(11.08966502, rel=1e-8)


def test_every_machine_and_mode_runs():
    small_grid = {"density_points": 11, "temperature_points": 9}
    for payload in ({}, {"machine_id": "fire", "mode": "basic"}, {"machine_id": "fire", "mode": "advanced"},
                    {"machine_id": "custom", "mode": "basic"}, {"machine_id": "custom", "mode": "advanced"}):
        assert client.post("/api/calculate", json={**payload, "grid": small_grid}).status_code == 200
        assert client.post("/api/point", json=payload).status_code == 200
    assert client.post("/api/cfs-reference", json={"machine_id": "custom"}).status_code == 200


def test_bad_input_gives_message():
    response = client.post("/api/calculate", json={"machine": {"H98": -1}})
    assert response.status_code == 400
    assert response.json["error"]
