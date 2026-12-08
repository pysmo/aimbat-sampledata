"""Unit tests for the pure (non-network) station-selection helpers."""

from pysmo import MiniSensor, MiniStation
from pysmo.lib.identities import SensorIdentity, StationIdentity

from fetch_events import _select_subset, _site


def _station(name: str, lat: float) -> MiniSensor:
    identity = StationIdentity(network_code="XX", station_code=name)
    station = MiniStation(identity=identity, latitude=lat, longitude=0.0)
    return MiniSensor(
        identity=SensorIdentity(station=identity),
        station=station,
        latitude=lat,
        longitude=0.0,
    )


def test_select_subset_returns_all_when_pool_not_larger_than_count() -> None:
    stations = [_station(f"S{i}", float(i)) for i in range(5)]
    result = _select_subset(stations, 10)
    assert sorted(map(_site, result)) == sorted(map(_site, stations))


def test_select_subset_spreads_across_full_latitude_range() -> None:
    """The original bug this guards against: a floor-divided stride
    degrades to no spread at all once the pool isn't much bigger than the
    target count.
    """
    stations = [_station(f"S{i}", float(i - 50)) for i in range(100)]
    subset = _select_subset(stations, 10)

    assert len(subset) == 10
    lats = [s.latitude for s in subset]
    assert lats == sorted(lats)
    assert lats[0] == -50.0
    assert lats[-1] == 49.0
    assert max(b - a for a, b in zip(lats, lats[1:])) > 1


def test_select_subset_is_deterministic() -> None:
    stations = [_station(f"S{i}", float(i)) for i in range(37)]
    first = [_site(s) for s in _select_subset(stations, 15)]
    second = [_site(s) for s in _select_subset(stations, 15)]
    assert first == second
