"""Example studies. Electrical data of the nine-bus network is the well-known WSCC textbook case; ratings,
weather and failure numbers are made up for illustration.

    cd python && python -m pgweb.examples      # rewrite the file the editor opens first
"""
from . import study_pb2 as pb

TEMPERATURE, WIND = 1, 2


def nine_bus():
    s = pb.Study(name="Nine-bus cold snap")
    for i, (x, y, kv) in enumerate([(20, 37, 16.5), (-5, 16, 18), (45, 16, 13.8), (20, 31, 230), (10, 24, 230), (30, 24, 230), (8, 16, 230), (20, 11, 230), (32, 16, 230)], 1):
        s.buses.add(id=i, name=f"Bus {i}", x=x, y=y, base_kv=kv)
    s.drivers.add(id=TEMPERATURE, name="Temperature", unit="°C", mean=-9, daily_swing=4, peak_hour=15, sigma=5, reversion_hours=48)
    s.drivers.add(id=WIND, name="Wind speed", unit="m/s", mean=8, sigma=3, reversion_hours=12)
    s.correlations.add(a=TEMPERATURE, b=WIND, rho=-0.3)
    for i, (f, t, x, mw) in enumerate([(1, 4, 0.0576, 250), (4, 5, 0.085, 130), (5, 7, 0.161, 130), (3, 9, 0.0586, 150), (9, 8, 0.1008, 110),
                                       (8, 7, 0.072, 130), (7, 2, 0.0625, 220), (4, 6, 0.092, 130), (6, 9, 0.17, 110)], 1):
        transformer = min(f, t) <= 3
        b = s.branches.add(id=i, name=f"{'T' if transformer else 'L'}{f}-{t}", kind=pb.TRANSFORMER if transformer else pb.LINE,
                           from_bus=f, to_bus=t, reactance_pu=x, rating_mw=mw, trip_loading=1.4)
        b.resistance_pu, b.charging_pu = {2: (0.01, 0.176), 3: (0.032, 0.306), 5: (0.0119, 0.209), 6: (0.0085, 0.149), 8: (0.017, 0.158), 9: (0.039, 0.358)}.get(i, (0, 0))
        b.thermal.ambient_driver, b.thermal.rise_c = TEMPERATURE, 65 if transformer else 50
        b.thermal.tau_hours, b.thermal.exponent = (3.5, 1.6) if transformer else (0.25, 2)
        b.reliability.failures_per_year, b.reliability.repair_hours = (0.1, 200) if transformer else (2, 12)
        if not transformer:
            b.reliability.effects.add(driver=WIND, coefficient=0.25, reference=12, side=pb.ABOVE)
            b.rating_effects.add(driver=TEMPERATURE, coefficient=0.008, reference=25, side=pb.BELOW)
    for i, (bus, x, y, mw, rate) in enumerate([(1, 20, 42, 250, 8), (2, -6, 10, 300, 10), (3, 46, 10, 270, 12)], 1):
        g = s.generators.add(id=i, name=f"G{i}", bus=bus, x=x, y=y, capacity_mw=mw, voltage_pu=1.04 if bus == 1 else 1.025)
        r = g.reliability
        r.failures_per_year, r.repair_hours, r.wear_per_day, r.wear_sigma, r.wear_effect = rate, 36, 0.02, 0.05, 1
        r.effects.add(driver=TEMPERATURE, coefficient=0.12, reference=-5, side=pb.BELOW)
    for i, (bus, x, y, mw) in enumerate([(5, 6, 29, 125), (6, 34, 29, 90), (8, 20, 6, 100)], 1):
        d = s.loads.add(id=i, name=f"Load {bus}", bus=bus, x=x, y=y, demand_mw=mw, demand_mvar={125: 50, 90: 30, 100: 35}[mw], daily_swing=0.1, peak_hour=18)
        d.demand_effects.add(driver=TEMPERATURE, coefficient=0.015, reference=10, side=pb.BELOW)
    s.targets.add(quantity=pb.GENERATORS_OUT, threshold=2)
    s.targets.add(quantity=pb.UNSERVED_MW, threshold=50)
    s.givens.add(quantity=pb.DRIVER_VALUE, element=TEMPERATURE, comparison=pb.AT_MOST, threshold=-15)
    s.run.scenarios, s.run.steps, s.run.hours_per_step, s.run.seed = 100_000, 48, 1, 1
    return s


def grid(side, scenarios=20_000, steps=24):
    """A synthetic side x side mesh for load tests and benchmarks."""
    s = pb.Study(name=f"Synthetic {side} x {side} mesh")
    s.drivers.add(id=TEMPERATURE, name="Temperature", unit="°C", mean=-5, daily_swing=4, peak_hour=15, sigma=6, reversion_hours=48)
    for r in range(side):
        for c in range(side):
            i = r * side + c + 1
            s.buses.add(id=i, name=f"B{i}", x=c * 8, y=r * 8, base_kv=230)
            for j in ([i + 1] if c + 1 < side else []) + ([i + side] if r + 1 < side else []):
                b = s.branches.add(id=len(s.branches) + 1, name=f"L{i}-{j}", from_bus=i, to_bus=j, reactance_pu=0.05, rating_mw=150)
                b.reliability.failures_per_year, b.reliability.repair_hours = 1, 12
            if (r + c) % 3 == 0:
                g = s.generators.add(id=i, name=f"G{i}", bus=i, x=c * 8 - 1, y=r * 8 - 3, capacity_mw=180)
                g.reliability.failures_per_year, g.reliability.repair_hours = 10, 40
                g.reliability.effects.add(driver=TEMPERATURE, coefficient=0.1, reference=-5, side=pb.BELOW)
            else:
                s.loads.add(id=i, name=f"D{i}", bus=i, x=c * 8 + 1, y=r * 8 + 3, demand_mw=60).demand_effects.add(
                    driver=TEMPERATURE, coefficient=0.01, reference=10, side=pb.BELOW)
    s.targets.add(quantity=pb.UNSERVED_MW, threshold=100)
    s.run.scenarios, s.run.steps, s.run.hours_per_step, s.run.seed = scenarios, steps, 1, 1
    return s


if __name__ == "__main__":
    from pathlib import Path
    target = Path(__file__).resolve().parents[2] / "apps/web/examples/nine-bus.pgstudy"
    target.write_bytes(nine_bus().SerializeToString(deterministic=True))
