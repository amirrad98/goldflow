"""Make a small, offline table of water viscosity for the recorded thermometer values."""

from pathlib import Path

import numpy as np
import pandas as pd

from goldflow.particles.physics import critical_shear, settling_velocity

HERE = Path(__file__).resolve().parent


def build():
    from iapws import IAPWS95

    temp = pd.read_csv(HERE / "water/temperatures.csv", dtype={"site": str}).set_index("site")
    site5 = pd.read_csv(HERE / "gravel/cards.csv").query("site == 5").iloc[0]
    records = [
        ("Site 5", site5.date, site5.temperature_c, "1995 September field card"),
        *[
            (
                s,
                temp.loc[s, "observed_date_time"][:10],
                temp.loc[s, "temperature_c"],
                "preliminary, reported location conflicts with creek",
            )
            for s in ("E213284", "E214328")
        ],
    ]
    rows = []
    for site, date, c, status in records:
        water = IAPWS95(T=273.15 + c, P=0.1)
        assert water.phase == "Liquid"
        np.testing.assert_allclose(water.nu, water.mu / water.rho, rtol=1e-12)
        rows.append(
            {
                "site": site,
                "date": date,
                "temperature_c": c,
                "status": status,
                "pressure_MPa": 0.1,
                "rho_kg_m3": water.rho,
                "mu_Pa_s": water.mu,
                "nu_m2_s": water.nu,
            }
        )
    return pd.DataFrame(rows)


def diagnostics(prop):
    data = []
    for site, nu in [("default", 1e-6), *zip(prop.site, prop.nu_m2_s)]:
        for mm in (0.05, 0.1, 0.5, 1, 3):
            d = mm / 1000
            data.append(
                {
                    "site": site,
                    "nu_m2_s": nu,
                    "diameter_mm": mm,
                    "critical_pa": critical_shear(d, 19320, nu=nu),
                    "settling_m_s": settling_velocity(d, 19320, 0.8, nu=nu),
                }
            )
    return pd.DataFrame(data)


if __name__ == "__main__":
    table = build()
    table.to_csv(HERE / "viscosity.csv", index=False)
    diagnostics(table).to_csv(HERE / "response.csv", index=False)
    print(table.to_string(index=False))
