# Look-Ahead Demand Response of Power-Constrained Residential Air Conditioners Under Heat Waves

Supplementary material, data and code for the manuscript of the same title.

H. Wang, Z. Wu, W. Gu, and S. Yao

## Contents

- [supplement.pdf](supplement.pdf): omitted proofs and extensions (Appendix A), heat capacity of the air (B), details of the scheme (C), checks of Proposition 3 (D), test system, weather and generation cost (E), typical weather, peak load and outcomes by home (F), robustness (G), Long Island (H) and measured homes (I). Numbers without an appendix letter refer to the manuscript.
- [data/](data/): the results behind the tables, figures and statements of the paper and the supplement. The [data guide](data/README.md) explains files, names and units.
- [scheme/](scheme/): the proposed scheme, the schemes it is compared with, and an offline emulator of the main test system.
- [checks/](checks/): numerical checks of the propositions and examples.
- [inputs/](inputs/): homes, loads, grid and weather for the emulator.

## Quick start

Run the commands from this directory with [uv](https://docs.astral.sh/uv/) and a POSIX shell. The first command installs the locked packages for Python 3.12. No external simulator is needed.

```sh
uv sync --locked
uv run --locked sh checks/run.sh
uv run --locked python scheme/frontier.py out/example.jsonl fixed_setpoints hw2017
```

The last command simulates a warm-up day and the two evaluation days of June 2017 with fixed setpoints, in less than a minute. Expect about 1.540 °F h of severe overheating per home (`over3`) and a generation cost of 738.106 thousand USD (`C`).

## Compare the schemes

`frontier.py` takes an output file, a quoted list of schemes and one or more weather names (`hw2017`, `hw2021` or `typical`).

```sh
uv run --locked python scheme/frontier.py out/main.jsonl "benchmark limits_ignored limits_ignored~early15 proposed" hw2017 hw2021
```

In each iteration, a forward pass predicts prices and wall temperatures. A backward pass along those temperatures updates the marginal value of stored cooling and its slope. There are two iterations per round and eight in the first round and when a generator trips or returns. The proposed demand curve sums the predicted five-minute mean power of the units, taking account of each unit's on or off state and thermostat deadband.

Attach modifiers to a scheme with `~`, for example `proposed~passes5`.

| Code | Meaning |
| --- | --- |
| `proposed` | Anticipate both power limits |
| `limits_ignored` | Ignore future power limits in the backward pass |
| `benchmark` | Bid from the moving mean and standard deviation of recent prices |
| `fixed_setpoints` | Follow the setpoint schedule without responding to prices |
| `benchmark~curve` | Benchmark, with a demand curve from the planned mean power |
| `~rated` | Use the benchmark bid format |
| `~early15`, `~early30` | Start all units up to 15 or 30 minutes earlier (`early15` on Long Island) |
| `~alpha0.1` | Use a discomfort coefficient of 0.1 in bids (default 0.05) |
| `~flat` | Omit the slope of the marginal value of stored cooling |
| `~nocycles` | Submit a curve from planned mean power |
| `~passesN` | Use N iterations in ordinary rounds. The tests use 1, 3, 5 and 10 |
| `full_only`, `off_only` | Anticipate only the upper or lower limit |

A weather name can carry an outage bus (`hw2017@3`, or `@0` for no outage) or a temperature shift in °F (`hw2017-8`).

Each output line holds one run. The main keys are `over3` (severe overheating), `J` (total overheating) and `B` (absolute deviation) in °F h per home, `C` (generation cost) and `Z` (generation cost plus discomfort cost) in thousand USD, and `bill` in USD per home. The suffix `_day2` marks the outage day. Fixed setpoints have no bill.

The tables of the paper report co-simulations. The emulator replaces the building and feeder simulators with a two-state thermal model and recorded load profiles. Compare its results with the offline columns of [emulator_vs_cosim.csv](data/emulator_vs_cosim.csv), which list both. On another processor, rounding can change the results slightly.

## Code

| Module in `scheme/` | Content |
| --- | --- |
| `bidding.py` | Weather, load forecasts and thermostat schedules |
| `path.py` | Forward and backward passes along the planned wall temperatures and the demand curve from unit on and off states |
| `network.py`, `losses.py` | DC dispatch of the modified nine-bus system, and generation cost with losses |
| `emulator.py`, `params.py`, `history.py` | Two-state homes, retail auction, parameters and weather input |
| `variants.py`, `frontier.py` | Modifiers and the command line |

## Data and code availability

This repository shares the supplement, the result tables, the core of the scheme and the numerical checks. The remaining simulation code and inputs (co-simulation, further tests, Long Island and measured homes) will be released here after the manuscript is accepted.

## Sources and licenses

The code is available under the [MIT License](LICENSE). The supplement and the files in `data/` are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Please cite the manuscript when using them. The inputs keep the terms of their sources:

- [TESP v1.3.8](https://github.com/pnnl/tesp/tree/v1.3.8) provides the SGIP1 example (homes, loads and grid) and the typical-year weather. See the [TESP license](inputs/TESP-LICENSE). `inputs/history.npz` holds thermal parameters, load profiles and heat gains derived from it.
- [NOAA NCEI Global Hourly ISD](https://www.ncei.noaa.gov/products/land-based-station/integrated-surface-database) supplies the observations at Tucson airport (722740-23160) for 19–21 June 2017 and 15–17 June 2021.
- [NASA POWER](https://power.larc.nasa.gov/docs/acknowledgements/) supplies the solar radiation.
- The results in `data/measured_homes.json` were computed from N. Luo and T. Hong, "Ecobee Donate Your Data 1,000 homes in 2017," https://doi.org/10.25584/ecobee/1854924. The records are not included.
