# Data guide

All tables are UTF-8 CSV files with a header. Units are part of the column names. Blank fields mark quantities that do not apply. "Offline" results come from the emulator in `scheme/`, all others of the main test system from co-simulation.

## Where to find the results of the paper

| Item | File |
| --- | --- |
| Table II, Table F.I | `evaluation_days.csv` (day 1 without, day 2 with the outage) and `typical_cosim.csv` |
| Table H.I | `long_island.csv` |
| Table G.I | `conditions.csv` |
| Fig. 5 | `comfort_weight_early_starts.csv` and, for the benchmark, `bid_formats.csv` |
| Fig. 6 | `spare_capacity_tenths_by_day.csv` (rows of 2017) |
| Fig. 7 | `bill_and_comfort_homes.csv`, averaged over five groups of homes ordered by the ratio of cooling load to capacity |
| Measured homes, Appendix I | `measured_homes.json` |

## Names

| Code in the tables | Name in the paper |
| --- | --- |
| `new`, `proposed` | Proposed |
| `no_limits`, `limits_ignored` | Limits ignored |
| `rolling`, `benchmark` | Benchmark |
| `none`, `fixed_setpoints` | Fixed setpoints |
| `~curve` | Benchmark with the demand curve |
| `~rated` | Proposed scheme with the bid format of the benchmark |
| `~early15`, `~early30` | Uniform 15- or 30-min early start (`early15` on Long Island) |
| `~known5`, `~known10` | Home-specific early start, at most 5 or 10 min |
| `~grid64`, `~grid128` | Number of grid points of the mass temperature (default 16) |
| `~alpha0.1` | Comfort parameter α (default 0.05) |
| `~exact` | Solution of the first-order conditions, not necessarily the global optimum |
| `~kept`, `~scaled` | Weights without limits, before and after scaling them to their sum with limits |
| `~slope` | Bid slope that includes the change of the marginal value of stored cooling |
| `full_only`, `off_only` | Only one of the two power limits anticipated |
| `hw2017`, `hw2021`, `typical` | June 2017, June 2021, typical July weather |

Codes of `conditions.csv`:

| Code | Condition |
| --- | --- |
| `X3a` | Setpoint schedules rounded up to 5 min instead of full hours |
| `X3b-*` | Bus-3 outage, no outage, temperature shifts, forecasts, parameter errors and the benchmark bid format |
| `X3c`, `X3d` | Outage from 13:00 to 21:00. No outage with 15% more load at buses 5 and 9 and outside the feeder at bus 7 |
| `X3e` | Eight further heat waves |
| `X3f-*`, `X3g-*`, `X3h-*` | Cooling capacity factor, percentage of participating homes, horizon in steps |
| `X4-*` | Price forecast from two daily profiles, with a constant factor or random errors |
| `X5a` | Comfort parameters 0.025 and 0.075 for the weight ablation (`weights_equal_cost.csv`) |

On Long Island, market `M` uses the model price and `H` the historical price. `cost_usd` is the additional generation cost per home for `M` and the bill for `H`. `main1` to `main3` are three draws of the homes, `S1` has all homes away during their weekday away hours, and `S2` has more participants.

## Co-simulations of the main test system

- `evaluation_days.csv`: All 22 co-simulations by evaluation day (day 1 without outage, day 2 with outage): overheating, absolute deviation, generation cost, total cost, bill and bus-7 peak 5-min load. The generation cost of a day is that of its own hours. The days were separated after the two-day results were known.
- `typical_cosim.csv`: Co-simulation metrics under typical July weather (four schemes).
- `emulator_vs_cosim.csv`: Offline emulator compared with all 20 co-simulations across three weather sequences.
- `overheating_thresholds.csv`: Co-simulation degree-hours above the scheduled setpoint plus 0 to 5 degF over both evaluation days.
- `spare_capacity_groups.csv`: Co-simulation severe overheating grouped by spare cooling capacity quartiles and the 10% with the least spare capacity.
- `spare_capacity_tenths.csv`: Two-day totals of severe overheating in ten groups of homes ordered by the ratio of cooling load to capacity.
- `spare_capacity_tenths_by_day.csv`: The same groups and schemes for each heat wave, split into the no-outage and outage days.
- `bill_and_comfort_homes.csv`: Extra payment and monetized comfort gain of each home, proposed scheme against the benchmark.
- `private_cost_by_home.csv`: Home-by-home distribution of bill plus discomfort difference between the proposed scheme and the other co-simulated schemes.
- `load_and_starts.csv`: Co-simulation full-power hours, compressor starts, daytime load swing, joint starts, market error, and bus-7 peak load.
- `loss_treatments.csv`: Co-simulation generation cost under four treatments of transmission losses and dispatch interval.
- `grid_limits.csv`: Voltage at bus 7, excess of the bus-1 unit, line loadings and feeder load above 5 MW in all 22 co-simulations (Appendix E-C).
- `published_cases_rerun.csv`: Bus-7 prices in the published SGIP1 cases and in the re-runs with the bus-3 or bus-2 unit out.
- `home_parameters.csv`: Mean, 5th, 50th, and 95th percentiles of thermal parameters and schedules for the 755 controlled homes.
- `generators.csv`: Capacity limits and cost coefficients of the four generators in the modified IEEE nine-bus system.

## Offline runs of the main test system

- `mass_grid.csv`: Offline sensitivity to the mass-temperature grid (16, 64, 128 points, and first-order conditions).
- `limits_ablation.csv`: Offline ablation of the full-power limit, off limit, and price weights (64 grid points).
- `weights_sum_kept.csv`: Offline weight-ablation check keeping the sum of remaining price weights fixed, plus the value-slope demand curve.
- `weights_equal_cost.csv`: Weight ablation at three comfort parameters and interpolated to the generation cost of the solution of the first-order conditions.
- `bid_formats.csv`: Offline two-by-two comparison of benchmark and proposed scheme across both bid formats.
- `comfort_weight_early_starts.csv`: Comfort parameter (six settings at 64 grid points), 30 uniform early starts with limits ignored and three further variants.
- `home_specific_early_start_selected.csv`: Offline comparison of the two pre-selected settings of the home-specific early start against the proposed scheme and uniform early starts.
- `home_specific_early_start_all.csv`: Offline results for all 32 combinations of lead limit and comfort parameter for the home-specific early start.
- `break_even_comfort.csv`: Comfort parameter at which half of the homes break even, homes worse off at other values and after an equal refund.
- `outages.csv`: Offline results under alternative generator outages (192 MW bus 2, 128 MW bus 3, and no outage).
- `forecast_parameter_errors.csv`: Offline sensitivity to forecast errors, parameter errors, the line limit and the discomfort coefficient outside occupied warm rooms.
- `price_profile_errors.csv`: Mean absolute error and bias of the forecasts from daily price profiles, by lead (every hour), draw and scheme.
- `temperature_shifts.csv`: Offline sensitivity to outdoor temperature shifts from -8 to +8 degF.
- `initial_states.csv`: Offline sensitivity across three draws of initial house states.
- `conditions.csv`: Other conditions with their references (proposed scheme with 64 grid points unless marked `grid16`). `run here` marks the new cases, `earlier run` the reference runs.
- `further_heat_waves.csv`: First day and 48-h mean temperature of the eight further heat waves.
- `retail_limit_by_capacity.csv`: Time in which the retail price exceeds the bus-7 price, with the overheating and the feeder load in it, for four cooling capacities.

## Checks of Proposition 3

- `critical_run_length.csv`: Critical length of a full-power period (Proposition A.1) in hours for a home with the mean parameters across ratios of discomfort coefficients and unsaturated lead times.
- `two_plans_example.csv`: Data of the example with two plans that meet all first-order conditions (Appendix C-C).
- `given_plan_checks.csv`: Checks of Propositions 1 and 3 on recorded states of both heat waves and typical weather (Appendix D-B).
- `whole_plan_resolved.csv`: Sign agreement when one power limit is made non-binding and the whole plan is re-solved.
- `whole_plan_classes.csv`: Shares of the seven outcome classes and omitted near-zero/near-one trials when re-solving the whole plan.
- `whole_plan_other_steps.csv`: Sign agreement when making one power limit non-binding changes other steps.
- `scheme_vs_first_order.csv`: Comparison of bid-level changes in the five-minute scheme (64 grid points) against the solution of the first-order conditions.
- `criterion_vs_constant_rise.csv`: The condition of Proposition 3 against the constant guess that every weight rises, for re-solved plans and for the response of the bid to a weather error (Appendices D-B and D-C).
- `two_state_air.csv`: Sign agreement of the condition of Proposition 3 against the two-state air-capacity model for four representations of a step.
- `two_state_air_strata.csv`: Sign agreement in the two-state model stratified by change size (>1%, >10%) and range of the condition value.
- `load_forecast_errors.csv`: Offline results (64 grid points) if the forecast of all other load at bus 7 has an error that grows to 10% or 20% after 12 h (Appendix G).
- `load_forecast_accuracy.csv`: Error of the forecast of the uncontrolled feeder load in the finished co-simulations, by lead (Appendix C-A).
- `plan_accuracy.csv`: Planned against co-simulated room temperature in occupied hours, by lead, without rounds in which an outage starts or ends in between. Also the planned share of full power in hours in which an air conditioner ran without a stop (Appendix C-D).
- `sweeps.csv`: Offline results with 2, 5 and 10 sweeps of the backward and forward passes (Appendix C-B). `dispatch_cost_kUSD` counts a constant network loss, unlike the generation cost of the paper.
- `further_checks.csv`: Single numbers from further checks that no other file contains. The column `note` names the check behind each number. If the three weather columns are empty, the note gives the total over the three weathers.

## Long Island

- `long_island.csv`: Results for every sample, scenario, price, scheme and window. Table H.I gives the means of `main1`, `main2` and `main3` over four days.
- `long_island_criteria.csv`: Requirements on comfort and cost (`met`, `unmet` or `not judged`) of every Long Island comparison (Appendix H).
- `long_island_groups.csv`: Severe overheating per home-day on Long Island with and without a setpoint drop when residents return.

## Measured homes

`measured_homes.json` holds the evaluation of the thermostat records. The rules were written on the records of April to June and fixed before those of July to September were read, which were evaluated once.

| Entry | Content |
| --- | --- |
| `flow` | Number of homes after each requirement |
| `frequency` | Setpoint drops by time, size and cause. `regular` is the share of homes with a drop on at least half of the valid weekdays |
| `higher_by_day` | Share of homes whose median setpoint is higher at 10:00-16:00 than at 18:00-22:00 by the given number of °F on at least half of the weekdays |
| `runs` | Longest time of cooling without a stop between 12:00 and 24:00 |
| `day_overheating` | Severe overheating per home and day |
| `events` | Evening setpoint drops on the two hottest days, on days of 95 °F or more and on ordinary days. `homes_stuck` is the share of homes too warm despite cooling, `severe` the mean severe overheating within 2 h |
| `model` | Errors of the thermal models after 30, 60 and 120 min (median and 90th percentile over the homes) and the distribution of κ, τ and ω* |
| `ahead` | Share of the severe overheating in the tenth of the expected drops that each rule ranks highest one hour before, with 95% intervals of the difference to the one-state model |
| `by_home` | The same for homes chosen by their records of April to June |

The records contain neither power nor responses to bids. They show how common the conditions of the paper are and do not test the proposed scheme.
