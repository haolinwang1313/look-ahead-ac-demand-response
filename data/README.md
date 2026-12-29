# Data guide

All tables are UTF-8 CSV files with a header. Units are part of the column names. Blank fields mark quantities that do not apply. When a dispatch cannot serve the load or the power flow does not converge, the status is `not comparable` and the costs are blank. Offline results come from the emulator in `scheme/`, and the co-simulation tables use the recorded house and network states.

## Where to find the results of the paper

| Item | File |
| --- | --- |
| Table I, Table F.I | `evaluation_days.csv` (day 1 without, day 2 with the outage) and `typical_cosim.csv` |
| Table H.I | `long_island.csv` |
| Slope, demand curve and number of iterations | `ablations.csv` |
| Table G.I | `conditions.csv` |
| Fig. 5 | `comfort_weight_early_starts.csv` and, for the benchmark, `bid_formats.csv` |
| Fig. 6 | `spare_capacity_tenths_by_day.csv` (rows of 2017) |
| Fig. 7 | `bill_and_comfort_homes.csv`, averaged over five groups of homes ordered by the ratio of cooling load to capacity |
| Measured homes, Appendix I | `measured_homes.json` |

## Names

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
| `~known5`, `~known10` | Home-specific early starts with a maximum lead of 5 or 10 minutes. The study tests eight leads up to 90 minutes |
| `~exact` | Use the solution of the first-order conditions for the value and wall temperature after the first step |
| `~exact~kept`, `~exact~scaled` | Keep the weights without limits, or scale them to their sum with limits |
| `hw2017`, `hw2021`, `typical` | June 2017, June 2021 and typical July weather |

The condition groups cover the following tests.

| Code | Condition |
| --- | --- |
| `X3a` | Setpoint schedules rounded up to 5 min instead of full hours |
| `X3b-*` | Bus-3 outage, no outage, temperature shifts, forecasts, parameter errors and the benchmark bid format |
| `X3c`, `X3d` | Outage from 13:00 to 21:00. No outage with 15% more load at buses 5 and 9 and outside the feeder at bus 7 |
| `X3e` | Eight further heat waves |
| `X3f-*`, `X3g-*`, `X3h-*` | Cooling capacity factor, percentage of participating homes, horizon in steps |
| `X4-*` | Price forecast from two daily profiles, with a constant factor or random errors |
| `X5a` | Comfort parameters 0.025, 0.05 and 0.075 for the weight ablation (`weights_equal_cost.csv`) |

On Long Island, market `M` uses the model price and `H` the historical price. `cost_usd` is the additional generation cost per home for `M` and the bill for `H`. `main1` to `main3` are three draws of the homes, `S1` has all homes away during their weekday away hours, and `S2` has more participants.

## Co-simulations of the main test system

Each heat wave has eight cases. Typical weather has four.

- `evaluation_days.csv` — The 20 co-simulations report daily overheating, absolute deviation, generation cost, total cost, bill and bus-7 peak 5-min load. The generation cost of a day is that of its own hours. The days were separated after the two-day results were known.
- `typical_cosim.csv` — Co-simulation metrics under typical July weather (four schemes).
- `emulator_vs_cosim.csv` — Offline emulator compared with all 20 co-simulations across three weather sequences.
- `overheating_thresholds.csv` — Co-simulation degree-hours above the scheduled setpoint plus 0 to 5 degF over both evaluation days.
- `spare_capacity_groups.csv` — Co-simulation severe overheating grouped by spare cooling capacity quartiles and the 10% with the least spare capacity.
- `spare_capacity_tenths.csv` — Two-day totals of severe overheating in ten groups of homes ordered by the ratio of cooling load to capacity.
- `spare_capacity_tenths_by_day.csv` — The same groups and schemes for each heat wave, split into the no-outage and outage days.
- `bill_and_comfort_homes.csv` — Extra payment and monetized comfort gain of each home, proposed scheme against the benchmark.
- `private_cost_by_home.csv` — Home-by-home distribution of bill plus discomfort difference between the proposed scheme and the other co-simulated schemes.
- `load_and_starts.csv` — Co-simulation full-power hours, compressor starts, daytime load swing, joint starts, market error, and bus-7 peak load.
- `loss_treatments.csv` — Co-simulation generation cost under four treatments of transmission losses and dispatch interval.
- `grid_limits.csv` — Voltage at bus 7, excess of the bus-1 unit, line loadings and feeder load above 5 MW in all 20 co-simulations (Appendix E-C).
- `published_cases_rerun.csv` — Bus-7 prices in the published SGIP1 cases and in the re-runs with the bus-3 or bus-2 unit out.
- `home_parameters.csv` — Mean, 5th, 50th, and 95th percentiles of thermal parameters and schedules for the 755 controlled homes.
- `generators.csv` — Capacity limits and cost coefficients of the four generators in the modified IEEE nine-bus system.

- `break_even_comfort.csv` — Comfort coefficient at which half of the homes break even, homes worse off at other values and after an equal refund.

## Offline runs of the main test system

- `paired_plans.csv` reports the paired comparison with direct optimization for 276 home-rounds in the development weather. It gives the median, 95th and 99th percentiles of the normalized cost and first-power errors at the recorded precision. The `passes` column counts forward passes. Select `passes = 3` for the plan after two completed forward and backward passes.
- `limits_ablation.csv` — Offline ablation of the full-power limit, off limit, and price weights.
- `weights_sum_kept.csv` — Offline weight-ablation check keeping the sum of remaining price weights fixed.
- `weights_equal_cost.csv` — Weight ablation at three comfort parameters and interpolated to the generation cost of the solution of the first-order conditions.
- `bid_formats.csv` — Results by bid format. The benchmark demand curve uses planned mean power.
- `comfort_weight_early_starts.csv` — Comfort parameter (six settings), 30 uniform early starts with limits ignored and three further variants.
- `home_specific_early_start_selected.csv` — Settings selected on development weather by total cost and by generation cost subject to the overheating limit, plus the two reference settings and uniform early starts.
- `home_specific_early_start_all.csv` — Offline results for all 32 combinations of lead limit and comfort parameter for the home-specific early start.
- `outages.csv` — Offline results under alternative generator outages (192 MW bus 2, 128 MW bus 3, and no outage).
- `forecast_parameter_errors.csv` — Offline sensitivity to forecast errors, parameter errors, the line limit and the discomfort coefficient outside occupied warm rooms.
- `price_profile_errors.csv` — Mean absolute error and bias of the forecasts from daily price profiles, by lead (every hour), draw and scheme.
- `temperature_shifts.csv` — Offline sensitivity to outdoor temperature shifts from -8 to +8 degF.
- `initial_states.csv` — Offline sensitivity across three draws of initial house states.
- `conditions.csv` — Results under other conditions with their references. `main` identifies the base run, `run here` the sensitivity tests and `earlier run` the archived benchmark.
- `further_heat_waves.csv` — First day and 48-h mean temperature of the eight further heat waves.
- `retail_limit_by_capacity.csv` — Time in which the retail price exceeds the bus-7 price, with the overheating and the feeder load in it, for four cooling capacities.

## Checks of Proposition 3

- `critical_run_length.csv` — Critical length of a full-power period (Proposition A.1) in hours for a home with the mean parameters across ratios of discomfort coefficients and unsaturated lead times.
- `two_plans_example.csv` — Data of the example with two plans that meet all first-order conditions (Appendix C-C).
- `theory_checks.csv` — Checks of Propositions 1 and 3 on recorded states of both heat waves and typical weather (Appendix D-B).
- `whole_plan_resolved.csv` — Sign agreement when one power limit is made non-binding and the whole plan is re-solved.
- `whole_plan_classes.csv` — Shares of the seven outcome classes and omitted near-zero/near-one trials when re-solving the whole plan.
- `whole_plan_other_steps.csv` — Sign agreement when making one power limit non-binding changes other steps.
- `scheme_vs_first_order.csv` — Sign agreement of changes in the marginal value of stored cooling per unit of electricity between the five-minute scheme and the solution of the first-order conditions.
- `criterion_vs_constant_rise.csv` — The condition of Proposition 3 against the constant guess that every weight rises, for re-solved plans and for the response of the marginal value of stored cooling per unit of electricity to a weather error (Appendices D-B and D-C).
- `two_state_air.csv` — Sign agreement of the condition of Proposition 3 against the two-state air-capacity model for four representations of a step.
- `two_state_air_strata.csv` — Sign agreement in the two-state model stratified by change size (>1%, >10%) and range of the condition value.
- `load_forecast_errors.csv` — Offline results if the forecast of all other load at bus 7 has an error that grows to 10% or 20% after 12 h (Appendix G).
- `load_forecast_accuracy.csv` — Error of the forecast of the uncontrolled feeder load in the finished co-simulations, by lead (Appendix C-A).
- `plan_accuracy.csv` — Planned against co-simulated room temperature in occupied hours, by lead, without rounds in which an outage starts or ends in between. Also the planned share of full power in hours in which an air conditioner ran without a stop (Appendix C-D).
- `ablations.csv` compares slope, demand curve and number of iterations in all three weather sequences. The ramp is the 95th percentile of absolute five-minute load changes at bus 7. Median and maximum times are CPU seconds per round for 755 homes.
- `further_checks.csv` — Selected checks of the plans, grid, load, timing and comfort comparisons.

## Long Island

- `long_island.csv` — Results for every sample, scenario, price, scheme and window. Table H.I gives the means of `main1`, `main2` and `main3` over four days.
- `long_island_criteria.csv` — Requirements on comfort and cost (`met`, `unmet` or `not judged`) of every Long Island comparison (Appendix H).
- `long_island_groups.csv` — Severe overheating per home-day on Long Island with and without a setpoint drop when residents return.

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
