# Inverter verification record

[Workflow run 52977365579](https://github.com/AIMORA-dev/AIMORA.jl/actions/runs/52977365579) · [Engine 4748c7f](https://github.com/AIMORA-dev/AIMORA.jl/tree/4748c7fa8559fd1da5111065f556172cf211e33a) · [Input and archive 5c4c791](https://github.com/AIMORA-dev/AIMORAResources/tree/5c4c791d6bc0278a43962ff109e6b8f85cad67f0/AIMORACases/examples/emt/inverter) · [Comparison code](test/public_example.jl)

The public average-value model ran on a Linux x86-64 GitHub runner with Julia 1.10.14 and an AMD EPYC 9V45 processor. No production solver was active.

## What was checked

1. **Reproduction.** The default simulation produced 7,501 samples. The test compared all nine columns with the stored CSV, using an absolute tolerance of 10⁻⁸ in each column’s own units. The CSV stores nine decimal places.
2. **Analytical response.** With a stiff grid, compensated filter terms and an unsaturated controller, the tracking error after the step has two exponential modes. For the filter inductance L and controller gains Kp and Ki, let a and b be the roots of Ls² + Kp·s + Ki = 0. At elapsed time τ following the step, the error relative to the final setpoint is

   `P₁ − P(τ) = (P₁ − P₀) · [a exp(aτ) − b exp(bτ)] / (a − b)`.

   Before and at the step the continuous solution is P₀. The comparison uses the full interval including the discontinuity. The absolute tolerances were 0.01 pu for active power during a step and 10⁻¹⁰ pu for steady active power and reactive power.

## Recorded results

Maximum absolute difference from the nine-column archive (native units) = 4.997997571365431e-10

| P start → end (pu) | Q (pu) | Δt (µs) | Max P error (pu) | Max Q error (pu) | Warm run (s) |
|---|---|---|---|---|---|
| 0.45 → 0.45 | 0.10 | 20 | 0 | 0 | 0.000936 |
| 0.45 → 0.45 | 0.10 | 10 | 0 | 0 | 0.001858 |
| 0.45 → 0.85 | 0.10 | 20 | 0.0066666667 | 0 | 0.000914 |
| 0.45 → 0.85 | 0.10 | 10 | 0.0033333333 | 0 | 0.002137 |
| 0.85 → 0.45 | 0.10 | 20 | 0.0066666667 | 0 | 0.000919 |
| 0.85 → 0.45 | 0.10 | 10 | 0.0033333333 | 0 | 0.002179 |
| 0.20 → 0.40 | 0.00 | 20 | 0.0033333333 | 0 | 0.001074 |
| 0.20 → 0.40 | 0.00 | 10 | 0.0016666667 | 0 | 0.002157 |
| 0.60 → 0.30 | -0.10 | 20 | 0.005 | 0 | 0.001080 |
| 0.60 → 0.30 | -0.10 | 10 | 0.0025 | 0 | 0.002157 |

The 20 µs default run reaches 0.865314 pu after the command rises to 0.85 pu. That overshoot describes the controller response. The table instead compares each sample with the continuous trajectory. The fixed-step RK4 scheme samples the new command at the step boundary, so reducing the time step changes the largest discrepancy. Single-run timings are included for reproducibility and should not be used to rank hardware.

## Repeat the checks

Select **Run workflow** under [Public inverter checks](https://github.com/AIMORA-dev/AIMORA.jl/actions/workflows/public-example.yml) or run the following from the engine directory with a sibling resources checkout. Use the revisions above for an exact comparison.

```sh
julia --startup-file=no --project=. test/public_example.jl ../AIMORAResources/AIMORACases/examples/emt/inverter/outputs/inverter_timeseries.csv evidence
```

The check writes the waveform and comparison table to the output directory. Review the [model assumptions](src/models/inverter.jl) before changing controller gains. The formula requires distinct real roots and inactive voltage limiting. These tests give no accuracy guarantee for a complete network, switching model or production solver.
