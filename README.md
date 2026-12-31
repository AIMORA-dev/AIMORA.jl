# AIMORA.jl

[![Public package CI](https://github.com/AIMORA-dev/AIMORA.jl/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/AIMORA-dev/AIMORA.jl/actions/workflows/ci.yml)
[Engineering manual](https://aimora-dev.github.io/AIMORAResources/) · [Verification](VERIFICATION.md) · [Examples](https://github.com/AIMORA-dev/AIMORAResources/blob/main/GALLERY.md) · [Release notes](CHANGELOG.md)

AIMORA is a **power system simulation platform** for investigating electrical transients, equipment behavior and converter controls. This package provides the engineering API. Use it to prepare study inputs, check a model’s assumptions and inspect time series and results.

## First simulation

The public inverter model runs with Julia 1.10 or later. This example uses a temporary environment and the same revision as the [published comparison](VERIFICATION.md).

```julia
using Pkg
Pkg.activate(; temp=true)
Pkg.add(url="https://github.com/AIMORA-dev/AIMORA.jl", rev="4748c7fa8559fd1da5111065f556172cf211e33a")

using AIMORA
samples = AIMORA.Inverter.simulate_inverter()
peak, i = findmax(row -> row[6], samples)
(; peak_pu=peak, time_ms=1000 * samples[i][1])
```

![Recorded inverter active power, with an expanded view of settling after the step](https://raw.githubusercontent.com/AIMORA-dev/.github/main/profile/response.svg)

At 50 ms the active power command rises from 0.45 to 0.85 pu. The highest sampled output is **0.86531 pu at 51.30 ms**. The second panel enlarges the vertical scale. This average-value model assumes a balanced grid and constant DC voltage. Use it for control response, not switching ripple.

To reproduce the plots and export the samples, follow the [case instructions](https://github.com/AIMORA-dev/AIMORAResources/tree/main/AIMORACases/examples/emt/inverter). To work on the current source, clone this repository and use `julia --project=.` from its root.

## Selecting a study

| Task | Where to start |
| --- | --- |
| Understand the inverter equations and assumptions | [Inverter source](src/models/inverter.jl) · [Five numerical checks](VERIFICATION.md) |
| Select an equipment model | [Models](src/models/) · [Model reference](https://aimora-dev.github.io/AIMORAResources/model-reference/) |
| Check whether a study is available | [Study guide](https://aimora-dev.github.io/AIMORAResources/study-reference/) · [Study implementation](src/studies/) |
| Prepare project data, layouts and reports | [AIMORAPlatform](https://github.com/AIMORA-dev/AIMORAPlatform) |
| Review inputs and recorded results | [AIMORAResources](https://github.com/AIMORA-dev/AIMORAResources) |

Run `AIMORA.solver_status()` to inspect the active backend. A public installation supports the standalone model, data preparation and validation. Production network simulations require the corresponding solver capability. Requests without one return an availability result or the documented capability error. [Research and industry access](https://github.com/AIMORA-dev/.github/blob/main/ACCESS.md) is arranged separately.

## Development and citation

[Contribution guide](CONTRIBUTING.md) · [Source checks](check.jl) · [Public tests](test/runtests.jl) · [Citation file](CITATION.cff)

Record the full engine commit, case revision, inputs and numerical settings with a study. The package version alone cannot distinguish development revisions.

## Licence

This repository's AIMORA-authored content is distributed under the PolyForm Noncommercial License 1.0.0. Research, education, personal study, public-interest noncommercial use, and other purposes permitted by that licence are free; commercial use requires a separate written agreement with Ahmed Elkholy <ahmed_elkholy@f-eng.tanta.edu.eg>. There is no licence key, telemetry, or technical feature restriction in this public package. Clearly identified third-party material retains its own terms, and copies received under an earlier licence retain those prior grants.

## Cooperative simulation runs

Use `AIMORA.SimulationRuns` with a private local directory on a filesystem that supports exclusive locks, atomic rename and durable writes. Only open trusted checkpoints. The receipt and payload hashes detect damage, but they do not authenticate the producer. Keep the original application, inputs, Engine and backend available until migration succeeds.

With an active production backend and a prepared EMT circuit, supply SHA-256 digests of the exact project, model and numerical settings. Supply stable task and event program digests and a fresh workspace factory for hybrid circuits. The portable snapshot owner checks whether the circuit can be reconstructed.

```julia
using AIMORA, AIMORA.SimulationRuns
setup = AIMORA.EMTStudy.circuit_simulation(prepared;
    project_signature_sha256, model_signature_sha256, settings_signature_sha256)
receipt = start_simulation!(directory, setup.adapter, setup.initial; target=100)
```

A separate controller can call `ticket = request_pause!(directory)` during execution. After the writer returns, compare `receipt.pause` with the latest ticket. A request takes effect between accepted steps. Concurrent requests coalesce. Resume with `resume_simulation!(directory, setup.adapter, 200; expected=receipt.generation)`. Targets are absolute accepted indices within the prepared horizon. An inactive writer releases its lock automatically. Use `read_simulation(directory, setup.adapter)` to load a verified state while idle.

To migrate, save the approved `simulation_status(directory)` and the receiving installation's `simulation_revision()` independently. Start a fresh process in that installation, recreate the adapter and call `migrate_simulation!(directory, adapter, source_receipt, approved_revision, verify)`. The read-only function `verify(candidate, source_receipt)` must independently check the first successor, including events, state, time, work and study tolerances, and return true only on success. A changed schema, circuit, settings, Julia version or machine fails closed. Native checkpoint restrictions still apply. Battery checkpoints require their original producer. Each accepted step is saved and read back before the receipt changes. A refusal or crash before commit leaves the old receipt resumable. After an interrupted operation, inspect the receipt before choosing the runtime to restart. Never revert over a newer accepted step.

Use `machine_simulation` for a detailed Type 59 workspace after its first accepted dynamic step. Use `converter_simulation` or `battery_simulation` in `AIMORA.EMTStudy` for their corresponding integrators. Other study owners can implement `SimulationAdapter` with one accepted transition, an isolated checkpoint reader and writer, and an inspection function that validates the complete continuation state. A study without a compatible adapter cannot migrate safely. The application owns the decision to retry failed science.
