# AIMORA.jl

**Analytical Integration for Multiphase Overvoltage and Response Analysis**

AIMORA is a Julia-native power-system engineering platform. The public package owns study contracts, project and asset schemas, validation, model metadata, reporting utilities, and open engineering models. Production numerical capabilities are supplied through separately licensed distributions.

## Installation

```julia
using Pkg
Pkg.add(url = "https://github.com/AIMORA-dev/AIMORA.jl")

using AIMORA
AIMORA.solver_status()
```

The public package loads independently. Project data, study input profiles, asset tables, validation, inverter examples, and future study interfaces remain available. A production-solve request without an explicitly registered backend returns `AIMORA.SolverUnavailableResult`. Installation and explicit activation instructions for licensed capabilities are provided with the corresponding distribution.

## Current scientific scope

- Julia-only electromagnetic-transient execution for the accepted `aimora_bpa_emtp_replacement_v1` target set in the production distribution
- Typed project, scenario, study, result, validation, and asset-table APIs
- Open inverter model and fixed-step demonstration
- Overhead and cable line-constants implementations in the full engine
- Explicit architecture contracts for power flow, short circuit, protection, and arc flash; these studies are not yet claimed as implemented
- Optional CUDA fixed-admittance batching when the numerical backend and a functional CUDA device are present

CPU remains the default. Backend-neutral support for AMD, Intel, and other GPU families is an architectural target, not a current compatibility claim.

## Package layout

```text
src/AIMORA.jl              package entrypoint
src/solver_api/             public backend contracts and typed availability results
src/core/            public study, model, table, and validation contracts
src/models/          public equipment and component implementations
src/studies/         public study workflows and declared roadmap
src/io/              public input/output and reporting implementations
test/                      public and production integration package tests
check.jl                   package structure and publication-boundary check
Makefile                   test and check commands
```

## Related repositories

- [AIMORAResources](https://github.com/AIMORA-dev/AIMORAResources): compiled historical reference, unified documentation, public cases, catalogues, independent reference models, report templates, teaching material, and provenance
- [AIMORAPlatform](https://github.com/AIMORA-dev/AIMORAPlatform): project, format, layout, service, visual, reporting, and symbol packages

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
