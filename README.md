# AIMORA.jl

[![Public package CI](https://github.com/AIMORA-dev/AIMORA.jl/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/AIMORA-dev/AIMORA.jl/actions/workflows/ci.yml)
[Platform](https://aimora-dev.github.io/) · [Documentation](https://aimora-dev.github.io/AIMORAResources/) · [Programming interface](https://aimora-dev.github.io/AIMORAResources/api/) · [Release notes](CHANGELOG.md)

AIMORA is a **power system simulation platform** for investigating electrical transients, equipment behavior and converter controls. This package provides the engineering API. Use it to prepare study inputs, check a model’s assumptions and inspect time series and results.

## Set up a project

In Julia 1.10 or later, create a project environment and install the engineering package.

```julia
using Pkg
Pkg.activate("aimora-study")
Pkg.add(url="https://github.com/AIMORA-dev/AIMORA.jl")
using AIMORA
```

Use the [study guide](https://aimora-dev.github.io/AIMORAResources/getting-started/) to define the network, operating point, events and outputs. Keep the environment manifest with the study files.

## Find a study

Which calculations describe a line or cable? Query the public catalog after loading AIMORA.

```julia
studies = AIMORA.StudyCatalog.studies_by_domain(:lines)
ids = [string(s.id) for s in studies if s.status == :implemented]
println(join(sort(ids), ", "))
```

The catalog lists `cable_constants` for buried cables and `line_constants` for overhead lines. The query reads study definitions. To inspect an engineering result, [read the cable impedance scan](https://aimora-dev.github.io/AIMORAResources/generated/cable-scan/) or [explore capacitor bank switching](https://aimora-dev.github.io/switching/) in a browser.

## Activate and run a licensed study

`using AIMORA` loads the public package without signing in. A separate, licensed desktop installation supplies the production runtime. Windows, Linux and macOS integration is under test. Customer downloads remain on hold. After installing it, restart Julia and run the following from the folder containing your study.

```julia
using AIMORA
AIMORA.activate_license!()       # First activation on this device
AIMORA.run_licensed("study.jl")
```

Sign in to Center, check the matching code and accept the approved agreement. On Windows, if you already have a signed license file, use `AIMORA.activate_license!(file="aimora.lic")` instead. For subsequent studies, call only `run_licensed`. The study script should contain the calculation itself, with no passwords or activation calls.

After accepting a renewal in Center, run `AIMORA.activate_license!(renew=true)` to retain the same device binding, even if the previous term has ended. For a new agreement, use ordinary activation. Interactive launches check the installed license before starting. For batch jobs, activate in advance and set `AIMORA_UNATTENDED=1`.

The study can use the installed runtime project and Julia standard libraries. Packages from the calling project are unavailable in that process. Save the results to disk for plotting or post-processing in your original environment.

The public Julia session stays open. The study runs in a separate process that checks the license before reading the script. `solver_status()` describes the current process. It can still report `open_core` in the public session after successful device activation.

## Plan a calculation

| Task | Where to start |
| --- | --- |
| Select an equipment model | [Models](src/models/) · [Model reference](https://aimora-dev.github.io/AIMORAResources/model-reference/) |
| Check whether a study is available | [Study guide](https://aimora-dev.github.io/AIMORAResources/study-reference/) · [Study implementation](src/studies/) |
| Prepare project data, layouts and reports | [AIMORAPlatform](https://github.com/AIMORA-dev/AIMORAPlatform) |
| Review inputs and recorded results | [AIMORAResources](https://github.com/AIMORA-dev/AIMORAResources) |

Run `AIMORA.solver_status()` to inspect the active backend. A public installation supports model inspection, data preparation and validation. Production network simulations require the corresponding solver capability. Requests without one return an availability result or the documented capability error. [Research and industry access](https://github.com/AIMORA-dev/.github/blob/main/ACCESS.md) is arranged separately.

## Development and citation

[Contribution guide](CONTRIBUTING.md) · [Source checks](check.jl) · [Public tests](test/runtests.jl) · [Citation file](CITATION.cff)

Record the full engine commit, case revision, inputs and numerical settings with a study. The package version alone cannot distinguish development revisions.

## Using AI tools

AI tools and agents may help you learn AIMORA, run studies and build noncommercial projects. Commercial use, including commercial AI training, needs written permission. Keep license and attribution notices, and do not use AI to bypass activation or obtain the private solver. See the [AI use policy](https://github.com/AIMORA-dev/.github/blob/main/AI-USE.md).

## Licence

This repository's AIMORA-authored content is distributed under the PolyForm Noncommercial License 1.0.0. Research, education, personal study, public-interest noncommercial use, and other purposes permitted by that licence are free; commercial use requires a separate written agreement with Ahmed Elkholy. Contact AIMORA at https://aimora-access.ahmelkholy.workers.dev/contact. There is no licence key, telemetry, or technical feature restriction in this public package. Clearly identified third-party material retains its own terms, and copies received under an earlier licence retain those prior grants.

## Cooperative simulation runs

<details>
<summary>Advanced workflow for installations with a compatible backend</summary>

The following fragment assumes a prepared circuit, a working directory and the required project signatures. Check [study availability](https://aimora-dev.github.io/AIMORAResources/generated/availability/) before using it.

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

</details>
