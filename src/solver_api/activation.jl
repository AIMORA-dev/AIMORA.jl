# The public package never loads the production image into an existing process.
# The separate customer installation verifies the license and owns solver execution.
function _customer_installation()
    Sys.iswindows() && Sys.ARCH === :x86_64 ||
        error("Production activation requires the installed Windows x64 runtime.")
    root = get(ENV, "AIMORA_RUNTIME_HOME", "")
    isabspath(root) ||
        error("Install the AIMORA runtime and restart Julia to load AIMORA_RUNTIME_HOME.")
    bin = joinpath(root, "runtime", "bin")
    exe = joinpath(bin, "julia.exe")
    image = joinpath(bin, "aimora.dll")
    project = joinpath(root, "environment")
    assistant = joinpath(root, "Activate.ps1")
    all(isfile, (exe, image, assistant, joinpath(project, "Project.toml"))) ||
        error("Incomplete AIMORA runtime. Check AIMORA_RUNTIME_HOME.")
    return (; exe, image, project, assistant)
end

_unattended() = haskey(ENV, "CI") || haskey(ENV, "AIMORA_UNATTENDED")

"""
    AIMORA.activate_license!(; file=nothing, renew=false)

Open the signed Windows activation assistant. Match the code in Center and accept
the approved agreement, or import an already issued license using `file`.
The public Julia session stays open. Use `AIMORA.run_licensed` to launch a study.
"""
function activate_license!(; file::Union{Nothing,AbstractString}=nothing, renew::Bool=false)
    return _activate_windows(; file, renew)
end

function _activate_windows(; file=nothing, renew=false, ensure=false)
    _unattended() && error("Activate before starting an unattended job.")
    installation = _customer_installation()
    system = get(ENV, "SystemRoot", "")
    isabspath(system) || error("Windows system directory unavailable.")
    shell = joinpath(system, "System32", "WindowsPowerShell", "v1.0", "powershell.exe")
    args = [shell, "-NoProfile", "-ExecutionPolicy", "AllSigned", "-File", installation.assistant]
    if file !== nothing
        isfile(file) || throw(ArgumentError("Choose an existing license file."))
        append!(args, ["-LicensePath", abspath(file)])
    end
    ensure && push!(args, "-Ensure")
    renew && push!(args, "-Renew")
    run(Cmd(args))
    return nothing
end

"""
    AIMORA.run_licensed(script, args...)

Run a Julia study in the installed production runtime. The runtime verifies
access before the script starts. Returns nothing on success and throws on failure.
"""
function run_licensed(script::AbstractString, args::AbstractString...)
    isfile(script) && endswith(lowercase(script), ".jl") ||
        throw(ArgumentError("Choose an existing Julia study file."))
    get(ENV, "AIMORA_LICENSED_CHILD", "") == "1" &&
        error("Call study functions directly inside the licensed script.")
    installation = _customer_installation()
    localdir = get(ENV, "LOCALAPPDATA", "")
    isabspath(localdir) || error("Windows profile directory unavailable.")
    folder = joinpath(localdir, "AIMORA")
    if !_unattended() && (isinteractive() || stdin isa Base.TTY)
        _activate_windows(; ensure=true)
    elseif !isfile(joinpath(folder, "aimora.lic"))
        error("Run AIMORA.activate_license!() before this study.")
    end
    guard = joinpath(@__DIR__, "licensed_entry.jl")
    command = Cmd(String[installation.exe, "--startup-file=no", "--history-file=no",
        "--sysimage=" * installation.image, "--project=" * installation.project,
        "-L", guard, "--", abspath(script), args...])
    run(addenv(command, "AIMORA_LICENSED_CHILD" => "1",
        "JULIA_DEPOT_PATH" => joinpath(folder, "depot") * ";",
        "JULIA_LOAD_PATH" => "@;@stdlib"))
    return nothing
end
