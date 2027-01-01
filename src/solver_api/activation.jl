# The public package never loads the production image into an existing process.
# The separate customer installation verifies the license and owns solver execution.
function _customer_installation()
    default_root = Sys.isapple() ? "/Applications/aimora-studio.app/Contents/Resources/AIMORA" :
                   Sys.islinux() ? "/opt/aimora" : ""
    root = get(ENV, "AIMORA_RUNTIME_HOME", default_root)
    isabspath(root) ||
        error("Install the AIMORA runtime and restart Julia to load AIMORA_RUNTIME_HOME.")
    bin = joinpath(root, "runtime", "bin")
    exe = joinpath(bin, Sys.iswindows() ? "julia.exe" : "julia")
    image = joinpath(bin, Sys.iswindows() ? "aimora.dll" : Sys.isapple() ? "aimora.dylib" : "aimora.so")
    project = joinpath(root, "environment")
    assistant = joinpath(root, Sys.iswindows() ? "Activate.ps1" : "AIMORA")
    all(isfile, (exe, image, assistant, joinpath(project, "Project.toml"))) ||
        error("Incomplete AIMORA runtime. Check AIMORA_RUNTIME_HOME.")
    return (; exe, image, project, assistant)
end

_unattended() = haskey(ENV, "CI") || haskey(ENV, "AIMORA_UNATTENDED")

"""
    AIMORA.activate_license!(; file=nothing, renew=false)

Open the installed activation assistant. Match the code in Center and accept
the approved agreement, or on Windows import an already issued license using `file`.
The public Julia session stays open. Use `AIMORA.run_licensed` to launch a study.
"""
function activate_license!(; file::Union{Nothing,AbstractString}=nothing, renew::Bool=false)
    return _activate_installed(; file, renew)
end

function _activate_installed(; file=nothing, renew=false, ensure=false)
    _unattended() && error("Activate before starting an unattended job.")
    installation = _customer_installation()
    if !Sys.iswindows()
        file === nothing || throw(ArgumentError("Use browser activation on macOS and Linux."))
        mode = renew ? "renew" : ensure ? "ensure" : "activate"
        run(Cmd([installation.assistant, mode]))
        return nothing
    end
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
    localdir = Sys.iswindows() ? get(ENV, "LOCALAPPDATA", "") :
        joinpath(homedir(), Sys.isapple() ? "Library/Application Support" : ".local/share")
    isabspath(localdir) || error("User profile directory unavailable.")
    folder = joinpath(localdir, "AIMORA")
    if !_unattended() && (isinteractive() || stdin isa Base.TTY)
        _activate_installed(; ensure=true)
    elseif !isfile(joinpath(folder, "aimora.lic"))
        error("Run AIMORA.activate_license!() before this study.")
    end
    guard = joinpath(@__DIR__, "licensed_entry.jl")
    command = Cmd(String[installation.exe, "--startup-file=no", "--history-file=no",
        "--sysimage=" * installation.image, "--project=" * installation.project,
        "-L", guard, "--", abspath(script), args...])
    separator = Sys.iswindows() ? ";" : ":"
    run(addenv(command, "AIMORA_LICENSED_CHILD" => "1",
        "JULIA_DEPOT_PATH" => joinpath(folder, "depot") * separator,
        "JULIA_LOAD_PATH" => "@" * separator * "@stdlib"))
    return nothing
end
