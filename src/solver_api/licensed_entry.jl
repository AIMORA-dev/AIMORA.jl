# Loaded only by run_licensed in the child process, before any user script.
using AIMORA
AIMORA.require_solver()
get(AIMORA.backend_metadata(), :licensed_runtime, false) === true ||
    error("Select a licensed AIMORA installation before starting this study.")
