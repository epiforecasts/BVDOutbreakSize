# Fit and cache every model from the registry in one parallel pass, for a
# local full build. Mirrors the per-fit CI matrix (`docs/fits/one.jl`) but runs
# the whole registry through `fit_parallel`, writing each chain into the
# content-addressed cache (`BVD_FIT_CACHE`). Run this before
# `docs/make.jl`/`task docs`, which then render from the cache instead of
# refitting. Uses the same `docs/` environment as the render, so the chains are
# serialized and deserialized under identical package versions.
#
#   julia -t auto --project=docs docs/fits/all.jl
#
# `fit_parallel` runs `threads ÷ chains` fits at once, each keeping `chains`
# threads for its own chains, so a single-thread process fits the registry one
# model at a time. `task fit-all` passes
# `JULIA_NUM_THREADS` when it is set and `auto` otherwise, so setting that
# variable caps the fan-out on a shared box.
#
# Set `BVD_FIT_CACHE` to choose the cache directory (default `logs/fit_cache`),
# `BVD_REFIT=all` to ignore existing cache entries, and `BVD_RUN_SENSITIVITY`
# to include the sensitivity re-fits.
#
# The fits run in two passes: the base fits first, then the dependent fits
# that meld from a cached parent (the health-zone fits from the joints).
# `BVD_FIT_STAGE=base` or `dependent` runs one pass only; the dependent pass
# needs its parents already cached.
using Pkg: Pkg
Pkg.instantiate()

using BVDOutbreakSize
include(joinpath(@__DIR__, "registry.jl"))

const CACHE = fit_cache_dir()
const REFIT = lowercase(strip(get(ENV, "BVD_REFIT", ""))) in ("all", "true", "1")
const STAGE = fit_stage_env(:all)

obs = load_observations()
specs = build_fit_specs(obs; cache_dir = CACHE)
stages = STAGE === :all ? (:base, :dependent) : (STAGE,)
for stage in stages
    stage_specs = stage_fit_specs(specs, stage)
    n = length(stage_specs)
    @info "Fitting $n $stage models into the cache" cache = CACHE refit = REFIT threads = Threads.nthreads()
    fit_parallel(
        [
            () -> fit_or_load(
                fit_key(s.id; cache_dir = CACHE), s.thunk;
                cache_dir = CACHE, refit = REFIT
            ) for s in stage_specs
        ]
    )
end
@info "All fits cached" cache = CACHE stages = stages
