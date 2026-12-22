## Tests for the content-addressed fit cache (`docs/fits/cache.jl`): a cache
## hit reuses the serialised result, a miss (or forced refit) runs the thunk,
## and the content hash changes when the inputs change.

@testitem "fit_or_load caches, reuses and refits" tags = [:quality] begin
    include(joinpath(@__DIR__, "..", "docs", "fits", "cache.jl"))

    dir = mktempdir()
    calls = Ref(0)
    thunk = () -> (calls[] += 1; (payload = "chain", n = 42))
    key = "demo__" * content_hash([@__FILE__]; extra = "settings")

    r1 = fit_or_load(key, thunk; cache_dir = dir)                # miss → fit
    r2 = fit_or_load(key, thunk; cache_dir = dir)                # hit → load
    r3 = fit_or_load(key, thunk; cache_dir = dir, refit = true)  # forced refit

    @test calls[] == 2                     # fit once + forced refit once
    @test r1 == r2 == r3
    @test isfile(joinpath(dir, key * ".jls"))
end

@testitem "fit_or_load strict mode errors on a miss instead of fitting" tags = [
    :quality,
] begin
    include(joinpath(@__DIR__, "..", "docs", "fits", "cache.jl"))

    dir = mktempdir()
    calls = Ref(0)
    thunk = () -> (calls[] += 1; (payload = "chain", n = 42))
    key = "demo__" * content_hash([@__FILE__]; extra = "strict")

    ## A strict miss must throw (naming the key and dir) and never run the
    ## thunk, so a render can fail fast rather than silently refit the whole
    ## report.
    @test_throws Exception fit_or_load(
        key, thunk; cache_dir = dir, strict = true
    )
    @test calls[] == 0
    @test !isfile(joinpath(dir, key * ".jls"))

    ## Once the fit exists, strict mode loads it like a normal hit.
    fit_or_load(key, thunk; cache_dir = dir)      # populate (non-strict miss)
    r = fit_or_load(key, thunk; cache_dir = dir, strict = true)
    @test r == (payload = "chain", n = 42)
    @test calls[] == 1                            # only the populating fit ran
end

@testitem "every score_releases overlay is excluded from the fit hash" tags = [
    :quality,
] begin
    include(joinpath(@__DIR__, "..", "docs", "fits", "registry.jl"))

    ## score_releases.jl runs in the render job (before rendering) and writes
    ## overlay CSVs into data/. Every such file must be in FIT_DATA_EXCLUDE, or
    ## the render's data-dir hash diverges from the fit matrix's, every fit key
    ## changes, and the render misses the whole cache (a 2h refit / strict-mode
    ## failure). Auto-derive the written files from the script so a new overlay
    ## that forgets the exclusion fails here instead of in CI.
    ## Matched on the script's own write path (`@__DIR__/../data/...`), not
    ## on any mention of the data directory: the script also reads a fit
    ## input from there (the digitised onset triangle), which must stay in
    ## the hash rather than be excluded from it.
    src = read(
        joinpath(@__DIR__, "..", "scripts", "score_releases.jl"), String
    )
    ## A write into a subdirectory of data/ is captured as its relative path
    ## and checked the way the hash checks it, by basename or directory.
    written = Set(
        joinpath(
            (
                x.captures[1]
                    for x in eachmatch(r"\"([\w.]+)\"", m.captures[1])
            )...
        )
            for m in eachmatch(
                r"@__DIR__,\s*\"\.\.\",\s*\"data\",\s*" *
                r"((?:\"\w+\",\s*)*\"[\w.]+\.csv\")",
                src
            )
    )
    @test length(written) >= 4  # guards against a silent regex miss
    @test joinpath("province", "forecast_overlay.csv") in written
    @test joinpath("province", "released_estimates.csv") in written
    @test joinpath("zone", "released_estimates.csv") in written
    for f in written
        @test _is_excluded(f, FIT_DATA_EXCLUDE)
    end
end

@testitem "content hash reflects inputs" tags = [:quality] begin
    include(joinpath(@__DIR__, "..", "docs", "fits", "cache.jl"))

    h = content_hash([@__FILE__]; extra = "a")
    @test length(h) == 16
    ## The extra settings string is part of the hash.
    @test content_hash([@__FILE__]; extra = "a") == h
    @test content_hash([@__FILE__]; extra = "b") != h
    ## A missing source file hashes deterministically (does not throw).
    @test content_hash(["/no/such/file"]; extra = "a") isa String
    @test file_sha256("/no/such/file") == "absent"

    ## A directory tree hashes order-independently and picks up changes.
    d = mktempdir()
    write(joinpath(d, "b.csv"), "2")
    write(joinpath(d, "a.csv"), "1")
    t1 = tree_sha256(d)
    write(joinpath(d, "a.csv"), "1x")
    @test tree_sha256(d) != t1
end

@testitem "content hash can exclude non-input data files" tags = [:quality] begin
    include(joinpath(@__DIR__, "..", "docs", "fits", "cache.jl"))

    ## Excluding a file removes it from the tree digest; a fit-input CSV still
    ## contributes. This mirrors `fit_content_hash` ignoring the published
    ## `released_estimates.csv` overlay while genuine data changes still refit.
    d = mktempdir()
    write(joinpath(d, "observations.csv"), "1")
    write(joinpath(d, "released_estimates.csv"), "overlay")
    excl = ("released_estimates.csv",)

    ## The overlay is not part of the excluded digest.
    t_full = tree_sha256(d)
    t_excl = tree_sha256(d; exclude = excl)
    @test t_full != t_excl

    ## Changing the excluded file leaves the excluded digest unchanged.
    write(joinpath(d, "released_estimates.csv"), "overlay-v2")
    @test tree_sha256(d; exclude = excl) == t_excl

    ## Changing a fit-input file still changes the excluded digest.
    write(joinpath(d, "observations.csv"), "2")
    @test tree_sha256(d; exclude = excl) != t_excl

    ## The same guarantees hold through `content_hash`'s `data_exclude`.
    src = [@__FILE__]
    h = content_hash(src; data_dir = d, data_exclude = excl)
    write(joinpath(d, "released_estimates.csv"), "overlay-v3")
    @test content_hash(src; data_dir = d, data_exclude = excl) == h
    write(joinpath(d, "observations.csv"), "3")
    @test content_hash(src; data_dir = d, data_exclude = excl) != h
end

@testitem "the observation manifest enters the fit hash" tags = [:quality] begin
    include(joinpath(@__DIR__, "..", "docs", "fits", "registry.jl"))

    ## `data/observations.toml` is the single source of truth for every
    ## observation the model conditions on. A data update can touch it alone
    ## and change no hashed CSV, so a digest over `*.csv` only would keep
    ## serving cached fits after the data changed.
    d = mktempdir()
    write(joinpath(d, "observations.toml"), "cases = 1\n")
    write(joinpath(d, "onset_curve_scanned.csv"), "day,count\n1,1\n")
    h = tree_sha256(d; exclude = FIT_DATA_EXCLUDE)

    write(joinpath(d, "observations.toml"), "cases = 2\n")
    @test tree_sha256(d; exclude = FIT_DATA_EXCLUDE) != h

    ## The same holds for the manifest the repository ships, not just for a
    ## file of that name: the real data directory hashes differently with it
    ## excluded, so it is part of the real fit key.
    data_dir = joinpath(_PKG, "data")
    @test tree_sha256(data_dir; exclude = FIT_DATA_EXCLUDE) !=
        tree_sha256(
        data_dir;
        exclude = (FIT_DATA_EXCLUDE..., "observations.toml")
    )
end

@testitem "the fit hash skips excluded directories" tags = [:quality] begin
    include(joinpath(@__DIR__, "..", "docs", "fits", "cache.jl"))

    ## An exclude entry naming a directory drops everything under it. That is
    ## what keeps the situation report PDFs out of the key: they are the
    ## source the scans are taken from rather than something the model reads,
    ## and they are 230 MB to hash.
    d = mktempdir()
    mkpath(joinpath(d, "sitrep_pdfs"))
    write(joinpath(d, "observations.toml"), "cases = 1\n")
    write(joinpath(d, "sitrep_pdfs", "059.pdf"), "pdf bytes")
    h = tree_sha256(d; exclude = ("sitrep_pdfs",))

    write(joinpath(d, "sitrep_pdfs", "060.pdf"), "more pdf bytes")
    @test tree_sha256(d; exclude = ("sitrep_pdfs",)) == h

    ## Without the exclusion the same directory contributes.
    @test tree_sha256(d) != h
end

@testitem "validation fits follow the reporting status" tags = [:quality] begin
    using Dates
    using Dates: Date, Day

    include(joinpath(@__DIR__, "..", "docs", "fits", "registry.jl"))

    ## The validation panels take the still-reported streams, so a stream the
    ## situation reports have stopped updating must not be fitted at all: its
    ## fit feeds an overlay that is filtered out, and each one is a NUTS fit
    ## a docs build runs serially.
    cutoff = Date(2026, 7, 15)
    n = 60
    day(d) = n - Dates.value(cutoff - d)
    live = (; days = [day(cutoff - Day(1))], counts = [10.0])
    stale = (; days = [day(cutoff - Day(60))], counts = [10.0])
    obs = (;
        cutoff = cutoff, n = n,
        reported_history = stale, deaths_history = stale,
        confirmed_history = live, confirmed_deaths_history = live,
        isolation_history = live,
    )

    @test validation_stream_ids(obs) ==
        ("confirmed", "confirmed_deaths", "treatment")

    ## A stream that starts being reported again comes back on its own.
    revived = merge(obs, (; reported_history = live))
    @test "cases" in validation_stream_ids(revived)

    ## Every id names a single-stream fit the registry can build.
    ids = fit_ids(load_observations(); run_sensitivity = false)
    for sid in validation_stream_ids(load_observations())
        @test "frozen_validation_$sid" in ids
        @test sid in ids
    end
end

@testitem "dependent fits follow their parents in the registry" tags = [
    :quality,
] begin
    include(joinpath(@__DIR__, "..", "docs", "fits", "registry.jl"))

    obs = load_observations()
    specs = build_fit_specs(obs; run_sensitivity = true)

    ## Every parent a spec names is listed before it. Only a dependent spec
    ## carries a `needs` field; a base spec reads back as an empty list.
    seen = String[]
    for s in specs
        @test fit_needs(s) isa Vector{String}
        for parent in fit_needs(s)
            @test parent in seen
        end
        push!(seen, s.id)
    end
    @test isempty(fit_needs((; id = "base", kind = :chain)))
    @test validate_fit_specs(specs) === specs
    @test_throws Exception validate_fit_specs(
        [
            (; id = "child", needs = ["parent"]),
            (; id = "parent"),
        ]
    )

    ## The health-zone fits are the dependent stage and nothing else is.
    base = base_fit_ids(obs; run_sensitivity = true)
    dependent = dependent_fit_ids(obs; run_sensitivity = true)
    @test dependent == ["local", "local_frozen_validation"]
    @test dependent_fit_ids(obs; run_sensitivity = false) ==
        ["local", "local_frozen_validation"]
    @test "joint" in base
    @test "frozen_validation" in base
    @test isempty(intersect(base, dependent))
    @test sort(vcat(base, dependent)) ==
        sort(fit_ids(obs; run_sensitivity = true))
    @test fit_ids(obs; run_sensitivity = true, stage = :base) == base
    @test fit_ids(obs; run_sensitivity = true, stage = :dependent) ==
        dependent
    @test_throws Exception fit_ids(obs; stage = :nonsense)

    ## `BVD_FIT_STAGE` picks the stage for list.jl and all.jl.
    withenv("BVD_FIT_STAGE" => nothing) do
        @test fit_stage_env(:base) === :base
        @test fit_stage_env(:all) === :all
    end
    withenv("BVD_FIT_STAGE" => "dependent") do
        @test fit_stage_env(:base) === :dependent
    end
    withenv("BVD_FIT_STAGE" => "later") do
        @test_throws Exception fit_stage_env(:base)
    end

    ## The CI groups partition the same specs, and `zone` is exactly the
    ## dependent stage, so `list.jl --groups` and `BVD_FIT_STAGE` cannot
    ## disagree about which fits need a cached parent.
    groups = Dict(
        g => [s.id for s in specs if fit_group(s) == g]
            for g in FIT_GROUPS
    )
    @test groups["zone"] == dependent
    @test sort(reduce(vcat, values(groups))) == sort(
        fit_ids(
            obs; run_sensitivity = true
        )
    )
    @test groups["joint"] == ["joint", "sens_no_patches"]
    @test "frozen_validation" in groups["frozen"]
    ## Each May cut-off carries its confirmed and confirmed-deaths
    ## single-stream fits beside the frozen joint, in the same CI group, and
    ## each builds its own stream's model from the observations frozen at
    ## that cut-off.
    spec_of(id) = specs[findfirst(s -> s.id == id, specs)]
    for c in default_frozen_cutoffs(), sid in FROZEN_CUTOFF_STREAM_FITS
        @test "frozen_$(c)_$sid" in groups["frozen"]
        @test spec_of("frozen_$(c)_$sid").kind === :frozen
    end
    c = first(default_frozen_cutoffs())
    frozen_n = freeze_observations(c).n
    @test frozen_n < obs.n
    for (sid, f) in (
            ("confirmed", BVDOutbreakSize.confirmed_only_model),
            ("confirmed_deaths", BVDOutbreakSize.confirmed_deaths_only_model),
        )
        m = spec_of("frozen_$(c)_$sid").model()
        @test m.f === f
        @test m.args.n == frozen_n
    end
    @test all(startswith("sens_"), groups["sensitivity"])
end

@testitem "dependent thunks load their parent from the cache" tags = [
    :quality,
] begin
    using Dates: Date

    include(joinpath(@__DIR__, "..", "docs", "fits", "registry.jl"))

    obs = load_observations()
    dir = mktempdir()
    calls = Any[]
    ## A stand-in for `BVDOutbreakSize.fit_zone`, recording what it was
    ## handed and returning a fake chain.
    fake_zone = (parent, o; kwargs...) -> begin
        push!(calls, (; parent, o, kwargs...))
        (; zone = "chain", from = parent)
    end
    specs = build_fit_specs(
        obs; run_sensitivity = true,
        zone_fitter = fake_zone, cache_dir = dir
    )
    spec(id) = specs[findfirst(s -> s.id == id, specs)]

    withenv(
        "BVD_FIT_LOG" => "none", "BVD_ZONE_SAMPLES" => nothing,
        "BVD_ZONE_WARMUP" => nothing
    ) do
        ## A missing parent is a strict cache miss, not a refit: the zone
        ## fitter must not run.
        miss(thunk) =
        try
            thunk()
            nothing
        catch err
            err
        end
        for id in ("local", "local_frozen_validation")
            err = miss(spec(id).thunk)
            @test err isa ErrorException
            @test occursin("MISS", err.msg)
        end
        @test isempty(calls)

        ## A fake headline under the joint's own key reaches the zone fitter
        ## with the current observations and the joint's sampler settings.
        fake_joint = (; payload = "joint chain")
        fit_or_load(fit_key("joint"), () -> fake_joint; cache_dir = dir)
        r = spec("local").thunk()
        @test r == (; zone = "chain", from = fake_joint)
        @test length(calls) == 1
        c = calls[1]
        @test c.parent == fake_joint
        @test c.o === obs
        @test (; c.samples, c.n_adapts, c.target_accept, c.max_depth) ==
            joint_sampler_args()
        @test c.chains == 2
        @test c.callback === nothing

        ## The draw counts and both fit keys follow the joint overrides, so a
        ## zone chain melded from one joint is never served for another.
        joint_key, zone_key = fit_key("joint"), fit_key("local")
        withenv("BVD_JOINT_SAMPLES" => "50", "BVD_JOINT_WARMUP" => "25") do
            @test fit_key("joint") != joint_key
            @test fit_key("local") != zone_key
            fit_or_load(fit_key("joint"), () -> fake_joint; cache_dir = dir)
            spec("local").thunk()
        end
        @test calls[2].samples == 50
        @test calls[2].n_adapts == 25

        ## The frozen dependent melds from the frozen parent's chain on that
        ## parent's observations and returns the `(; cutoff, o, chn)` shape.
        frozen_o = (; n = 42, cutoff = Date(2026, 9, 1))
        fake_frozen = (;
            cutoff = frozen_o.cutoff, o = frozen_o,
            chn = (; payload = "frozen chain"),
        )
        fit_or_load(
            fit_key("frozen_validation"), () -> fake_frozen;
            cache_dir = dir
        )
        f = spec("local_frozen_validation").thunk()
        @test keys(f) == (:cutoff, :o, :chn)
        @test f.cutoff == frozen_o.cutoff
        @test f.o == frozen_o
        @test f.chn == (; zone = "chain", from = fake_frozen.chn)
        @test calls[3].parent == fake_frozen.chn
        @test calls[3].o == frozen_o
    end

    ## Without an injected fitter the package function is looked up when the
    ## thunk runs.
    lazy = build_fit_specs(obs; run_sensitivity = false, cache_dir = dir)
    @test any(s -> s.id == "local", lazy)
    @test default_zone_fitter() === BVDOutbreakSize.fit_zone
end

@testitem "a zone fit is keyed on the parent fit it was made from" tags = [
    :quality,
] begin
    include(joinpath(@__DIR__, "..", "docs", "fits", "registry.jl"))

    save(dir, id, x) = fit_or_load(
        fit_key(id; cache_dir = dir), () -> x; cache_dir = dir, refit = true
    )
    load(dir, id) = fit_or_load(
        fit_key(id; cache_dir = dir), () -> error("fitted");
        cache_dir = dir, strict = true
    )
    failure(f) =
    try
        f()
        ""
    catch err
        err.msg
    end

    for (id, parent) in FIT_PARENTS
        dir, copy = mktempdir(), mktempdir()
        key() = fit_key(id; cache_dir = dir)
        label() = last(split(key(), "__"))
        @test endswith(key(), "__$parent-absent")
        ## The two parents hold as many draws as each other, so no length
        ## tells them apart.
        old, new = (; chn = [1.0, 2.0, 3.0]), (; chn = [1.0, 2.0, 4.0])
        save(dir, parent, old)
        parent_key, old_key, old_label = fit_key(parent), key(), label()
        save(dir, id, "zone fit")
        @test load(dir, id) == "zone fit"
        ## The same parent file elsewhere gives the same key.
        cp(
            joinpath(dir, parent_key * ".jls"),
            joinpath(copy, parent_key * ".jls")
        )
        @test fit_key(id; cache_dir = copy) == old_key

        ## A refitted parent keeps its own key and moves the zone fit's.
        save(dir, parent, new)
        @test fit_key(parent) == parent_key
        @test key() != old_key
        msg = failure(() -> load(dir, id))
        @test occursin("MISMATCH", msg)
        @test occursin(old_label, msg)
        @test occursin(label(), msg)

        ## With no fit from any parent it is a plain miss.
        rm(joinpath(dir, old_key * ".jls"))
        @test occursin("MISS for key", failure(() -> load(dir, id)))
    end

    ## Every fit that loads another is in `FIT_PARENTS`, and no other fit's
    ## key names a parent.
    specs = build_fit_specs(load_observations(); run_sensitivity = true)
    dependent = dependent_fit_specs(specs)
    @test Dict(s.id => only(fit_needs(s)) for s in dependent) == FIT_PARENTS
    @test all(s -> count("__", fit_key(s.id)) == 1, base_fit_specs(specs))
end
