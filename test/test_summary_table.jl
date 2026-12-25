## Tests for summary_table: builds a DataFrame with one row per
## parameter and the documented quantile columns. We sample from
## Prior() on a trivial Turing model so the test does not depend on
## NUTS warm-up.

@testitem "summary_table returns expected columns and rows" tags = [:slow] begin
    using DataFrames: DataFrame, nrow
    using Distributions: Normal
    using Turing: @model, sample, Prior
    import FlexiChains
    using BVDOutbreakSize: summary_table

    ## kept: summary_table only needs two named parameters with sensible
    ## quantiles; the real models drag in BVD-specific structure that the
    ## test does not need.
    @model function _summary_model()
        a ~ Normal(0.0, 1.0)
        b ~ Normal(2.0, 0.5)
    end

    chn = sample(
        _summary_model(), Prior(), 200;
        chain_type = FlexiChains.VNChain, progress = false
    )
    params = [:a, :b]
    df = summary_table(chn, params)

    @test df isa DataFrame
    @test names(df) ==
        [
        "Quantity", "Lower 90%", "Lower 60%", "Lower 30%",
        "Upper 30%", "Upper 60%", "Upper 90%",
    ]
    @test nrow(df) == length(params)
    @test df[!, "Quantity"] == ["a", "b"]

    # Each row's quantile columns are monotone (an internal sanity
    # check that the rounded entries still respect the ordering).
    for r in eachrow(df)
        @test r["Lower 90%"] <= r["Lower 60%"] <= r["Lower 30%"]
        @test r["Upper 30%"] <= r["Upper 60%"] <= r["Upper 90%"]
        @test r["Lower 30%"] <= r["Upper 30%"]
    end
end

## `doubling_time = log(2) / r` is unbounded at zero growth, so quantiling
## its own draws returns endpoints that bound nothing once the posterior for
## `r` spans zero. The row is built from `r`'s interval instead.

@testitem "summary_table maps doubling_time through r's interval" tags = [
    :slow,
] begin
    using DataFrames: DataFrame
    using Distributions: Normal
    using Statistics: quantile
    using Turing: @model, sample, Prior
    import FlexiChains
    using BVDOutbreakSize: summary_table, posterior_summary

    ## An `r` centred on zero is the case the direct quantiles get wrong.
    @model function _growth_model()
        r ~ Normal(0.0, 0.02)
        doubling_time := log(2) / r
    end

    chn = sample(
        _growth_model(), Prior(), 2000;
        chain_type = FlexiChains.VNChain, progress = false
    )
    df = summary_table(chn, [:r, :doubling_time])
    row = df[2, :]
    @test row["Quantity"] == "doubling_time"

    ## Every endpoint is the image of the matching quantile of `r`.
    r_draws = vec(Array(chn[:r]))
    for (col, p) in [
            ("Lower 90%", 0.05), ("Lower 60%", 0.2),
            ("Lower 30%", 0.35), ("Upper 30%", 0.65),
            ("Upper 60%", 0.8), ("Upper 90%", 0.95),
        ]
        @test row[col] == round(log(2) / quantile(r_draws, p); digits = 2)
    end

    ## Ordering is induced by `r`, so the row runs from the fastest decline
    ## through the zero-growth pole to the fastest growth and is not sorted.
    @test row["Lower 90%"] < 0 < row["Upper 90%"]
    @test abs(row["Lower 30%"]) > abs(row["Lower 90%"])
    @test row["Upper 30%"] > row["Upper 90%"]

    ## Quantiling doubling_time's own draws puts a large negative number at
    ## the low end when r spans zero, so the mapped row must differ from it.
    direct = posterior_summary(vec(Array(chn[:doubling_time])))
    @test round(direct.lo90; digits = 2) != row["Lower 90%"]
end

@testitem "summary_table falls back when the source is absent" tags = [
    :slow,
] begin
    using Distributions: Normal
    using Turing: @model, sample, Prior
    import FlexiChains
    using BVDOutbreakSize: summary_table

    ## A chain carrying the derived quantity but not `r` still summarises.
    @model function _no_r_model()
        doubling_time ~ Normal(30.0, 5.0)
    end

    chn = sample(
        _no_r_model(), Prior(), 200;
        chain_type = FlexiChains.VNChain, progress = false
    )
    df = summary_table(chn, [:doubling_time])
    @test df[1, "Lower 90%"] <= df[1, "Upper 90%"]
end

## With a one-signed growth rate the transform is strictly decreasing, so
## the row is ordered by growth rate and runs from the longest doubling time
## to the shortest.

@testitem "summary_table orders doubling_time by r when r is one-signed" tags = [
    :slow,
] begin
    using Statistics: quantile
    using Distributions: Normal, truncated
    using Turing: @model, sample, Prior
    import FlexiChains
    using BVDOutbreakSize: summary_table

    @model function _positive_growth()
        r ~ truncated(Normal(0.05, 0.01); lower = 0.005)
        doubling_time := log(2) / r
    end

    chn = sample(
        _positive_growth(), Prior(), 2000;
        chain_type = FlexiChains.VNChain, progress = false
    )
    df = summary_table(chn, [:r, :doubling_time])
    row = df[2, :]

    r_draws = vec(Array(chn[:r]))
    for (col, p) in [("Lower 90%", 0.05), ("Upper 90%", 0.95)]
        @test row[col] == round(log(2) / quantile(r_draws, p); digits = 2)
    end

    ## Every value is a positive doubling time, and the slowest growth sits
    ## in the Lower column because the row is ordered by growth rate.
    @test row["Lower 90%"] > row["Upper 90%"] > 0
    @test row["Lower 30%"] > row["Upper 30%"] > 0
end

@testsnippet PatchHeadlineDraws begin
    using Random: MersenneTwister
    using BVDOutbreakSize: PROVINCE_LABELS

    rng = MersenneTwister(7)
    nd = 400
    np = 3
    ndays = 10
    draws(centre, sd) = [centre .+ sd .* randn(rng, np) for _ in 1:nd]
    base = (;
        C_T_patch = draws([900.0, 300.0, 80.0], 20.0),
        R_T_patch = draws([1.2, 0.9, 0.7], 0.05),
    )
    full = (;
        base...,
        CFR_patch = draws([0.4, 0.3, 0.2], 0.01),
        province_ascertainment = draws([1.4, 0.8, 0.6], 0.05),
        ## One import a day into every patch, flattened patch-fastest.
        importation_patch = [ones(np * ndays) for _ in 1:nd],
    )
end

@testitem "patch_headline tabulates the provinces" setup = [
    PatchHeadlineDraws,
] begin
    using Markdown
    using BVDOutbreakSize: patch_headline

    md = patch_headline(base, np)
    rows = filter(startswith("| "), split(md, "\n"))
    ## A header, a separator and one row per province.
    @test length(rows) == np + 2
    @test occursin("Share of infections (%)", rows[1])
    @test occursin("R at the cut-off | P(R > 1)", rows[1])
    @test !occursin("CFR", rows[1])
    @test !occursin("ascertainment", rows[1])
    @test !occursin("median", md)
    for p in 1:np
        @test startswith(rows[p + 2], "| $(PROVINCE_LABELS[p]) | ")
    end
    ## The reproduction number is given for every province, with the
    ## probability it is above one read from the draws.
    @test occursin(r"\| Ituri \| \d+–\d+ \| [\d.]+–[\d.]+ \| over 99% \|", md)
    @test occursin(r"\| Haut-Uele \| .* \| under 1% \|", md)
    ## Ituri, the largest in every draw, is named as carrying the most.
    @test occursin(
        "Ituri has the most infections with probability over 99%", md
    )
    @test occursin("1 of 3 provinces is more likely than not", md)
    ## Both callers parse the markdown, so the table must parse as one.
    content = Markdown.parse(md).content
    @test length(content) == 2
    @test content[1] isa Markdown.Table
    @test content[2] isa Markdown.Paragraph

    ## The optional columns appear only when the chain carries them.
    fmd = patch_headline(full, np)
    frows = filter(startswith("| "), split(fmd, "\n"))
    @test occursin("CFR (%)", frows[1])
    @test occursin("Relative ascertainment", frows[1])
    ## Ituri's case-fatality ratio and ascertainment close its row.
    @test occursin(r"\| 3\d\.\d–4\d\.\d \| [\d.]+–[\d.]+ \|$", frows[3])
    ## Thirty imports against about 1 280 infections.
    @test occursin(r"another province make up 2\.\d–2\.\d%", fmd)
    @test Markdown.parse(fmd).content[1] isa Markdown.Table

    @test_throws ErrorException patch_headline((; base.C_T_patch), np)
end

@testitem "joint_log_rt_draws pairs national and province draws" setup = [
    PatchHeadlineDraws,
] begin
    using Dates: Date
    using DataFrames: nrow, names
    using BVDOutbreakSize: joint_log_rt_draws, PROVINCE_NAMES

    chn = (; base..., R_T = [1.0 + 0.001 * i for i in 1:nd])
    cutoff = Date(2026, 12, 21)
    df = joint_log_rt_draws(chn, np; as_of = cutoff)

    @test names(df) == ["draw", "patch", "as_of", "log_rt"]
    @test nrow(df) == (np + 1) * nd
    @test unique(df.patch) == ["national"; PROVINCE_NAMES[1:np]]
    @test all(==(cutoff), df.as_of)
    ## Every patch carries each draw once, and the row for draw `i` of
    ## patch `p` holds the log of that draw's value.
    for (j, patch) in enumerate(unique(df.patch))
        rows = df[df.patch .== patch, :]
        @test rows.draw == 1:nd
        truth = j == 1 ? chn.R_T : [v[j - 1] for v in chn.R_T_patch]
        @test rows.log_rt == log.(truth)
    end
    ## More patches than names are capped at the names given.
    @test nrow(
        joint_log_rt_draws(chn, np; as_of = cutoff, patch_names = ["a"])
    ) == 2 * nd
end

@testitem "patch_headline reads importation for the requested patches only" setup = [
    PatchHeadlineDraws,
] begin
    using BVDOutbreakSize: patch_headline

    ## One import a day into the first two patches and a hundred into the
    ## third, flattened patch-fastest.
    skewed = (;
        base...,
        importation_patch = [
            repeat([1.0, 1.0, 100.0], ndays) for _ in 1:nd
        ],
    )
    ## Twenty imports against about 1 200 infections in the first two
    ## patches. Summing the third patch's imports would give over 80%.
    md = patch_headline(skewed, 2)
    @test occursin(r"another province make up 1\.\d–1\.\d%", md)
    ## An importation vector that is not a whole number of days of the
    ## chain's patches is an error rather than a silent misread.
    bad = (; base..., importation_patch = [ones(3 * ndays + 1) for _ in 1:nd])
    @test_throws ErrorException patch_headline(bad, np)
end

@testitem "median_interval_text reads as plain words" begin
    using BVDOutbreakSize: median_interval_text

    draws = collect(0.0:100.0)
    @test median_interval_text(draws) ==
        "about 50 (90% credible interval 5 to 95)"
    @test median_interval_text(draws ./ 100; digits = 2) ==
        "about 0.50 (90% credible interval 0.05 to 0.95)"
    ## Decimals are padded, so a reproduction number reads 0.80, not 0.8.
    @test median_interval_text(fill(0.8, 10); digits = 2) ==
        "about 0.80 (90% credible interval 0.80 to 0.80)"
    ## A share reads as a percentage through the same phrase.
    @test median_interval_text(draws ./ 100; scale = 100, suffix = "%") ==
        "about 50% (90% credible interval 5% to 95%)"
end

@testitem "province_forecast_headline compares the provinces draw by draw" begin
    using DataFrames: DataFrame
    using BVDOutbreakSize: province_forecast_headline, PROVINCE_LABELS

    ## Province 1 always projects the most cases, province 2 always has R
    ## above one, and province 3 always fills its beds.
    nd = 100
    fc = DataFrame(
        patch = repeat(1:3; inner = nd),
        province = repeat(PROVINCE_LABELS[1:3]; inner = nd),
        draw = repeat(1:nd; outer = 3),
        confirmed_new = vcat(fill(50.0, nd), fill(10.0, nd), fill(1.0, nd)),
        rt_forecast = vcat(fill(0.8, nd), fill(1.3, nd), fill(0.9, nd)),
        isolation_level = vcat(fill(20.0, nd), fill(5.0, nd), fill(12.0, nd)),
        bed_capacity = vcat(fill(40.0, nd), fill(10.0, nd), fill(10.0, nd))
    )
    md = province_forecast_headline(fc; n_patches = 3)
    @test occursin("| Province |", md)
    @test occursin("P(R > 1)", md)
    @test occursin("**Most new confirmed cases:** $(PROVINCE_LABELS[1])", md)
    @test occursin("1 of 3 provinces are more likely than not to be growing ($(PROVINCE_LABELS[2]))", md)
    @test occursin("**Beds full at T+7:** $(PROVINCE_LABELS[3]) is", md)
end

@testitem "province_summary_table gives infections, R and recent cases" setup = [
    PatchHeadlineDraws,
] begin
    using Markdown
    using BVDOutbreakSize: province_summary_table

    md = province_summary_table(base, np; recent_cases = [12, 3, 0])
    rows = filter(startswith("| "), split(md, "\n"))
    @test length(rows) == np + 2
    @test occursin(
        "| Province | Infections to date | R at the cut-off | " *
            "Confirmed cases, latest week |", rows[1]
    )
    @test occursin(r"^\| Ituri \| 8\d\d–9\d\d \| 1\.\d+–1\.\d+ \| 12 \|$", rows[3])
    @test endswith(rows[5], "| 0 |")
    @test Markdown.parse(md).content[1] isa Markdown.Table
    ## Without recent cases the column is left out.
    @test !occursin("latest week", province_summary_table(base, np))
    @test_throws ArgumentError province_summary_table(
        base, np; recent_cases = [1, 2]
    )
end
