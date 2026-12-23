#!/usr/bin/env julia
#
# Emit the `[province_isolation_history]`, `[province_bed_capacity_history]`
# and `[province_admissions_history]` blocks for data/observations.toml from
# the two reads of the per-province isolation occupancy, bed and admissions
# figures:
#
#   data/province_care_scanned.csv   scripts/scan_province_care.jl, deterministic
#   data/province_care_read.csv      an independent blind read of the same PDFs
#
# A cell enters the manifest when both reads carry it and agree, or when one
# read carries it and the other has no figure for that (SitRep, province).
# A cell the two reads disagree on stops the script, since it has to be
# settled against the PDF by hand and the disagreement recorded in the CSV.
# Table-era bed counts (to SitRep 080) come from the scan alone: the scan
# reads the printed `Nombre de lits` row, while the blind read's table-era bed
# figures are implied from the printed occupancy rate and the national
# `bed_capacity_history` already carries that derivation. The occupancy rates
# are reconciled like the other cells. Each bed entry is the province's
# effective beds that day (scripts/province_effective_beds.jl): the printed
# beds, or the rate-implied beds when the patients exceed the printed beds
# and the rate implies more. The patients are not a bed count, so a province
# can hold more patients than beds. The CSVs keep what was printed. SitReps with no
# row in data/insp_sitrep_scanned.csv have no report date and are skipped,
# as the laboratory scan skips them.
#
# A (SitRep, province) cell listed in `STALE` is left out of every block, so
# the province has no entry that day. It is for a care paragraph that repeats
# an earlier report's word for word, or says it carries the day before
# forward, which is a reporting gap and not a fresh figure. Both CSVs keep the printed values; only the
# manifest drops them. `MISPRINTED` cells, and province occupancy after the
# last national tile, are left out as data/README.md describes.
#
# Each block is sparse: one `[block.province]` sub-table per province with its
# own `dates` and `values`, since the reports print the figures for different
# provinces on different days. A province with no printed figure on a day has
# no entry. The three blocks are printed to stdout for pasting into the manifest,
# as scan_province_lab.jl does for the laboratory block.
#
# Usage:
#
#   julia --project=scripts scripts/province_care_manifest.jl [scan.csv] [read.csv]

using CSV
using DataFrames
using Dates
using TOML

include(joinpath(@__DIR__, "province_effective_beds.jl"))
include(joinpath(@__DIR__, "province_care_rules.jl"))

const ROOT = normpath(joinpath(@__DIR__, ".."))
const SCAN_CSV = length(ARGS) >= 1 ? ARGS[1] :
    joinpath(ROOT, "data", "province_care_scanned.csv")
const READ_CSV = length(ARGS) >= 2 ? ARGS[2] :
    joinpath(ROOT, "data", "province_care_read.csv")
const SITREP_CSV = joinpath(ROOT, "data", "insp_sitrep_scanned.csv")
const MANIFEST = joinpath(ROOT, "data", "observations.toml")
## Last SitRep of the occupation-table era; the prose era starts at 081.
const TABLE_ERA_END = 80

const KEYS = Dict(
    "Ituri" => "ituri", "Nord-Kivu" => "nord_kivu", "Sud-Kivu" => "sud_kivu",
    "Haut-Uele" => "haut_uele", "Haut-Uélé" => "haut_uele", "Tshopo" => "tshopo",
    "Bas-Uele" => "bas_uele", "Bas-Uélé" => "bas_uele",
    "Sud Ubangi" => "sud_ubangi", "Sud-Ubangi" => "sud_ubangi",
    "Nord Ubangi" => "nord_ubangi", "Nord-Ubangi" => "nord_ubangi",
)
## Care paragraphs that carry an earlier report's figures forward, left out
## of every block as stale carry-forwards. Each entry needs its reason and a
## matching line in data/README.md.
const STALE = Dict(
    ## Haut-Uélé's paragraph repeats SitRep 151's in full (45 patients, 169
    ## lits, 26,6 %), while Tableau 2 records its two deaths that day as
    ## community deaths. Decided by @seabbs on #1141.
    (152, "haut_uele") => "word-for-word repeat of SitRep 151",
    ## Haut-Uélé's paragraph says the day's data did not arrive and carries
    ## the day before forward: "les 29 patients hospitalisés de la veille
    ## sont reportés". Flagged for @seabbs on #1141.
    (159, "haut_uele") => "SitRep 158's 29 patients carried forward",
    ## Haut-Uélé's paragraph repeats SitRep 162's word for word, and its
    ## challenges say "les données de prise en charge ne sont pas remontées".
    (163, "haut_uele") => "word-for-word repeat of SitRep 162",
    ## Bas-Uélé's paragraph repeats SitRep 154's word for word ("3 patients
    ## restent en isolement, sans guérison ni décès notifié") on both days,
    ## while its laboratory bullet changes and SitRep 158's flows imply 27
    ## patients at the start of 19 October.
    (155, "bas_uele") => "word-for-word repeat of SitRep 154",
    (156, "bas_uele") => "word-for-word repeat of SitRep 154",
    ## Ituri's and Nord-Kivu's paragraphs repeat SitRep 175's census word for
    ## word (344 patients, "341 la veille"; 578 patients, "595 la veille",
    ## 394/434 lits), so their "la veille" figures are SitRep 175's own
    ## previous day rather than SitRep 175's counts; only the admission and
    ## discharge figures changed.
    (176, "ituri") => "SitRep 175's census repeated with SitRep 175's la veille",
    (176, "nord_kivu") => "SitRep 175's census repeated with SitRep 175's la veille",
    ## Nord-Ubangi's paragraph repeats SitRep 180's word for word (Wapinda 4
    ## confirmés et 15 suspects, Yakoma 2 et 12).
    (181, "nord_ubangi") => "word-for-word repeat of SitRep 180",
    ## The Haut-Uélé, Nord-Ubangi and Sud-Ubangi paragraphs repeat SitRep
    ## 182's word for word, as does Haut-Uélé's laboratory bullet (20 samples,
    ## 4 positives) against 13 new Haut-Uélé cases that day.
    (183, "haut_uele") => "word-for-word repeat of SitRep 182",
    (183, "nord_ubangi") => "word-for-word repeat of SitRep 182",
    (183, "sud_ubangi") => "word-for-word repeat of SitRep 182",
    ## Haut-Uélé's paragraph repeats SitRep 189's 35 confirmés et 19
    ## suspects, 17 admissions, 2 deaths, 231 cumulative recoveries, its 25,
    ## 22 and 27 % rates and its meals (54 patients, 83 PPL, 47
    ## accompagnants); only the total changes, to 71, which its own 35 + 19
    ## does not give, while page 1 prints 6 Haut-Uélé recoveries that day.
    (190, "haut_uele") => "SitRep 189's paragraph repeated with a new total of 71",
    ## Haut-Uélé's census repeats SitRep 191's (80 patients, 34 confirmés et
    ## 46 suspects, 43 %, 51 % and 34 %) while its admissions and sorties
    ## change (13 and 7 against 7 and 2), which 80 + 13 - 7 does not close.
    (192, "haut_uele") => "SitRep 191's census repeated with new flows",
    ## Sud-Ubangi's census sentence repeats SitRep 196's word for word (6
    ## suspects, 2 a Zongo et 4 a Mbaya) with no flows printed on either.
    (197, "sud_ubangi") => "word-for-word repeat of SitRep 196's census",
    ## Haut-Uélé's paragraph repeats SitRep 199's 14 admissions, 0 sortie and
    ## 0 décès, its 43, 45 and 41 % rates and its meals (74 patients, 77 PPL,
    ## 51 accompagnants); only the census changes, to 18 (11 suspects et 7
    ## confirmés), which 53 + 14 - 0 does not give.
    (200, "haut_uele") => "SitRep 199's paragraph repeated with a new census of 18",
    ## Sud-Ubangi's paragraph repeats SitRep 205's word for word (6 suspects,
    ## 5 a Mbaya et 1 decharge a Gemena, 10 % (6/60), 20 % (6/30)).
    (207, "sud_ubangi") => "word-for-word repeat of SitRep 205",
    ## Sud-Ubangi's paragraph dates its own figures to "période 08–10/12/2026"
    ## (2 suspects en report, 2 admissions, 0 sortie, 2 au lit), nine days
    ## before the 19 December report date, and the surveillance section notes
    ## "tableaux non actualisés à la date du jour au Sud-Ubangi".
    (219, "sud_ubangi") => "figures dated 8-10 December, not the report date",
    ## Sud-Ubangi's paragraph again dates its figures to "référence 10/12"
    ## (2 suspects en report/admission/au lit, 3 %), ten days before the 20
    ## December report date.
    (220, "sud_ubangi") => "figures dated 10 December, not the report date",
)
const MISPRINTED = Dict(
    (164, "nord_kivu", :admissions_24h) =>
        "495 admissions cannot close SitRep 163's 495 patients to 497",
    ## SitRep 177's own editors' notes say these two cells are wrong.
    (177, "ituri", :patients_isolated) =>
        "the report's own editors' note says 363 does not close (371 by flow, 358 by split)",
    (177, "nord_kivu", :admissions_24h) =>
        "the report's own editors' note says the 6 + 73 split gives 79, not 81",
    (179, "nord_kivu", :patients_isolated) =>
        "535 + 167 - 118 = 584, the 15 + 100 + 14 sorties give 129 not 118, and 535 repeats SitRep 178's total",
    (181, "nord_kivu", :admissions_24h) =>
        "604 (132 confirmés et 472 suspects) is SitRep 180's census printed as admissions",
    ## SitRep 193 opens Ituri at 347 (84 admissions against 84 sorties, 32 %),
    ## which SitRep 192's 68 (7 admissions, 74 sorties, also 32 %) cannot close.
    (192, "ituri", :patients_isolated) =>
        "68 at 32 % cannot close SitRep 193's opening census of 347 at the same 32 %",
    ## Sud-Ubangi prints '4 cas suspects ... (2 a Zongo et 4 a Mbaya)'.
    (195, "sud_ubangi", :patients_isolated) =>
        "4 against its own split of 2 + 4",
    ## Haut-Uélé opens from SitRep 196's 75 with 5 admissions and 3 sorties.
    (197, "haut_uele", :patients_isolated) =>
        "132 cannot follow from SitRep 196's 75 with 5 admissions and 3 sorties (77)",
)
const ORDER = [
    "ituri", "nord_kivu", "sud_kivu", "haut_uele", "tshopo", "bas_uele",
    "sud_ubangi", "nord_ubangi",
]

function last_national_isolation()
    manifest = TOML.parsefile(MANIFEST)
    last = last_isolation_date(manifest)
    as_of = Date(manifest["as_of_date"])
    last < as_of && println(
        stderr, "warning: the national isolation_history ends $(last), " *
            "before as_of_date $(as_of); later province occupancy is left out"
    )
    return last
end

## SitRep numbers that have a report date in the hand-scanned headline CSV.
function dated_sitreps()
    out = Dict{Int, Date}()
    for (i, line) in enumerate(eachline(SITREP_CSV))
        i == 1 && continue
        fields = split(line, ',')
        length(fields) >= 2 || continue
        sr = tryparse(Int, fields[1])
        sr === nothing && continue
        d = tryparse(Date, fields[2])
        d === nothing || (out[sr] = d)
    end
    return out
end

function read_cells(path, column, T::Type = Int)
    df = CSV.read(
        path, DataFrame; types = Dict(column => Union{Missing, T}, :sitrep => Int),
        ntasks = 1
    )
    out = Dict{Tuple{Int, String}, T}()
    for row in eachrow(df)
        v = row[column]
        ismissing(v) && continue
        key = get(KEYS, String(row.province), nothing)
        key === nothing && error("$(path): unknown province `$(row.province)`")
        out[(Int(row.sitrep), key)] = T(v)
    end
    return drop_misprinted!(out, MISPRINTED, column)
end

"""
Union of the two reads for one field, with the agreement rules above.
`table_era_scan_only` drops the blind read's table-era cells (the beds).
"""
function reconcile(scan, read, dates; table_era_scan_only::Bool = false)
    out = Dict{String, Vector{Tuple{Date, valtype(scan)}}}()
    conflicts = String[]
    for key in union(keys(scan), keys(read))
        sr, prov = key
        haskey(dates, sr) || continue
        haskey(STALE, key) && continue
        a = get(scan, key, nothing)
        b = get(read, key, nothing)
        if table_era_scan_only && sr <= TABLE_ERA_END
            b = nothing
        end
        v = if a !== nothing && b !== nothing
            a == b || push!(conflicts, "SitRep $(sr) $(prov): scan $(a), read $(b)")
            a
        else
            a === nothing ? b : a
        end
        v === nothing && continue
        push!(get!(out, prov, Tuple{Date, valtype(scan)}[]), (dates[sr], v))
    end
    isempty(conflicts) || error(
        "the two reads disagree; settle these against the PDF and record " *
            "the decision in the CSV:\n  " * join(conflicts, "\n  ")
    )
    for pairs in values(out)
        sort!(pairs; by = first)
        ds = first.(pairs)
        allunique(ds) || error("more than one figure on one date: $(ds)")
    end
    return out
end

## The figure `data` carries for `prov` on date `d`, or `nothing`.
function lookup(data, prov, d)
    for (dd, v) in get(data, prov, ())
        dd == d && return v
    end
    return nothing
end

## Effective beds on each day a province has a bed entry, from that day's
## patients and occupancy rate (`effective_beds`).
function effective_bed_block(printed_beds, isolation, rates)
    return Dict(
        prov => [
            (d, effective_beds(b, lookup(isolation, prov, d), lookup(rates, prov, d)))
                for (d, b) in pairs
        ] for (prov, pairs) in printed_beds
    )
end

function emit(io, block, comment, source, data)
    println(io, comment)
    println(io, "[", block, "]")
    println(io, "source = \"", source, "\"")
    for key in ORDER
        haskey(data, key) || continue
        pairs = data[key]
        println(io)
        println(io, "[", block, ".", key, "]")
        println(io, "dates = [", join(("\"$(d)\"" for (d, _) in pairs), ", "), "]")
        println(io, "values = [", join((v for (_, v) in pairs), ", "), "]")
    end
    return println(io)
end

function main()
    dates = dated_sitreps()
    isolation = reconcile(
        read_cells(SCAN_CSV, :patients_isolated),
        read_cells(READ_CSV, :patients_isolated), dates
    )
    printed_beds = reconcile(
        read_cells(SCAN_CSV, :beds), read_cells(READ_CSV, :beds), dates;
        table_era_scan_only = true
    )
    rates = reconcile(
        read_cells(SCAN_CSV, :occupancy_rate_pct, Float64),
        read_cells(READ_CSV, :occupancy_rate_pct, Float64), dates
    )
    beds = effective_bed_block(printed_beds, isolation, rates)
    iso_last = last_national_isolation()
    for (prov, d, v) in drop_after!(isolation, iso_last)
        println(stderr, "after the last national tile $(iso_last): $(prov) $(d) $(v)")
    end
    admissions = reconcile(
        read_cells(SCAN_CSV, :admissions_24h),
        read_cells(READ_CSV, :admissions_24h), dates
    )
    println("===== paste into data/observations.toml =====\n")
    emit(
        stdout, "province_isolation_history",
        """
        # Per-province patients in isolation at the end of the day, from the
        # occupation table of the INSP situation reports (Tableau IV, V, 5, 6
        # or 7 by vintage, to SitRep 080) and the per-province care-continuity
        # prose from SitRep 081. Generated by
        # `julia --project=scripts scripts/province_care_manifest.jl` from the
        # deterministic scan (data/province_care_scanned.csv) and an
        # independent blind read (data/province_care_read.csv), which agree on
        # every cell both carry. One sub-table per province with its own
        # dates, since coverage differs by province and by day; a province
        # that prints nothing on a day has no entry. Where a report separates
        # patients in normed structures from the total hospitalised (Nord-Kivu
        # from SitRep 124), the value is the total, which is what the national
        # tile counts. Fitted as a split of the printed sum of the provinces
        # present each day, alongside the national isolation_history.""",
        "INSP situation reports, occupation table (Patients en isolement, Fin J) to SitRep 080 and Continuité des soins / Prise en charge holistique prose from SitRep 081, per province; scripts/scan_province_care.jl reconciled with an independent blind read by scripts/province_care_manifest.jl.",
        isolation
    )
    emit(
        stdout, "province_bed_capacity_history",
        """
        # Per-province effective isolation and treatment beds, on each day a
        # province prints a bed count (`lits`): the `Nombre de lits` row of
        # the occupation table (from SitRep 062) and the bed counts in the
        # care-continuity prose from SitRep 081. Generated by
        # `julia --project=scripts scripts/province_care_manifest.jl` from the
        # same two reads as the occupancy block; table-era counts are the
        # scan's, since the blind read's table-era figures are implied from
        # the printed rate. Where the patients held exceed the printed beds,
        # each value is the larger of the printed beds and the beds implied
        # by the printed occupancy rate (patients / rate x 100); otherwise it
        # is the printed beds (scripts/province_effective_beds.jl). A
        # province can hold more patients than beds. The CSVs keep the
        # printed counts. Fitted as a split of
        # the sum of the provinces present each day, over per-patch shares of
        # the national capacity walk.""",
        "INSP situation reports, per-province bed counts (lits), occupancy rates and patients in isolation from the occupation table and the care-continuity prose; scripts/scan_province_care.jl reconciled with an independent blind read, and the effective beds taken, by scripts/province_care_manifest.jl.",
        beds
    )
    emit(
        stdout, "province_admissions_history",
        """
        # Per-province admissions to isolation and treatment over the last
        # 24h, from the occupation table's admissions row (to SitRep 080)
        # and the care-continuity prose from SitRep 081 (confirmed and
        # suspected admissions together). Generated by
        # `julia --project=scripts scripts/province_care_manifest.jl` from the
        # same two reads as the occupancy block. On days every province
        # prints, they sum to the national treatment_admissions_history.""",
        "INSP situation reports, per-province 24h admissions from the occupation table and the care-continuity prose; scripts/scan_province_care.jl reconciled with an independent blind read by scripts/province_care_manifest.jl.",
        admissions
    )
    for ((sr, prov), why) in sort!(collect(STALE); by = first)
        println(stderr, "excluded SitRep $(sr) $(prov): $(why)")
    end
    for ((sr, prov, column), why) in sort!(collect(MISPRINTED); by = first)
        println(stderr, "excluded SitRep $(sr) $(prov) $(column): $(why)")
    end
    for (name, data) in (
            ("isolation", isolation), ("beds", beds), ("admissions", admissions),
        )
        n = sum(length(v) for v in values(data); init = 0)
        println(stderr, "$(name): $(n) entries over $(length(data)) provinces")
    end
    return nothing
end

main()
