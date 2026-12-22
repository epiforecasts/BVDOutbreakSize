# Content-addressed caching for the expensive model fits in the analysis
# report. Each fit is serialised to `<cache_dir>/<key>.jls`, where `key`
# already encodes a content hash of the fit-relevant source and data, so a
# cached fit is reused only when the code and data that produced it are
# unchanged. This lets the docs build load precomputed chains — produced once,
# e.g. by a per-fit CI matrix or on the HPC — instead of refitting every model
# inline, and lets each fit be recomputed independently.

using SHA: SHA256_CTX, update!, digest!, sha256
using Serialization: serialize, deserialize

# Rebuild a deserialised FlexiChain's parameter keys in the current environment
# so a FlexiChains version skew between the fit and render jobs doesn't break
# `chn[:name]` lookups (the chain loads but its keys can't be indexed).
function _is_chain(x)
    return hasfield(typeof(x), :_data) && hasfield(typeof(x), :_metadata) &&
        hasfield(typeof(x), :_structures)
end
function _rebuild_varname(vn)
    (
        APL = parentmodule(typeof(vn));
        APL.VarName{APL.getsym(vn)}(APL.getoptic(vn))
    )
end
function repair_chain_keys(x)
    if _is_chain(x)
        FC = parentmodule(typeof(x))
        return FC.map_keys(
            k -> k isa FC.Parameter ? FC.Parameter(_rebuild_varname(FC.get_name(k))) :
                k, x
        )
    elseif x isa NamedTuple && haskey(x, :chn)
        return merge(x, (; chn = repair_chain_keys(x.chn)))
    end
    return x
end

"SHA-256 hex digest of a file's bytes, or `\"absent\"` when the file is missing."
function file_sha256(path::AbstractString)
    isfile(path) || return "absent"
    return bytes2hex(sha256(read(path)))
end

"""
    other_parent(key, cache_dir) -> Union{Nothing, NTuple{3, String}}

The fit id, the parent label in `key` and the parent label of a cached fit
that differs from `key` only in its parent, or `nothing` when there is no such
fit or `key` names no parent. A label is `<parent id>-<digest>`, the last
`__` part of a dependent fit's key.
"""
function other_parent(key::AbstractString, cache_dir::AbstractString)
    parts = split(key, "__")
    length(parts) == 3 || return nothing
    id, hash, wanted = String.(parts)
    prefix = string(id, "__", hash, "__")
    for f in readdir(cache_dir)
        startswith(f, prefix) && endswith(f, ".jls") || continue
        return id, wanted, String(chopsuffix(chopprefix(f, prefix), ".jls"))
    end
    return nothing
end

"""
    _is_excluded(rel, exclude) -> Bool

Whether the path `rel`, relative to the directory being hashed, is covered by
`exclude`. An entry matches the file's basename, the relative path itself, or
any directory that contains it, so a whole subdirectory is dropped by naming
it once.
"""
function _is_excluded(rel::AbstractString, exclude)
    parts = splitpath(rel)
    last(parts) in exclude && return true
    for i in eachindex(parts)
        joinpath(parts[1:i]...) in exclude && return true
    end
    return false
end

"""
    tree_sha256(dir; exts = nothing, exclude = ()) -> String

SHA-256 hex digest over every file under `dir` (recursively), hashing the
sorted `(relative path, contents)` pairs so the result is order-independent
and reproducible. Returns `"absent"` for a missing directory.

A file is skipped when `exclude` names its basename, its path relative to
`dir`, or a directory that contains it, so a directory can hold non-input
files (a published-estimate overlay, the scanned source PDFs) without them
contributing to the digest. The rule is opt-out by name rather than opt-in by
format, so a new input in a format nothing has read before is hashed rather
than silently dropped.

`exts` narrows the digest to files whose name ends in one of the given
suffixes. It defaults to `nothing`, which hashes every file.
"""
function tree_sha256(dir::AbstractString; exts = nothing, exclude = ())
    isdir(dir) || return "absent"
    files = String[]
    for (root, _, fs) in walkdir(dir), f in fs

        exts === nothing || any(endswith(f, e) for e in exts) || continue
        path = joinpath(root, f)
        _is_excluded(relpath(path, dir), exclude) && continue
        push!(files, path)
    end
    ctx = SHA256_CTX()
    for path in sort(files)
        update!(ctx, codeunits(relpath(path, dir)))
        update!(ctx, read(path))
    end
    return bytes2hex(digest!(ctx))
end

"""
    content_hash(source_files; data_dir = nothing, data_exclude = (),
                 extra = "", len = 16) -> String

Short content hash combining the digests of each file in `source_files`, the
`tree_sha256` of `data_dir` (when given: every file under it, whatever its
format, less anything `data_exclude` names) and an `extra` string (sampler
settings, a schema version, ...). Used to build cache keys, so a change to the
model source, to any data file that is not excluded, or to the settings yields
a fresh key.
"""
function content_hash(
        source_files;
        data_dir = nothing, data_exclude = (),
        extra::AbstractString = "", len::Integer = 16
    )
    ctx = SHA256_CTX()
    for f in source_files
        update!(ctx, codeunits(file_sha256(f)))
    end
    data_dir === nothing ||
        update!(ctx, codeunits(tree_sha256(data_dir; exclude = data_exclude)))
    update!(ctx, codeunits(extra))
    return bytes2hex(digest!(ctx))[1:len]
end

"""
    fit_or_load(key, thunk; cache_dir, refit = false, strict = false) -> Any

Return the cached result at `<cache_dir>/<key>.jls` when it exists and `refit`
is false; otherwise run `thunk()`, serialise its result to that path and return
it. `key` should already encode a content hash (see [`content_hash`](@ref)) so
a stale cache is never silently reused. The result is written to a temporary
file and moved into place, so an interrupted fit does not leave a half-written
cache entry.

Hits and misses are written straight to `stderr` (bypassing any output capture
by `Literate`/`Documenter`), so during a render the cache behaviour is visible
in the job log rather than silent.

`strict = true` turns a miss into an error instead of refitting. The render
loads every fit that the per-fit CI matrix already produced, so a miss there
means the render is looking in the wrong cache directory (or asking for a fit
the matrix never made) — a bug that should fail in seconds naming the key and
the directory, not silently refit the whole report for hours. A cached fit made
from another parent fit gets an error naming both parents.
"""
function fit_or_load(
        key::AbstractString, thunk;
        cache_dir::AbstractString, refit::Bool = false, strict::Bool = false
    )
    mkpath(cache_dir)
    path = joinpath(cache_dir, key * ".jls")
    if !refit && isfile(path)
        println(stderr, "[fit cache] HIT  $key")
        return repair_chain_keys(deserialize(path))
    end
    if strict && !refit
        other = other_parent(key, cache_dir)
        other === nothing || error(
            "fit cache MISMATCH: the `$(other[1])` fit in $cache_dir was " *
                "made from $(other[3]), but the parent fit there is " *
                "$(other[2]). Run `$(other[1])` again from this parent, or " *
                "collect the parent it was made from."
        )
        error(
            "fit cache MISS for key $key in $cache_dir — expected this fit " *
                "to have been produced by the CI fit matrix and downloaded here. " *
                "Refusing to refit inline (strict mode). Check that the render's " *
                "BVD_FIT_CACHE points at the collected fits."
        )
    end
    println(stderr, "[fit cache] MISS — fitting $key")
    result = thunk()
    tmp = path * ".tmp"
    serialize(tmp, result)
    mv(tmp, path; force = true)
    return result
end
