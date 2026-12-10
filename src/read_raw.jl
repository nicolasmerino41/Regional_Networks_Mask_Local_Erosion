# Readers for the original data files in data/raw/.
#
# Each reader returns the records of one dataset as a NamedTuple of vectors:
#   occurrences: (site, species, guild, evidence, uncertain, source, species_original)
#   interactions: (site, consumer, resource)
#   sites: (site, site_original)
#
# Conventions reproduced from the loaders used by Galiana et al. (2024):
#   * a site matrix is binarised (any non-zero, non-missing value is an interaction);
#   * rows or columns without a name, and rows or columns with no interaction, are dropped;
#   * a species occurs at a site if it has at least one interaction there; further
#     occurrence evidence (for example unparasitised hosts) is added explicitly;
#   * spreadsheet column headers become identifiers after R's `make.names` repair
#     (spaces and symbols become "."), which is how the identifiers were first created.
#     The label as written in the file is kept in `species_original`.

using CSV, DataFrames, XLSX

const DATASETS = ["Quercus", "Nahuel", "Salix_Galpar", "Gottin_HP", "Gottin_PP",
                  "Garraf_HP", "Garraf_PP", "Garraf_PP2", "Olot", "Montseny"]

# ----------------------------------------------------------------------------
# Small helpers
# ----------------------------------------------------------------------------

blank(x) = x === missing || x === nothing || strip(string(x)) == ""

"""Numeric value of a cell as R's `as.numeric` would read it; non-numbers give `missing`."""
function cellnum(x)
    (x === missing || x === nothing) && return missing
    x isa Number && return Float64(x)
    v = tryparse(Float64, strip(string(x)))
    v === nothing ? missing : v
end

"""Numeric value as used for presence evidence: anything unreadable counts as zero."""
num0(x) = coalesce(cellnum(x), 0.0)

cellstring(x) = x isa AbstractFloat && isinteger(x) ? string(Int(x)) : string(x)

const R_RESERVED = Set(["if", "else", "repeat", "while", "function", "for", "next", "break",
    "TRUE", "FALSE", "NULL", "Inf", "NaN", "NA", "NA_integer_", "NA_real_",
    "NA_character_", "in"])

"""R's `make.names` for one string."""
function make_name(s::AbstractString)
    t = map(c -> (isletter(c) || isdigit(c) || c in ('.', '_')) ? c : '.', s)
    if isempty(t) || !(isletter(t[1]) || t[1] == '.') ||
       (t[1] == '.' && length(t) > 1 && isdigit(t[nextind(t, 1)]))
        t = "X" * t
    end
    t in R_RESERVED ? t * "." : t
end

"""R's `make.unique`: later duplicates receive suffixes .1, .2, ..."""
function make_unique(v::Vector{String})
    seen = Set(v); count = Dict{String,Int}(); out = similar(v); used = Set{String}()
    for (i, s) in enumerate(v)
        if !(s in used)
            out[i] = s
        else
            k = get(count, s, 0)
            while true
                k += 1
                cand = "$s.$k"
                if !(cand in seen) && !(cand in used)
                    out[i] = cand; count[s] = k; break
                end
            end
        end
        push!(used, out[i])
    end
    out
end

"""Column names of a sheet as R's XLConnect + make.names produced them."""
function repaired_header(row)
    raw = [blank(x) ? "Col$j" : cellstring(x) for (j, x) in enumerate(row)]
    make_unique(make_name.(raw))
end

# A site web: resources in rows, consumers in columns.
struct Web
    site::String
    site_original::String
    resources::Vector{String}
    consumers::Vector{String}
    resources_original::Vector{String}
    consumers_original::Vector{String}
    values::Matrix{Union{Missing,Float64}}
    source::String
end

"""Binarise a web and drop unnamed or empty rows and columns."""
function clean(w::Web)
    # R keeps headers it renamed "ColN"; only genuinely empty names are dropped.
    ok_r = .!blank.(w.resources)
    ok_c = .!blank.(w.consumers)
    A = [coalesce(x, 0.0) != 0 for x in w.values[ok_r, ok_c]]
    r = vec(any(A; dims=2)); c = vec(any(A; dims=1))
    (resources=w.resources[ok_r][r], consumers=w.consumers[ok_c][c],
     resources_original=w.resources_original[ok_r][r], consumers_original=w.consumers_original[ok_c][c],
     A=A[r, c])
end

function new_records()
    (occurrences=DataFrame(site=String[], species=String[], guild=String[], evidence=String[],
                           uncertain=Bool[], source=String[], species_original=String[]),
     interactions=DataFrame(site=String[], consumer=String[], resource=String[]),
     sites=DataFrame(site=String[], site_original=String[]))
end

"""Records from site webs: every species in a cleaned web occurs there through an interaction."""
function records_from_webs(webs::Vector{Web})
    rec = new_records()
    for w in webs
        c = clean(w)
        (isempty(c.resources) || isempty(c.consumers)) && continue
        push!(rec.sites, (w.site, w.site_original))
        for (s, o) in zip(c.consumers, c.consumers_original)
            push!(rec.occurrences, (w.site, s, "consumer", "interaction", false, w.source, o))
        end
        for (s, o) in zip(c.resources, c.resources_original)
            push!(rec.occurrences, (w.site, s, "resource", "interaction", false, w.source, o))
        end
        for i in axes(c.A, 1), j in axes(c.A, 2)
            c.A[i, j] && push!(rec.interactions, (w.site, c.consumers[j], c.resources[i]))
        end
    end
    unique!(rec.interactions); unique!(rec.sites)
    rec
end

"""Add an occurrence that is not evidenced by an interaction, at a site already in the dataset."""
function add_presence!(rec, site, species, guild, evidence, source; uncertain=false)
    site = strip(cellstring(site)); sp = strip(cellstring(species))
    (site in rec.sites.site) || return
    (blank(species) || sp in ("None", "NA", "NaN")) && return
    push!(rec.occurrences, (site, sp, guild, evidence, uncertain, source, sp))
end

sheet_values(xf, name) = xf[name][:]

# ----------------------------------------------------------------------------
# Quercus: oak-tree host–parasitoid webs (one workbook per tree, 2006)
# ----------------------------------------------------------------------------

function read_quercus(raw)
    dir = joinpath(raw, "Quercus")
    meta = CSV.read(joinpath(dir, "metadata.csv"), DataFrame; types=String, select=[1])
    trees = meta[1:22, 1]
    webs = Web[]; tables = Dict{String,Matrix{Any}}()
    for t in trees
        file = "Web$t 2006 Kaartinen.xlsx"
        a = XLSX.openxlsx(xf -> sheet_values(xf, "Sheet1"), joinpath(dir, file))
        tables[t] = a
        head = repaired_header(a[1, :])
        keep = [j for j in 2:size(a, 2) if !(head[j] in ("Unpar", "unpar"))]
        rows = 2:size(a, 1)
        rnames = [blank(a[i, 1]) ? "" : cellstring(a[i, 1]) for i in rows]
        cnames_o = [blank(a[1, j]) ? "" : cellstring(a[1, j]) for j in keep]
        push!(webs, Web(t, t, rnames, head[keep], rnames, cnames_o,
                        [cellnum(a[i, j]) for i in rows, j in keep], "Quercus/$file"))
    end
    rec = records_from_webs(webs)
    # Hosts recorded unparasitised on a tree occur there although they have no interaction.
    for t in trees
        a = tables[t]
        u = findfirst(x -> !blank(x) && lowercase(string(x)) == "unpar", a[1, :])
        for i in 2:size(a, 1)
            !blank(a[i, 1]) && num0(a[i, u]) > 0 &&
                add_presence!(rec, t, a[i, 1], "resource", "unparasitised_host",
                              "Quercus/Web$t 2006 Kaartinen.xlsx")
        end
    end
    rec
end

# ----------------------------------------------------------------------------
# Nahuel: plant–pollinator matrices, one tab-separated file per site
# ----------------------------------------------------------------------------

function read_nahuel(raw)
    files = ["vaz_ag_matr_f.txt", "vaz_cl_matr_f.txt", "vaz_ll_matr_f.txt", "vaz_mh_matr_f.txt",
             "vaz_mnh_matr_f.txt", "vaz_qh_matr_f.txt", "vaz_qnh_matr_f.txt", "vaz_s_matr_f.txt"]
    mats = map(files) do f
        lines = filter(!isempty, readlines(joinpath(raw, "Nahuel", f)))
        cells = [split(l, '\t') for l in lines]
        nc = maximum(length, cells)
        # file rows are pollinators and file columns plants: transpose to plants × pollinators
        [j <= length(cells[i]) ? cellnum(cells[i][j]) : missing for j in 1:nc, i in eachindex(cells)]
    end
    nr, nc = size(mats[1])
    plants = ["Plant$i" for i in 1:nr]; pols = ["Pol$j" for j in 1:nc]
    webs = [Web(string(i), files[i], plants, pols, plants, pols, m, "Nahuel/$(files[i])")
            for (i, m) in enumerate(mats)]
    records_from_webs(webs)
end

# ----------------------------------------------------------------------------
# Gottin: trap-nest host–parasitoid and plant–pollinator records (long format)
# ----------------------------------------------------------------------------

read_gottin_csv(raw, f) = CSV.read(joinpath(raw, "Gottin", f), DataFrame; delim=';', types=String,
                                   missingstring=["NA"], stripwhitespace=false)

"""Webs from long records, as `bipartite::frame2webs`: per site, sum `freq` over (lower, higher)."""
function frame_webs(df, lower, higher, site, freq, source)
    sums = Dict{Tuple{String,String,String},Union{Missing,Float64}}()
    for r in eachrow(df)
        (r[lower] === missing || r[higher] === missing || r[site] === missing) && continue
        f = freq === nothing ? 1.0 : cellnum(r[freq])
        k = (r[site], r[lower], r[higher])
        sums[k] = get(sums, k, 0.0) + f
    end
    webs = Web[]
    for s in sort(unique(k[1] for k in keys(sums)))
        ks = [k for k in keys(sums) if k[1] == s]
        lo = sort(unique(k[2] for k in ks)); hi = sort(unique(k[3] for k in ks))
        li = Dict(x => i for (i, x) in enumerate(lo)); hj = Dict(x => j for (j, x) in enumerate(hi))
        M = Matrix{Union{Missing,Float64}}(fill(0.0, length(lo), length(hi)))
        for k in ks
            M[li[k[2]], hj[k[3]]] = sums[k]
        end
        push!(webs, Web(s, s, lo, hi, lo, hi, M, source))
    end
    webs
end

function read_gottin_hp(raw)
    f = "host_para_all_interactions.csv"; d = read_gottin_csv(raw, f)
    # A nest can hold up to three parasitoid species (P1, P2, P3), each with its parasitised cells.
    # Records with parasitised cells but no parasitoid name (23, all in P1) cannot be assigned to a
    # consumer and are skipped; their hosts are still recorded as present below.
    long = reduce(vcat, [DataFrame("Site" => d[!, "Site"], "Genus.Species" => d[!, "Genus.Species"],
                                   "parasitoid" => d[!, "P$k.Species.Genus"], "parasitised" => d[!, "P$k.cells"])
                         for k in 1:3])
    rec = records_from_webs(frame_webs(long, "Genus.Species", "parasitoid", "Site", "parasitised", "Gottin/$f"))
    # Any host with occupied nest cells occurs at the site, parasitised or not.
    for r in eachrow(d)
        num0(r["cells"]) > 0 && add_presence!(rec, r["Site"], r["Genus.Species"], "resource",
                                              "host_in_trap_nest", "Gottin/$f")
    end
    rec
end

function read_gottin_pp(raw)
    f = "plant_poll_all_interactions.csv"; d = read_gottin_csv(raw, f)
    rec = records_from_webs(frame_webs(d, "P.Genus.Species", "Genus.Species", "Site", nothing, "Gottin/$f"))
    # Insects recorded without a plant identity: presence is plausible but not certain.
    for r in eachrow(d)
        p = r["P.Genus.Species"]
        (p === missing || strip(p) in ("", "NA", "NaN")) &&
            add_presence!(rec, r["Site"], r["Genus.Species"], "consumer",
                          "insect_without_plant", "Gottin/$f"; uncertain=true)
    end
    rec
end

# ----------------------------------------------------------------------------
# Garraf, Olot and Montseny: one workbook per dataset, one sheet per site
# ----------------------------------------------------------------------------

const GMO_FILE = Dict("Garraf_HP" => "garraf-hp", "Garraf_PP" => "garraf-pp", "Garraf_PP2" => "garraf-pp-2",
                      "Olot" => "olot", "Montseny" => "montseny")

function read_gmo(raw, ds)
    file = GMO_FILE[ds] * ".xlsx"; src = "Garraf-Montseny-Olot/$file"
    sheets = XLSX.openxlsx(joinpath(raw, "Garraf-Montseny-Olot", file)) do xf
        names = XLSX.sheetnames(xf)
        site_sheets = ds == "Garraf_PP2" ? names : names[2:end-1]   # drop the info and metaweb sheets
        [(s, sheet_values(xf, s)) for s in site_sheets]
    end
    webs = Web[]
    for (s, a) in sheets
        head = repaired_header(a[1, :])
        rows = [i for i in 2:size(a, 1)]
        rn_o = [blank(a[i, 1]) ? "" : cellstring(a[i, 1]) for i in rows]
        cn_o = [blank(a[1, j]) ? "" : cellstring(a[1, j]) for j in 2:size(a, 2)]
        cn = head[2:end]
        V = [cellnum(a[i, j]) for i in rows, j in 2:size(a, 2)]
        if ds == "Garraf_PP2"           # sheets have pollinators in rows: transpose
            push!(webs, Web(s, s, cn, rn_o, cn_o, rn_o, permutedims(V), "$src:$s"))
        elseif ds == "Montseny"         # plant and pollinator codes overlap: prefix them
            pre(p, x) = blank(x) ? "" : p * x
            push!(webs, Web(s, s, pre.("Plant-", rn_o), pre.("Pol-", cn), rn_o, cn_o, V, "$src:$s"))
        else
            push!(webs, Web(s, s, rn_o, cn, rn_o, cn_o, V, "$src:$s"))
        end
    end
    rec = records_from_webs(webs)
    # Hosts or plants listed in a site sheet with no recorded interaction.
    for (s, a) in sheets
        cols = [j for j in 2:size(a, 2) if a[1, j] !== missing]
        rows = [i for i in 2:size(a, 1) if a[i, 1] !== missing]
        if ds == "Garraf_PP2"
            for j in cols
                all(num0(a[i, j]) == 0 for i in rows) &&
                    add_presence!(rec, s, a[1, j], "resource", "plant_without_visits", "$src:$s"; uncertain=true)
            end
        elseif ds in ("Garraf_HP", "Olot", "Montseny")
            for i in rows
                all(num0(a[i, j]) == 0 for j in cols) || continue
                if ds == "Montseny"
                    add_presence!(rec, s, "Plant-" * strip(cellstring(a[i, 1])), "resource",
                                  "plant_without_visits", "$src:$s"; uncertain=true)
                else
                    add_presence!(rec, s, a[i, 1], "resource", "unparasitised_host", "$src:$s")
                end
            end
        end
    end
    rec
end

# ----------------------------------------------------------------------------
# Salix–galler–parasitoid rearings (Kopelke et al.), one wide CSV
# ----------------------------------------------------------------------------

function read_salix(raw)
    f = "Salix_webs.csv"
    d = CSV.read(joinpath(raw, "Salix", f), DataFrame; header=false, types=String, missingstring=["NA"])
    nr, nc = size(d)
    rpar = [d[10, j] for j in 25:nc]                     # parasitoid codes (row "RPAR")
    body = 12:nr
    # Sites of each rearing (a rearing number may be listed on several rows).
    sites_of = Dict{String,Set{String}}()
    for i in body
        d[i, 2] === missing && continue
        push!(get!(sites_of, d[i, 2], Set{String}()), coalesce(d[i, 6], "\0NA"))
    end
    rows = NamedTuple[]
    for i in body
        rn = d[i, 2]; g = d[i, 15]
        rn === missing && continue
        # a parasitoid was reared from this gall sample if its cell is a non-zero number
        hits = [j for j in 25:nc if coalesce(cellnum(d[i, j]), 0.0) != 0]
        for s in sites_of[rn]
            if isempty(hits)
                push!(rows, (site=s, galler=g, par="none"))
            else
                for j in hits
                    push!(rows, (site=s, galler=g, par=rpar[j-24]))
                end
            end
        end
    end
    t = DataFrame(rows)
    t = t[(t.site .!= "\0NA") .& .!ismissing.(t.galler) .& (coalesce.(t.galler, "") .!= ""), :]
    ints = unique(DataFrame(site=t.site, consumer=t.par, resource=t.galler)[
        .!ismissing.(t.par) .& (coalesce.(t.par, "") .!= "none") .& (coalesce.(t.par, "") .!= ""), :])
    rec = new_records()
    append!(rec.interactions, ints)
    # Parasitoids occur where they were reared; gallers occur at every site where some
    # parasitoid was reared, whether or not that galler was parasitised.
    for r in eachrow(unique(ints[:, [:site, :consumer]]))
        push!(rec.occurrences, (r.site, r.consumer, "consumer", "interaction", false, "Salix/$f", r.consumer))
    end
    par_sites = Set(ints.site)
    for r in eachrow(unique(t[in.(t.site, Ref(par_sites)), [:site, :galler]]))
        ev = (r.site, r.galler) in Set(zip(ints.site, ints.resource)) ? "interaction" : "reared_gall"
        push!(rec.occurrences, (r.site, r.galler, "resource", ev, false, "Salix/$f", r.galler))
    end
    for s in sort(collect(par_sites))
        push!(rec.sites, (s, s))
    end
    rec
end

# ----------------------------------------------------------------------------

function read_dataset(raw, ds)
    ds == "Quercus" && return read_quercus(raw)
    ds == "Nahuel" && return read_nahuel(raw)
    ds == "Salix_Galpar" && return read_salix(raw)
    ds == "Gottin_HP" && return read_gottin_hp(raw)
    ds == "Gottin_PP" && return read_gottin_pp(raw)
    haskey(GMO_FILE, ds) && return read_gmo(raw, ds)
    error("Unknown dataset $ds")
end
