# Build the standardised tables in data/standardised/ from the original files in data/raw/.
#
#   julia --project=. analysis/00_standardise.jl
#
# This is the only script that reads data/raw/. Every later analysis reads data/standardised/.
# Species labels that name the same taxon in different ways are merged as listed, with reasons, in
# data/synonyms.csv.

include(joinpath(@__DIR__, "..", "src", "RegionalNetworks.jl"))
using .RegionalNetworks, CSV, DataFrames

const DATASET_INFO = DataFrame(
    dataset = DATASETS,
    system = ["host–parasitoid", "plant–pollinator", "host–parasitoid", "host–parasitoid",
              "plant–pollinator", "host–parasitoid", "plant–pollinator", "plant–pollinator",
              "host–parasitoid", "plant–pollinator"],
    consumer_guild = ["parasitoid", "pollinator", "parasitoid", "parasitoid", "pollinator",
                      "parasitoid", "pollinator", "pollinator", "parasitoid", "pollinator"],
    resource_guild = ["host", "plant", "host", "host", "plant", "host", "plant", "plant", "host", "plant"],
    region = ["Finland", "Argentina", "Europe", "Germany", "Germany",
              "Spain", "Spain", "Spain", "Spain", "Spain"],
    raw_files = ["Quercus/", "Nahuel/", "Salix/Salix_webs.csv",
                 "Gottin/host_para_all_interactions.csv", "Gottin/plant_poll_all_interactions.csv",
                 "Garraf-Montseny-Olot/garraf-hp.xlsx", "Garraf-Montseny-Olot/garraf-pp.xlsx",
                 "Garraf-Montseny-Olot/garraf-pp-2.xlsx", "Garraf-Montseny-Olot/olot.xlsx",
                 "Garraf-Montseny-Olot/montseny.xlsx"])

const SYNONYMS = CSV.read(joinpath(ROOT, "data", "synonyms.csv"), DataFrame; types=String, stripwhitespace=false)

"""Replace synonym identifiers of dataset `ds` by their accepted identifier."""
function apply_synonyms!(rec, ds)
    syn = SYNONYMS[SYNONYMS.dataset .== ds, :]
    map_for(guild) = Dict(r.species => r.accepted for r in eachrow(syn) if r.guild == guild)
    con, res = map_for("consumer"), map_for("resource")
    rec.occurrences.identifier_in_file = copy(rec.occurrences.species)
    rec.occurrences.species = [get(o.guild == "consumer" ? con : res, o.species, o.species) for o in eachrow(rec.occurrences)]
    rec.interactions.consumer = [get(con, x, x) for x in rec.interactions.consumer]
    rec.interactions.resource = [get(res, x, x) for x in rec.interactions.resource]
    rec
end

# Evidence ranking when a species has several kinds of record at one site.
rank(evidence, uncertain) = evidence == "interaction" ? 0 : uncertain ? 2 : 1

"""One row per (site, species, guild), keeping its strongest evidence."""
function collapse_occurrences(occ)
    occ = transform(occ, [:evidence, :uncertain] => ByRow(rank) => :rank)
    sort!(occ, [:site, :guild, :species, :rank])
    out = combine(groupby(occ, [:site, :species, :guild]), first)
    select(out, :site, :species, :guild, :evidence, :uncertain, :source, :species_original)
end

function main()
    n = check_raw_checksums()
    println("Checked $n raw files against data/checksums.csv")
    tabs = Dict(k => DataFrame[] for k in (:sites, :species, :occurrences, :interactions))
    for ds in DATASETS
        rec = apply_synonyms!(read_dataset(RAW, ds), ds)
        occ = collapse_occurrences(rec.occurrences)
        ints = sort(unique(rec.interactions))
        # every interaction endpoint must occur at that site
        present = Set(zip(occ.site, occ.species, occ.guild))
        @assert all((r.site, r.consumer, "consumer") in present && (r.site, r.resource, "resource") in present
                    for r in eachrow(ints)) "$ds: interaction without occurrence"
        sites = sort(unique(rec.sites[in.(rec.sites.site, Ref(Set(occ.site))), :]), :site)
        # species_original: the label in the file (the accepted one when labels were merged);
        # synonyms: the other labels merged into this species
        species = sort(combine(groupby(rec.occurrences, [:species, :guild]),
            [:species, :identifier_in_file, :species_original] => ((sp, id, lab) -> begin
                main = first(sort(unique(lab[id .== sp[1]])))
                (species_original = [main], synonyms = [join(filter(!=(main), sort(unique(lab))), "; ")])
            end) => AsTable), [:guild, :species])
        @assert Set(zip(species.species, species.guild)) == Set(zip(occ.species, occ.guild))
        push!(tabs[:sites], insertcols(sites, 1, :dataset => ds))
        push!(tabs[:species], insertcols(select(species, :species, :guild, :species_original, :synonyms), 1, :dataset => ds))
        push!(tabs[:occurrences], insertcols(select(occ, Not(:species_original)), 1, :dataset => ds))
        push!(tabs[:interactions], insertcols(ints, 1, :dataset => ds))
        u = count(occ.uncertain)
        println(rpad(ds, 13), " sites=", nrow(sites), " occurrences=", nrow(occ), " (uncertain ", u, ")",
                " interactions=", nrow(ints))
    end
    mkpath(STANDARDISED)
    for (k, v) in tabs
        CSV.write(joinpath(STANDARDISED, "$k.csv"), reduce(vcat, v))
    end
    # Dataset summary, counted on the records the analyses use (uncertain occurrences excluded).
    occ = reduce(vcat, tabs[:occurrences]); occ = occ[.!occ.uncertain, :]
    ints = reduce(vcat, tabs[:interactions])
    info = transform(DATASET_INFO, :dataset => ByRow(ds -> begin
        o = occ[occ.dataset .== ds, :]; i = ints[ints.dataset .== ds, :]
        (n_sites = length(unique(o.site)),
         n_consumers = length(unique(o.species[o.guild .== "consumer"])),
         n_resources = length(unique(o.species[o.guild .== "resource"])),
         n_links = nrow(unique(i[:, [:consumer, :resource]])))
    end) => AsTable)
    CSV.write(joinpath(STANDARDISED, "datasets.csv"),
              select(info, :dataset, :system, :consumer_guild, :resource_guild, :region,
                     :n_sites, :n_consumers, :n_resources, :n_links, :raw_files))
    println("Wrote ", joinpath("data", "standardised"))
end

main()
