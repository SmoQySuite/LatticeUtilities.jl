using Documenter, Literate, LatticeUtilities

# generate the getting started and examples pages from the Literate.jl scripts
const LITERATE_DIR = joinpath(@__DIR__, "literate")
const GENERATED_DIR = joinpath(@__DIR__, "src")
for script in ("getting_started.jl", "examples.jl")
    Literate.markdown(joinpath(LITERATE_DIR, script), GENERATED_DIR; documenter = true)
end

DocMeta.setdocmeta!(LatticeUtilities, :DocTestSetup, :(using LatticeUtilities); recursive=true)

makedocs(
    sitename = "LatticeUtilities.jl",
    modules  = [LatticeUtilities],
    pages    = [
        "Home"            => "index.md",
        "Getting Started" => "getting_started.md",
        "Examples"        => "examples.md",
        "API"             => "api.md"
    ],
    format = Documenter.HTML(
        prettyurls = get(ENV, "CI", nothing) == "true"
    )
)

deploydocs(
    repo = "github.com/SmoQySuite/LatticeUtilities.jl.git"
)
