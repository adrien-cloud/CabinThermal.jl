using Documenter
using CabinThermal

makedocs(
    sitename  = "CabinThermal.jl",
    modules   = [CabinThermal],
    checkdocs = :exports,
    format    = Documenter.HTML(prettyurls = get(ENV, "CI", nothing) == "true"),
    pages     = [
        "Home"                => "index.md",
        "How-To Guide"        => "howto.md",
        "User Guide"          => "guide.md",
        "Physics & Equations" => "physics.md",
        "API Reference"       => "api.md",
    ],
)

deploydocs(
    repo      = "github.com/adrien-cloud/CabinThermal.jl.git",
    devbranch = "main",
)
