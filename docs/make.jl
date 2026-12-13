using Documenter
using CabinThermal

makedocs(
    sitename = "CabinThermal.jl",
    modules  = [CabinThermal],
    format   = Documenter.HTML(prettyurls = get(ENV, "CI", nothing) == "true"),
    pages    = [
        "Home"          => "index.md",
        "User Guide"    => "guide.md",
        "API Reference" => "api.md",
    ],
)

deploydocs(
    repo = "github.com/adrien-cloud/CabinThermal.jl.git",
    devbranch = "main",
)
