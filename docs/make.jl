using OEDGEReader
using Documenter

DocMeta.setdocmeta!(OEDGEReader, :DocTestSetup, :(using OEDGEReader); recursive=true)

makedocs(;
    modules=[OEDGEReader],
    authors="Jerome Guterl",
    sitename="OEDGEReader.jl",
    format=Documenter.HTML(;
        canonical="https://jguterl.github.io/OEDGEReader.jl",
        edit_link="main",
        assets=String[],
    ),
    pages=[
        "Home" => "index.md",
    ],
)

deploydocs(;
    repo="github.com/jguterl/OEDGEReader.jl",
    devbranch="main",
)
