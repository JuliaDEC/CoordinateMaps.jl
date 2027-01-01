using Documenter
using CoordinateMaps
using Test

DocMeta.setdocmeta!(
    CoordinateMaps, :DocTestSetup, :(using CoordinateMaps); recursive = true)

doctest(CoordinateMaps)
