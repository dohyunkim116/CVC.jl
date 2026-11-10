using CVC
using Test

@testset "CVC.jl" begin
    include("strata_test.jl")
    include("zero_variance_test.jl")
    include("km_ties_test.jl")
end
