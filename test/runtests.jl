using Test
using SafeTestsets

@safetestset "Data tests" begin
    include("data_tests.jl")
end
@safetestset "Utils tests" begin
    include("utils_tests.jl")
end
@safetestset "Metadata tests" begin
    include("metadata_tests.jl")
end
@safetestset "Weights tests" begin
    include("weights_tests.jl")
end
