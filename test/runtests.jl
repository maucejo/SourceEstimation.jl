# Test suite, one file per topic.
#
#   Pkg.test()                                   # everything
#   Pkg.test(test_args = ["gibbs", "sparse"])    # only the files whose name contains one of the arguments
include("setup.jl")

const TEST_FILES = ["problem", "regularization", "linsolve", "parameter_choice", "analysis", "sparse", "scaling", "additive_multiplicative",
                    "noise", "bayesian", "posterior", "strategy", "gibbs", "indicators", "quality",
                    "extensions"]    # last: loads Makie, whose absence is tested first

selected = isempty(ARGS) ? TEST_FILES : filter(f -> any(a -> occursin(a, f), ARGS), TEST_FILES)
isempty(selected) && error("no test file matches $(join(ARGS, ", ")), available: $(join(TEST_FILES, ", "))")

@testset "SourceEstimation.jl" begin
    @testset "$file" for file in selected
        include("$file.jl")
    end
end
