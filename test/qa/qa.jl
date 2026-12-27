using SciMLTesting, IRKGaussLegendre, JET, Test

# The SciML common interface IRKGaussLegendre deliberately reexports so that
# `using IRKGaussLegendre` is enough to build and solve an ODE problem, as the README's
# Quick Start does. Owned and documented upstream; kept in sync with the reexport
# `export` block in src/IRKGaussLegendre.jl.
const REEXPORTS = (
    :DEStats, :EnsembleAnalysis, :EnsembleDistributed, :EnsembleProblem, :EnsembleSerial,
    :EnsembleSolution, :EnsembleSplitThreads, :EnsembleSummary, :EnsembleThreads,
    :NullParameters, :ODEFunction, :ODEProblem, :ODESolution, :ReturnCode, :remake,
    :solve, :successful_retcode,
)

run_qa(IRKGaussLegendre; reexports_allow = REEXPORTS)

@testset "Extrapolation coefficient inference" begin
    JET.@test_opt target_modules = (IRKGaussLegendre,) IRKGaussLegendre._extrapolation_coefficients!(
        zeros(2, 2), [0.0, 1.0], [1.0 3.0; 2.0 6.0], [0.25, 0.75]
    )
end

@testset "Reexport surface" begin
    # Every approved reexport must actually be reachable from `using IRKGaussLegendre`,
    # so the allow-list cannot drift into approving names the package no longer provides.
    @testset "$name" for name in REEXPORTS
        @test name in names(IRKGaussLegendre)
        @test isdefined(@__MODULE__, name)
    end
end
