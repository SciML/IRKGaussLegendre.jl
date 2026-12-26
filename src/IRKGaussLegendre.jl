__precompile__()

module IRKGaussLegendre

    import SciMLBase
    using DiffEqBase: DEVerbosity

    # The SciML common interface that IRKGaussLegendre reexports (see the second
    # `export` below), so that `using IRKGaussLegendre` on its own is enough to build an
    # ODE problem, solve it with `IRKGL16`, and inspect the result -- which is exactly
    # what the README's Quick Start and the docs examples do. Callbacks and the iterator
    # interface are deliberately absent: this solver implements only `__solve` and
    # honors no `callback` keyword. Every name stays owned and documented upstream.
    using SciMLBase: DEStats, EnsembleAnalysis, EnsembleDistributed, EnsembleProblem,
        EnsembleSerial, EnsembleSolution, EnsembleSplitThreads, EnsembleSummary,
        EnsembleThreads, NullParameters, ODEFunction, ODEProblem, ODESolution,
        ReturnCode, remake, solve, successful_retcode
    using SciMLLogging: AbstractVerbosityPreset, Standard, @SciMLMessage
    import LinearAlgebra
    using PrecompileTools: @compile_workload, @setup_workload
    using RecursiveArrayTools: DiffEqArray
    using SIMD: Vec, vload

    """
            CompiledFloats

        Floating-point element types supported by the compiled SIMD IRK implementation.

        ```jldoctest
        julia> using IRKGaussLegendre

        julia> Float64 <: CompiledFloats
        true
        ```
    """
    const CompiledFloats = Union{Float32, Float64}

    include("IRKCoefficients.jl")
    include("./simd/VecArray_def.jl")
    include("compensated_sum.jl")
    include("IRKGL16Solver.jl")
    include("IRKGL16Interpolation.jl")
    include("IRKGL16AuxFunctions.jl")
    include("IRKGL16step_fixed_seq.jl")
    include("IRKGL16step_adaptive_seq.jl")
    include("./simd/IRKGL16step_fixed_SIMD.jl")
    include("./simd/IRKGL16step_adaptive_SIMD.jl")
    include("./hybrid/IRKGL16step_fixed_HYBR.jl")
    include("./hybrid/IRKGL16step_adaptive_HYBR.jl")

    # Untyped lookup tables prevent inference from pulling unused step variants
    # (e.g., adaptive during a fixed-step solve) into `__solve`; `_irk_integrate!`
    # still specializes on the selected concrete step function type.
    const _SIMD_STEP_FUNCS = Any[
        IRKGLstep_SIMD_fixed!,          # adaptive=false, second_order_ode=false, fseq=false
        IRKGLstep_HYBR_fixed!,          # adaptive=false, second_order_ode=false, fseq=true
        IRKNGLstep_SIMD_fixed_2nd!,     # adaptive=false, second_order_ode=true,  fseq=false
        IRKNGLstep_HYBR_fixed_2nd!,     # adaptive=false, second_order_ode=true,  fseq=true
        IRKstep_SIMD_adaptive!,         # adaptive=true,  second_order_ode=false, fseq=false
        IRKstep_HYBR_adaptive!,         # adaptive=true,  second_order_ode=false, fseq=true
        IRKNGLstep_SIMD_adaptive_2nd!,  # adaptive=true,  second_order_ode=true,  fseq=false
        IRKNGLstep_HYBR_adaptive_2nd!,  # adaptive=true,  second_order_ode=true,  fseq=true
    ]

    const _SEQ_STEP_FUNCS = Any[
        IRKstep_fixed!,                 # adaptive=false, second_order_ode=false
        IRKNGLstep_fixed_2nd!,          # adaptive=false, second_order_ode=true
        IRKstep_adaptive!,              # adaptive=true,  second_order_ode=false
        IRKNGLstep_adaptive_2nd!,       # adaptive=true,  second_order_ode=true
    ]

    SciMLBase.allows_arbitrary_number_types(::IRKAlgorithm) = true
    SciMLBase.isautodifferentiable(::IRKAlgorithm) = true
    SciMLBase.forwarddiffs_model(::IRKAlgorithm) = false
    SciMLBase.forwarddiffs_model_time(::IRKAlgorithm) = false
    SciMLBase.allowscomplex(::IRKAlgorithm) = true
    SciMLBase.isadaptive(::IRKAlgorithm) = true
    SciMLBase.isdiscrete(::IRKAlgorithm) = false

    function _irkgl16_applicable(ctx)
        return ctx.isinplace ? true : (false, "IRKGL16 requires an in-place ODEProblem")
    end

    if isdefined(SciMLBase, :alg_spec) && isdefined(SciMLBase, :ODEAlgSpec)
        SciMLBase.alg_spec(::Type{<:IRKGL16}) = (
            SciMLBase.ODEAlgSpec(
                id = :irkgl16,
                name = "IRKGL16",
                provider = :irkgl,
                families = (:implicit_rk,),
                domains = (:nonstiff,),
                coverage = :comprehensive,
                tags = (:external, :irkgl, :implicit_rk),
                kwargs = (simd = false,),
                applicable = _irkgl16_applicable,
                dense = true,
                inplace = true,
                static = false,
                mass_matrix = false,
            ),
            SciMLBase.ODEAlgSpec(
                id = :irkgl16_simd,
                name = "IRKGL16 SIMD",
                provider = :irkgl,
                families = (:implicit_rk,),
                domains = (:nonstiff,),
                coverage = :comprehensive,
                tags = (:external, :irkgl, :implicit_rk, :simd),
                kwargs = (simd = true,),
                applicable = _irkgl16_applicable,
                dense = true,
                inplace = true,
                static = false,
                mass_matrix = false,
            ),
        )
    end

    export IRKGL16, IRKAlgorithm
    export tcoeffs, CompiledFloats

    # Reexported SciML common interface; approved via `reexports_allow` in test/qa/qa.jl.
    export DEStats, EnsembleAnalysis, EnsembleDistributed, EnsembleProblem,
        EnsembleSerial, EnsembleSolution, EnsembleSplitThreads, EnsembleSummary,
        EnsembleThreads, NullParameters, ODEFunction, ODEProblem, ODESolution,
        ReturnCode, remake, solve, successful_retcode

    @setup_workload begin
        @compile_workload begin
            function precompile_rhs!(du, u, p, t)
                du[1] = u[1]
                return nothing
            end

            prob = SciMLBase.ODEProblem(precompile_rhs!, [1.0], (0.0, 0.1))
            SciMLBase.solve(prob, IRKGL16(); adaptive = false, dt = 0.05)
        end
    end

end # module
