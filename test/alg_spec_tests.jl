using Test
using IRKGaussLegendre, SciMLBase, DiffEqDevTools

@testset "IRKGL16 alg_spec metadata" begin
    if isdefined(SciMLBase, :alg_spec) && isdefined(SciMLBase, :ODEAlgSpec)
        specs = SciMLBase.alg_spec(IRKGL16)
        @test specs isa Tuple
        @test length(specs) == 2
        @test SciMLBase.alg_spec(typeof(IRKGL16())) == specs

        scalar_spec, simd_spec = specs
        @test scalar_spec isa SciMLBase.ODEAlgSpec
        @test simd_spec isa SciMLBase.ODEAlgSpec
        @test scalar_spec.id === :irkgl16
        @test simd_spec.id === :irkgl16_simd
        @test scalar_spec.name == "IRKGL16"
        @test simd_spec.name == "IRKGL16 SIMD"
        @test :simd ∉ scalar_spec.tags
        @test :simd in simd_spec.tags

        for spec in specs
            @test spec.provider === :irkgl
            @test spec.families === (:implicit_rk,)
            @test spec.domains === (:nonstiff,)
            @test spec.coverage === :comprehensive
            @test spec.dense === true
            @test spec.inplace === true
            @test spec.static === false
            @test spec.mass_matrix === false
            @test spec.applicable((; isinplace = true)) === true
            ok, reason = spec.applicable((; isinplace = false))
            @test ok === false
            @test reason isa String
        end

        @test IRKGL16(; scalar_spec.kwargs...) isa IRKGL16{8, false, false}
        @test IRKGL16(; simd_spec.kwargs...) isa IRKGL16{8, false, true}
    end

    if isdefined(DiffEqDevTools, :default_catalog)
        cat = DiffEqDevTools.default_catalog(; env = @__MODULE__)
        by_id = Dict(s.id => s for s in cat.specs)
        @test haskey(by_id, :irkgl16)
        @test haskey(by_id, :irkgl16_simd)
        for id in (:irkgl16, :irkgl16_simd)
            s = by_id[id]
            @test s.supports_dense === true
            @test s.supports_mass_matrix === false
            @test s.supports_static === false
        end

        f!(du, u, p, t) = (du[1] = u[1]; nothing)
        prob = ODEProblem(f!, [1.0], (0.0, 0.5))
        ref = solve(prob, IRKGL16(); abstol = 1.0e-12, reltol = 1.0e-12)
        profile = DiffEqDevTools.NonstiffODE(
            coverage = :comprehensive,
            outputs = (:endpoint, :dense),
            external = :available,
            include_simd = true,
            abstols = [1.0e-6],
            reltols = [1.0e-6],
        )
        plan = DiffEqDevTools.benchmark_plan(
            prob, profile;
            catalog = cat,
            reference = ref,
            env = @__MODULE__,
            problem_name = "IRKGL16SpecTest",
        )
        lane_ids = Dict(
            lane.name => lane.spec_ids for lane in plan.lanes
        )
        @test :irkgl16 in lane_ids[:endpoint]
        @test :irkgl16_simd in lane_ids[:endpoint]
        @test :irkgl16 in lane_ids[:dense_output]
        @test :irkgl16_simd in lane_ids[:dense_output]
        skipped_ids = Set(d.spec_id for d in plan.skipped)
        @test :irkgl16 ∉ skipped_ids
        @test :irkgl16_simd ∉ skipped_ids
    end
end
