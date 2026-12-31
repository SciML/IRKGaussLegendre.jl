"""
    tcoeffs{T}

Container for the Gauss-Legendre tableau and interpolation coefficients used by
the IRK solver.

`tcoeffs` is part of the low-level solver API. Most applications should create
an [`IRKGL16`](@ref) algorithm and pass it to `solve` instead of constructing
this container directly.
"""
struct tcoeffs{tType}
    mu::Array{tType, 2}
    c::Array{tType, 1}
    b::Array{tType, 1}
    nu::Array{tType, 2}
    alpha::Array{tType, 1}
    X::Array{tType, 1}
    Y::Array{tType, 2}
    Z::Array{tType, 1}
    kappa::Array{tType, 1}
    X2::Array{tType, 1}
    Y2::Array{tType, 2}
    Z2::Array{tType, 1}
    eta::Array{tType, 2}
end

struct tcache{uType, realuType, tType, fT, pT}
    odef::fT # function defining the ODE system
    p::pT # parameters and so
    abstol::tType
    reltol::tType
    U::Array{uType, 1}
    U_::Array{uType, 1}
    L::Array{uType, 1}
    L_::Array{uType, 1}
    F::Array{uType, 1}
    Dmin::realuType
    maxiters::Int
    maxtrials::Int
    step_number::typeof(Ref(0))
    initial_extrap::Bool
    length_u::Int
    length_q::Int
    tf::tType
    lambdas::Array{tType, 1}
    verbose::DEVerbosity
end

struct tcoeffs_SIMD{floatT, s_}
    b::Vec{s_, floatT}
    c::Vec{s_, floatT}
    mu::VecArray{s_, floatT, 2}
    nu::VecArray{s_, floatT, 2}
    alpha::Vec{s_, floatT}
    X::Array{floatT, 1}
    Y::Array{floatT, 2}
    Z::Array{floatT, 1}
    nu_::Array{floatT, 2}
    kappa::Vec{s_, floatT}
    kappa_::Array{floatT, 1}
    X2::Array{floatT, 1}
    Y2::Array{floatT, 2}
    Z2::Array{floatT, 1}
    eta::VecArray{s_, floatT, 2}
end

struct IRKGL_SIMD_Cache{realuType, floatT, fType, pType, s_, dim_}
    odef::fType # function defining the ODE system
    p::pType # parameters and so
    abstol::floatT
    reltol::floatT
    U::VecArray{s_, floatT, dim_}
    U_::VecArray{s_, floatT, dim_}
    L::VecArray{s_, floatT, dim_}
    L_::VecArray{s_, floatT, dim_}
    F::VecArray{s_, floatT, dim_}
    Dmin::realuType
    maxiters::Int
    maxtrials::Int
    step_number::typeof(Ref(0))
    initial_extrap::Bool
    length_u::Int
    length_q::Int
    tf::floatT
    lambdas::Array{floatT, 1}
    verbose::DEVerbosity
end

"""
    IRKAlgorithm

Abstract base type for algorithms provided by IRKGaussLegendre.

```jldoctest
julia> using IRKGaussLegendre

julia> IRKGL16() isa IRKAlgorithm
true
```
"""
abstract type IRKAlgorithm{
    s,
    second_order_ode,
    simd,
    fseq,
    maxtrials,
    initial_extrapolation,
} <: SciMLBase.AbstractODEAlgorithm end
"""
    IRKGL16

Algorithm configuration for the 16th-order implicit Runge-Kutta
Gauss-Legendre method.
"""
struct IRKGL16{
        s,
        second_order_ode,
        simd,
        fseq,
        maxtrials,
        initial_extrapolation,
    } <: IRKAlgorithm{
        s,
        second_order_ode,
        simd,
        fseq,
        maxtrials,
        initial_extrapolation,
    } end
"""
    IRKGL16(; s = 8, second_order_ode = false, simd = true, fseq = true,
            maxtrials = 5, initial_extrapolation = true)

A 16th order implicit Runge-Kutta Gauss-Legendre integrator for high-precision
numerical integration of non-stiff ODE systems. The default 8-stage scheme is
based on Gauss-Legendre nodes, making it symplectic and well-suited for
Hamiltonian and other geometric-structure-preserving problems.

## Keyword Arguments

  - `s`: Number of stages (default `8`, giving 16th order accuracy).
  - `second_order_ode`: Set to `true` for second-order differential equations
    (default `false`).
  - `simd`: Enable the SIMD-vectorized implementation for `Float32`/`Float64`
    state (default `true`).
  - `fseq`: Use the hybrid step implementation (default `true`).
  - `maxtrials`: Maximum number of attempts to accept an adaptive step size
    (default `5`).
  - `initial_extrapolation`: Use extrapolation from the previous step for stage
    initialization (default `true`).

Step-size control and tolerances (`dt`, `adaptive`, `abstol`, `reltol`,
`maxiters`, `saveat`, `save_everystep`, `dense`) are passed to `solve` as common
solver keyword arguments. When every step is saved (the default), the solution is
dense: `sol(t)` evaluates the collocation polynomial of the step containing `t`
(the polynomial the `saveat` path uses, except that `second_order_ode` position
components use the Nyström interpolant instead), and `sol(t, Val{1})` evaluates
the first derivative of that interpolant. With `dense = false` the solution
interpolates linearly between saved points.

# Example

```jldoctest
julia> using IRKGaussLegendre, SciMLBase

julia> f!(du, u, p, t) = (du .= u);

julia> prob = ODEProblem(f!, [1.0], (0.0, 0.1));

julia> sol = solve(prob, IRKGL16(); abstol = 1e-9, reltol = 1e-9);

julia> sol.retcode == ReturnCode.Success
true
```
"""
function IRKGL16(;
        s = 8,
        second_order_ode = false,
        #simd = eltype(prob.u0)<:Union{Float32,Float64} ? true : false,
        simd = true,
        fseq = true,
        maxtrials = 5,
        initial_extrapolation = true
    )
    return IRKGL16{
        s,
        second_order_ode,
        simd,
        fseq,
        maxtrials,
        initial_extrapolation,
    }()
end

function _fill_tableau_interp!(X, Y, X2, Y2, mu, c, s, ::Type{tType}) where {tType}
    @inbounds for i in 1:s
        X[i] = -c[s - i + 1]
    end
    @inbounds X[s + 1] = zero(tType)

    @inbounds for j in 1:s, i in 1:s
        Y[i, j] = mu[i, j]
    end
    @inbounds for i in 1:s
        Y[i, s + 1] = zero(tType)
    end

    @inbounds X2[1] = zero(tType)
    @inbounds for i in 1:s
        X2[i + 1] = c[i]
    end

    @inbounds for i in 1:s
        Y2[i, 1] = zero(tType)
    end
    @inbounds for j in 1:s, i in 1:s
        Y2[i, j + 1] = mu[j, i]
    end
    return nothing
end

function _compute_save_times(saveat, t0::tType, tf::tType) where {tType}
    return if saveat isa Number
        if tf > t0
            return sort(union(collect(t0:saveat:tf), tf))
        else
            return sort(union(collect(tf:saveat:t0), t0), rev = true)
        end
    elseif saveat isa AbstractVector
        forward = tf >= t0
        all(t -> forward ? t >= t0 : t <= t0, saveat) ||
            throw(ArgumentError("Vector saveat times must not precede the start of tspan"))
        # Times beyond the final endpoint are never reached.
        in_span = filter(t -> forward ? t <= tf : t >= tf, saveat)
        return sort(union(t0, in_span, tf); rev = !forward)
    else
        error("Unsupported saveat format")
    end
end

function _interp_saveat_seq!(
        tt, uu, ux, uj_, tj_, tj1, dts2, signdt, save_times, next_save_index,
        X2, Y2, Z2, kappa, L, indices, s
    )
    while signdt * (tj1 - save_times[next_save_index]) > 0
        theta = abs((save_times[next_save_index] - tj_) / dts2)
        Z2[1] = theta
        PolInterp!(kappa, X2, Y2, Z2)
        for k in indices
            dUik = kappa[1] * L[1][k]
            for js in 2:s
                dUik = muladd(kappa[js], L[js][k], dUik)
            end
            ux[k] = uj_[k] + dUik
        end
        push!(tt, save_times[next_save_index])
        push!(uu, copy(ux))
        next_save_index += 1
    end
    return next_save_index
end

function _interp_saveat_simd!(
        tt, uu, ux, uj_, tj_, tj1, dts2, signdt, save_times, next_save_index,
        X2, Y2, Z2, kappa_matrix, kappa_buf, L, indices, ::Val{s}, ::Type{floatType}
    ) where {s, floatType}
    while signdt * (tj1 - save_times[next_save_index]) > 0
        theta = abs((save_times[next_save_index] - tj_) / dts2)
        Z2[1] = theta
        PolInterp!(kappa_matrix, X2, Y2, Z2)
        kappa = vload(Vec{s, floatType}, kappa_buf, 1)
        for k in indices
            Lk = L[k]
            ux[k] = uj_[k] + sum(Lk * kappa)
        end
        push!(tt, save_times[next_save_index])
        push!(uu, copy(ux))
        next_save_index += 1
    end
    return next_save_index
end

function _build_dense_interp(
        tt, uu, hh, Ls, X2, Y2, dense_c, dense_b, dense_eta, s,
        ::Type{tType}, second_order_ode::Bool, len_u::Int
    ) where {tType}
    XD = copy(dense_c)
    YD = zeros(tType, s, s)
    @inbounds for i in 1:s
        YD[i, i] = inv(dense_b[i])
    end
    if second_order_ode
        X3 = Vector{tType}(undef, s + 2)
        @inbounds X3[1] = zero(tType)
        @inbounds for i in 1:s
            X3[i + 1] = dense_c[i]
        end
        @inbounds X3[s + 2] = one(tType)

        Y3 = Matrix{tType}(undef, s, s + 2)
        @inbounds for i in 1:s
            Y3[i, 1] = zero(tType)
        end
        @inbounds for j in 1:s, i in 1:s
            Y3[i, j + 1] = dense_eta[j, i]
        end
        @inbounds for i in 1:s
            Y3[i, s + 2] = one(tType) - dense_c[i]
        end
    else
        X3 = tType[]
        Y3 = zeros(tType, s, 0)
    end
    return IRKGLInterpolation(
        tt, uu, hh, Ls, copy(X2), copy(Y2), X3, Y3, XD, YD,
        second_order_ode ? div(len_u, 2) : 0
    )
end

function _irk_integrate!(
        step_fun::SF, prob, alg, u0::uType, t0::tType, tf::tType,
        signdt, dts, stats, coeffs, cache,
        dense_c, dense_b, dense_eta, X2, Y2, Z2, kappa_buf,
        ::Val{s}, ::Val{use_simd}, ::Val{second_order_ode},
        save_everystep::Bool, saveat, save_start, save_end, dense::Bool, verbose
    ) where {SF, uType, tType, s, use_simd, second_order_ode}
    has_saveat = saveat !== nothing
    kappa = reshape(kappa_buf, s, 1)
    if has_saveat
        save_everystep = false
        save_times = _compute_save_times(saveat, t0, tf)
    else
        save_times = tType[]
    end
    next_save_index = 2  # start saving after t0
    explicit_save_times = saveat isa AbstractVector && !isempty(saveat)
    save_start = something(save_start, !explicit_save_times || t0 in saveat)
    save_end = something(save_end, !explicit_save_times || tf in saveat)

    dense = dense && save_everystep && save_start && save_end
    hh = tType[]
    Ls = Matrix{eltype(u0)}[]

    #   initialization output variables
    uu = uType[]
    tt = tType[]

    if save_start
        push!(uu, copy(u0))
        push!(tt, t0)
    end

    tj = [t0, zero(t0)]
    uj = copy(u0)
    ej = zero(u0)
    ux = copy(u0)  # to compute saveat
    indices = eachindex(uj)
    uj_ = copy(uj)
    tj_ = tj[1]

    cont = true
    error_warn = 0
    step_retcode = true
    L = cache.L
    floatType = eltype(u0)

    while cont
        tj_ = tj[1]

        if has_saveat
            uj_ .= uj
        end

        cache.step_number[] += 1
        step_retcode = step_fun(
            tj,
            uj,
            ej,
            dts,
            stats,
            coeffs,
            cache
        )

        if !step_retcode
            error_warn = 1
            cont = false
            break
        end

        if dense
            push!(hh, dts[2] * dts[3])
            _store_step_L!(Ls, L, indices, s, use_simd)
        end

        if tj[1] == tf
            cont = false
            break
        end

        if save_everystep
            push!(tt, tj[1])
            push!(uu, copy(uj))
        elseif has_saveat
            if use_simd
                next_save_index = _interp_saveat_simd!(
                    tt, uu, ux, uj_, tj_, tj[1], dts[2], signdt, save_times, next_save_index,
                    X2, Y2, Z2, kappa, kappa_buf, L, indices, Val(s), floatType
                )
            else
                next_save_index = _interp_saveat_seq!(
                    tt, uu, ux, uj_, tj_, tj[1], dts[2], signdt, save_times, next_save_index,
                    X2, Y2, Z2, kappa, L, indices, s
                )
            end
            if tj[1] == save_times[next_save_index]
                push!(tt, tj[1])
                push!(uu, copy(uj))
                next_save_index += 1
            end
        end
    end

    stats.naccept = cache.step_number[]

    if error_warn != 0
        @SciMLMessage("Error during the integration warn=$error_warn", verbose, :max_iters)
        return SciMLBase.build_solution(
            prob, alg, tt, uu, stats = stats, retcode = ReturnCode.Failure
        )
    end

    if has_saveat
        if use_simd
            _interp_saveat_simd!(
                tt, uu, ux, uj_, tj_, tj[1], dts[2], signdt, save_times, next_save_index,
                X2, Y2, Z2, kappa, kappa_buf, L, indices, Val(s), floatType
            )
        else
            _interp_saveat_seq!(
                tt, uu, ux, uj_, tj_, tj[1], dts[2], signdt, save_times, next_save_index,
                X2, Y2, Z2, kappa, L, indices, s
            )
        end
    end

    if save_end
        push!(uu, copy(uj))
        push!(tt, tj[1])
    end

    if dense
        interp = _build_dense_interp(
            tt, uu, hh, Ls, X2, Y2, dense_c, dense_b, dense_eta, s,
            tType, second_order_ode, length(u0)
        )
        return SciMLBase.build_solution(
            prob, alg, tt, uu, stats = stats, retcode = ReturnCode.Success,
            dense = true, interp = interp
        )
    else
        return SciMLBase.build_solution(
            prob, alg, tt, uu, stats = stats, retcode = ReturnCode.Success
        )
    end
end

function _solve_simd!(
        prob, alg::IRKGL16{s, second_order_ode, simd, fseq, maxtrials, initial_extrapolation},
        f::fT, u0::uType, t0::tType, tf::tType, dtprev, signdt, dts, abstol, reltol,
        Dmin, step_number, length_u, length_q, maxiters, save_everystep, saveat,
        save_start, save_end, dense, adaptive::Bool, verbose, stats
    ) where {s, second_order_ode, simd, fseq, maxtrials, initial_extrapolation, fT, uType, tType}
    floatType = eltype(u0)
    coeffs_base = tcoeffs{tType}(
        zeros(s, s), zeros(s), zeros(s), zeros(s, s),
        zeros(s), zeros(s + 1), zeros(s, s + 1), zeros(s),
        zeros(s), zeros(s + 1), zeros(s, s + 1), zeros(1),
        zeros(s, s)
    )
    mu_ = coeffs_base.mu
    c_ = coeffs_base.c
    b_ = coeffs_base.b
    nu_ = coeffs_base.nu
    alpha_ = coeffs_base.alpha
    X = coeffs_base.X
    Y = coeffs_base.Y
    Z = coeffs_base.Z
    kappa_ = coeffs_base.kappa
    X2 = coeffs_base.X2
    Y2 = coeffs_base.Y2
    Z2 = coeffs_base.Z2
    eta_ = coeffs_base.eta

    EstimateCoeffs!(s, alpha_, tType)
    GaussLegendreCoefficients!(s, mu_, c_, b_, eta_, tType)
    _fill_tableau_interp!(X, Y, X2, Y2, mu_, c_, s, tType)
    Z .= c_
    if dtprev != 0
        nu_ .= -(PolInterp(X, Y, Z))'
    end

    dims = size(u0)
    c = vload(Vec{s, floatType}, c_, 1)
    b = vload(Vec{s, floatType}, b_, 1)
    nu = VecArray{s, floatType, 2}(nu_)
    mu = VecArray{s, floatType, 2}(mu_)
    alpha = vload(Vec{s, floatType}, alpha_, 1)
    kappa = vload(Vec{s, floatType}, kappa_, 1)
    eta = VecArray{s, floatType, 2}(eta_)

    nd = length(dims) + 1
    U = VecArray{s, Float64, nd}(zeros(Float64, s, dims...))
    U_ = VecArray{s, Float64, nd}(zeros(Float64, s, dims...))
    L = VecArray{s, Float64, nd}(zeros(Float64, s, dims...))
    L_ = VecArray{s, Float64, nd}(zeros(Float64, s, dims...))
    F = VecArray{s, Float64, nd}(zeros(Float64, s, dims...))

    coeffs = tcoeffs_SIMD(
        b, c, mu, nu, alpha, X, Y, Z, nu_, kappa, kappa_, X2, Y2, Z2, eta
    )

    cache = IRKGL_SIMD_Cache(
        f, prob.p, abstol, reltol,
        U, U_, L, L_, F,
        Dmin, maxiters, maxtrials, step_number,
        initial_extrapolation, length_u, length_q, tf,
        fill(zero(tType), 2),
        verbose
    )

    step_idx = 1 + (fseq ? 1 : 0) + (second_order_ode ? 2 : 0) + (adaptive ? 4 : 0)
    # Single lookup through `_SIMD_STEP_FUNCS` keeps Julia from inferring the
    # unused step variants for this call's concrete cache and RHS types; inside
    # `_irk_integrate!`, `step_fun::SF` is fully specialized.
    return _irk_integrate!(
        _SIMD_STEP_FUNCS[step_idx], prob, alg, u0, t0, tf, signdt, dts, stats, coeffs, cache,
        c_, b_, eta_, X2, Y2, Z2, kappa_, Val(s), Val(true), Val(second_order_ode),
        save_everystep, saveat, save_start, save_end, dense, verbose
    )
end

function _solve_seq!(
        prob, alg::IRKGL16{s, second_order_ode, simd, fseq, maxtrials, initial_extrapolation},
        f::fT, u0::uType, t0::tType, tf::tType, dtprev, signdt, dts, abstol, reltol,
        Dmin, step_number, length_u, length_q, maxiters, save_everystep, saveat,
        save_start, save_end, dense, adaptive::Bool, verbose, stats
    ) where {s, second_order_ode, simd, fseq, maxtrials, initial_extrapolation, fT, uType, tType}
    coeffs = tcoeffs{tType}(
        zeros(s, s), zeros(s), zeros(s),
        zeros(s, s), zeros(s), zeros(s + 1), zeros(s, s + 1), zeros(s),
        zeros(s), zeros(s + 1), zeros(s, s + 1), zeros(1),
        zeros(s, s)
    )

    (; mu, c, b, nu, alpha, X, Y, Z, kappa, X2, Y2, Z2, eta) = coeffs
    EstimateCoeffs!(s, alpha, tType)
    GaussLegendreCoefficients!(s, mu, c, b, eta, tType)
    _fill_tableau_interp!(X, Y, X2, Y2, mu, c, s, tType)
    Z .= c
    if dtprev != 0
        nu .= -(PolInterp(X, Y, Z))'
    end

    U = Array{uType}(undef, s)
    U_ = Array{uType}(undef, s)
    L = Array{uType}(undef, s)
    L_ = Array{uType}(undef, s)
    F = Array{uType}(undef, s)
    for i in 1:s
        U[i] = zero(u0)
        U_[i] = zero(u0)
        L[i] = zero(u0)
        L_[i] = zero(u0)
        F[i] = zero(u0)
    end

    cache = tcache(
        f,
        prob.p,
        abstol,
        reltol,
        U,
        U_,
        L,
        L_,
        F,
        Dmin,
        maxiters,
        maxtrials,
        step_number,
        initial_extrapolation,
        length_u,
        length_q,
        tf,
        fill(zero(tType), 2),
        verbose
    )

    step_idx = 1 + (second_order_ode ? 1 : 0) + (adaptive ? 2 : 0)
    return _irk_integrate!(
        _SEQ_STEP_FUNCS[step_idx], prob, alg, u0, t0, tf, signdt, dts, stats, coeffs, cache,
        c, b, eta, X2, Y2, Z2, kappa, Val(s), Val(false), Val(second_order_ode),
        save_everystep, saveat, save_start, save_end, dense, verbose
    )
end

function _initial_dt(f::fT, u0, p, t0, abstol, reltol, ::Type{tType}) where {fT, tType}
    d0 = MyNorm(u0, abstol, reltol)
    du0 = similar(u0)
    f(du0, u0, p, t0)
    d1 = MyNorm(du0, abstol, reltol)
    if d0 < 1.0e-5 || d1 < 1.0e-5
        return convert(tType, 1.0e-6)
    else
        return convert(tType, 0.01 * (d0 / d1))
    end
end

function SciMLBase.__solve(
        prob::SciMLBase.AbstractODEProblem{
            uType,
            tspanType,
            isinplace,
        },
        alg::IRKGL16{
            s,
            second_order_ode,
            simd,
            fseq,
            maxtrials,
            initial_extrapolation,
        },
        args...;
        dt = zero(eltype(tspanType)),
        maxiters = 100,
        save_everystep = true,
        saveat = nothing,
        save_start = nothing,
        save_end = nothing,
        dense = save_everystep && saveat === nothing,
        adaptive = true,
        reltol = eltype(tspanType)(1.0e-6),
        abstol = eltype(tspanType)(1.0e-6),
        verbose = Standard(),
        kwargs...
    ) where {
        uType,
        tspanType,
        isinplace,
        s,
        second_order_ode,
        simd,
        fseq,
        maxtrials,
        initial_extrapolation,
    }
    checks = true
    verbose = normalize_verbose(verbose)

    stats = SciMLBase.DEStats(0)

    (; u0, tspan, p) = prob

    if (prob.f isa ODEFunction)
        f = SciMLBase.unwrapped_f(prob.f)
    else
        @SciMLMessage("Error: incorrect ODEFunction", verbose, :mismatched_input_output_type)
        sol = SciMLBase.build_solution(
            prob, alg, [prob.tspan[1]], [u0], stats = stats, retcode = ReturnCode.Failure
        )
        return (sol)
    end

    t0 = prob.tspan[1]
    tf = prob.tspan[2]

    tType = eltype(tspanType)
    # The SIMD code paths only apply to Float32/Float64 state; for any other
    # element type (e.g. BigFloat) we fall back to the generic implementation,
    # regardless of the `simd` algorithm option.
    use_simd = simd && eltype(u0) <: Union{Float32, Float64}

    abstol = convert(tType, abstol)
    reltol = convert(tType, reltol)

    if (dt == 0)
        dt = _initial_dt(f, u0, p, t0, abstol, reltol, tType)
    end

    dt = min(abs(dt), abs(tf - t0))
    signdt = sign(tspan[2] - tspan[1])

    if !adaptive
        dtprev = dt
    else
        dtprev = zero(tType)
    end

    dts = [dt, dtprev, signdt]

    Dmin = similar(real(u0))
    step_number = Ref{Int}(0)
    length_u = length(u0)
    length_q = div(length_u, 2)

    if use_simd
        return _solve_simd!(
            prob, alg, f, u0, t0, tf, dtprev, signdt, dts, abstol, reltol,
            Dmin, step_number, length_u, length_q, maxiters, save_everystep, saveat,
            save_start, save_end, dense, adaptive, verbose, stats
        )
    else
        return _solve_seq!(
            prob, alg, f, u0, t0, tf, dtprev, signdt, dts, abstol, reltol,
            Dmin, step_number, length_u, length_q, maxiters, save_everystep, saveat,
            save_start, save_end, dense, adaptive, verbose, stats
        )
    end
end
