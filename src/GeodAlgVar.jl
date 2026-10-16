using Oscar
using LinearAlgebra
using OrdinaryDiffEq
using Logging
import OrdinaryDiffEq.SciMLBase: successful_retcode
import Oscar: lower_bound, upper_bound

export geodesic_distance, geodesic_distance_parametric, geodesic_ring, geodesic_system, lower_bound, upper_bound
export polynomial_ring, QQ

"""
    geodesic_distance(F, x, p, q; case = "real")

Computes the length of a geodesic from point `p` to point `q` on the real variety X = V(F), where
F is a vector of polynomials in the variables x = [x1, ..., xn].

The result is the length of the geodesic. It is not guaranteed to be the shortest one.
The points `p` and `q` must be smooth points of X.
"""

function geodesic_distance(F, x, p, q; case = "real")
    n = length(x)
    p, q = float.(p), float.(q)
    lengths = Float64[]

    formulas, _, _ = very_smart_rewriting(F, n; case = case)
    par = runge_kutta_data(formulas, n)

    targets = [q]
    if case == "projective"
        p, q = p / norm(p), q / norm(q)
        targets = [q, -q]
    end

    for qt in targets
        v = shoot_by_hand(runge_kutta_data_rhs, p, qt, qt - p, par)
        v === nothing || push!(lengths, norm(v))
    end
    isempty(lengths) && error("shooting did not converge")
    return minimum(lengths)
end



function geodesic_distance_parametric(φ, d, sp, sq; η = nothing, steps = 50)
    sp, sq = float.(sp), float.(sq)

    formulas, Jφ, η = parametric_rewriting(φ, d; η = η)
    par = runge_kutta_data(formulas, d)

    v = shoot_by_hand(runge_kutta_data_rhs, sp, sq, sq - sp, par)    
    if v === nothing                                                  
        v = (sq - sp) / steps
        for k in 1:steps
            target = sp + k / steps * (sq - sp)
            v = shoot_by_hand(runge_kutta_data_rhs, sp, target, v, par)
            v === nothing && error("shooting did not converge at step $k")
            k < steps && (v = v * (k + 1) / k)        
        end
    end

    u = vcat(sp, v)
    J = [tofun(numerator(f), 2d)(u) / tofun(denominator(f), 2d)(u) for f in Jφ]
    w = J * v                                       
    return sqrt(abs(sum(η .* w .^ 2)))              
end

function parametric_rewriting(φ, d; η = nothing)
    S, v = polynomial_ring(QQ, vcat(["s$i" for i in 1:d], ["ds$i" for i in 1:d]))
    K = fraction_field(S)
    s, ds = v[1:d], v[d+1:2d]
    f = φ(K.(s))
    n = length(f)
    η = η === nothing ? ones(Int, n) : η            

    Jφ = [derivative(fi, sj) for fi in f, sj in s]
    c = [sum(derivative(derivative(fi, s[j]), s[l]) * ds[j] * ds[l] for j in 1:d, l in 1:d) for fi in f]

    g = [sum(η[k] * Jφ[k, i] * Jφ[k, j] for k in 1:n) for i in 1:d, j in 1:d]    
    b = [-sum(η[k] * Jφ[k, i] * c[k] for k in 1:n) for i in 1:d]                
    sol = Oscar.solve(matrix(K, g), matrix(K, d, 1, b); side = :right)

    return [sol[i, 1] for i in 1:d], Jφ, η
end


function geodesic_ring(n::Int)
    R, v = polynomial_ring(QQ, vcat(["x$i" for i in 1:n], ["ddx$i" for i in 1:n]))
    return R, v[1:n], v[n+1:2n]
end

function geodesic_system(F, x, ddx, case)
    J = [derivative(f, xi) for f in F, xi in x]
    if case == "projective"
        M = matrix(vcat(permutedims(ddx), permutedims(x), J))
    else
        M = matrix(vcat(permutedims(ddx), J))
    end
    r = nrows(M)
    eqs = filter(!iszero, minors(M, r))
    return vcat(F, eqs)
end

function very_smart_rewriting(F, n; case = "real")
    S, v = polynomial_ring(QQ, vcat(["x$i" for i in 1:n], ["dx$i" for i in 1:n], ["ddx$i" for i in 1:n]))
    K = fraction_field(S)
    x, dx, ddx = v[1:n], v[n+1:2n], v[2n+1:3n]
    F = [hom(parent(f), S, vcat(x, ddx))(f) for f in F]

    G = case == "projective" ? vcat(F, sum(xi^2 for xi in x) - 1) : F


    minor_eqs = geodesic_system(F, x, ddx, case)[length(F)+1:end]
    der_2_F = [sum(derivative(g, x[j]) * ddx[j] for j in 1:n) +
               sum(derivative(derivative(g, x[j]), x[l]) * dx[j] * dx[l] for j in 1:n, l in 1:n) for g in G]
    eqs = vcat(minor_eqs, der_2_F)

    A = [derivative(e, d) for e in eqs, d in ddx]
    b = [-(e - sum(A[i, j] * ddx[j] for j in 1:n)) for (i, e) in enumerate(eqs)]
    sol = Oscar.solve(matrix(K, A), matrix(K, length(b), 1, K.(b)); side = :right)

    return [sol[i, 1] for i in 1:n], x, dx
end

# polynomial to function (for evaluation)
function tofun(f, m)
    cs = [Float64(c) for c in coefficients(f)]
    es = [e[1:m] for e in exponents(f)]
    all(all(iszero, e[m+1:end]) for e in exponents(f)) ||
        error("formula still depends on ddx")
    return u -> begin
        s = 0.0
        for (c, e) in zip(cs, es)
            t = c
            for j in 1:m
                e[j] == 0 || (t *= u[j]^e[j])
            end
            s += t
        end
        s
    end
end

function runge_kutta_data(ddx_formulas, n)
    num = [tofun(numerator(f), 2n) for f in ddx_formulas]
    den = [tofun(denominator(f), 2n) for f in ddx_formulas]
    return (num, den, n)
end


function runge_kutta_data_rhs(du, u, par, t)
    num, den, n = par
    du[1:n] .= u[n+1:2n]
    for i in 1:n
        du[n+i] = num[i](u) / den[i](u)
    end
end

function endpoint(rhs!, p, v, par = nothing)
    n = length(p)
    problem = ODEProblem(rhs!, vcat(p, v), (0.0, 1.0), par)
    sol = with_logger(NullLogger()) do                                          
        OrdinaryDiffEq.solve(problem, Vern9(); abstol = 1e-12, reltol = 1e-12)
    end
    successful_retcode(sol) || return fill(NaN, n)
    return sol.u[end][1:n]
end

function shoot_by_hand(rhs!, p, q, v, par; h = 1e-6, maxiter = 20)
    n = length(v)
    for _ in 1:maxiter
        X = endpoint(rhs!, p, v, par)
        any(isnan, X) && return nothing
        E = X - q
        norm(E) < 1e-11 && return v
        D = hcat([(endpoint(rhs!, p, v + h * e, par) - X) / h
                  for e in eachcol(Matrix(1.0I, n, n))]...)
        any(isnan, D) && return nothing
        v = v - D \ E
    end
    return nothing
end


#------- bounds -------#

"""
    lower_bound(p, q; metric = nothing)

Distance from p to q in R^n. For a Minkowski metric it is an upper bound for the proper time.
"""
function lower_bound(p::AbstractVector, q::AbstractVector; metric = nothing)
    if metric === nothing
        metric = ones(Int, length(p))
    end
    return metric_norm(p - q, metric)
end

"""
    upper_bound(param, sp, sq; metric = nothing, steps = 100000)

Length of the curve param(sp + t (sq - sp)), t in [0, 1], approximated by a polygon.
For a Minkowski metric it is a lower bound for the proper time.
"""
function upper_bound(param::Function, sp::AbstractVector, sq::AbstractVector; metric = nothing, steps = 100000)
    sp = float.(sp)
    sq = float.(sq)
    L = 0.0
    x = param(sp)
    for k in 1:steps
        y = param(sp + k / steps * (sq - sp))
        L = L + lower_bound(x, y; metric = metric)
        x = y
    end
    return L
end

function metric_norm(w, metric)
    return sqrt(abs(sum(metric[k] * w[k]^2 for k in 1:length(w))))
end

