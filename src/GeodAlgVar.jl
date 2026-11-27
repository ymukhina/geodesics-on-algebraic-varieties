
using Oscar
using LinearAlgebra
using OrdinaryDiffEq
using Logging
import OrdinaryDiffEq.SciMLBase: successful_retcode
import Oscar: lower_bound, upper_bound

export geodesic_distance, geodesic_distance_parametric, geodesic_ring, geodesic_system, lower_bound, upper_bound
export polynomial_ring, QQ


#------- implicit case: X = V(F) -------#

"""
    geodesic_distance(F, x, p, q; case = "real", metric = nothing)

Length of a geodesic from p to q on X = V(F). F is a vector of polynomials in the variables x
of `R, x, ddx = geodesic_ring(n)`, with exactly codim X polynomials.
metric is a vector of signs, e.g. [-1, 1, 1, 1, 1] for Minkowski space (default: all 1);
then the result is the proper time.
p and q must be smooth points of X. The geodesic is not necessarily the shortest one.
"""
function geodesic_distance(F, x, p, q; case = "real", metric = nothing)
    n = length(x)
    p = float.(p)
    q = float.(q)
    if metric === nothing
        metric = ones(Int, n)
    end

    if case == "projective"
        p = p / norm(p)
        q = q / norm(q)
        targets = [q, -q]
    else
        targets = [q]
    end

    formulas = very_smart_rewriting(F, n; case = case, metric = metric)
    par = runge_kutta_data(formulas, n)

    lengths = Float64[]
    for target in targets
        v = tangent_part(F, x, p, target - p; case = case)
        v = shoot_by_hand(runge_kutta_data_rhs, p, target, v, par)
        if v !== nothing
            push!(lengths, metric_norm(v, metric))
        end
    end

    if isempty(lengths)
        error("shooting did not converge")
    end
    return minimum(lengths)
end

"""
    tangent_part(F, x, p, w; case = "real")

Projection of the vector w onto the tangent space of X at p.
"""
function tangent_part(F, x, p, w; case = "real")
    n = length(x)
    J = [tofun(derivative(f, xi), n)(p) for f in F, xi in x]
    if case == "projective"
        J = vcat(J, permutedims(p))
    end
    return w - J' * ((J * J') \ (J * w))
end

"""
    geodesic_ring(n)

Polynomial ring in x1, ..., xn, ddx1, ..., ddxn.
"""
function geodesic_ring(n::Int)
    R, v = polynomial_ring(QQ, vcat(["x$i" for i in 1:n], ["ddx$i" for i in 1:n]))
    return R, v[1:n], v[n+1:2n]
end

"""
    geodesic_system(F, x, ddx, case; metric = nothing)

The polynomials F and the maximal minors of the matrix with rows ddx, x (if projective)
and the normal vectors metric .* grad(f) for f in F.
"""
function geodesic_system(F, x, ddx, case; metric = nothing)
    n = length(x)
    if metric === nothing
        metric = ones(Int, n)
    end
    J = [metric[j] * derivative(f, x[j]) for f in F, j in 1:n]
    if case == "projective"
        M = matrix(vcat(permutedims(ddx), permutedims(x), J))
    else
        M = matrix(vcat(permutedims(ddx), J))
    end
    minor_eqs = filter(!iszero, minors(M, nrows(M)))
    return vcat(F, minor_eqs)
end

"""
    very_smart_rewriting(F, n; case = "real", metric = nothing)

Solves the minors and the second derivatives of F for ddx.
Returns the formulas for ddx1, ..., ddxn in terms of x and dx.
"""
function very_smart_rewriting(F, n; case = "real", metric = nothing)
    S, v = polynomial_ring(QQ, vcat(["x$i" for i in 1:n], ["dx$i" for i in 1:n], ["ddx$i" for i in 1:n]))
    K = fraction_field(S)
    x = v[1:n]
    dx = v[n+1:2n]
    ddx = v[2n+1:3n]

    F = [hom(parent(f), S, vcat(x, ddx))(f) for f in F]
    minor_eqs = geodesic_system(F, x, ddx, case; metric = metric)[length(F)+1:end]

    if case == "projective"
        G = vcat(F, sum(x[i]^2 for i in 1:n) - 1)
    else
        G = F
    end
    second_derivatives = [sum(derivative(g, x[j]) * ddx[j] for j in 1:n) +
                          sum(derivative(derivative(g, x[j]), x[l]) * dx[j] * dx[l] for j in 1:n, l in 1:n)
                          for g in G]

    eqs = vcat(minor_eqs, second_derivatives)
    A = [derivative(e, d) for e in eqs, d in ddx]
    b = [-(eqs[i] - sum(A[i, j] * ddx[j] for j in 1:n)) for i in 1:length(eqs)]
    sol = Oscar.solve(matrix(K, A), matrix(K, length(b), 1, K.(b)); side = :right)

    return [sol[i, 1] for i in 1:n]
end


#------- parametric case: X = image of param -------#

"""
    geodesic_distance_parametric(param, d, sp, sq; metric = nothing, steps = 50)

Length of a geodesic from param(sp) to param(sq), where param: R^d -> R^n is a rational
parametrisation. metric is a vector of signs, e.g. [-1, 1, 1, 1, 1] for Minkowski space
(default: all 1); then the result is the proper time.
First shoots directly at sq; if this fails, uses continuation in the given number of steps.
"""
function geodesic_distance_parametric(param, d, sp, sq; metric = nothing, steps = 50)
    sp = float.(sp)
    sq = float.(sq)
    n = length(param(sp))
    if metric === nothing
        metric = ones(Int, n)
    end

    formulas, J = parametric_rewriting(param, d, metric)
    par = runge_kutta_data(formulas, d)

    v = shoot_by_hand(runge_kutta_data_rhs, sp, sq, sq - sp, par)
    if v === nothing
        v = (sq - sp) / steps
        for k in 1:steps
            target = sp + k / steps * (sq - sp)
            v = shoot_by_hand(runge_kutta_data_rhs, sp, target, v, par)
            if v === nothing
                error("shooting did not converge at step $k")
            end
            if k < steps
                v = v * (k + 1) / k
            end
        end
    end

    u = vcat(sp, v)
    Jp = [tofun(numerator(f), 2d)(u) / tofun(denominator(f), 2d)(u) for f in J]
    return metric_norm(Jp * v, metric)
end

"""
    parametric_rewriting(param, d, metric)

Solves (J^T M J) dds = -J^T M c for dds, where J is the Jacobian of param,
c_k = ds^T Hess(param_k) ds and M = diag(metric). Returns the formulas and J.
"""
function parametric_rewriting(param, d, metric)
    S, v = polynomial_ring(QQ, vcat(["s$i" for i in 1:d], ["ds$i" for i in 1:d]))
    K = fraction_field(S)
    s = v[1:d]
    ds = v[d+1:2d]
    f = param(K.(s))
    n = length(f)

    J = [derivative(f[k], s[i]) for k in 1:n, i in 1:d]
    c = [sum(derivative(derivative(f[k], s[j]), s[l]) * ds[j] * ds[l] for j in 1:d, l in 1:d) for k in 1:n]

    g = [sum(metric[k] * J[k, i] * J[k, j] for k in 1:n) for i in 1:d, j in 1:d]
    b = [-sum(metric[k] * J[k, i] * c[k] for k in 1:n) for i in 1:d]
    sol = Oscar.solve(matrix(K, g), matrix(K, d, 1, b); side = :right)

    return [sol[i, 1] for i in 1:d], J
end


#------- shoot me please -------#

"""
    tofun(f, m)

Turns a polynomial f in the first m variables into a Julia function.
"""
function tofun(f, m)
    cs = [Float64(c) for c in coefficients(f)]
    es = collect(exponents(f))
    for e in es
        if any(e[m+1:end] .!= 0)
            error("formula still depends on ddx")
        end
    end

    function fun(u)
        s = 0.0
        for k in 1:length(cs)
            t = cs[k]
            e = es[k]
            for j in 1:m
                if e[j] != 0
                    t = t * u[j]^e[j]
                end
            end
            s = s + t
        end
        return s
    end
    return fun
end

"""
    runge_kutta_data(formulas, n)

Numerators and denominators of the formulas for ddx as Julia functions.
"""
function runge_kutta_data(formulas, n)
    num = [tofun(numerator(f), 2n) for f in formulas]
    den = [tofun(denominator(f), 2n) for f in formulas]
    return (num, den, n)
end

"""
    runge_kutta_data_rhs(du, u, par, t)

Right-hand side of the first-order system x' = v, v' = num / den, with u = (x, v).
"""
function runge_kutta_data_rhs(du, u, par, t)
    num, den, n = par
    for i in 1:n
        du[i] = u[n+i]
        du[n+i] = num[i](u) / den[i](u)
    end
end

"""
    endpoint(rhs!, p, v, par)

Solves the ODE with x(0) = p, x'(0) = v and returns x(1) (NaNs if the solver fails).
"""
function endpoint(rhs!, p, v, par)
    n = length(p)
    problem = ODEProblem(rhs!, vcat(p, v), (0.0, 1.0), par)
    sol = with_logger(NullLogger()) do
        OrdinaryDiffEq.solve(problem, Vern9(); abstol = 1e-12, reltol = 1e-12)
    end
    if !successful_retcode(sol)
        return fill(NaN, n)
    end
    return sol.u[end][1:n]
end

"""
    shoot_by_hand(rhs!, p, q, v, par; h = 1e-6, maxiter = 20)

Newton's method for the initial velocity v with x(0) = p, x(1) = q.
Returns nothing if it does not converge.
"""
function shoot_by_hand(rhs!, p, q, v, par; h = 1e-6, maxiter = 20)
    n = length(v)
    for iter in 1:maxiter
        X = endpoint(rhs!, p, v, par)
        if any(isnan, X)
            return nothing
        end

        E = X - q
        if norm(E) < 1e-11
            return v
        end

        D = zeros(n, n)
        for j in 1:n
            w = copy(v)
            w[j] = w[j] + h
            D[:, j] = (endpoint(rhs!, p, w, par) - X) / h
        end
        if any(isnan, D)
            return nothing
        end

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

