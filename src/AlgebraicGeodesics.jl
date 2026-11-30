
using Oscar
using LinearAlgebra
using OrdinaryDiffEq
using Logging
import OrdinaryDiffEq.SciMLBase: successful_retcode
import Oscar: lower_bound, upper_bound

export geodesic, geodesic_distance, geodesic_equations, geodesic_distance_parametric, geodesic_ring, geodesic_system, lower_bound, upper_bound
export polynomial_ring, QQ


#------- implicit case: X = V(F), Algorithm 1 of the paper -------#

function geodesic_distance(F, x, p, q; K = 10, eps = 1e-8, delta = 1e-11, case = "real", metric = nothing)
    g = geodesic(F, x, p, q; K = K, eps = eps, delta = delta, case = case, metric = metric)
    return g.length
end

function geodesic(F, x, p, q; K = 10, eps = 1e-8, delta = 1e-11, case = "real", metric = nothing,
                  maxiter = 20, npoints = nothing, tol = nothing)
    n = length(x)
    p = float.(p)
    q = float.(q)
    if metric === nothing
        metric = ones(Int, n)
    end
    if npoints !== nothing
        K = npoints - 1
    end
    if tol !== nothing
        eps = tol
    end

    if case == "projective"
        p = p / norm(p)
        q = q / norm(q)
        targets = [q, -q]
    else
        targets = [q]
    end

    # line 1: the geodesic equations x'' = R(x, x')
    par = runge_kutta_data(geodesic_equations(F, x; case = case, metric = metric), n)
    vd = variety_residual_data(F, x; case = case)
    B = tangent_basis(F, x, p; case = case)

    best = nothing
    for target in targets
        # line 2: the first guess for v
        v = tangent_part(F, x, p, target - p; case = case)
        g = gauss_newton_shooting(p, target, v, par, vd, B, K, eps, delta, metric; maxiter = maxiter)
        if g !== nothing && (best === nothing || metric_norm(g.v, metric) < metric_norm(best.v, metric))
            best = g
        end
    end
    if best === nothing
        error("fail: a check |F| <= eps failed, or the Gauss-Newton method did not converge")
    end
    return (length = metric_norm(best.v, metric),
            velocity = best.v,
            t = collect(0:K) ./ K,
            points = best.P,
            velocities = best.W,
            residual = [variety_residual(vcat(best.P[:, k], best.W[:, k]), vd) for k in 1:K+1],
            drift = best.drift,
            iterations = best.iterations)
end

function geodesic_equations(F, x; case = "real", metric = nothing)
    n = length(x)
    if metric === nothing
        metric = ones(Int, n)
    end
    S, u = polynomial_ring(QQ, vcat(["x$i" for i in 1:n], ["v$i" for i in 1:n]))
    y = u[1:n]
    w = u[n+1:2n]
    G = [hom(parent(f), S, vcat(y, [zero(S) for _ in 1:ngens(parent(f)) - n]))(f) for f in F]
    if case == "projective"
        push!(G, sum(y[i]^2 for i in 1:n) - 1)
    end
    c = length(G)
    J = [derivative(g, y[j]) for g in G, j in 1:n]
    Q = [sum(derivative(J[i, k], y[l]) * w[k] * w[l] for k in 1:n, l in 1:n) for i in 1:c]
    A = [sum(metric[k] * J[i, k] * J[j, k] for k in 1:n) for i in 1:c, j in 1:c]
    KS = fraction_field(S)
    lambda = Oscar.solve(matrix(KS, A), matrix(KS, c, 1, KS.(Q)); side = :right)
    return [-metric[i] * sum(J[j, i] * lambda[j, 1] for j in 1:c) for i in 1:n]
end

values_at(vd, y) = [f(y) for f in vd[1]]
jacobian_at(vd, y) = [vd[2][i, j](y) for i in 1:size(vd[2], 1), j in 1:vd[3]]

function newton_onto_variety(y, vd; maxiter = 10)
    for _ in 1:maxiter
        J = jacobian_at(vd, y)
        dy = J' * ((J * J') \ values_at(vd, y))
        y = y - dy
        if norm(dy) <= 1e-15 * max(1.0, norm(y))
            break
        end
    end
    return y
end

function tangent_projection(J, w, metric)
    M = Diagonal(float.(metric))
    return w - M * (J' * ((J * M * J') \ (J * w)))
end

function shoot(p, v, par, vd, K, eps, metric)
    n = length(p)
    P = zeros(n, K + 1)
    W = zeros(n, K + 1)
    P[:, 1] = p
    W[:, 1] = v
    drift = 0.0
    for k in 1:K
        problem = ODEProblem(runge_kutta_data_rhs, vcat(P[:, k], W[:, k]), ((k - 1) / K, k / K), par)
        sol = with_logger(NullLogger()) do
            OrdinaryDiffEq.solve(problem, Vern9(); abstol = 1e-12, reltol = 1e-12, save_everystep = false)
        end
        if !successful_retcode(sol)
            return nothing
        end
        y = sol.u[end][1:n]
        r = norm(values_at(vd, y))
        drift = max(drift, r)
        if !(r <= eps)
            return nothing
        end
        P[:, k + 1] = newton_onto_variety(y, vd)
        W[:, k + 1] = tangent_projection(jacobian_at(vd, P[:, k + 1]), sol.u[end][n+1:2n], metric)
    end
    return (P = P, W = W, drift = drift)
end

function gauss_newton_shooting(p, q, v, par, vd, B, K, eps, delta, metric; h = 1e-6, maxiter = 20)
    for iter in 1:maxiter
        s = shoot(p, v, par, vd, K, eps, metric)
        if s === nothing
            return nothing
        end
        E = s.P[:, end] - q
        if norm(E) < delta
            return (v = v, P = s.P, W = s.W, drift = s.drift, iterations = iter)
        end
        D = zeros(length(q), size(B, 2))
        for j in 1:size(B, 2)
            sj = shoot(p, v + h * B[:, j], par, vd, K, eps, metric)
            if sj === nothing
                return nothing
            end
            D[:, j] = (sj.P[:, end] - s.P[:, end]) / h
        end
        v = v - B * (D \ E)
    end
    return nothing
end

function tangent_basis(F, x, p; case = "real")
    n = length(x)
    J = [tofun(derivative(f, xi), n)(p) for f in F, xi in x]
    if case == "projective"
        J = vcat(J, permutedims(p))
    end
    return nullspace(J)
end

function variety_residual_data(F, x; case = "real")
    n = length(x)
    G = collect(F)
    if case == "projective"
        push!(G, sum(x[i]^2 for i in 1:n) - 1)
    end
    g = [tofun(f, n) for f in G]
    dg = [tofun(derivative(f, xi), n) for f in G, xi in x]
    return (g, dg, n)
end

function variety_residual(u, vd)
    g, dg, n = vd
    y = u[1:n]
    w = u[n+1:2n]
    r = maximum(abs(f(y)) for f in g)
    for i in 1:size(dg, 1)
        r = max(r, abs(sum(dg[i, j](y) * w[j] for j in 1:n)))
    end
    return r
end

function tangent_part(F, x, p, w; case = "real")
    n = length(x)
    J = [tofun(derivative(f, xi), n)(p) for f in F, xi in x]
    if case == "projective"
        J = vcat(J, permutedims(p))
    end
    return w - J' * ((J * J') \ (J * w))
end

function geodesic_ring(n::Int)
    R, v = polynomial_ring(QQ, vcat(["x$i" for i in 1:n], ["ddx$i" for i in 1:n]))
    return R, v[1:n], v[n+1:2n]
end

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

function runge_kutta_data(formulas, n)
    num = [tofun(numerator(f), 2n) for f in formulas]
    den = [tofun(denominator(f), 2n) for f in formulas]
    return (num, den, n)
end

function runge_kutta_data_rhs(du, u, par, t)
    num, den, n = par
    for i in 1:n
        du[i] = u[n+i]
        du[n+i] = num[i](u) / den[i](u)
    end
end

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

function endpoint_checked(rhs!, p, v, par, vd)
    n = length(p)
    problem = ODEProblem(rhs!, vcat(p, v), (0.0, 1.0), par)
    sol = with_logger(NullLogger()) do
        OrdinaryDiffEq.solve(problem, Vern9(); abstol = 1e-12, reltol = 1e-12)
    end
    if !successful_retcode(sol)
        return fill(NaN, n), NaN
    end
    return sol.u[end][1:n], maximum(variety_residual(u, vd) for u in sol.u)
end

function shoot_by_hand(rhs!, p, q, v, par; h = 1e-6, maxiter = 20, basis = nothing, vd = nothing, residual = nothing)
    n = length(v)
    B = basis === nothing ? Matrix{Float64}(I, n, n) : basis
    for iter in 1:maxiter
        if vd === nothing
            X = endpoint(rhs!, p, v, par)
        else
            X, res = endpoint_checked(rhs!, p, v, par, vd)
            residual === nothing || (residual[] = res)
        end
        if any(isnan, X)
            return nothing
        end

        E = X - q
        if norm(E) < 1e-11
            return v
        end

        D = zeros(length(X), size(B, 2))
        for j in 1:size(B, 2)
            D[:, j] = (endpoint(rhs!, p, v + h * B[:, j], par) - X) / h
        end
        if any(isnan, D)
            return nothing
        end

        v = v - B * (D \ E)
    end
    return nothing
end


#------- bounds -------#

function lower_bound(p::AbstractVector, q::AbstractVector; metric = nothing)
    if metric === nothing
        metric = ones(Int, length(p))
    end
    return metric_norm(p - q, metric)
end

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

