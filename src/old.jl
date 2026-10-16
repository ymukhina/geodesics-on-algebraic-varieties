using Oscar
using LinearAlgebra
using OrdinaryDiffEq
import OrdinaryDiffEq.SciMLBase: successful_retcode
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
    sol = OrdinaryDiffEq.solve(problem, Vern9(); abstol = 1e-12, reltol = 1e-12)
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


"""
    geodesic_distance_parametric(φ, d, sp, sq)

Computes the length of a geodesic from φ(sp) to φ(sq) on a variety with a rational
parametrisation φ: R^d -> R^n. The geodesic is computed in the parameters s = (s1, ..., sd).

The result is the length of the geodesic. It is not guaranteed to be the shortest one.
The points must lie in the chart, and the Jacobian of φ must have rank d along the geodesic.
"""
function geodesic_distance_parametric(φ, d, sp, sq)
    sp, sq = float.(sp), float.(sq)

    formulas, Jφ = parametric_rewriting(φ, d)
    par = runge_kutta_data(formulas, d)

    v = shoot_by_hand(runge_kutta_data_rhs, sp, sq, sq - sp, par)
    v === nothing && error("shooting did not converge")

    # length = speed in R^n = |Jφ(sp) * v|  (constant along the geodesic)
    J = [tofun(numerator(f), 2d)(vcat(sp, v)) / tofun(denominator(f), 2d)(vcat(sp, v)) for f in Jφ]
    return norm(J * v)
end

# The geodesic equation in the parameters:  s'' = num(s, s') / den(s)
#   the curve x(t) = φ(s(t)) has acceleration  x'' = Jφ s'' + c,   c_i = s'^T Hess(φ_i) s'
#   geodesic:  x'' is orthogonal to the tangent space, i.e.  Jφ^T x'' = 0
#   so         (Jφ^T Jφ) s'' = -Jφ^T c
function parametric_rewriting(φ, d)
    S, v = polynomial_ring(QQ, vcat(["s$i" for i in 1:d], ["ds$i" for i in 1:d]))
    K = fraction_field(S)
    s, ds = v[1:d], v[d+1:2d]
    f = φ(K.(s))                                              # the parametrisation, entries in K

    Jφ = [derivative(fi, sj) for fi in f, sj in s]            # n x d
    c = [sum(derivative(derivative(fi, s[j]), s[l]) * ds[j] * ds[l] for j in 1:d, l in 1:d) for fi in f]

    g = transpose(Jφ) * Jφ                                    # the metric, d x d
    b = -transpose(Jφ) * c
    sol = Oscar.solve(matrix(K, g), matrix(K, d, 1, b); side = :right)

    return [sol[i, 1] for i in 1:d], Jφ
end

χ(s) = [s[1]^2, s[1]*s[4], s[1]*s[5], -s[1]*s[2], -s[1]*s[3], s[2]*s[5] - s[3]*s[4]]
t = @elapsed parametric_rewriting(χ, 5); println("\nGr(2,4) rewriting: ", round(t, digits=2), " s")
table = [([1, 2, 3, 4, 5], [6, 7, 8, 9, 10]), ([1, -2, 3, 4, 5], [6, 7, 8, 9, 10]),
         ([1, 2, -3, 4, 5], [6, 7, 8, 9, 10]), ([1, 2, 3, -4, 5], [6, 7, 8, 9, 10]),
         ([1, 2, 3, 4, -5], [6, 7, 8, 9, 10]), ([1, 2, 10, 4, 5], [24, 7, 1, 9, 10]),
         ([1, -2, 10, 4, 5], [24, 7, 1, 9, 10]), ([0.1, 2, 1, 2.2, 3], [1, 0.2, 1.3, 2, 2])]
println(rpad("s(p) -> s(q)", 44), rpad("length", 18), "time (s)")
for (sp, sq) in table
    time = @elapsed geodesic = try geodesic_distance_parametric(χ, 5, sp, sq) catch; NaN end
    println(rpad("$sp -> $sq", 44), rpad(round(geodesic, digits = 10), 18), round(time, digits = 3))
end

φ(s) = (S = s[1] + s[2] + 1; [S / s[1], S / s[2], S])
formulas, _ = parametric_rewriting(φ, 2)
for (i, f) in enumerate(formulas) println("s$(i)'' = ", f) end

table = [([2, 3], [3, 4]), ([3, 4], [2, 3]), ([10, 3], [20, 7]),
         ([-3, -2], [-7, -3]), ([1, 1], [2, 10]), ([1, 0.1], [0.1, 1])]
geodesic_distance_parametric(φ, 2, [2, 3], [3, 4])
println(rpad("s(p) -> s(q)", 34), rpad("length", 18), "time (s)")
for (sp, sq) in table
    time = @elapsed geodesic = geodesic_distance_parametric(φ, 2, sp, sq)
    println(rpad("$sp -> $sq", 34), rpad(round(geodesic, digits = 10), 18), round(time, digits = 3))
end


ψ(s) = [1 - s[1]^2 - s[2]^2 + s[3]^2, -2(s[1] + s[2]*s[3]),         2(-s[2] + s[1]*s[3]),
        2(s[1] - s[2]*s[3]),          1 - s[1]^2 + s[2]^2 - s[3]^2, -2(s[1]*s[2] + s[3]),
        2(s[2] + s[1]*s[3]),          2(-s[1]*s[2] + s[3]),         1 + s[1]^2 - s[2]^2 - s[3]^2] ./
       (1 + s[1]^2 + s[2]^2 + s[3]^2)
t = @elapsed formulas, _ = parametric_rewriting(ψ, 3); println("\nSO(3) rewriting: ", round(t, digits=2), " s")
for (i, f) in enumerate(formulas) println("s$(i)'' = ", f) end
table = [([1, 2, 3], [4, 5, 6]), ([1, -2, 3], [4, 5, -6]), ([10, -2, 3], [-32, 17, -15]),
         ([-5, 3, 4], [-1, 7, 100]), ([-5, 3, 4], [-1, 7, -24]), ([0, 1, 0], [3, 0, 5])]
println(rpad("s(p) -> s(q)", 34), rpad("length", 18), "time (s)")
for (sp, sq) in table
    time = @elapsed geodesic = try geodesic_distance_parametric(ψ, 3, sp, sq) catch; NaN end
    println(rpad("$sp -> $sq", 34), rpad(round(geodesic, digits = 10), 18), round(time, digits = 3))
end




# using Oscar
# using LinearAlgebra                 
# using OrdinaryDiffEq               
# import OrdinaryDiffEq.SciMLBase: successful_retcode
 
# """
#     geodesic_distance(F, x, p, q; case = "real")
 
# Computes the length of a geodesic from point `p` to point `q` on the real variety X = V(F), where
# F is a vector of polynomials in the variables x = [x1, ..., xn].
 
# The result is the length of the geodesic. It is not guaranteed to be the shortest one.
# The points `p` and `q` must be smooth points of X.
# """

# function geodesic_distance(F, x, p, q; case = "real")
#     n = length(x)
#     p, q = float.(p), float.(q)
#     lengths = Float64[]
 
#     formulas, _, _ = very_smart_rewriting(F, n; case = case)
#     par = runge_kutta_data(formulas, n)
 
#     targets = [q]
#     if case == "projective"
#         p, q = p / norm(p), q / norm(q)
#         targets = [q, -q]
#     end
 
#     for qt in targets
#         v = shoot_by_hand(runge_kutta_data_rhs, p, qt, qt - p, par)
#         v === nothing || push!(lengths, norm(v))   
#     end
#     isempty(lengths) && error("shooting did not converge")
#     return minimum(lengths)
# end


# # """
# #     geodesic_distance_parametric(φ, d, sp, sq; steps = 50)

# # Computes the length of a geodesic from φ(sp) to φ(sq) on a variety with a rational
# # parametrisation φ: R^d -> R^n. The geodesic is computed in the parameters s = (s1, ..., sd).

# # """
# # function geodesic_distance_parametric(φ, d, sp, sq; steps = 50)
# #     sp, sq = float.(sp), float.(sq)

# #     formulas, Jφ = parametric_rewriting(φ, d)
# #     par = runge_kutta_data(formulas, d)

# #     v = (sq - sp) / steps
# #     for k in 1:steps
# #         target = sp + k / steps * (sq - sp)
# #         v = shoot_by_hand(runge_kutta_data_rhs, sp, target, v, par)
# #         v === nothing && error("shooting did not converge at step $k")
# #         k < steps && (v = v * (k + 1) / k)          # guess for the next target
# #     end

# #     u = vcat(sp, v)
# #     J = [tofun(numerator(f), 2d)(u) / tofun(denominator(f), 2d)(u) for f in Jφ]
# #     return norm(J * v)
# # end


# # function parametric_rewriting(φ, d)
# #     S, v = polynomial_ring(QQ, vcat(["s$i" for i in 1:d], ["ds$i" for i in 1:d]))
# #     K = fraction_field(S)
# #     s, ds = v[1:d], v[d+1:2d]
# #     f = φ(K.(s))                                             

# #     Jφ = [derivative(fi, sj) for fi in f, sj in s]            
# #     c = [sum(derivative(derivative(fi, s[j]), s[l]) * ds[j] * ds[l] for j in 1:d, l in 1:d) for fi in f]

# #     g = transpose(Jφ) * Jφ                                  
# #     b = -transpose(Jφ) * c
# #     sol = Oscar.solve(matrix(K, g), matrix(K, d, 1, b); side = :right)

# #     return [sol[i, 1] for i in 1:d], Jφ
# # end

# function geodesic_distance_parametric(φ, d, sp, sq; η = nothing, steps = 50)
#     sp, sq = float.(sp), float.(sq)

#     formulas, Jφ, η = parametric_rewriting(φ, d; η = η)
#     par = runge_kutta_data(formulas, d)

#     v = (sq - sp) / steps
#     for k in 1:steps
#         target = sp + k / steps * (sq - sp)
#         v = shoot_by_hand(runge_kutta_data_rhs, sp, target, v, par)
#         v === nothing && error("shooting did not converge at step $k")
#         k < steps && (v = v * (k + 1) / k)          # guess for the next target
#     end

#     u = vcat(sp, v)
#     J = [tofun(numerator(f), 2d)(u) / tofun(denominator(f), 2d)(u) for f in Jφ]
#     w = J * v                                       # the velocity in R^n
#     return sqrt(abs(sum(η .* w .^ 2)))              # Euclidean: = norm(w);  Minkowski: proper time
# end

# function parametric_rewriting(φ, d; η = nothing)
#     S, v = polynomial_ring(QQ, vcat(["s$i" for i in 1:d], ["ds$i" for i in 1:d]))
#     K = fraction_field(S)
#     s, ds = v[1:d], v[d+1:2d]
#     f = φ(K.(s))
#     n = length(f)
#     η = η === nothing ? ones(Int, n) : η            # the metric of R^n: signs, default Euclidean

#     Jφ = [derivative(fi, sj) for fi in f, sj in s]
#     c = [sum(derivative(derivative(fi, s[j]), s[l]) * ds[j] * ds[l] for j in 1:d, l in 1:d) for fi in f]

#     g = [sum(η[k] * Jφ[k, i] * Jφ[k, j] for k in 1:n) for i in 1:d, j in 1:d]    # = Jφ^T η Jφ
#     b = [-sum(η[k] * Jφ[k, i] * c[k] for k in 1:n) for i in 1:d]                 # = -Jφ^T η c
#     sol = Oscar.solve(matrix(K, g), matrix(K, d, 1, b); side = :right)

#     return [sol[i, 1] for i in 1:d], Jφ, η
# end

 
# function geodesic_ring(n::Int)
#     R, v = polynomial_ring(QQ, vcat(["x$i" for i in 1:n], ["ddx$i" for i in 1:n]))
#     return R, v[1:n], v[n+1:2n]
# end
 
# function geodesic_system(F, x, ddx, case)
#     J = [derivative(f, xi) for f in F, xi in x]
#     if case == "projective"
#         M = matrix(vcat(permutedims(ddx), permutedims(x), J))
#     else
#         M = matrix(vcat(permutedims(ddx), J))
#     end
#     r = nrows(M)
#     eqs = filter(!iszero, minors(M, r))
#     return vcat(F, eqs)
# end
 
# function very_smart_rewriting(F, n; case = "real")
#     S, v = polynomial_ring(QQ, vcat(["x$i" for i in 1:n], ["dx$i" for i in 1:n], ["ddx$i" for i in 1:n]))
#     K = fraction_field(S)
#     x, dx, ddx = v[1:n], v[n+1:2n], v[2n+1:3n]
#     F = [hom(parent(f), S, vcat(x, ddx))(f) for f in F]
 
#     G = case == "projective" ? vcat(F, sum(xi^2 for xi in x) - 1) : F
 

#     minor_eqs = geodesic_system(F, x, ddx, case)[length(F)+1:end]
#     der_2_F = [sum(derivative(g, x[j]) * ddx[j] for j in 1:n) +
#                sum(derivative(derivative(g, x[j]), x[l]) * dx[j] * dx[l] for j in 1:n, l in 1:n) for g in G]
#     eqs = vcat(minor_eqs, der_2_F)
 
#     A = [derivative(e, d) for e in eqs, d in ddx]
#     b = [-(e - sum(A[i, j] * ddx[j] for j in 1:n)) for (i, e) in enumerate(eqs)]
#     sol = Oscar.solve(matrix(K, A), matrix(K, length(b), 1, K.(b)); side = :right)
 
#     return [sol[i, 1] for i in 1:n], x, dx
# end
 
# # polynomial to function (for evaluation)
# function tofun(f, m)
#     cs = [Float64(c) for c in coefficients(f)]
#     es = [e[1:m] for e in exponents(f)]
#     all(all(iszero, e[m+1:end]) for e in exponents(f)) ||
#         error("formula still depends on ddx")
#     return u -> begin
#         s = 0.0
#         for (c, e) in zip(cs, es)
#             t = c
#             for j in 1:m
#                 e[j] == 0 || (t *= u[j]^e[j])
#             end
#             s += t
#         end
#         s
#     end
# end
 
# function runge_kutta_data(ddx_formulas, n)
#     num = [tofun(numerator(f), 2n) for f in ddx_formulas]
#     den = [tofun(denominator(f), 2n) for f in ddx_formulas]
#     return (num, den, n)
# end
 
# # right-hand side:  x' = v,  v' = num / den.   par = (num, den, n)
# function runge_kutta_data_rhs(du, u, par, t)
#     num, den, n = par
#     du[1:n] .= u[n+1:2n]
#     for i in 1:n
#         du[n+i] = num[i](u) / den[i](u)
#     end
# end
 
# function endpoint(rhs!, p, v, par = nothing)
#     n = length(p)
#     problem = ODEProblem(rhs!, vcat(p, v), (0.0, 1.0), par)
#     sol = OrdinaryDiffEq.solve(problem, Vern9(); abstol = 1e-12, reltol = 1e-12)
#     successful_retcode(sol) || return fill(NaN, n)
#     return sol.u[end][1:n]
# end
 
# function shoot_by_hand(rhs!, p, q, v, par; h = 1e-6, maxiter = 20)
#     n = length(v)
#     for _ in 1:maxiter
#         X = endpoint(rhs!, p, v, par)
#         any(isnan, X) && return nothing
#         E = X - q
#         norm(E) < 1e-11 && return v
#         D = hcat([(endpoint(rhs!, p, v + h * e, par) - X) / h
#                   for e in eachcol(Matrix(1.0I, n, n))]...)
#         any(isnan, D) && return nothing
#         v = v - D \ E
#     end
#     return nothing
# end
 
 
