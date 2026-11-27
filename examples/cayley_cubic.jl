include("../src/GeodAlgVar.jl") 

R, x, ddx = geodesic_ring(3)
F = [x[1]*x[2]*x[3] - x[1]*x[2] - x[1]*x[3] - x[2]*x[3]]
cayley(s) = (S = s[1] + s[2] + 1; [S / s[1], S / s[2], S])

table = [
    ([2, 3],   [3, 4]),
    ([3, 4],   [2, 3]),
    ([10, 3],  [20, 7]),
    ([-3, -2], [-7, -3]),
    ([1, 1],   [2, 10]),
    ([1, 0.1], [0.1, 1]),
]

geodesic_distance(F, x, cayley([2, 3]), cayley([3, 4]))
geodesic_distance_parametric(cayley, 2, [2, 3], [3, 4])

println(rpad("s(p) -> s(q)", 28), rpad("lower", 12), rpad("implicit", 16), rpad("time (s)", 10),
        rpad("parametric", 16), rpad("time (s)", 10), "upper")
for (sp, sq) in table
    time_implicit = @elapsed implicit = geodesic_distance(F, x, cayley(sp), cayley(sq))
    time_param = @elapsed parametric = geodesic_distance_parametric(cayley, 2, sp, sq)
    lower = lower_bound(cayley(sp), cayley(sq))
    upper = upper_bound(cayley, sp, sq)
    println(rpad("$sp -> $sq", 28), rpad(round(lower, digits = 6), 12),
            rpad(round(implicit, digits = 10), 16), rpad(round(time_implicit, digits = 3), 10),
            rpad(round(parametric, digits = 10), 16), rpad(round(time_param, digits = 3), 10),
            round(upper, digits = 6))
end


