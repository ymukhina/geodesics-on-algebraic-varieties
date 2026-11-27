include("../src/GeodAlgVar.jl") 

R, x, ddx = geodesic_ring(6)
F = [x[1]*x[6] - x[2]*x[5] + x[3]*x[4]]
grassmannian(s) = [s[1]^2, s[1]*s[4], s[1]*s[5], -s[1]*s[2], -s[1]*s[3], s[2]*s[5] - s[3]*s[4]]

table = [
    ([1, 2, 3, 4, 5],     [6, 7, 8, 9, 10]),
    ([1, -2, 3, 4, 5],    [6, 7, 8, 9, 10]),
    ([1, 2, -3, 4, 5],    [6, 7, 8, 9, 10]),
    ([1, 2, 3, -4, 5],    [6, 7, 8, 9, 10]),
    ([1, 2, 3, 4, -5],    [6, 7, 8, 9, 10]),
    ([1, 2, 10, 4, 5],    [24, 7, 1, 9, 10]),
    ([1, -2, 10, 4, 5],   [24, 7, 1, 9, 10]),
    ([0.1, 2, 1, 2.2, 3], [1, 0.2, 1.3, 2, 2]),
]

geodesic_distance(F, x, grassmannian([1, 2, 3, 4, 5]), grassmannian([6, 7, 8, 9, 10]))
geodesic_distance_parametric(grassmannian, 5, [1, 2, 3, 4, 5], [6, 7, 8, 9, 10])

println(rpad("s(p) -> s(q)", 56), rpad("lower", 12), rpad("implicit", 16), rpad("time (s)", 10),
        rpad("parametric", 16), rpad("time (s)", 10), "upper")
for (sp, sq) in table
    time_implicit = @elapsed implicit = geodesic_distance(F, x, grassmannian(sp), grassmannian(sq))
    time_param = @elapsed parametric = geodesic_distance_parametric(grassmannian, 5, sp, sq)
    lower = lower_bound(grassmannian(sp), grassmannian(sq))
    upper = upper_bound(grassmannian, sp, sq)
    println(rpad("$sp -> $sq", 56), rpad(round(lower, digits = 6), 12),
            rpad(round(implicit, digits = 10), 16), rpad(round(time_implicit, digits = 3), 10),
            rpad(round(parametric, digits = 10), 16), rpad(round(time_param, digits = 3), 10),
            round(upper, digits = 6))
end


