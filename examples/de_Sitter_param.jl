include("../src/GeodAlgVar.jl") 

R = 1
S, x, ddx = geodesic_ring(5)
F = [-x[1]^2 + x[2]^2 + x[3]^2 + x[4]^2 + x[5]^2 - R^2]
desitter(s) = [(s[1]^2 - s[2]^2 - s[3]^2 - s[4]^2 - R^2) / (2 * s[1]),
               -R * s[2] / s[1],
               -R * s[3] / s[1],
               -R * s[4] / s[1],
               (s[1]^2 - s[2]^2 - s[3]^2 - s[4]^2 + R^2) / (2 * s[1])]
metric = [-1, 1, 1, 1, 1]

function implicit_or_nan(F, x, p, q; metric = nothing)
    try
        return geodesic_distance(F, x, p, q; metric = metric)
    catch
        return NaN
    end
end

table = [
    ([1, 2, 3, 4], [5, 2.1, 3.1, 4.1]),
    ([2, 5, 3, 4], [10, 3, 4, 7]),
    ([2, 5, 3, 4], [10, 3, -4, 7]),
    ([2, 5, 3, 4], [120, 3, 4, -7]),
    ([2, 0, 3, 4], [120, -3, 0, 0]),
]

geodesic_distance(F, x, desitter([1, 2, 3, 4]), desitter([5, 2.1, 3.1, 4.1]); metric = metric)
geodesic_distance_parametric(desitter, 4, [1, 2, 3, 4], [5, 2.1, 3.1, 4.1]; metric = metric)

println(rpad("s(p) -> s(q)", 40), rpad("lower", 12), rpad("implicit", 16), rpad("time (s)", 10),
        rpad("parametric", 16), rpad("time (s)", 10), "upper")
for (sp, sq) in table
    time_implicit = @elapsed implicit = implicit_or_nan(F, x, desitter(sp), desitter(sq); metric = metric)
    time_param = @elapsed parametric = geodesic_distance_parametric(desitter, 4, sp, sq; metric = metric)
    lower = upper_bound(desitter, sp, sq; metric = metric)
    upper = lower_bound(desitter(sp), desitter(sq); metric = metric)
    println(rpad("$sp -> $sq", 40), rpad(round(lower, digits = 6), 12),
            rpad(round(implicit, digits = 10), 16), rpad(round(time_implicit, digits = 3), 10),
            rpad(round(parametric, digits = 10), 16), rpad(round(time_param, digits = 3), 10),
            round(upper, digits = 6))
end

