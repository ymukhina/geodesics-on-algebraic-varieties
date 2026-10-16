include("../src/GeodAlgVar.jl") 

R = 1
desitter(s) = [(s[1]^2 - s[2]^2 - s[3]^2 - s[4]^2 - R^2) / (2 * s[1]),
               -R * s[2] / s[1],
               -R * s[3] / s[1],
               -R * s[4] / s[1],
               (s[1]^2 - s[2]^2 - s[3]^2 - s[4]^2 + R^2) / (2 * s[1])]
metric = [-1, 1, 1, 1, 1]

table = [
    ([1, 2, 3, 4], [5, 2.1, 3.1, 4.1]),
    ([2, 5, 3, 4], [10, 3, 4, 7]),
    ([2, 5, 3, 4], [10, 3, -4, 7]),
    ([2, 5, 3, 4], [120, 3, 4, -7]),
    ([2, 0, 3, 4], [120, -3, 0, 0]),
]

geodesic_distance_parametric(desitter, 4, [1, 2, 3, 4], [5, 2.1, 3.1, 4.1]; η = metric)

# for the proper time the bounds are swapped (section 1.2.4 of new.pdf)
println(rpad("s(p) -> s(q)", 40), rpad("lower", 18), rpad("proper time", 18), rpad("upper", 18), "time (s)")
for (sp, sq) in table
    time = @elapsed geodesic = geodesic_distance_parametric(desitter, 4, sp, sq; η = metric)
    lower = upper_bound(desitter, sp, sq; metric = metric)
    upper = lower_bound(desitter(sp), desitter(sq); metric = metric)
    println(rpad("$sp -> $sq", 40), rpad(round(lower, digits = 6), 18), rpad(round(geodesic, digits = 10), 18),
            rpad(round(upper, digits = 6), 18), round(time, digits = 3))
end
