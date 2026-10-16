include("../src/GeodAlgVar.jl") 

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

geodesic_distance_parametric(grassmannian, 5, [1, 2, 3, 4, 5], [6, 7, 8, 9, 10])

println(rpad("s(p) -> s(q)", 56), rpad("lower", 18), rpad("length", 18), rpad("upper", 18), "time (s)")
for (sp, sq) in table
    time = @elapsed geodesic = geodesic_distance_parametric(grassmannian, 5, sp, sq)
    lower = lower_bound(grassmannian(sp), grassmannian(sq))
    upper = upper_bound(grassmannian, sp, sq)
    println(rpad("$sp -> $sq", 56), rpad(round(lower, digits = 6), 18), rpad(round(geodesic, digits = 10), 18),
            rpad(round(upper, digits = 6), 18), round(time, digits = 3))
end

