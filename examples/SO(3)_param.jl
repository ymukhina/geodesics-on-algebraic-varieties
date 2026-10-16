include("../src/GeodAlgVar.jl") 

so3(s) = [1 - s[1]^2 - s[2]^2 + s[3]^2, -2(s[1] + s[2]*s[3]),         2(-s[2] + s[1]*s[3]),
          2(s[1] - s[2]*s[3]),          1 - s[1]^2 + s[2]^2 - s[3]^2, -2(s[1]*s[2] + s[3]),
          2(s[2] + s[1]*s[3]),          2(-s[1]*s[2] + s[3]),         1 + s[1]^2 - s[2]^2 - s[3]^2] ./
        (1 + s[1]^2 + s[2]^2 + s[3]^2)

table = [
    ([1, 2, 3],   [4, 5, 6]),
    ([1, -2, 3],  [4, 5, -6]),
    ([10, -2, 3], [-32, 17, -15]),
    ([-5, 3, 4],  [-1, 7, 100]),
    ([-5, 3, 4],  [-1, 7, -24]),
    ([0, 1, 0],   [3, 0, 5]),
]

geodesic_distance_parametric(so3, 3, [1, 2, 3], [4, 5, 6])

println(rpad("s(p) -> s(q)", 34), rpad("lower", 18), rpad("length", 18), rpad("upper", 18), "time (s)")
for (sp, sq) in table
    time = @elapsed geodesic = geodesic_distance_parametric(so3, 3, sp, sq)
    lower = lower_bound(so3(sp), so3(sq))
    upper = upper_bound(so3, sp, sq)
    println(rpad("$sp -> $sq", 34), rpad(round(lower, digits = 6), 18), rpad(round(geodesic, digits = 10), 18),
            rpad(round(upper, digits = 6), 18), round(time, digits = 3))
end
