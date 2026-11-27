include("../src/GeodAlgVar.jl") 

R, x, ddx = geodesic_ring(9)
A = [x[1] x[2] x[3]; x[4] x[5] x[6]; x[7] x[8] x[9]]
B = transpose(A) * A
F = [B[1, 1] - 1, B[1, 2], B[1, 3], B[2, 2] - 1, B[2, 3], B[3, 3] - 1]

so3(s) = [1 - s[1]^2 - s[2]^2 + s[3]^2, -2(s[1] + s[2]*s[3]),         2(-s[2] + s[1]*s[3]),
          2(s[1] - s[2]*s[3]),          1 - s[1]^2 + s[2]^2 - s[3]^2, -2(s[1]*s[2] + s[3]),
          2(s[2] + s[1]*s[3]),          2(-s[1]*s[2] + s[3]),         1 + s[1]^2 - s[2]^2 - s[3]^2] ./
        (1 + s[1]^2 + s[2]^2 + s[3]^2)

function implicit_or_nan(F, x, p, q)
    try
        return geodesic_distance(F, x, p, q)
    catch
        return NaN
    end
end


table = [
    ([1, 2, 3],   [4, 5, 6]),
    ([1, -2, 3],  [4, 5, -6]),
    ([10, -2, 3], [-32, 17, -15]),
    ([-5, 3, 4],  [-1, 7, 100]),
    ([-5, 3, 4],  [-1, 7, -24]),
    ([0, 1, 0],   [3, 0, 5]),
]

geodesic_distance_parametric(so3, 3, [1, 2, 3], [4, 5, 6])

println(rpad("s(p) -> s(q)", 34), rpad("lower", 12), rpad("implicit", 16), rpad("time (s)", 10),
        rpad("parametric", 16), rpad("time (s)", 10), "upper")
for (sp, sq) in table
    time_implicit = @elapsed implicit = implicit_or_nan(F, x, so3(sp), so3(sq))
    time_param = @elapsed parametric = geodesic_distance_parametric(so3, 3, sp, sq)
    lower = lower_bound(so3(sp), so3(sq))
    upper = upper_bound(so3, sp, sq)
    println(rpad("$sp -> $sq", 34), rpad(round(lower, digits = 6), 12),
            rpad(round(implicit, digits = 10), 16), rpad(round(time_implicit, digits = 3), 10),
            rpad(round(parametric, digits = 10), 16), rpad(round(time_param, digits = 3), 10),
            round(upper, digits = 6))
end
