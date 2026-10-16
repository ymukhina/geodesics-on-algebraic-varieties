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

println(rpad("s(p) -> s(q)", 28), rpad("lower", 18), rpad("length", 18), rpad("upper", 18), "time (s)")
for (sp, sq) in table
    time = @elapsed geodesic = geodesic_distance(F, x, cayley(sp), cayley(sq))
    lower = lower_bound(cayley(sp), cayley(sq))
    upper = upper_bound(cayley, sp, sq)
    println(rpad("$sp -> $sq", 28), rpad(round(lower, digits = 6), 18), rpad(round(geodesic, digits = 10), 18),
            rpad(round(upper, digits = 6), 18), round(time, digits = 3))
end

