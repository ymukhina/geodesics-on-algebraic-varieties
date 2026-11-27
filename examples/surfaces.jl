include("../src/GeodAlgVar.jl")

R, x, ddx = geodesic_ring(3)

sphere_F = [x[1]^2 + x[2]^2 + x[3]^2 - 1]
sphere(s) = [2s[1], 2s[2], s[1]^2 + s[2]^2 - 1] ./ (1 + s[1]^2 + s[2]^2)

ellipsoid_F = [4x[1]^2 + 9x[2]^2 + 36x[3]^2 - 36]
ellipsoid(s) = [6s[1], 4s[2], s[1]^2 + s[2]^2 - 1] ./ (1 + s[1]^2 + s[2]^2)

paraboloid_F = [x[1]^2 - x[2]^2 - 2x[3]]
paraboloid(s) = [s[1], s[2], (s[1]^2 - s[2]^2) / 2]

table = [
    ("sphere",     sphere_F,     sphere,     [0, 0.5],   [0, 2]),
    ("sphere",     sphere_F,     sphere,     [0.3, 0.4], [1, 2]),
    ("sphere",     sphere_F,     sphere,     [0, -0.4], [0, 0.4]),
    ("sphere",     sphere_F,     sphere,     [0.6, 0.8], [-0.8, 0.6]),
    ("ellipsoid",  ellipsoid_F,  ellipsoid,  [0, 0.5],   [0, 2]),
    ("ellipsoid",  ellipsoid_F,  ellipsoid,  [0.3, 0.4], [1, 2]),
    ("ellipsoid",  ellipsoid_F,  ellipsoid,  [0.5, -0.5], [-0.3, 0.2]),
    ("paraboloid", paraboloid_F, paraboloid, [0, -1],    [0, 2]),
    ("paraboloid", paraboloid_F, paraboloid, [1, 0],     [2, 0]),
    ("paraboloid", paraboloid_F, paraboloid, [1, 2],     [-1, 0.5]),
]

geodesic_distance(sphere_F, x, sphere([0, 0.5]), sphere([0, 2]))
geodesic_distance_parametric(sphere, 2, [0, 0.5], [0, 2])

println(rpad("surface", 12), rpad("s(p) -> s(q)", 28), rpad("lower", 12), rpad("implicit", 16), rpad("time (s)", 10),
        rpad("parametric", 16), rpad("time (s)", 10), "upper")
for (name, F, param, sp, sq) in table
    time_implicit = @elapsed implicit = geodesic_distance(F, x, param(sp), param(sq))
    time_param = @elapsed parametric = geodesic_distance_parametric(param, 2, sp, sq)
    lower = lower_bound(param(sp), param(sq))
    upper = upper_bound(param, sp, sq)
    println(rpad(name, 12), rpad("$sp -> $sq", 28), rpad(round(lower, digits = 6), 12),
            rpad(round(implicit, digits = 10), 16), rpad(round(time_implicit, digits = 3), 10),
            rpad(round(parametric, digits = 10), 16), rpad(round(time_param, digits = 3), 10),
            round(upper, digits = 6))
end

