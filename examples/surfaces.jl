R, x, ddx = geodesic_ring(3)

sphere_F = [x[1]^2 + x[2]^2 + x[3]^2 - 1]
sphere(s) = [2s[1], 2s[2], s[1]^2 + s[2]^2 - 1] ./ (1 + s[1]^2 + s[2]^2)

ellipsoid_F = [4x[1]^2 + 9x[2]^2 + 36x[3]^2 - 36]
ellipsoid(s) = [6s[1], 4s[2], s[1]^2 + s[2]^2 - 1] ./ (1 + s[1]^2 + s[2]^2)

paraboloid_F = [x[1]^2 - x[2]^2 - 2x[3]]
paraboloid(s) = [s[1], s[2], (s[1]^2 - s[2]^2) / 2]

function implicit_or_nan(F, p, q)
    try
        return geodesic_distance(F, x, p, q)
    catch
        return NaN
    end
end

table = [
    ("sphere",     sphere_F,     sphere,     [0, 0.5],   [0, 2]),
    ("sphere",     sphere_F,     sphere,     [0.3, 0.4], [1, 2]),
    ("sphere",     sphere_F,     sphere,     [0.6, 0.8], [-0.8, 0.6]),
    ("ellipsoid",  ellipsoid_F,  ellipsoid,  [0, 0.5],   [0, 2]),
    ("ellipsoid",  ellipsoid_F,  ellipsoid,  [0.3, 0.4], [1, 2]),
    ("ellipsoid",  ellipsoid_F,  ellipsoid,  [0.5, -0.5], [-0.3, 0.2]),
    ("paraboloid", paraboloid_F, paraboloid, [0, -1],    [0, 2]),
    ("paraboloid", paraboloid_F, paraboloid, [1, 0],     [2, 0]),
    ("paraboloid", paraboloid_F, paraboloid, [1, 2],     [-1, 0.5]),
]

geodesic_distance(paraboloid_F, x, paraboloid([0, -1]), paraboloid([0, 2]))
geodesic_distance_parametric(sphere, 2, [0, 0.5], [0, 2])

println(rpad("surface", 12), rpad("s(p) -> s(q)", 28), rpad("lower", 12), rpad("implicit", 16),
        rpad("parametric", 16), rpad("upper", 12), "time (s)")
for (name, F, param, sp, sq) in table
    time = @elapsed geodesic = implicit_or_nan(F, param(sp), param(sq))
    geodesic_param = geodesic_distance_parametric(param, 2, sp, sq)
    lower = lower_bound(param(sp), param(sq))
    upper = upper_bound(param, sp, sq)
    println(rpad(name, 12), rpad("$sp -> $sq", 28), rpad(round(lower, digits = 6), 12),
            rpad(round(geodesic, digits = 10), 16), rpad(round(geodesic_param, digits = 10), 16),
            rpad(round(upper, digits = 6), 12), round(time, digits = 3))
end
