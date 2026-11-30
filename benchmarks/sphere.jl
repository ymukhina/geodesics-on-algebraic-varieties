include("../src/AlgebraicGeodesics.jl")
using Printf

R, x, _ = geodesic_ring(3)
F = [x[1]^2 + x[2]^2 + x[3]^2 - 1]
phi(s) = [2s[1], 2s[2], s[1]^2 + s[2]^2 - 1] ./ (1 + s[1]^2 + s[2]^2)
pairs = [([0, 0.5], [0, 2]), ([0.3, 0.4], [1, 2]), ([0.6, 0.8], [-0.8, 0.6])]

# compilation, not timed
geodesic_distance(F, x, phi(pairs[1][1]), phi(pairs[1][2]); K = 10, eps = 1e-6, delta = 1e-11)
geodesic_distance_parametric(phi, 2, pairs[1]...)

println("sphere")
for (sp, sq) in pairs
    p, q = phi(sp), phi(sq)
    t_imp = @elapsed L_imp = geodesic_distance(F, x, p, q; K = 10, eps = 1e-6, delta = 1e-11)
    t_par = @elapsed L_par = geodesic_distance_parametric(phi, 2, sp, sq)
    @printf("%-18s %-18s lower %7.2f   implicit %7.2f (%5.1f s)   parametric %7.2f (%5.1f s)\n",
            string(sp), string(sq), lower_bound(p, q), L_imp, t_imp, L_par, t_par)
end
