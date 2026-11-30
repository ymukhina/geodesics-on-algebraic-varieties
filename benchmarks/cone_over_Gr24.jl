include("../src/AlgebraicGeodesics.jl")
using Printf

R, x, _ = geodesic_ring(6)
F = [x[1]*x[6] - x[2]*x[5] + x[3]*x[4]]
phi(s) = [s[1]^2, s[1]*s[4], s[1]*s[5], -s[1]*s[2], -s[1]*s[3], s[2]*s[5] - s[3]*s[4]]
pairs = [([1, 2, 3, 4, 5], [6, 7, 8, 9, 10]), ([1, -2, 3, 4, 5], [6, 7, 8, 9, 10]),
         ([0.1, 2, 1, 2.2, 3], [1, 0.2, 1.3, 2, 2])]

# compilation, not timed
geodesic_distance(F, x, phi(pairs[1][1]), phi(pairs[1][2]); K = 10, eps = 1e-6, delta = 1e-11)
geodesic_distance_parametric(phi, 5, pairs[1]...)

println("cone over Gr(2,4)")
for (sp, sq) in pairs
    p, q = phi(sp), phi(sq)
    t_imp = @elapsed L_imp = geodesic_distance(F, x, p, q; K = 10, eps = 1e-6, delta = 1e-11)
    t_par = @elapsed L_par = geodesic_distance_parametric(phi, 5, sp, sq)
    @printf("%-18s %-18s lower %7.2f   implicit %7.2f (%5.1f s)   parametric %7.2f (%5.1f s)\n",
            string(sp), string(sq), lower_bound(p, q), L_imp, t_imp, L_par, t_par)
end
