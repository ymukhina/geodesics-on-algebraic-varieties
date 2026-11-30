include("../src/AlgebraicGeodesics.jl")
using Printf

R, x, _ = geodesic_ring(9)
A = [x[1] x[2] x[3]; x[4] x[5] x[6]; x[7] x[8] x[9]]
AtA = transpose(A) * A
F = [AtA[1, 1] - 1, AtA[1, 2], AtA[1, 3], AtA[2, 2] - 1, AtA[2, 3], AtA[3, 3] - 1]
phi(s) = [1 - s[1]^2 - s[2]^2 + s[3]^2, -2(s[1] + s[2]*s[3]),         2(-s[2] + s[1]*s[3]),
          2(s[1] - s[2]*s[3]),          1 - s[1]^2 + s[2]^2 - s[3]^2, -2(s[1]*s[2] + s[3]),
          2(s[2] + s[1]*s[3]),          2(-s[1]*s[2] + s[3]),         1 + s[1]^2 - s[2]^2 - s[3]^2] ./
         (1 + s[1]^2 + s[2]^2 + s[3]^2)
pairs = [([1, 2, 3], [4, 5, 6]), ([-5, 3, 4], [-1, 7, 100]), ([0, 1, 0], [3, 0, 5]),
         ([1, -2, 3], [4, 5, -6]), ([10, -2, 3], [-32, 17, -15]), ([-5, 3, 4], [-1, 7, -24])]

# compilation, not timed
geodesic_distance(F, x, phi(pairs[1][1]), phi(pairs[1][2]); K = 10, eps = 1e-6, delta = 1e-11)
geodesic_distance_parametric(phi, 3, pairs[1]...)

println("SO(3)")
for (sp, sq) in pairs
    p, q = phi(sp), phi(sq)
    t_imp = @elapsed L_imp = geodesic_distance(F, x, p, q; K = 10, eps = 1e-6, delta = 1e-11)
    t_par = @elapsed L_par = geodesic_distance_parametric(phi, 3, sp, sq)
    @printf("%-18s %-18s lower %7.2f   implicit %7.2f (%5.1f s)   parametric %7.2f (%5.1f s)\n",
            string(sp), string(sq), lower_bound(p, q), L_imp, t_imp, L_par, t_par)
end
