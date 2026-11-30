# F and the maximal minors of [ddx; grad F] for SO(3) in R^9 (Theorem impl affine), written one per line.
using Oscar
R, v = polynomial_ring(QQ, vcat(["x$i" for i in 1:9], ["ddx$i" for i in 1:9]))
x = v[1:9]; ddx = v[10:18]
A = matrix(R, 3, 3, x)
B = transpose(A) * A
F = [B[i, j] - (i == j ? 1 : 0) for i in 1:3 for j in i:3]
M = matrix(R, vcat(permutedims(ddx), [derivative(f, xi) for f in F, xi in x]))
mins = filter(!iszero, minors(M, 7))
open(ARGS[1], "w") do io
    for f in vcat(F, mins)
        println(io, replace(string(f), "//" => "/"))
    end
end
println(length(F), " equations F, ", length(mins), " minors")
