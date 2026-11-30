from DifferentialAlgebra import function
from common import parametric_geodesic, rankings, decompose

s1, s2 = function('s1, s2')

def phi(s):
    S = -(s[0] + s[1] + 1)
    return [S/s[0], S/s[1], S]

decompose("cayley", "parametric_geodesic", parametric_geodesic(phi, [s1, s2]), rankings([s1, s2]))
