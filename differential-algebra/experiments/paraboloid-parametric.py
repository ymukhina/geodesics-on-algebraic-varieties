from DifferentialAlgebra import function
from common import parametric_geodesic, rankings, decompose

s1, s2 = function('s1, s2')

def phi(s):
    return [s[0], s[1], (s[0]**2 - s[1]**2)/2]

decompose("paraboloid", "parametric_geodesic", parametric_geodesic(phi, [s1, s2]), rankings([s1, s2]))
