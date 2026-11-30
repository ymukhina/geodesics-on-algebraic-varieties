from DifferentialAlgebra import function
from common import parametric_geodesic, rankings, decompose

s1, s2 = function('s1, s2')

def phi(s):
    d = 1 + s[0]**2 + s[1]**2
    return [6*s[0]/d, 4*s[1]/d, (s[0]**2 + s[1]**2 - 1)/d]

decompose("ellipsoid", "parametric_geodesic", parametric_geodesic(phi, [s1, s2]), rankings([s1, s2]))
