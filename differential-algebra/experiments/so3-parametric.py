from DifferentialAlgebra import function
from common import parametric_geodesic, rankings, decompose

s1, s2, s3 = function('s1, s2, s3')

def phi(s):
    a, b, c = s
    d = 1 + a**2 + b**2 + c**2
    M = [1 - a**2 - b**2 + c**2, -2*(a + b*c), 2*(-b + a*c), 2*(a - b*c), 1 - a**2 + b**2 - c**2,
         -2*(a*b + c), 2*(b + a*c), 2*(-a*b + c), 1 + a**2 - b**2 - c**2]
    return [e/d for e in M]

decompose("SO3", "parametric_geodesic", parametric_geodesic(phi, [s1, s2, s3]), rankings([s1, s2, s3]))
