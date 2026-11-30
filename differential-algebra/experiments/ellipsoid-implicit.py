from DifferentialAlgebra import function
from common import implicit_geodesic, rankings, decompose

x1, x2, x3 = function('x1, x2, x3')
F = [lambda a, b, c: 4*a**2 + 9*b**2 + 36*c**2 - 36]
decompose("ellipsoid", "implicit_geodesic", implicit_geodesic(F, [x1, x2, x3]), rankings([x1, x2, x3]))
