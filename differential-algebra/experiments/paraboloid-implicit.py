from DifferentialAlgebra import function
from common import implicit_geodesic, rankings, decompose

x1, x2, x3 = function('x1, x2, x3')
F = [lambda a, b, c: a**2 - b**2 - 2*c]
decompose("paraboloid", "implicit_geodesic", implicit_geodesic(F, [x1, x2, x3]), rankings([x1, x2, x3]))
