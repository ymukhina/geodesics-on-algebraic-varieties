from DifferentialAlgebra import function
from common import implicit_pregeodesic, rankings, decompose

x1, x2, x3 = function('x1, x2, x3')
F = [lambda a, b, c: a**2 + b**2 + c**2 - 1]
decompose("sphere", "implicit_pregeodesic", implicit_pregeodesic(F, [x1, x2, x3]), rankings([x1, x2, x3]))
