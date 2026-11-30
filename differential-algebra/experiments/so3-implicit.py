import os
from sympy import symbols, sympify, Derivative, expand
from DifferentialAlgebra import function
from common import t, decompose

y = function(', '.join('y%d' % i for i in range(1, 10)))
X = symbols('x1:10')
DDX = symbols('ddx1:10')
sub = {X[i]: y[i](t) for i in range(9)}
sub.update({DDX[i]: Derivative(y[i](t), t, 2) for i in range(9)})
loc = {str(v): v for v in list(X) + list(DDX)}
path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "input", "so3_implicit_system.txt")
eqs = [expand(sympify(line, locals=loc).xreplace(sub)) for line in open(path) if line.strip()]
decompose("SO3", "implicit_geodesic", eqs, [[list(y)], list(y)])
