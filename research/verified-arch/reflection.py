"""Reflection pair elimination over the rational function field Q(a,b). Requires SymPy."""
from sympy import symbols, groebner, QQ, factor, Rational as Q

a,b,x,y,t = symbols("a b x y t")
# x=cos(2 theta), y=sin(2 theta). t is the common squared residual.
p = (a*a+b*b+(b*b-a*a)*x)/2
G = groebner([x*x+y*y-1,t-p-a*b*y,t-p+a*b*y],
             x,y,t,order="lex",domain=QQ.frac_field(a,b))
poly = factor(G.polys[-1].as_expr())
print("Eliminant:",poly)
if factor(poly-(t-a*a)*(t-b*b))!=0:
    raise ArithmeticError("unexpected eliminant")
# Exact toy counterexample to mean-energy truncation: two critical loads
# and ten slack loads along the second coordinate. POD here is unweighted.
A,B = Q(3),Q(1)
slack = 10
if not (2*B**2+slack*4 > 2*A**2 and B**2 <= 2 < A**2 and 4<=5):
    raise AssertionError("toy inequality")
print("pair minimax penalty",B**2,"versus unweighted POD penalty",A**2)

