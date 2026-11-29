# Symbolic derivation of the theta-derivative rules for the Yamaguchi-Yau variables u, v1, v2, v3
# following Hosono-Konishi (3.9), (3.14).  Abstract symbols: L = theta log(x C_xxx), r = r(x),
# r1..r4 = PF coefficients (B4 + r1 B3 + r2 B2 + r3 B1 + r4 = 0), dL = theta L, dr = theta r.
import sympy as sp
u, v1, v2, v3 = sp.symbols('u v1 v2 v3')
L, r, r1, r2, r3, r4, dL, dr = sp.symbols('L r r1 r2 r3 r4 dL dr')
A1 = v1 - 2*u - 1
B1 = u
B2 = v2 + u*v1
B3 = v3 + u*(2*v1 + L*v1 - v2 + 3*L + r - 1)
A2 = -4*B2 - 2*B1*(A1 - B1 - 1) + L*(A1 + 2*B1 + 4) + r          # (3.9)
B4 = -(r1*B3 + r2*B2 + r3*B1 + r4)                               # Picard-Fuchs
# theta on generators
thA1 = A2 - A1**2
thB1 = B2 - B1**2
thB2 = B3 - B1*B2
thB3 = B4 - B1*B3
# chain rule: theta acting on expressions in (A1,B1,B2,B3) plus explicit x-dependence via L, r
def theta(expr):
    return (sp.diff(expr, u)*thB1 + sp.diff(expr, v1)*0 + 0)  # placeholder, not used
# express theta of u, v1, v2, v3 using theta of A1,B1,B2,B3
# v1 = A1 + 2 B1 + 1 ; v2 = B2 - B1 v1 ; v3 = B3 - B1*(2 v1 + L v1 - v2 + 3L + r - 1)
thu  = sp.expand(thB1)
thv1 = sp.expand(thA1 + 2*thB1)
thv2 = sp.expand(thB2 - thB1*v1 - B1*thv1)
G = 2*v1 + L*v1 - v2 + 3*L + r - 1
thG = 2*thv1 + dL*v1 + L*thv1 - thv2 + 3*dL + dr
thv3 = sp.expand(thB3 - thB1*G - B1*thG)
for name, e in [('theta u', thu), ('theta v1', thv1), ('theta v2', thv2), ('theta v3', thv3)]:
    print(name, '=', sp.collect(sp.expand(e), [u, v1, v2, v3]))
    print('   u-dependence:', sp.simplify(sp.diff(e, u)))
