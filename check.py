"""Independent numerical diagnostics for PC-90032. Python 3.10+, standard library.
These checks do not certify the analytic proof or give rigorous error bars.
"""
import cmath
import math
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def algebra():
    # Verify the projection formula on finite samples via exact Gram elimination.
    def det(mat):
        m=[r[:] for r in mat]
        d=Q(1)
        for k,r in enumerate(m):
            d*=r[k]
            for i in range(k+1,len(m)):
                w=m[i][k]/r[k]
                for j in range(k+1,len(m)):
                    m[i][j]-=w*r[j]
        return d
    def gram(rates):
        return [[1/(x+y) for y in rates] for x in rates]
    for n in range(1,13):
        rates=[Q(j*j+7,3) for j in range(1,n+1)]
        a=Q(2,5)
        ratio=det(gram(rates+[a]))/det(gram(rates))
        require(ratio == math.prod(((a-x)/(a+x))**2 for x in rates)/(2*a),
                "Cauchy quotient")
    # At the critical scale the fourth-order remainder must be o(1).
    # Exact power series of sqrt(1+4u) from its square.
    coeff=[Q(1),Q(2)]
    for n in range(2,6):
        coeff.append(-sum(coeff[k]*coeff[n-k] for k in range(1,n))/2)
    require(coeff[1:4]==[2,-2,4],"cubic term")
    print("Exact rational tests passed: 12 Gram determinants and cubic coefficient.")


def contour(m,X,terminal,panels=8192,cut=16.0):
    """Apply the kernel to q(U)=exp(-U) by Simpson integration over both rays.
    epsilon=m**(-3), s=m**2. None denotes the limiting operator.
    """
    def integrand(b):
        z=complex(-0.5-b/3,b)
        if m is None:
            v=cmath.exp(-4*z**3+X*z)
        else:
            d=4*z/m
            u,w=cmath.sqrt(1+d),cmath.sqrt(1-d)
            L=u+w
            # 2*m^2*z + m^3*(w-u)/2, rationalized to avoid cancellation.
            exponent=-64*z**3/((1+u*w)*(L+2)*L)
            v=cmath.exp(exponent)*(u/w)*(1-cmath.exp(-m**3*w))/(1-cmath.exp(-m**3*u))
            if terminal:
                v*=cmath.exp(2*X*z/(u+1))*(1-cmath.exp(-X*m*u))/u
            else:
                v*=cmath.exp(X*z)
        return ((1+1j/3)*v/(1-z)).real/math.pi
    h=cut/panels
    total=math.fsum((4 if k%2 else 2)*integrand(k*h) for k in range(1,panels))
    return h*(total+integrand(0)+integrand(cut))/3


def sin_decimal(z):
    term=total=z
    for j in range(1,220):
        term*=-z*z/((2*j)*(2*j+1))
        nxt=total+term
        if total==nxt:
            return nxt
        total=nxt
    raise ArithmeticError("sine")


def residues(m,X,terminal,count=112):
    """Sum poles at -lambda_n/s directly with high precision.
    Res B(-lambda_n) = (-1)^(n+1)*2*eps*(n*pi)^2*F(lambda_n).
    """
    with localcontext() as ctx:
        ctx.prec=105
        pi=D("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803482534211706798214808651")
        eps=D(1)/m**3
        s=D(m*m)
        x=D(str(X))/s
        ans=D(0)
        for j in range(1,count+1):
            w=pi*j
            lam=1/(4*eps)+eps*w*w
            h=(1/(4*eps**2)+lam/eps).sqrt()
            # Exponential factors grouped with exp(-2*lambda_n).
            v=(-1)**(j+1)*eps*w*w*((h-2*lam).exp()-(-h-2*lam).exp())/(h*(s+lam))
            if terminal:
                v*=(-x/(2*eps)).exp()*sin_decimal(w*x)/(eps*w)
            else:
                v*=(-x*lam).exp()
            ans+=v
        return float(ans)


def main():
    algebra()
    errors=[]
    for m in (4,6,8):
        for x in (0.125,0.5,1.0,2.0):
            for terminal in (False,True):
                i=contour(m,x,terminal)
                p=residues(m,x,terminal)
                p2=residues(m,x,terminal,96)
                errors.append(abs(i-p))
                require(abs(p-p2)<1e-14,"residue truncation sensitivity")
    print("24 comparisons of two-ray quadrature and high-precision pole sums.")
    print("Maximum absolute discrepancy %.3e" % max(errors))
    require(max(errors)<2e-9,"contour normalization")
    print("q(U)=exp(-U), X=0.5. Sampled scaled kernels applied to q.")
    print("  m       epsilon            tail           state")
    for m in (4,8,16,32,64,128,256,512):
        t=contour(m,0.5,False)
        v=contour(m,0.5,True)
        print("%3d  %12.5e  %14.10f  %14.10f" % (m,1/m**3,t,v))
    k=contour(None,0.5,False)
    print("Limiting integral %.10f" % k)
    require(abs(v-k)<0.001 and abs(t-k)<0.001,"scaled limits")
    # Evaluate an entirely different expression for the limiting kernel at zero.
    expected=12**(-1/3)/(3**(2/3)*math.gamma(2/3))
    def airy_integrand(b):
        z=complex(-0.5-b/3,b)
        return ((1+1j/3)*cmath.exp(-4*z**3)).real/math.pi
    h=6/16384
    quadrature=h*(airy_integrand(0)+airy_integrand(6)+math.fsum(
        (4 if j%2 else 2)*airy_integrand(h*j) for j in range(1,16384)))/3
    print("k(0) contour %.13f, Airy formula %.13f" % (quadrature,expected))
    require(abs(quadrature-expected)<1e-12,"Airy normalization")
    print("Analytic upper estimate 1/sqrt(6*pi*sqrt(3)-1) = %.12f" %
          (1/math.sqrt(6*math.pi*math.sqrt(3)-1)))
    print("PASS. Numerical diagnostics only. Expert review is required.")


if __name__=="__main__":
    main()
