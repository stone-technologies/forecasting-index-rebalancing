#!/usr/bin/env python3
"""Exact and numerical audit of the two-date parameter-region theorem.

Run with Python 3, SymPy, and NumPy.  This script verifies original-cost
identities, polynomial/resultant/Bernstein certificates, and critical/IFT
identities.  Numerical samples illustrate the proved signs; they are not the
existence or classification proof.  No parameter fitting is performed.
"""
from __future__ import annotations
import argparse
import csv
import json
from pathlib import Path
from paths import OUTPUT_ROOT
import sympy as S
from region_coefficients import coefficients, normalized_slopes


def exact_zero(expression):
    return S.cancel(expression) == 0


def radical_simplify(expression):
    return S.simplify(S.radsimp(expression))


def bernstein(poly, variable):
    p = S.Poly(poly, variable)
    n = p.degree()
    return [S.factor(sum(p.coeff_monomial(variable**k) * S.binomial(j,k)
                         / S.binomial(n,k) for k in range(j+1)))
            for j in range(n+1)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', default=str(OUTPUT_ROOT / 'results' / 'theory'))
    args = parser.parse_args()
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    checks = {}
    def check(name, expression):
        ok = exact_zero(expression)
        checks[name] = ok
        print('checked',name,ok,flush=True)
        if not ok:
            raise ArithmeticError(f'Exact identity failed: {name}: {S.factor(expression)}')

    s,r = S.symbols('s r', real=True)
    eta0,eta1,L,phi0,phi1,lam = S.symbols('eta0 eta1 L phi0 phi1 lam', real=True)
    b=1-r; c=lam*b; h=eta1+phi1+L+2*c; d=phi1+L+c
    k=-(h*d-c*lam/2)/(h*h-c*c)
    ell=-(h*lam/2-c*d)/(h*h-c*c)
    g=-b/(h+c); beta=1/(h+c)
    response=ell*(1+1/s)+g*r*lam
    f=lam*(S.Rational(1,2)-r)*response-lam*r*r
    tau=(d+c*(response+r))/h
    Q0=phi0+phi1+L+lam
    A=Q0+f-tau*d
    H=eta0+lam+Q0+2*f-h*tau*tau
    Psi=s*H+A
    C=lam*(S.Rational(1,2)-r)-tau*c; D=-r-tau*b
    P=A+C*ell; Q=lam*(1-tau)/2+C*k; R=r*lam*(D+C*g); F=tau-1+C*beta
    Mp=eta0+3*lam/2+P+Q+2*R
    Mm=eta0+lam/2+P-Q

    # Start with primitive date-1 execution and compulsory-liquidation costs.
    x,z,u,v,Y,alpha1 = S.symbols('x z u v Y alpha1', real=True)
    last = (eta1*u*u/2+u*Y+lam*u*(u+v)/2+phi1*(x+u)**2/2
            -alpha1*(x+u)-r*(x+u)*(Y+lam*(u+v))
            +lam*(x+u)*(x+u+z+v)/2+L*(x+u)**2/2)
    M=d*x+lam*z/2+c*v+b*Y-alpha1
    B=lam*z/2+lam*(S.Rational(1,2)-r)*v-r*Y-alpha1
    last_expanded=h*u*u/2+M*u+(phi1+L+lam)*x*x/2+B*x
    check('original_last_cost_square_completion', last-last_expanded)
    check('continuation_own_coefficient',h*k+c*ell+d)
    check('continuation_rival_coefficient',h*ell+c*k+lam/2)
    check('continuation_pressure', (h+c)*g+b)
    check('continuation_forecast', (h+c)*beta-1)

    # Profile the original last-stage cost and differentiate along a first-order
    # deviation.  Use a free rival-response derivative to keep algebra compact.
    a,aj,theta,v0,rr,alpha0 = S.symbols('a aj theta v0 rr alpha0', real=True)
    hist={x:theta+a,Y:r*lam*(a+aj),v:v0+rr*a}
    first=(eta0+lam)*a*a/2+lam*a*aj/2+phi0*(theta+a)**2/2-alpha0*(theta+a)
    prof=first+((phi1+L+lam)*x*x/2+B*x-M*M/(2*h)).subs(hist)
    f_free=lam*(S.Rational(1,2)-r)*rr-lam*r*r
    tau_free=(d+c*(rr+r))/h
    A_free=Q0+f_free-tau_free*d
    H_free=eta0+lam+Q0+2*f_free-h*tau_free*tau_free
    C_free=lam*(S.Rational(1,2)-r)-tau_free*c
    D_free=-r-tau_free*b
    gradient=((eta0+lam)*a+lam*aj/2-alpha0+A_free*x
              +lam*(1-tau_free)*z/2+C_free*v+D_free*Y
              +(tau_free-1)*alpha1).subs(hist)
    check('original_profile_gradient', S.diff(prof,a)-gradient)
    check('original_profile_curvature', S.diff(prof,a,2)-H_free)
    check('original_profile_own_type_coefficient', S.diff(prof,a,theta)-A_free)
    check('curvature_two_representations',H_free-(eta0+lam+A_free+C_free*rr+r*lam*D_free))

    # The mean equations are checked with a symbolic local response, then the
    # continuation coefficients are substituted only after collecting terms.
    ci,cj,mi,mj,baralpha = S.symbols('ci cj mi mj baralpha', real=True)
    aa,cc,dd,tt,kk,ll,gg,bb = S.symbols('aa cc dd tt kk ll gg bb')
    mean_v=kk*(mj+cj)+ll*(mi+ci)+gg*r*lam*(ci+cj)+bb*baralpha
    mean_grad=((eta0+lam)*ci+lam*cj/2-alpha0+aa*(mi+ci)
               +lam*(1-tt)*(mj+cj)/2+cc*mean_v+dd*r*lam*(ci+cj)
               +(tt-1)*baralpha)
    pp=aa+cc*ll; qq=lam*(1-tt)/2+cc*kk
    RR=r*lam*(dd+cc*gg); FF=tt-1+cc*bb
    mean_target=((eta0+lam+pp+RR)*ci+(lam/2+qq+RR)*cj-alpha0
                 +FF*baralpha+pp*mi+qq*mj)
    check('mean_order_system',mean_grad-mean_target)

    base={eta0:1,eta1:1,L:2,phi0:0,phi1:0,lam:1}
    An=S.factor(A.subs(base)); Hn=S.factor(H.subs(base))
    Ps=S.factor(Psi.subs(base)); Mpn=S.factor(Mp.subs(base)); Mmn=S.factor(Mm.subs(base))
    a2=8*r**7-116*r**6+652*r**5-1572*r**4+250*r**3+6641*r**2-12632*r+7363
    a1=-4*r**6+58*r**5-222*r**4-88*r**3+2165*r**2-4362*r+2750
    E=2*r*r-6*r+1
    T=2*r**3-14*r*r+16*r+5
    a0=-E*T
    poly=a2*s*s+a1*s+a0
    den=36*s*(r-4)**2*(r-2)**2
    Dpoly=16*r**8-208*r**7+884*r**6-648*r**5-4628*r**4+9140*r**3+5084*r*r-22728*r+13385
    check('normalized_slope_polynomial',Ps-poly/den)
    check('discriminant_factorization',a1*a1-4*a2*a0-9*(r-4)**2*(r-2)**2*Dpoly)
    U=2*r**3-3*r*r-10*r+14
    Vp=64*r**10-912*r**9+5048*r**8-12492*r**7+7160*r**6+28354*r**5-53374*r**4+15084*r**3+19167*r*r+7809*r-17096
    Vm=4*r**6-4*r**5-274*r**4+1598*r**3-3270*r*r+1953*r+389
    NA=S.cancel(12*s*(r-4)*(r-2)*(2*r-5)*An)
    Np=S.cancel(36*s*(r-4)*(r-2)**2*Mpn)
    Nm=S.cancel(12*s*(r-4)**2*(r-2)*Mmn)
    check('curvature_resultant',S.resultant(poly,NA,s)+36*(r-4)**2*(r-2)**2*(r*r-4*r+2)*E*E*U)
    check('mean_plus_resultant',S.resultant(poly,Np,s)-18*(r-4)**2*(r-2)**2*E*Vp)
    check('mean_minus_resultant',S.resultant(poly,Nm,s)-18*(r-4)**3*(r-2)**2*E*Vm)
    certs={}
    for name,p,expected_min in [('a2',a2,594),('a1',a1,297),('D',Dpoly,297),('T',T,5),('U',U,3),('-Vplus',-Vp,1188),('Vminus',Vm,389)]:
        bs=bernstein(p,r)
        if not all(x>0 for x in bs) or min(bs)!=expected_min:
            raise ArithmeticError(f'Bernstein certificate failed: {name}')
        certs[name]={'degree':len(bs)-1,'coefficients':list(map(str,bs)),'minimum':str(min(bs))}
        checks[f'bernstein_positive_{name}']=True

    rho0=(3-S.sqrt(7))/2
    zero_expected={An:(13+11*S.sqrt(7))/36,Hn:(317+67*S.sqrt(7))/162,
                   Mpn:(173+49*S.sqrt(7))/81,Mmn:(16+2*S.sqrt(7))/9}
    for i,(expression,expected) in enumerate(zero_expected.items()):
        val=radical_simplify(expression.subs(r,rho0)-expected)
        check(f'zero_artifact_coeff_{i}',val)
    # Along the upper algebraic root, ell/s has this finite limit; no
    # separation map exists at the actual zero root.
    qlim=radical_simplify((a1/(6*(r-4)*(r-2)*T)).subs(r,rho0))
    check('artifact_ratio_limit',qlim-(S.Rational(29,9)+23*S.sqrt(7)/18))
    rlim=radical_simplify(g.subs(base).subs(r,rho0)*rho0+qlim)
    Hlim=H_free.subs(base).subs({r:rho0,rr:rlim})
    check('artifact_curvature_limit',radical_simplify(Hlim+S.Rational(21,8)+5*S.sqrt(7)/4))

    rc=2-S.sqrt(2);sc=(163-116*S.sqrt(2))/49
    critical={r:rc,s:sc}
    cfull={**base,**critical}
    ce=lambda e:radical_simplify(e.subs(cfull))
    check('critical_slope',radical_simplify(Ps.subs(critical)))
    check('critical_A',ce(A));check('critical_H',ce(H))
    check('critical_tau',ce(tau)-1)
    check('critical_F',ce(F)+S.sqrt(2)/12)
    check('critical_Mplus',ce(Mp)-(35*S.sqrt(2)-8)/24)
    check('critical_Mminus',ce(Mm)-(14-3*S.sqrt(2))/8)
    check('critical_polynomial_derivative',radical_simplify(S.diff(poly,s).subs(critical))-(390+294*S.sqrt(2)))
    # Derivatives in s,r can be evaluated on the normalized rational expressions.
    J=S.Matrix([[radical_simplify(S.diff(Ps,x).subs(critical)) for x in [s,r]],
                [radical_simplify(S.diff(Hn,x).subs(critical)) for x in [s,r]]])
    Jexpected=S.Matrix([[-(3781+2655*S.sqrt(2))/168,(177-438*S.sqrt(2))/98],
                        [-(5787+4091*S.sqrt(2))/84,-5-4*S.sqrt(2)]])
    for i in range(2):
        for j in range(2):check(f'jacobian_{i}_{j}',J[i,j]-Jexpected[i,j])
    det=radical_simplify(J.det())
    check('critical_jacobian_determinant',det+(1511+1069*S.sqrt(2))/21)
    kappa=radical_simplify(det/J[0,0])
    check('critical_kappa',kappa-(856+704*S.sqrt(2))/577)
    rphysical=ell.subs(base)+g.subs(base)*r
    Hphysical=radical_simplify(H_free.subs(base).subs(rr,rphysical).subs(r,rc))
    check('physical_curvature',Hphysical-S.Rational(179,144)-67*S.sqrt(2)/72)
    qvars=[eta0,eta1,L,phi0,phi1]
    expected_dr=[S.Rational(3,8)-S.sqrt(2)/2,S.Rational(5,8)-S.sqrt(2)/4,0,S.Rational(5,8),0]
    cost_derivatives={}
    for qvar,expected in zip(qvars,expected_dr):
        column=S.Matrix([ce(S.diff(Psi,qvar)),ce(S.diff(H,qvar))])
        derivatives=J.inv()*(-column)
        ds=radical_simplify(derivatives[0]); dr=radical_simplify(derivatives[1])
        check(f'critical_surface_derivative_{qvar}',dr-expected)
        cost_derivatives[str(qvar)]={'ds':str(ds),'drho':str(dr),'drho_numeric':float(dr)}

    # Exact full-information zero-type comparison.  Rival continuation uses the
    # known true initial inventory, not the inverse map of a positive-variance prior.
    fullinfo={**base,r:1,theta:0,alpha0:1,alpha1:0,v0:-S.Rational(2,3)*aj,rr:-S.Rational(1,6),z:aj}
    check('full_information_first_derivative',S.diff(prof,a).subs(fullinfo)-(S.Rational(11,6)*a-1))
    for sign in [-1,1]:
        root=(-11+sign*S.sqrt(33))/44
        check(f'positive_variance_mean_{sign}',radical_simplify((1/Mpn).subs({r:1,s:root}))-(S.Rational(3,4)+sign*S.sqrt(33)/44))

    rows=[]
    for retention in [0,.1,.3,.5,float(rc),.6,.7,.8,.9,1]:
        for branch,slope in zip(['steep','shallow'],normalized_slopes(retention)):
            values=coefficients(retention,slope)
            rows.append({'rho':retention,'branch':branch,'s':slope,'H':values['H'],
                         'Mplus':values['Mplus'],'Mminus':values['Mminus'],
                         'tau':values['tau'],'F':values['F'],'slope_residual':values['psi']})
    with (out/'branch_samples.csv').open('w',newline='') as fobj:
        writer=csv.DictWriter(fobj,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    summary={'all_exact_checks_passed':all(checks.values()),'exact_checks':checks,
             'bernstein_certificates':certs,
             'critical':{'rho':str(rc),'s':str(sc),'kappa':str(kappa),
                         'rho_numeric':float(rc),'s_numeric':float(sc),'kappa_numeric':float(kappa),
                         'jacobian':[[str(x) for x in row] for row in J.tolist()],
                         'jacobian_determinant':str(det),'physical_curvature':str(Hphysical)},
             'critical_surface_cost_derivatives':cost_derivatives,
             'proof_scope':'Exact inverse beliefs, common affine first-order slope, symmetric primitive costs; no all-equilibrium uniqueness claim.',
             'numerical_samples_are_proof':False,'parameters_refitted':False}
    (out/'verification.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps({'status':'PASS','number_of_exact_checks':len(checks),'output_dir':str(out.resolve()),
                      'critical_rho':float(rc),'critical_slope':float(sc),'kappa':float(kappa)},indent=2),flush=True)

if __name__=='__main__':
    main()
