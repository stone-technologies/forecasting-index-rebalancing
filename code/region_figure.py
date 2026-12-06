"""Illustrate the proved retention classification and recomputed cost perturbations."""
from pathlib import Path
import csv, json, math
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.optimize import root
from region_coefficients import coefficients, normalized_slopes
from paths import OUTPUT_ROOT as BASE
OUT=BASE/'results'/'theory';OUT.mkdir(exist_ok=True,parents=True)
FIG=BASE/'figures';FIG.mkdir(exist_ok=True)
rc=2-math.sqrt(2); sc=(163-116*math.sqrt(2))/49
rows=[]
for rho in np.linspace(0,1,1001):
 for label,s in zip(['steep','shallow'],normalized_slopes(rho)):
  p=coefficients(rho,s)
  p['branch']=label;p['status']='strict equilibrium' if p['H']>0 else 'negative curvature'
  rows.append(p)
with (OUT/'retention_branches.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
pert=[]
x=np.array([sc,rc])
for eps in np.linspace(0,.2,81):
 def fun(x):
  p=coefficients(x[1],x[0],phi0=eps,phi1=eps)
  return [p['psi'],p['H']]
 sol=root(fun,x,tol=1e-11)
 assert sol.success or np.max(np.abs(fun(sol.x)))<1e-10
 x=sol.x;p=coefficients(x[1],x[0],phi0=eps,phi1=eps)
 assert p['Mplus']>0 and p['Mminus']>0 and abs(p['psi'])<1e-9 and abs(p['H'])<1e-9
 pert.append({'inventory_penalty':eps,'rho_critical':x[1],'s_critical':x[0],'Mplus':p['Mplus'],'Mminus':p['Mminus'],'residual':max(abs(p['psi']),abs(p['H']))})
with (OUT/'critical_penalty_curve.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=pert[0]);w.writeheader();w.writerows(pert)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none'})
blue='#23668b';green='#168477';grey='#999999'
fig,axs=plt.subplots(2,2,figsize=(8.2,5.6),layout='constrained')
for ax in axs.flat:
 ax.grid(alpha=.2,linewidth=.6)
for label,col in [('steep',blue),('shallow',green)]:
 r=[v for v in rows if v['branch']==label]
 xx=np.array([v['rho'] for v in r]);ss=np.array([v['s'] for v in r]);hh=np.array([v['H'] for v in r])
 mask=np.ones(len(r),bool) if label=='steep' else xx>rc
 axs[0,0].plot(xx[mask],ss[mask],color=col,label=label.capitalize(),lw=1.8)
 axs[0,1].plot(xx[mask],hh[mask],color=col,lw=1.8)
 if label=='shallow':
  axs[0,0].plot(xx[~mask],ss[~mask],color=grey,ls='--',lw=1.1,label='Excluded candidate')
axs[0,0].plot(rc,sc,'o',ms=4,color=green)
axs[0,1].plot(rc,0,'o',ms=4,color=green)
r0=(3-math.sqrt(7))/2
axs[0,0].plot(r0,0,'o',ms=4,mfc='white',mec=grey)
for ax in axs[0,:]:
 ax.axvline(rc,color='0.4',lw=.8,ls=':');ax.set_xlabel(r'Retention $\rho$');ax.set_xlim(0,1)
axs[0,0].set(title='A  Separating slopes',ylabel=r'Inventory slope $s$')
axs[0,0].legend(frameon=False,fontsize=8,loc='center left')
axs[0,1].set(title='B  Unilateral curvature',ylabel=r'Profiled curvature $H_s$',ylim=(-.12,3.6))
axs[0,1].axhline(0,color='0.5',lw=.6)
dist=np.geomspace(1e-5,.3,250)
pars=[coefficients(rc+e,normalized_slopes(rc+e)[1]) for e in dist]
axs[1,0].loglog(dist,[1/p['H'] for p in pars],color=green,label=r'Unilateral $1/H_s$',lw=1.8)
axs[1,0].loglog(dist,[1/p['Mplus'] for p in pars],color='0.2',label=r'Common recalculation $1/M_+$',lw=1.5)
axs[1,0].set(title='C  Sensitivity to a current forecast',xlabel=r'Distance above boundary $\rho-\rho_c$',ylabel='Order change per forecast unit')
axs[1,0].legend(frameon=False,fontsize=8)
eps=np.array([v['inventory_penalty'] for v in pert])
axs[1,1].plot(eps,[v['rho_critical'] for v in pert],color=green,lw=1.8,label='Recomputed critical pair')
axs[1,1].plot(eps,rc+5*eps/8,color='0.4',ls='--',lw=1.2,label='First-order expansion')
axs[1,1].set(title='D  Positive inventory penalties',xlabel=r'Equal penalties $\phi_0=\phi_1$',ylabel=r'Critical retention $\rho_c(\phi)$')
axs[1,1].legend(frameon=False,fontsize=8)
for ext in ['pdf','svg','png']:
 fig.savefig(FIG/f'retention_boundary.{ext}',dpi=220)
(OUT/'critical_figure_checks.json').write_text(json.dumps({'rho_c':rc,'s_c':sc,'max_critical_residual':max(p['residual'] for p in pert),'minimum_mean_eigenvalue':min(min(p['Mplus'],p['Mminus']) for p in pert),'positive_penalty_endpoint':pert[-1]},indent=2))
print(json.dumps({'rho_c':rc,'s_c':sc,'penalty_endpoint':pert[-1]},indent=2))
