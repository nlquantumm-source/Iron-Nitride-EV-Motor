import sys,time,json,math; from pathlib import Path; sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
import tempfile, numpy as np
from sim import calibration as c, frames, field, losses, operation
from sim.motor import Motor
name,fine=sys.argv[1],float(sys.argv[2])
curve=c.inferred_curve()
with tempfile.TemporaryDirectory() as f:
    m=Motor(name,Path(f),magnet=field.linear_magnet(curve.remanence,curve.permeability) if name!='L75' else losses.magnet_for('L75'),fineness=fine)
    I=m.motor['operation']['peak_current']
    d,q=frames.from_current_angle(I,math.radians(45))
    t=time.time()
    ans=m.solve(*(m.at(d,q,30*k) for k in range(3)))
    el=(time.time()-t)/3
    fl=np.mean([a.flux() for a in ans],axis=0).tolist()
    T=frames.torque(*fl,d,q,4); st=np.mean([a.torque() for a in ans])
    psi0=np.mean([a.flux() for a in m.solve(*(m.at(0,0,30*k) for k in range(3)))],axis=0)
    out=dict(motor=name,fine=fine,s_per_solve=round(el,2),torque_dq=T,torque_stress=st,V=frames.line_voltage(*fl,d,q,0.0,5500*2*math.pi/60,4),emf_flux=psi0[0],
      its=[len(a.step.residuals) for a in ans],res=[a.step.residuals[-1]/a.step.residuals[0] for a in ans])
    if name!='L75':
        m2=Motor(name,Path(f),magnet=curve.material(),fineness=fine)
        a=m2.solve(*(m2.at(d,q,30*k) for k in range(3)))[-1]
        p=np.array(a.step.magnets); lost=1-p[:,c.LEFT] if p[:,c.LEFT].max()<=1.0001 else 1-p[:,c.LEFT]/curve.remanence
        out|={f'area{s}':float(p[lost>s/100,c.AREA].sum()*1e6) for s in (1,5)}; out['area_all']=float(p[:,c.AREA].sum()*1e6);out['worst']=float(lost.max())
    print(json.dumps(out),flush=True)
