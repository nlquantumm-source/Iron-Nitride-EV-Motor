# upper bound: eddy loss in the magnets, resistance limited, each magnet one uncut block along its width
import sys,math,json; from pathlib import Path; sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
import tempfile,numpy as np
from concurrent.futures import ThreadPoolExecutor
from sim import losses,frames,mesh
from sim.motor import Motor
for name,rho in (('p4-q2-mod',0.3e-6),('L75',1.4e-6)):
  with tempfile.TemporaryDirectory() as f:
    m=Motor(name,Path(f),magnet=losses.magnet_for(name),fineness=0.5)
    I=m.motor['operation']['peak_current']; widths={k:v['magnet_length'] for k,v in m.motor['magnets'].items()}
    pts=[(5500,*frames.from_current_angle(I,math.radians(45)))]
    if name!='L75': pts.append((9623,-205.0,23.541))
    for rpm,d,q in pts:
      pos=list(range(0,90,6))
      with ThreadPoolExecutor(2) as p: ans=[a for part in p.map(lambda ps:m.solve(*(m.at(d,q,k) for k in ps)),(pos[:8],pos[8:])) for a in part]
      B=np.array([[r[5] for r in a.step.magnets] for a in ans]); M=np.array(ans[0].step.magnets)
      names={v:k for k,v in m.mesh.regions.items()}
      f1=6*4*rpm/60; h=np.fft.rfft(B,axis=0)[1:]*2/len(B); w2=((2*math.pi*f1*np.arange(1,len(h)+1))[:,None]*abs(h))**2
      dens=w2.sum(0)/2
      tot=0
      for reg in set(M[:,0]):
        s=M[:,0]==reg; w=widths[names[int(reg)].split('_')[1]]
        # mean over the block first removes nothing: local dB/dt used, so an upper bound
        tot+=w**2/(12*rho)*(dens[s]*M[s,3]).sum()
      print(name,rpm,'d q',round(d),round(q),'magnet eddy upper bound W',round(tot*m.whole_length()),'widths mm',{k:round(v*1e3,1) for k,v in widths.items()})
