#!/usr/bin/env python3
"""Test C: LiquidO optical transport integration regression.

Run: python3 test_liquido.py workflow_liquido.root [--inspect]
Dependencies: numpy, awkward, uproot. Standalone; exit 0/1/2 = pass/fail/input error.
Defaults match Workflow_OpaScint.geo (assumed renamed original Workflow_LiquidO.geo),
Workflow_LiquidO.ratdb, and reduced macro: 5 events x 500 photons at 400 nm.
Positions mm, time ns, KE MeV, unpruned post-step states with pre-step volume codes.
The test assumes RAT GLG4Scint re-emission, not the separate G4OpWLS model.
"""
import argparse
from collections import Counter
from dataclasses import dataclass
import math
import sys
import numpy as np

HC = 1.239841984e-3  # MeV nm
WORLD = np.array([40., 40., 70.])
LIQUID = np.array([15., 15., 20.])
VESSEL = np.array([17., 17., 22.])
CENTRES = np.array([(x,y) for y in (-10.,0.,10.) for x in (-10.,0.,10.)])
RADII = np.array([.46,.48,.50])
HALF_Z = 50.
LAYERS = ('core','inner','outer')
FIBRES = {f'fibre_{i:02d}_{layer}': (i,j) for i in range(9) for j,layer in enumerate(LAYERS)}
TRACK = ['trackPDG','trackID','trackParentID']
STEP = ['trackPosX','trackPosY','trackPosZ','trackDirX','trackDirY','trackDirZ',
        'trackPolX','trackPolY','trackPolZ','trackKE','trackTime','trackProcess',
        'trackVolume','trackDep','trackQDep']
REQUIRED = TRACK + STEP
START = {'start','primary'}
PASSIVE = {'transportation','coupledtransportation','opboundary','boundary'}
RAYLEIGH = {'oprayleigh','rayleigh'}
ABSORB = {'opabsorption', 'absorption', 'attenuation'}

def canon(s):
    return str(s).strip().lower()

def read_map(root, field):
    import awkward as ak
    from numbers import Integral
    meta = root['meta']
    if meta.num_entries != 1:
        raise ValueError(f'expected one metadata entry, got {meta.num_entries}')
    for prefix in (field+'/', ''):
        keys = [prefix+field+'.'+x for x in ('first','second')]
        if all(k in meta.keys() for k in keys):
            first, second = [ak.to_list(meta[k].array(library='ak'))[0] for k in keys]
            if not first or len(first) != len(second):
                raise ValueError(f'empty/mismatched {field}')
            result = {}
            for name, code in zip(first, second):
                if isinstance(name, Integral): name, code = code, name
                if not isinstance(name, (str,bytes)) or not isinstance(code, Integral):
                    raise ValueError(f'invalid {field} pair: {name!r}, {code!r}')
                if isinstance(name, bytes): name = name.decode()
                if name in result or int(code) in result.values():
                    raise ValueError(f'duplicate name/code in {field}')
                result[name] = int(code)
            return result
    raise ValueError(f'cannot find split {field} branches')

def is_wls(name):
    return canon(name) == 'reemission' or canon(name).startswith('reemission_from_comp')

def fibre_location(point, tol=0.):
    """Geometric fibre ID, or -1. Includes cladding and end faces within tol."""
    if abs(point[2]) > HALF_Z+tol: return -1
    rr = np.linalg.norm(CENTRES-point[:2],axis=1)
    i = int(np.argmin(rr))
    return i if rr[i] <= RADII[-1]+tol else -1

def endpoint_crossings(pos, d, moving, media, tol):
    """Actual outgoing fibre-to-air flights, not just touches of an end face.

    media is the pre-step volume of each nonzero flight. Require a subsequent
    nonzero flight in world, directed outwards. Skip zero-length relocations.
    Geometric radius and z checks disambiguate end faces from side walls.
    """
    if len(moving)<2: return set()
    ends = set()
    for k in np.flatnonzero((media[:-1] != 'world') & (media[1:] == 'world')):
        info = FIBRES.get(media[k])
        if info is None: continue
        i,j = info
        hit = pos[moving[k]+1]
        next_start = pos[moving[k+1]]
        next_mid = (next_start+pos[moving[k+1]+1])/2
        if (abs(abs(hit[2])-HALF_Z)<=tol and
            np.linalg.norm(hit[:2]-CENTRES[i])<=RADII[j]+tol and
            np.linalg.norm(hit[:2]-CENTRES[i])>= (RADII[j-1]-tol if j else 0.) and
            np.linalg.norm(next_start-hit)<=tol and
            np.sign(hit[2])*d[moving[k+1],2]>0 and
            np.sign(hit[2])*next_mid[2]>HALF_Z):
            ends.add((i,LAYERS[j],int(np.sign(hit[2]))))
    return ends

@dataclass
class TrackSummary:
    tid: int
    parent: int
    start: np.ndarray
    end: np.ndarray
    t0: float
    t1: float
    energy: float
    creator: str
    last_process: str
    last_volume: str
    scatter: int
    entered_core: bool
    ends: set
    world_exit: bool

class Validator:
    def __init__(self,a,processes,volumes):
        self.a=a
        self.processes={v:canon(k) for k,v in processes.items()}
        self.volumes={v:k for k,v in volumes.items()}
        self.count=Counter(); self.proc_counts=Counter(); self.vol_counts=Counter()
        self.absorptions=Counter(); self.failures=Counter(); self.examples={}
        self.max_errors=Counter(); self.delays=[]; self.wavelengths=[]; self.initial=[]
        self.liquid_exposure=0.; self.liquid_scatters=0
        self.endpoint_layers=Counter(); self.event_rows=[]

    def check(self,ok,name,where='',detail=''):
        if not bool(ok):
            self.failures[name]+=1
            self.examples.setdefault(name, f'{where}: {detail}'.strip(': '))
        return bool(ok)

    def invariant(self,name,values,tol,where):
        err=float(np.max(np.abs(values))) if np.size(values) else 0.
        self.max_errors[name]=max(self.max_errors[name],err)
        self.check(err<=tol,name,where,f'{err:.6g} > {tol:g}')

    def event(self,event):
        idx=self.count['events']; self.count['events']+=1
        where=f'entry {idx}'
        n=len(event['trackPDG'])
        if not self.check(all(len(event[b])==n for b in REQUIRED),'track array shape',where): return
        ids=event['trackID']; parents=event['trackParentID']
        if not self.check(len(set(ids))==n and all(int(t)==t and t>0 for t in ids) and
                          all(int(t)==t and t>=0 for t in parents),'invalid or duplicate track ID',where): return
        primaries=sum(p==0 for p in parents)
        self.check(primaries==self.a.photons_per_event,'primary photons per event',where,str(primaries))
        self.count['primary records']+=primaries
        records={}
        for i in range(n):
            tid=int(ids[i]); parent=int(parents[i]); loc=f'{where}, track {tid}'
            if not self.check(event['trackPDG'][i]==self.a.pdg,'unexpected particle PDG',loc,str(event['trackPDG'][i])): continue
            r=self.track(tid,parent,{b:event[b][i] for b in STEP},loc)
            if r is not None: records[tid]=r
        children=Counter(); valid_children=set(); chain_parents=set(); end_children=0
        for r in records.values():
            if r.parent==0: continue
            loc=f'{where}, track {r.tid}, parent {r.parent}'
            p=records.get(r.parent)
            if not self.check(p is not None and p.tid!=r.tid,'missing/self parent',loc): continue
            children[p.tid]+=1
            ok=self.check(p.parent==0,'unexpected higher generation WLS',loc)
            ok=self.check(is_wls(r.creator),'unexpected secondary creator',loc,r.creator) and ok
            ok=self.check(p.last_process in ABSORB,'WLS parent did not end in absorption',loc,p.last_process) and ok
            info=FIBRES.get(p.last_volume)
            ok=self.check(info is not None and info[1]==0,'WLS parent absorption outside core',loc,p.last_volume) and ok
            gap=float(np.linalg.norm(r.start-p.end))
            self.max_errors['parent-child position (mm)']=max(self.max_errors['parent-child position (mm)'],gap)
            ok=self.check(gap<=self.a.position_tol,'WLS vertex differs from parent endpoint',loc,str(gap)) and ok
            delay=r.t0-p.t1
            ok=self.check(delay>=-self.a.time_tol,'negative WLS delay',loc,str(delay)) and ok
            ok=self.check(r.energy<p.energy,'WLS child not redshifted',loc) and ok
            if info is not None:
                i=info[0]
                ok=self.check(np.linalg.norm(r.start[:2]-CENTRES[i])<=RADII[0]+self.a.position_tol and
                              abs(r.start[2])<=HALF_Z+self.a.position_tol,'WLS vertex outside parent fibre core',loc) and ok
            if not ok: continue
            valid_children.add(r.tid); self.delays.append(max(0.,delay)); self.wavelengths.append(HC/r.energy)
            if r.ends:
                self.count['valid WLS tracks exiting any fibre end']+=1
            same=[end for end in r.ends if end[0]==info[0]]
            if same:
                self.count['valid WLS tracks exiting birth fibre end']+=1
                end_children+=1
                for layer in {e[1] for e in same}: self.endpoint_layers[layer]+=1
                if p.scatter>0 and p.entered_core: chain_parents.add(p.tid)
        for tid,num in children.items():
            self.check(num<=1,'multiple children of single absorbed photon',where,f'parent {tid}: {num}')
        self.count['valid WLS children']+=len(valid_children)
        self.count['full chain primary photons']+=len(chain_parents)
        self.count['events with full chain']+=int(bool(chain_parents))
        self.event_rows.append((idx,primaries,len(valid_children),end_children,len(chain_parents)))

    def track(self,tid,parent,data,where):
        a=self.a; n=len(data['trackKE'])
        if not self.check(n>=2 and all(len(data[b])==n for b in STEP),'step array shape',where): return
        x={b:np.asarray(data[b],dtype=float) for b in STEP}
        if not self.check(all(v.ndim==1 and np.all(np.isfinite(v)) for v in x.values()),'nonfinite or nonscalar step',where): return
        for key in ('trackProcess','trackVolume'):
            if not self.check(np.all(x[key]==np.floor(x[key])),'noninteger '+key,where): return
        proc=x['trackProcess'].astype(int); vol=x['trackVolume'].astype(int)
        if not self.check(all(c in self.processes for c in np.unique(proc)) and all(c in self.volumes for c in np.unique(vol)), 'unmapped process/volume',where): return
        names=np.array([self.processes[c] for c in proc]); volumes=np.array([self.volumes[c] for c in vol])
        self.proc_counts.update(names.tolist()); self.vol_counts.update(volumes.tolist())
        self.count['tracks']+=1; self.count['points']+=n
        pos,d,p=[np.column_stack([x[b+s] for s in 'XYZ']) for b in ('trackPos','trackDir','trackPol')]
        e=x['trackKE']; t=x['trackTime']; terminal=names[-1] in ABSORB
        self.check(names[0] in START if parent==0 else is_wls(names[0]),'unexpected initial process',where,names[0])
        self.check(set(names[1:])<=PASSIVE|RAYLEIGH|ABSORB,'unexpected transport process',where,str(set(names[1:])))
        self.check(not np.any(np.isin(names[1:-1],list(ABSORB))),'absorption before track end',where)
        # A killed photon may have zero KE and undefined direction/polarisation at its final point.
        # Exclude only that terminal absorbed state; all other states must have positive KE.
        live=slice(None,-1) if terminal and e[-1]==0 else slice(None)
        if not self.check(np.all(e[live]>0) and e[-1]>=0,'invalid kinetic energy',where): return
        self.count['zero-energy absorption endpoints']+=int(terminal and e[-1]==0)
        self.invariant('direction',np.linalg.norm(d[live],axis=1)-1,a.vector_tol,where)
        self.invariant('polarisation',np.linalg.norm(p[live],axis=1)-1,a.vector_tol,where)
        self.invariant('perpendicularity',np.einsum('ij,ij->i',d[live],p[live]),a.vector_tol,where)
        self.invariant('energy',e[live]/e[0]-1,a.energy_rtol,where)
        self.check(np.all(np.diff(t)>=-a.time_tol),'time decreases',where)
        self.check(np.all(np.abs(pos)<=WORLD+a.position_tol),'position outside world',where)
        self.check(np.all(x['trackDep']>=-1e-12) and np.all(x['trackQDep']>=-1e-12),'negative energy deposition',where)
        self.check(np.all(np.abs(x['trackDep'][:-1])<=1e-12) and np.all(np.abs(x['trackQDep'][:-1])<=1e-12),'energy deposition before terminal step',where)
        wavelength=HC/e[0]
        if parent==0:
            self.initial.append(d[0]); self.count['primaries']+=1
            self.check(abs(wavelength-a.wavelength)<=a.wavelength_tol,'wrong primary wavelength',where,str(wavelength))
            self.check(np.linalg.norm(pos[0]-a.source)<=a.position_tol and volumes[0]=='scintillator','primary outside intended liquid source',where,str(pos[0]))
        else:
            self.count['secondaries']+=1
            self.check(a.emission_min-a.wavelength_tol<=wavelength<=a.emission_max+a.wavelength_tol,'WLS emission outside configured band',where,str(wavelength))
            self.check(FIBRES.get(volumes[0],(-1,-1))[1]==0,'secondary initial volume not fibre core',where,volumes[0])
        delta=np.diff(pos,axis=0); dist=np.linalg.norm(delta,axis=1)
        moving=np.flatnonzero(dist>a.zero_tol)
        if not self.check(len(moving)>0,'no nonzero flight',where): return
        resid=np.linalg.norm(delta[moving]-dist[moving,None]*d[moving],axis=1)
        self.check(np.all(resid<=a.position_tol+1e-5*dist[moving]),'flight not aligned with prior direction',where,f'max {resid.max():.6g} mm')
        # RAT Trajectory::FillStep records the PRE-step volume at arrival.
        media=volumes[moving+1]
        scatter_mask=np.isin(names[1:],list(RAYLEIGH)); scatter=int(scatter_mask.sum())
        self.check(np.all(volumes[1:][scatter_mask]=='scintillator'),'Rayleigh outside scattering liquid',where)
        self.count['Rayleigh interactions']+=scatter
        self.count['tracks scattering']+=int(scatter>0)
        if parent==0:
            self.count['primaries scattering']+=int(scatter>0)
            self.liquid_scatters+=scatter
            self.liquid_exposure+=float(dist[volumes[1:]=='scintillator'].sum())
        entered_core=any(v.endswith('_core') and v in FIBRES for v in set(media))
        if parent==0: self.count['primaries entering core']+=int(entered_core)
        if terminal:
            self.check(volumes[-1] in {'scintillator','vessel'} or FIBRES.get(volumes[-1],(-1,-1))[1]==0,
                       'absorption in transparent material',where,volumes[-1])
            self.absorptions[volumes[-1]]+=1
            self.count['absorbed tracks']+=1
            if parent==0 and FIBRES.get(volumes[-1],(-1,-1))[1]==0:
                self.count['primary core absorptions']+=1
        ends=endpoint_crossings(pos,d,moving,media,a.position_tol)
        world_exit=not terminal and bool(np.any(np.abs(np.abs(pos[-1])-WORLD)<=a.position_tol))
        self.count['world exits']+=int(world_exit)
        self.count['unexplained terminations']+=int(not terminal and not world_exit)
        self.count['tracks exiting any fibre end']+=int(bool(ends))
        return TrackSummary(tid,parent,pos[0].copy(),pos[-1].copy(),float(t[0]),float(t[-1]),float(e[0]),names[0],names[-1],volumes[-1],scatter,entered_core,ends,world_exit)

    def report(self):
        a=self.a; c=self.count
        self.check(c['events']==a.events,'event count',detail=str(c['events']))
        self.check(c['primaries']==a.events*a.photons_per_event,'total primary photon count',detail=str(c['primaries']))
        self.check(c['primary records']==c['primaries'],'invalid primary records')
        for key,minimum in [('Rayleigh interactions',1),('primaries entering core',1),('primary core absorptions',1),('valid WLS children',a.min_wls),('valid WLS tracks exiting birth fibre end',a.min_end),('full chain primary photons',a.min_chain)]:
            self.check(c[key]>=minimum,'insufficient '+key,detail=f'{c[key]} < {minimum}')
        self.check(c['valid WLS children']==c['secondaries'],'invalid secondary ancestry',detail=f'{c["valid WLS children"]}/{c["secondaries"]}')
        print(f'\nEvents: {c["events"]}, optical tracks: {c["tracks"]}, recorded points: {c["points"]}')
        print('Processes:',dict(self.proc_counts)); print('Volumes:',dict(self.vol_counts))
        print('Absorptions by volume:',dict(self.absorptions))
        print('\nTransport counters:')
        for k in ('primaries','primaries scattering','Rayleigh interactions','primaries entering core','primary core absorptions','secondaries','valid WLS children','tracks exiting any fibre end','valid WLS tracks exiting any fibre end','valid WLS tracks exiting birth fibre end','full chain primary photons','events with full chain','absorbed tracks','world exits','unexplained terminations','zero-energy absorption endpoints'):
            print(f'  {k}: {c[k]}')
        print('WLS birth-fibre endpoint layers (distinct tracks per layer):',dict(self.endpoint_layers))
        print('\nPer-event: entry / primaries / valid WLS / WLS birth-fibre exits / full chain')
        for row in self.event_rows: print('  '+' / '.join(map(str,row)))
        if self.initial:
            d=np.asarray(self.initial); n=len(d); means=d.mean(axis=0); seconds=(d*d).mean(axis=0)
            print('\nInitial direction means:',means,'second moments:',seconds)
            self.check(np.all(np.abs(means)<=a.sigma/math.sqrt(3*n)) and np.all(np.abs(seconds-1/3)<=a.sigma*math.sqrt(4/(45*n))), 'initial direction isotropy')
        if self.liquid_scatters:
            expected=float(np.interp(1/a.wavelength,1/np.array([900.,682.,466.,250.]),[16.,8.,4.,2.]))
            print(f'Primary liquid scattering MFP (diagnostic): {self.liquid_exposure/self.liquid_scatters:.5g} mm; expected {expected:.5g} mm')
        if c['primary core absorptions']:
            n=c['primary core absorptions']; k=c['valid WLS children']; q=a.reemit_prob
            z=(k-n*q)/math.sqrt(n*q*(1-q)); print(f'WLS yield: {k}/{n} = {k/n:.3%}; expected {q:.1%}; z={z:.3f}')
            if n>=a.min_stat and n*min(q,1-q)>=5:
                self.check(abs(z)<=a.sigma,'WLS reemission yield',detail=f'z={z:.3f}')
            else: print('NOTE: too few core absorptions for quantitative yield assertion.')
        if self.wavelengths:
            w=np.asarray(self.wavelengths); t=np.asarray(self.delays); n=len(w)
            print(f'WLS wavelengths (nm): min={w.min():.4f}, mean={w.mean():.4f}, max={w.max():.4f}')
            print(f'WLS delays (ns): min={t.min():.5g}, mean={t.mean():.5g}, max={t.max():.5g}; expected mean {a.decay_ns:g}')
            # The default RAT spectrum has one nonzero knot at 520 nm. Its
            # integrated energy-space areas on either side give this binomial
            # probability, regardless of inverse-CDF interpolation within bins.
            if a.emission_min==480. and a.emission_max==560.:
                q=(1/480-1/520)/(1/480-1/560)
                k=int(np.sum(w<520.)); zspec=(k-n*q)/math.sqrt(n*q*(1-q))
                print(f'WLS short-side spectrum fraction (<520 nm): {k/n:.3%}; expected {q:.3%}; z={zspec:.3f}')
                if n>=a.min_stat: self.check(abs(zspec)<=a.sigma,'WLS spectrum bin balance',detail=f'z={zspec:.3f}')
            if n>=a.min_stat:
                z=(t.mean()-a.decay_ns)*math.sqrt(n)/a.decay_ns
                print(f'WLS mean delay z={z:.3f}')
                self.check(abs(z)<=a.sigma,'WLS mean delay',detail=f'z={z:.3f}')
            else: print('NOTE: too few WLS photons for quantitative timing assertion.')
        if c['primaries']: print(f'Full-chain efficiency: {c["full chain primary photons"]/c["primaries"]:.3%}')
        if c['unexplained terminations']:
            print('NOTE: non-world, non-absorption terminations are not counted as successes.')
            if a.require_all_terminated: self.check(False,'unexplained track terminations',detail=str(c['unexplained terminations']))
        print('\nMaximum invariant errors:')
        for k,v in self.max_errors.items(): print(f'  {k}: {v:.6g}')
        if self.failures:
            print('\nFAIL — Test C LiquidO checks failed:')
            for k,n in self.failures.items(): print(f'  {k}: {n}; first example: {self.examples[k]}')
            return 1
        print('\nPASS — Test C LiquidO checks passed.')
        return 0

def parse_args():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument('file'); p.add_argument('--inspect',action='store_true'); p.add_argument('--tree',default='output')
    p.add_argument('--events',type=int,default=5); p.add_argument('--photons-per-event',type=int,default=500)
    p.add_argument('--wavelength',type=float,default=400.); p.add_argument('--source',type=float,nargs=3,default=[3.,3.,0.]); p.add_argument('--pdg',type=int,default=-22)
    p.add_argument('--emission-min',type=float,default=480.); p.add_argument('--emission-max',type=float,default=560.)
    p.add_argument('--decay-ns',type=float,default=8.); p.add_argument('--reemit-prob',type=float,default=.9)
    p.add_argument('--min-wls',type=int,default=10); p.add_argument('--min-end',type=int,default=1); p.add_argument('--min-chain',type=int,default=1)
    p.add_argument('--min-stat',type=int,default=30); p.add_argument('--sigma',type=float,default=5.)
    p.add_argument('--vector-tol',type=float,default=1e-5); p.add_argument('--energy-rtol',type=float,default=1e-6); p.add_argument('--wavelength-tol',type=float,default=.5)
    p.add_argument('--position-tol',type=float,default=1e-4); p.add_argument('--zero-tol',type=float,default=1e-8); p.add_argument('--time-tol',type=float,default=1e-6)
    p.add_argument('--require-all-terminated',action='store_true',help='fail on non-world, non-absorption endings')
    p.add_argument('--batch-size',default='32 MB',help='uproot target batch size (not a hard memory cap)')
    a=p.parse_args(); a.source=np.array(a.source)
    if min(a.events,a.photons_per_event,a.min_wls,a.min_end,a.min_chain,a.min_stat)<=0 or not 0<a.reemit_prob<1 or not 0<a.wavelength<a.emission_min<a.emission_max or min(a.decay_ns,a.sigma,a.vector_tol,a.energy_rtol,a.position_tol,a.zero_tol,a.time_tol,a.wavelength_tol)<=0:
        p.error('invalid test parameters')
    if not np.all(np.abs(a.source)<LIQUID) or fibre_location(a.source)>=0: p.error('source must be inside opaque liquid, outside fibres')
    return a

def main():
    a=parse_args()
    try:
        import uproot
        import awkward as ak
        with uproot.open(a.file) as root:
            if a.inspect:
                for key,obj in root.items():
                    print(f'\n{key}: {getattr(obj,"classname",type(obj).__name__)}')
                    if hasattr(obj,'num_entries'): print(' entries:',obj.num_entries); print('  '+'\n  '.join(obj.keys()))
            processes=read_map(root,'processCodeMap'); volumes=read_map(root,'volumeCodeMap')
            print('Tracking tree:',a.tree); print('Process map:',processes); print('Volume map:',volumes)
            tree=root[a.tree]; missing=sorted(set(REQUIRED)-set(tree.keys()))
            if a.inspect:
                print('Missing required tracking branches:',missing or 'none'); return 2 if missing else 0
            if missing: raise ValueError(f'missing tracking branches: {missing}')
            unknown=set(volumes)-set(FIBRES)-{'world','scintillator','vessel','NULL'}
            if unknown: raise ValueError(f'unexpected geometry volume names {sorted(unknown)}; check geometry against script defaults')
            v=Validator(a,processes,volumes)
            for batch in tree.iterate(REQUIRED,step_size=a.batch_size,library='ak',how=dict):
                for i in range(len(batch['trackPDG'])):
                    v.event({b:ak.to_list(batch[b][i]) for b in REQUIRED})
            return v.report()
    except Exception as exc:
        print(f'ERROR — {type(exc).__name__}: {exc}',file=sys.stderr); return 2

if __name__=='__main__':
    sys.exit(main())

