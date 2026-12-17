#!/usr/bin/env python3
"""Test B: passive double-cladded fibre optical regression test.

Run: python3 test_fibre.py workflow_fibre.root [--inspect]
Requires numpy, awkward, uproot. Assumes post-step states, mm, MeV, ns,
full unpruned trajectories, and the supplied Workflow_Fibre.geo/materials.
No dependency on test_scattering.py. Exit: 0 pass, 1 assertions, 2 input error.
"""
import argparse
from collections import Counter
import json
import math
from numbers import Integral
import sys
import numpy as np

HC = 1.239841984e-3  # MeV nm
RADII = np.array([0.46, 0.48, 0.50])  # mm
N = np.array([1.59, 1.49, 1.42, 1.00])
LAYERS = ['core', 'inner', 'outer', 'air']
HALF_Z = 50.0
WORLD = np.array([30., 30., 70.])
TRACK = ['trackPDG', 'trackID', 'trackParentID']
STEP = ['trackPosX', 'trackPosY', 'trackPosZ', 'trackDirX', 'trackDirY',
        'trackDirZ', 'trackPolX', 'trackPolY', 'trackPolZ', 'trackKE',
        'trackTime', 'trackProcess', 'trackVolume', 'trackDep', 'trackQDep']
REQUIRED = TRACK + STEP
START = {'start', 'primary'}
PASSIVE = {'transportation', 'coupledtransportation', 'opboundary', 'boundary'}


def canonical(x):
    return str(x).strip().lower()


def flatten(x):
    if isinstance(x, np.ndarray):
        x = x.tolist()
    if isinstance(x, (list, tuple)):
        return [y for item in x for y in flatten(item)]
    return [x]


def decode_columns(first, second):
    """Decode the split C++ map used by the confirmed LiquidO output."""
    first, second = flatten(first), flatten(second)
    if len(first) != len(second) or not first:
        raise ValueError('empty or mismatched metadata columns')
    result = {}
    for a, b in zip(first, second):
        if isinstance(a, Integral) and isinstance(b, (str, bytes)):
            a, b = b, a
        if not isinstance(a, (str, bytes)) or not isinstance(b, Integral):
            raise ValueError(f'invalid metadata pair: {a!r}, {b!r}')
        name = a.decode() if isinstance(a, bytes) else a
        if name in result or int(b) in result.values():
            raise ValueError(f'duplicate metadata name/code: {name}, {b}')
        result[name] = int(b)
    return result


def read_map(root, field, override=None):
    if override:
        with open(override) as f:
            obj = json.load(f)
        return decode_columns(list(obj.keys()), list(obj.values()))
    import awkward as ak
    meta = root['meta']
    for prefix in (field + '/', ''):
        keys = [prefix + field + '.' + s for s in ('first', 'second')]
        if all(k in meta.keys() for k in keys):
            if meta.num_entries != 1:
                raise ValueError(f'expected exactly one meta entry, got {meta.num_entries}')
            first, second = [ak.to_list(meta[k].array(library='ak'))[0] for k in keys]
            return decode_columns(first, second)
    raise ValueError(f'cannot find split {field} branches; use --inspect')


def region(points):
    """Material at an interior point, not a point lying on an interface."""
    r = np.linalg.norm(points[..., :2], axis=-1)
    return np.where(np.abs(points[..., 2]) < HALF_Z,
                    np.searchsorted(RADII, r, side='right'), 3)


def boundary_model(point, incident, tol):
    """Return (normal from incident toward adjacent medium, adjacent index).

    Exclude rim/corner intersections (normal is not unique). A ray entering
    from air at an end can hit any of the three concentric end faces.
    """
    r = np.linalg.norm(point[:2])
    z = abs(point[2])
    on_radial = np.flatnonzero(np.abs(RADII - r) <= tol)
    if abs(z - HALF_Z) <= tol and r <= RADII[-1] + tol:
        if len(on_radial):
            return None
        layer = int(np.searchsorted(RADII, r))
        if layer >= 3 or incident not in (layer, 3):
            return None
        normal = np.array([0., 0., np.sign(point[2])])
        return (normal, 3) if incident == layer else (-normal, layer)
    if z < HALF_Z - tol and len(on_radial) == 1:
        layer = int(on_radial[0])
        if incident not in (layer, layer + 1):
            return None
        normal = np.array([point[0] / r, point[1] / r, 0.])
        return (normal, layer + 1) if incident == layer else (-normal, layer)
    return None



class Validator:
    def __init__(self, args, processes, volumes=None):
        self.a = args
        self.processes = {v: k for k, v in processes.items()}
        self.volumes = {v: k for k, v in (volumes or {}).items()}
        self.failures, self.examples = Counter(), {}
        self.count, self.interactions, self.observed, self.volume_counts = (Counter() for _ in range(4))
        self.max_errors = dict(direction=0., polarisation=0., perpendicularity=0.,
                               energy=0., reflection=0., snell=0.)
        self.initial = []

    def check(self, ok, name, where='', detail=''):
        if not bool(ok):
            self.failures[name] += 1
            self.examples.setdefault(name, f'{where}: {detail}'.strip(': '))
        return bool(ok)

    def invariant(self, name, error, tol, where):
        e = float(np.max(np.abs(error)))
        self.max_errors[name] = max(self.max_errors[name], e)
        self.check(e <= tol, name, where, f'max error {e:.6g} > {tol:g}')

    def event(self, event):
        entry = self.count['events']
        self.count['events'] += 1
        where = f'entry {entry}'
        ntracks = len(event['trackPDG'])
        if not self.check(all(len(event[b]) == ntracks for b in REQUIRED), 'track array shape', where):
            return
        self.check(ntracks == self.a.photons_per_event, 'photons per event', where, str(ntracks))
        ids = event['trackID']
        self.check(len(set(ids)) == ntracks, 'duplicate track IDs', where)
        for i in range(ntracks):
            w = f'{where}, track {ids[i]}'
            if not self.check(event['trackPDG'][i] == self.a.pdg, 'unexpected particle PDG', w):
                continue
            self.count['photons'] += 1
            self.check(event['trackParentID'][i] == 0, 'unexpected secondary photon', w)
            self.track({b: event[b][i] for b in STEP}, w)

    def track(self, data, where):
        a = self.a
        size = len(data['trackKE'])
        if not self.check(size >= 2 and all(len(data[b]) == size for b in STEP), 'step array shape', where):
            return
        x = {b: np.asarray(data[b], dtype=float) for b in STEP}
        if not self.check(all(v.ndim == 1 and np.all(np.isfinite(v)) for v in x.values()), 'non-finite or nonscalar step', where):
            return
        self.count['points'] += size
        pos, d, p = [np.column_stack([x[b+s] for s in 'XYZ']) for b in ('trackPos', 'trackDir', 'trackPol')]
        e = x['trackKE']
        for key in ('trackProcess', 'trackVolume'):
            if not self.check(np.all(x[key] == np.floor(x[key])), 'noninteger '+key, where):
                return
        proc, vol = x['trackProcess'].astype(int), x['trackVolume'].astype(int)
        self.observed.update(proc.tolist())
        self.volume_counts.update(vol.tolist())
        names = [canonical(self.processes.get(int(code), '<unmapped>')) for code in np.unique(proc[1:])]
        self.check(canonical(self.processes.get(int(proc[0]), '')) in START, 'wrong initial process', where)
        self.check(all(name in PASSIVE for name in names), 'unexpected process in passive fibre', where, str(names))
        self.invariant('direction', np.linalg.norm(d, axis=1)-1, a.vector_tol, where)
        self.invariant('polarisation', np.linalg.norm(p, axis=1)-1, a.vector_tol, where)
        self.invariant('perpendicularity', np.einsum('ij,ij->i', d, p), a.vector_tol, where)
        if not self.check(np.all(e > 0), 'nonpositive energy', where):
            return
        self.invariant('energy', e/e[0]-1, a.energy_rtol, where)
        self.check(abs(HC/e[0]-a.wavelength) <= a.wavelength_tol, 'wrong wavelength', where, f'{HC/e[0]:.6f} nm')
        self.check(np.all(np.diff(x['trackTime']) >= -1e-8), 'time decreases', where)
        self.check(np.all(np.abs(x['trackDep']) <= 1e-12) and np.all(np.abs(x['trackQDep']) <= 1e-12), 'energy deposition in passive fibre', where)
        self.check(np.max(np.abs(pos[0])) <= a.position_tol, 'wrong source position', where)
        self.check(np.all(np.abs(pos) <= WORLD+a.position_tol), 'position outside world', where)
        self.initial.append(d[0])
        guided = abs(d[0, 2]) > N[1]/N[0]
        self.count['initially guided'] += int(guided)
        exit_world = bool(np.any(np.abs(np.abs(pos[-1])-WORLD) <= a.position_tol))
        self.count['world exits'] += int(exit_world)
        self.count['non-world terminations'] += int(not exit_world)
        if a.require_world_exit:
            self.check(exit_world, 'track did not end at world face', where)
        delta = np.diff(pos, axis=0)
        dist = np.linalg.norm(delta, axis=1)
        moving = np.flatnonzero(dist > a.zero_tol)
        self.count['zero-length steps'] += int(len(dist)-len(moving))
        if not self.check(len(moving) > 0, 'no nonzero photon flights', where):
            return
        # Short relocation steps after reflection must not cause direction jumps.
        zero = dist <= a.zero_tol
        if np.any(zero):
            self.check(np.all(np.linalg.norm(np.diff(d, axis=0)[zero], axis=1) <= a.boundary_tol), 'direction changed on zero-length step', where)
        residual = np.linalg.norm(delta[moving]-dist[moving,None]*d[moving], axis=1)
        self.check(np.all(residual <= a.flight_abs_tol+a.flight_rtol*dist[moving]), 'flight not aligned with prior direction', where, f'max residual {np.max(residual):.6g} mm')
        # Midpoints of nonzero flights identify actual media independently of
        # whether trackVolume records the pre- or post-step touchable.
        media = region((pos[moving]+pos[moving+1])/2)
        self.check(media[0] == 0, 'first flight is not in core', where)
        endpoint = core_endpoint = tir_track = first_core_tir = any_tir = False
        first_core_side_seen = first_core_side_supercritical = False
        # Interior intersection test is vectorised; detect missing intermediate
        # boundaries even if a chord crosses a shell and returns to its medium.
        start = pos[moving]; v = d[moving]; length = dist[moving]
        aa = np.sum(v[:,:2]**2, axis=1); bb = np.sum(start[:,:2]*v[:,:2], axis=1)
        rr = np.sum(start[:,:2]**2, axis=1)
        missed = np.zeros(len(moving), dtype=bool)
        for radius in RADII:
            disc = bb**2-aa*(rr-radius**2)
            for sign in (-1, 1):
                t = np.divide(-bb+sign*np.sqrt(np.maximum(disc, 0)), aa, out=np.zeros_like(aa), where=aa>1e-20)
                missed |= (disc>1e-14)&(aa>1e-20)&(t>a.position_tol)&(t<length-a.position_tol)&(np.abs(start[:,2]+t*v[:,2])<HALF_Z-a.position_tol)
        for z in (-HALF_Z, HALF_Z):
            t = np.divide(z-start[:,2], v[:,2], out=np.zeros_like(aa), where=np.abs(v[:,2])>1e-12)
            hitr = np.linalg.norm(start[:,:2]+t[:,None]*v[:,:2], axis=1)
            missed |= (np.abs(v[:,2])>1e-12)&(t>a.position_tol)&(t<length-a.position_tol)&(hitr<RADII[-1]-a.position_tol)
        self.check(not np.any(missed), 'flight crosses unrecorded optical boundary', where, f'{int(missed.sum())} flights')
        # A physical interaction is at the arrival point of a nonzero flight.
        # Compare it to the next nonzero flight, skipping relocation steps.
        for k in range(len(moving)-1):
            i, j = int(moving[k]), int(moving[k+1])
            incident, outgoing = int(media[k]), int(media[k+1])
            point = pos[i+1]
            u, w = d[i], d[j]
            # No boundary in homogeneous medium: valid pure straight continuation.
            model = boundary_model(point, incident, a.position_tol)
            if model is None:
                r = np.linalg.norm(point[:2]); z = abs(point[2])
                rim = abs(z-HALF_Z)<=a.position_tol and np.any(abs(RADII-r)<=a.position_tol)
                if rim:
                    self.count['ambiguous rim interactions'] += 1
                    continue
                self.check(incident == outgoing and np.linalg.norm(u-w) <= a.boundary_tol,
                           'unidentified direction/medium change', f'{where}, step {i+1}', f'position {point}')
                continue
            normal, adjacent = model
            ci, co = float(np.dot(u, normal)), float(np.dot(w, normal))
            if ci < -a.angle_tol:
                self.check(False, 'incident direction points away from boundary', f'{where}, step {i+1}', f'normal projection {ci:.6g}')
                continue
            if ci <= a.angle_tol:
                self.count['grazing interactions'] += 1
                continue
            tangent_i = u-ci*normal
            tangent_o = w-co*normal
            sin_i = float(np.linalg.norm(tangent_i))
            excess = N[incident]*sin_i-N[adjacent]
            # Exclude only the narrow critical-angle numerical band from TIR assertions.
            tir = excess > a.angle_tol
            side = abs(point[2]) < HALF_Z-a.position_tol
            first_core_side = side and incident == 0 and adjacent == 1 and not first_core_side_seen
            if first_core_side:
                first_core_side_seen = True
                first_core_side_supercritical = tir
            label = f'{LAYERS[incident]}->{LAYERS[adjacent]}' + (' side' if side else ' end')
            loc = f'{where}, step {i+1}, {label}'
            self.count['classified interactions'] += 1
            if outgoing == incident:
                self.interactions[label, 'TIR' if tir else 'reflection'] += 1
                any_tir |= tir
                self.invariant('reflection', np.array([np.linalg.norm(w-(u-2*ci*normal))]), a.boundary_tol, loc)
                self.check(co <= a.angle_tol, 'reflection points into wrong medium', loc)
                if tir and side and incident == 0 and adjacent == 1:
                    tir_track = True
                    if first_core_side:
                        first_core_tir = True
            elif outgoing == adjacent:
                self.interactions[label, 'transmission'] += 1
                self.check(not tir, 'transmission above critical angle', loc, f'n1*sin(theta)-n2={excess:.6g}')
                self.invariant('snell', np.array([np.linalg.norm(N[incident]*tangent_i-N[outgoing]*tangent_o)]), a.boundary_tol, loc)
                self.check(co >= -a.angle_tol, 'transmission points into wrong medium', loc)
                if not side and incident < 3 and outgoing == 3:
                    endpoint = True
                    core_endpoint |= incident == 0
            else:
                self.check(False, 'nonadjacent medium transition', loc, f'outgoing {LAYERS[outgoing]}')
            if first_core_side and guided and tir:
                self.check(outgoing == 0, 'guided photon transmitted through core side', loc)
        self.count['tracks with core TIR'] += int(tir_track)
        self.count['first core-side TIR'] += int(first_core_tir)
        self.count['tracks exiting fibre end'] += int(endpoint)
        self.count['tracks exiting core end'] += int(core_endpoint)
        self.count['guided tracks exiting core end'] += int(guided and core_endpoint)
        if guided:
            if first_core_side_supercritical:
                self.check(
                    first_core_tir,
                    'guided photon missing first side-wall TIR',
                    where
                )
        # Non-world endpoints are reported; an ideal lossless fibre can support
        # trapped rays. A non-world termination with no evidence of TIR is
        # unexpected here. Observing TIR alone does not prove indefinite trapping.
        if not exit_world:
            self.check(any_tir, 'non-world termination without observed TIR', where)

    def finish(self):
        a = self.a; c = self.count
        self.check(c['events'] == a.expected_events, 'event count', detail=str(c['events']))
        self.check(c['photons'] == a.expected_events*a.photons_per_event, 'total photon count', detail=str(c['photons']))
        self.check(c['photons'] >= a.min_photons, 'insufficient optical tracks')
        print(f"\nEvents: {c['events']}, optical tracks: {c['photons']}, recorded points: {c['points']}")
        print('Processes:', {self.processes.get(k, k): v for k, v in self.observed.items()})
        print('Volume codes:', {self.volumes.get(k, k): v for k, v in self.volume_counts.items()})
        if self.initial:
            d = np.asarray(self.initial); n = len(d)
            mean, second = d.mean(axis=0), (d*d).mean(axis=0)
            print('\nInitial direction means:', mean, 'second moments:', second)
            self.check(np.all(abs(mean) <= a.sigma/math.sqrt(3*n)), 'initial direction isotropy')
            self.check(np.all(abs(second-1/3) <= a.sigma*math.sqrt(4/(45*n))), 'initial direction second moments')
            prob = 1-N[1]/N[0]; observed = c['initially guided']; expected = n*prob
            z = (observed-expected)/math.sqrt(n*prob*(1-prob))
            print(f'Initial core-guided fraction: {observed}/{n} = {observed/n:.4%}; expected {prob:.4%}; z={z:.3f}')
            self.check(abs(z) <= a.sigma, 'initial core-guided fraction', detail=f'z={z:.3f}')
        print('\nBoundary interactions (inferred from geometry and directions):')
        print(f'{"Interface":26s} {"TIR":>9s} {"Reflection*":>12s} {"Transmission":>13s}')
        for label in sorted({label for label, _ in self.interactions}):
            print(f'{label:26s} {self.interactions[label,"TIR"]:9d} {self.interactions[label,"reflection"]:12d} {self.interactions[label,"transmission"]:13d}')
        print('*Reflection not above the critical-angle tolerance.')
        for name in ('classified interactions', 'zero-length steps', 'ambiguous rim interactions', 'grazing interactions', 'tracks with core TIR', 'first core-side TIR', 'tracks exiting fibre end', 'tracks exiting core end', 'guided tracks exiting core end', 'world exits', 'non-world terminations'):
            print(f'  {name}: {c[name]}')
        if c['non-world terminations']:
            print('NOTE: non-world terminations are not counted as successful endpoint arrivals; investigate possible trapping or tracking limits.')
        self.check(c['tracks with core TIR'] >= a.min_tir_tracks, 'insufficient observed core TIR tracks')
        self.check(c['tracks exiting fibre end'] >= a.min_end_tracks, 'insufficient fibre endpoint exits')
        self.check(self.interactions['core->inner side','transmission'] >= a.min_transmissions, 'insufficient core-side refraction')
        self.check(c['ambiguous rim interactions']+c['grazing interactions'] <= max(5, 0.001*c['classified interactions']), 'too many unclassified boundary interactions')
        # Check the overall guided photon exit efficiency.
        n_guided = c['initially guided']
        n_exited = c['guided tracks exiting core end']

        if n_guided > 0:
            efficiency = n_exited / n_guided

            print(
                f'\nGuided photon exit efficiency: '
                f'{n_exited}/{n_guided} = {efficiency:.3%}; '
                f'required >= {a.min_guided_exit_fraction:.1%}'
            )
        
            self.check(
                efficiency >= a.min_guided_exit_fraction,
                'insufficient guided photon exit efficiency',
                detail=(
                    f'{efficiency:.3%} < '
                    f'{a.min_guided_exit_fraction:.1%}'
                )
            )
        else:
            self.check(False, 'no initially guided photons')
        print('\nMaximum invariant errors:')
        for name, value in self.max_errors.items():
            print(f'  {name}: {value:.6g}')
        if self.failures:
            print('\nFAIL — failed checks (counts of failed assertions):')
            for name, count in self.failures.items():
                print(f'  {name}: {count}; first example: {self.examples[name]}')
            return 1
        print('\nPASS — Test B fibre checks passed.')
        return 0


def arguments(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('file', nargs='?', default='workflow_fibre.root')
    p.add_argument('--inspect', action='store_true')
    p.add_argument('--tree', default='output')
    p.add_argument('--process-map', help='verified JSON name-to-ID map override')
    p.add_argument('--pdg', type=int, default=-22)
    p.add_argument('--expected-events', type=int, default=20)
    p.add_argument('--photons-per-event', type=int, default=100)
    p.add_argument('--wavelength', type=float, default=520.)
    p.add_argument('--wavelength-tol', type=float, default=.5)
    p.add_argument('--vector-tol', type=float, default=1e-5)
    p.add_argument('--energy-rtol', type=float, default=1e-6)
    p.add_argument('--position-tol', type=float, default=1e-4, help='mm; boundary-location tolerance, much smaller than cladding thickness')
    p.add_argument('--zero-tol', type=float, default=1e-8, help='mm')
    p.add_argument('--flight-abs-tol', type=float, default=1e-4, help='mm')
    p.add_argument('--flight-rtol', type=float, default=1e-4)
    p.add_argument('--boundary-tol', type=float, default=1e-4, help='reflection/Snell vector residual')
    p.add_argument('--angle-tol', type=float, default=1e-5, help='critical or grazing angle numerical margin, dimensionless')
    p.add_argument('--sigma', type=float, default=5.)
    p.add_argument('--min-photons', type=int, default=100)
    p.add_argument('--min-tir-tracks', type=int, default=20)
    p.add_argument('--min-end-tracks', type=int, default=20)
    p.add_argument('--min-transmissions', type=int, default=20)
    p.add_argument('--require-world-exit', action='store_true', help='also require every photon to terminate on a world face')
    p.add_argument('--step-size', default='8 MB', help='uproot batch size target (not a strict memory cap)')
    p.add_argument('--min-guided-exit-fraction', type=float, default=0.95, help='Minimum fraction of initially guided photon that must exit through the fibre core end')
    a = p.parse_args(argv)
    if not 0.0 < a.min_guided_exit_fraction <= 1.0:
        p.error('--min-guided-exit-fraction must be in (0, 1]')
    if not 0 < a.position_tol < 0.005:
        p.error('--position-tol must be positive and <0.005 mm to distinguish the claddings')
    if any(getattr(a,k)<=0 for k in ('expected_events','photons_per_event','min_photons','min_tir_tracks','min_end_tracks','min_transmissions','wavelength','wavelength_tol','vector_tol','energy_rtol','zero_tol','flight_abs_tol','flight_rtol','boundary_tol','angle_tol','sigma')):
        p.error('counts and tolerances must be positive')
    return a


def main(argv=None):
    a = arguments(argv)
    try:
        import awkward as ak
        import uproot
        with uproot.open(a.file) as root:
            if a.inspect:
                for name, obj in root.items(cycle=False):
                    print(f'\n{name}: {getattr(obj,"classname",type(obj).__name__)}')
                    if hasattr(obj,'num_entries'):
                        print('  entries:', obj.num_entries)
                        for b in obj.keys(): print('  ', b)
                print('Missing tracking branches:', sorted(set(REQUIRED)-set(root[a.tree].keys())) or 'none')
                for field in ('processCodeMap','volumeCodeMap'):
                    try: print(field+':', read_map(root,field,a.process_map if field=='processCodeMap' else None))
                    except Exception as exc: print(f'{field}: {exc}')
                return 0
            tree = root[a.tree]
            missing = sorted(set(REQUIRED)-set(tree.keys()))
            if missing:
                raise ValueError(f'Missing required branches: {missing}. Rebuild the modified output processor and regenerate the ROOT file.')
            processes = read_map(root,'processCodeMap',a.process_map)
            try: volumes = read_map(root,'volumeCodeMap')
            except Exception as exc:
                print(f'NOTE: volume map not decoded ({exc}); geometry-based checks do not use volume labels.')
                volumes = {}
            print('Tracking tree:', a.tree, '\nProcess map:', processes, '\nVolume map:', volumes)
            validator = Validator(a,processes,volumes)
            for batch in tree.iterate(REQUIRED,library='ak',how=dict,step_size=a.step_size):
                for i in range(len(batch['trackPDG'])):
                    validator.event({b:ak.to_list(batch[b][i]) for b in REQUIRED})
            return validator.finish()
    except Exception as exc:
        print(f'ERROR — {type(exc).__name__}: {exc}',file=sys.stderr)
        return 2


if __name__ == '__main__':
    sys.exit(main())

