#!/usr/bin/env python3
"""CI validator for Workflow_Scattering.geo / TestA_Scattering.mac.

Usage: python test_scattering.py workflow_scattering.root
       python test_scattering.py workflow_scattering.root --inspect
Dependencies: numpy, awkward, uproot (uproot 5 / awkward 2).
Assumes unpruned event -> track -> step arrays, MeV, mm, ns and
post-step process/state conventions (initial point at index 0).
"""
import argparse
from collections import Counter
import json
import math
from numbers import Integral
import sys

import numpy as np

HC = 1.239841984e-3  # MeV nm
WAVELENGTHS = np.array([250., 466., 682., 900.])
LENGTHS = np.array([10., 20., 30., 40.])
TRACK = ['trackPDG', 'trackID', 'trackParentID']
STEP = ['trackPosX', 'trackPosY', 'trackPosZ', 'trackDirX', 'trackDirY',
        'trackDirZ', 'trackPolX', 'trackPolY', 'trackPolZ', 'trackKE',
        'trackTime', 'trackProcess', 'trackVolume', 'trackDep', 'trackQDep']
REQUIRED = TRACK + STEP
RAYLEIGH_NAMES = {'oprayleigh', 'rayleigh'}
TRANSPORT_NAMES = {'transportation', 'coupledtransportation'}


def canonical(name):
    return str(name).strip().lower()


def as_name(value):
    return value.decode() if isinstance(value, bytes) else str(value)


def decode_pairs(pairs):
    """Accept either map<string,int> or map<int,string>, without guessing IDs."""
    result = {}
    for k, v in pairs:
        if isinstance(k, (str, bytes)) and isinstance(v, Integral):
            name, code = as_name(k), int(v)
        elif isinstance(v, (str, bytes)) and isinstance(k, Integral):
            name, code = as_name(v), int(k)
        else:
            raise ValueError(f'expected a string/integer pair, got {k!r}, {v!r}')
        if name in result or code in result.values():
            raise ValueError(f'duplicate process name or code: {name!r}, {code}')
        result[name] = code
    if not result:
        raise ValueError('process map is empty')
    return result


def flatten_map_column(values):
    """Flatten an individual metadata entry, not multiple ROOT entries."""
    if isinstance(values, np.ndarray):
        values = values.tolist()
    if isinstance(values, (list, tuple)):
        return [item for child in values for item in flatten_map_column(child)]
    return [values]


def decode_columns(first, second):
    first, second = flatten_map_column(first), flatten_map_column(second)
    if len(first) != len(second):
        raise ValueError('metadata name and ID counts differ')
    return decode_pairs(zip(first, second))


def name_to_id(obj):
    """Decode a mapping, pair records, or column-oriented ROOT map record."""
    if isinstance(obj, dict):
        for first, second in (('first', 'second'), ('key', 'value'),
                              ('processCodeMap.first', 'processCodeMap.second')):
            if first in obj and second in obj:
                return decode_columns(obj[first], obj[second])
    if hasattr(obj, 'items'):
        return decode_pairs(obj.items())
    if isinstance(obj, (list, tuple)):
        if len(obj) == 1 and isinstance(obj[0], dict):
            return name_to_id(obj[0])
        pairs = []
        for x in obj:
            if isinstance(x, dict):
                if 'first' in x and 'second' in x:
                    a, b = x['first'], x['second']
                elif 'key' in x and 'value' in x:
                    a, b = x['key'], x['value']
                elif 'processCodeMap.first' in x and 'processCodeMap.second' in x:
                    a, b = x['processCodeMap.first'], x['processCodeMap.second']
                else:
                    raise ValueError(f'unknown pair fields: {list(x)}')
            else:
                a, b = x
            pairs.extend(zip_checked(flatten_map_column(a), flatten_map_column(b)))
        return decode_pairs(pairs)
    raise ValueError(f'unsupported process-map representation: {type(obj)}')


def zip_checked(first, second):
    if len(first) != len(second):
        raise ValueError('metadata name and ID counts differ')
    return list(zip(first, second))


def read_last_entry(branch, library):
    data = branch.array(library=library, entry_start=branch.num_entries-1,
                        entry_stop=branch.num_entries)
    if library == 'ak':
        import awkward as ak
        return ak.to_list(data)[0]
    return data[0]


def get_process_map(root, override):
    if override:
        with open(override) as f:
            return name_to_id(json.load(f))
    errors = []
    for key, obj in root.items(cycle=False):
        if not hasattr(obj, 'num_entries') or not obj.num_entries:
            continue
        fields = set(obj.keys())
        # Split std::map branches in LiquidONtupleProc (as seen in --inspect).
        for first, second in (
            ('processCodeMap/processCodeMap.first', 'processCodeMap/processCodeMap.second'),
            ('processCodeMap.first', 'processCodeMap.second'),
            ('processName', 'processCodeIndex'),
        ):
            if {first, second} <= fields:
                for lib in ('ak', 'np'):
                    try:
                        return decode_columns(read_last_entry(obj[first], lib),
                                              read_last_entry(obj[second], lib))
                    except Exception as exc:
                        errors.append(f'{key}/{first}/{lib}: {exc}')
        if 'processCodeMap' in fields:
            for lib in ('np', 'ak'):
                try:
                    return name_to_id(read_last_entry(obj['processCodeMap'], lib))
                except Exception as exc:
                    errors.append(f'{key}/{lib}: {exc}')
    raise ValueError('Cannot decode process metadata. Use --inspect and, if necessary, '
                     '--process-map with a verified JSON name-to-ID mapping. ' + '; '.join(errors))


def inspect(root, override=None):
    for name, obj in root.items(cycle=False):
        print(f'\n{name}: {getattr(obj, "classname", type(obj).__name__)}')
        if hasattr(obj, 'num_entries'):
            print(f'  entries: {obj.num_entries}')
            for branch in obj.keys():
                print('  ', branch)
            if 'trackPDG' in obj.keys():
                missing = sorted(set(REQUIRED) - set(obj.keys()))
                print('  Missing required tracking branches:', missing or 'none')
    try:
        print('\nProcess map:', get_process_map(root, override))
    except ValueError as exc:
        print('\n', exc)


def select_tree(root, name):
    if name:
        tree = root[name]
    else:
        candidates = [(key, obj) for key, obj in root.items(cycle=False)
                      if hasattr(obj, 'num_entries') and 'trackPDG' in obj.keys()]
        if len(candidates) != 1:
            raise ValueError(f'Found {len(candidates)} tracking trees. Use --tree to select one.')
        key, tree = candidates[0]
        print('Tracking tree:', key)
    missing = set(REQUIRED) - set(tree.keys())
    if missing:
        message = f'Missing required branches: {sorted(missing)}.'
        if {'trackMomX', 'trackMomY', 'trackMomZ'} <= set(tree.keys()):
            message += ' Legacy trackMomX/Y/Z are present; they do not substitute for the new direction and polarisation branches.'
        raise ValueError(message + ' Check the LiquidONtupleProc build and regenerate the ROOT file. No physics checks were run.')
    return tree


def likelihood_z(n, distance, expected):
    """Signed root likelihood ratio for an exponential rate with censoring.

    Exposure includes the terminal flight to the world face. Asymptotically
    standard normal under the null; adequate here with hundreds of scatters.
    """
    if n <= 0 or distance <= 0:
        return math.inf
    predicted = distance / expected
    deviance = 2 * (n * math.log(n / predicted) - n + predicted)
    return math.copysign(math.sqrt(max(0., deviance)), n - predicted)


class Validator:
    def __init__(self, args, process_map):
        self.a = args
        self.processes = {v: k for k, v in process_map.items()}
        self.rayleigh = {v for k, v in process_map.items() if canonical(k) in RAYLEIGH_NAMES}
        self.transport = {v for k, v in process_map.items() if canonical(k) in TRANSPORT_NAMES}
        if not self.rayleigh or not self.transport:
            raise ValueError(f'Expected Rayleigh and Transportation in process map, got {process_map}')
        self.failures = Counter()
        self.examples = {}
        self.events = self.tracks = self.steps = 0
        self.n = np.zeros(4, dtype=int)  # primaries per wavelength
        self.scat = np.zeros(4, dtype=int)
        self.exposure = np.zeros(4)
        self.first_n = np.zeros(4, dtype=int)
        self.first_exposure = np.zeros(4)
        self.angular = [[] for _ in range(4)]
        self.initial_dirs = [[] for _ in range(4)]
        self.max_errors = dict(direction=0., polarisation=0., perpendicularity=0., energy=0.)
        self.observed = Counter()

    def check(self, ok, name, where='', detail=''):
        if not bool(ok):
            self.failures[name] += 1
            self.examples.setdefault(name, f'{where} {detail}'.strip())
        return bool(ok)

    def invariant(self, name, error, tol, where):
        index = int(np.argmax(np.abs(error)))
        worst = float(np.abs(error)[index])
        self.max_errors[name] = max(self.max_errors[name], worst)
        self.check(worst <= tol, name, where, f'step {index}: max error {worst:.6g} > {tol:g}')

    def event(self, event):
        self.events += 1
        where = f'entry {self.events - 1}'
        ntracks = len(event['trackPDG'])
        if not self.check(all(len(event[b]) == ntracks for b in REQUIRED), 'track-array shape', where):
            return
        ids = event['trackID']
        self.check(len(set(ids)) == ntracks, 'duplicate track IDs', where)
        self.check(ntracks > 0, 'empty event', where)
        for i in range(ntracks):
            w = f'{where}, track {ids[i]}'
            if not self.check(event['trackPDG'][i] == self.a.pdg, 'unexpected particle PDG', w,
                              str(event['trackPDG'][i])):
                continue
            self.tracks += 1
            self.check(event['trackParentID'][i] == 0, 'unexpected secondary photon', w)
            self.track({b: event[b][i] for b in STEP}, w)

    def track(self, data, where):
        size = len(data['trackKE'])
        if not self.check(size >= 2 and all(len(data[b]) == size for b in STEP),
                          'step-array shape or truncated track', where):
            return
        x = {b: np.asarray(data[b], dtype=float) for b in STEP}
        if not self.check(all(v.ndim == 1 and np.all(np.isfinite(v)) for v in x.values()),
                          'non-finite or non-scalar step data', where):
            return
        self.steps += size
        pos = np.column_stack([x['trackPos'+s] for s in 'XYZ'])
        direction = np.column_stack([x['trackDir'+s] for s in 'XYZ'])
        pol = np.column_stack([x['trackPol'+s] for s in 'XYZ'])
        energy = x['trackKE']
        raw_proc = x['trackProcess']
        if not self.check(np.all(raw_proc == np.floor(raw_proc)), 'noninteger process IDs', where):
            return
        proc = raw_proc.astype(int)
        self.observed.update(map(int, proc))
        self.check(all(int(p) in self.processes for p in proc), 'unmapped process IDs', where)
        # Initial point has creator process, not a completed physical flight.
        is_ray = np.isin(proc[1:], list(self.rayleigh))
        is_transport = np.isin(proc[1:], list(self.transport))
        self.check(np.all(is_ray | is_transport), 'unexpected optical process', where,
                   str([self.processes.get(int(p), int(p)) for p in np.unique(proc[1:][~(is_ray | is_transport)])]))
        self.invariant('direction', np.linalg.norm(direction, axis=1) - 1, self.a.vector_tol, where)
        self.invariant('polarisation', np.linalg.norm(pol, axis=1) - 1, self.a.vector_tol, where)
        self.invariant('perpendicularity', np.einsum('ij,ij->i', direction, pol), self.a.vector_tol, where)
        self.check(np.all(np.diff(x['trackTime']) >= -1e-8), 'time decreases', where)
        self.check(np.all(np.abs(x['trackDep']) <= 1e-12) and np.all(np.abs(x['trackQDep']) <= 1e-12),
                   'energy deposition in scattering-only medium', where)
        self.check(np.max(np.abs(pos[0])) <= self.a.position_tol, 'wrong source position', where)
        self.check(np.all(np.abs(pos) <= self.a.half_size + self.a.position_tol), 'position outside world', where)
        ended = bool(is_transport[-1] and abs(np.max(np.abs(pos[-1])) - self.a.half_size) <= self.a.position_tol)
        self.check(ended, 'track did not end at world boundary', where)
        if not self.check(np.all(energy > 0), 'nonpositive optical energy', where):
            return
        self.invariant('energy', energy / energy[0] - 1, self.a.energy_rtol, where)
        wave = HC / energy[0]
        group = int(np.argmin(abs(WAVELENGTHS-wave)))
        if not self.check(abs(WAVELENGTHS[group] - wave) <= self.a.wavelength_tol,
                          'unexpected primary wavelength', where, f'{wave:.6g} nm'):
            return
        self.n[group] += 1
        self.initial_dirs[group].append(direction[0])
        delta = np.diff(pos, axis=0)
        distance = np.linalg.norm(delta, axis=1)
        # At a post-step point D is outgoing; the NEXT displacement follows D.
        moving = distance > 1e-8
        if np.any(moving):
            residual = np.linalg.norm(delta[moving] - distance[moving, None] * direction[:-1][moving], axis=1)
            # Absolute slack for short flights and rounded position storage.
            limit = 1e-4 + self.a.flight_tol * distance[moving]
            self.check(np.all(residual <= limit), 'flight not aligned with prior direction',
                       where, f'max residual {np.max(residual):.6g} mm; check compaction and step convention')
        # Sum exposure over all flights, including terminal right-censored one.
        self.scat[group] += int(is_ray.sum())
        self.exposure[group] += float(distance.sum())
        indices = np.flatnonzero(is_ray)
        if len(indices):
            j = int(indices[0])
            self.first_n[group] += 1
            self.first_exposure[group] += float(distance[:j+1].sum())
            # One scatter per photon for independent angular observations.
            old, new = direction[j], direction[j+1]
            cos_theta = float(np.dot(old, new))
            self.angular[group].append((cos_theta, cos_theta**2))
        else:
            self.first_exposure[group] += float(distance.sum())
        if np.any(is_ray):
            changes = np.linalg.norm(np.diff(direction, axis=0)[is_ray], axis=1)
            self.check(np.any(changes > self.a.vector_tol), 'no direction change at Rayleigh steps', where)

    def finish(self):
        a = self.a
        if a.expected_events is not None:
            self.check(self.events == a.expected_events, 'event count', detail=f'{self.events} vs {a.expected_events}')
        if a.expected_photons is not None:
            self.check(self.tracks == a.expected_photons, 'primary photon count',
                       detail=f'{self.tracks} vs {a.expected_photons}')
        self.check(self.tracks > 0 and self.steps > 0, 'no optical tracking data')
        print(f'\nEvents: {self.events}, optical tracks: {self.tracks}, recorded points: {self.steps}')
        print('Processes (including initial points):', {self.processes.get(k, k): v for k, v in self.observed.items()})
        print('\n nm  photons   scatters  expected    all MFP   first MFP     z(all)  z(first)')
        for i, (wave, target) in enumerate(zip(WAVELENGTHS, LENGTHS)):
            n, k, k1 = self.n[i], self.scat[i], self.first_n[i]
            t, t1 = self.exposure[i], self.first_exposure[i]
            m, m1 = t/k if k else math.nan, t1/k1 if k1 else math.nan
            z, z1 = likelihood_z(k, t, target), likelihood_z(k1, t1, target)
            print(f'{wave:3.0f} {n:8d} {k:10d} {target:9.2f} {m:10.2f} {m1:11.2f} {z:10.2f} {z1:9.2f}')
            tag = f'{wave:g} nm'
            self.check(n >= a.min_photons and k1 >= a.min_photons, 'insufficient photons or first scatters', tag)
            self.check(abs(z) <= a.sigma, 'all-flight mean free path', tag, f'z={z:.3f}')
            self.check(abs(z1) <= a.sigma, 'first-flight mean free path', tag, f'z={z1:.3f}')
        # Pool all wavelengths: Rayleigh angular law is wavelength independent.
        initial = [d for group in self.initial_dirs for d in group]
        angular = [d for group in self.angular for d in group]
        if initial:
            arr = np.asarray(initial)
            mean = arr.mean(axis=0)
            second = (arr**2).mean(axis=0)
            print('\nInitial direction means:', mean, 'second moments:', second)
            self.check(np.all(np.abs(mean) <= a.sigma / math.sqrt(3*len(arr))), 'initial direction isotropy')
            self.check(np.all(np.abs(second - 1/3) <= a.sigma * math.sqrt(4/(45*len(arr)))),
                       'initial direction second moments')
        if angular:
            arr = np.asarray(angular)
            n = len(arr)
            m, q = arr.mean(axis=0)
            # For the Rayleigh marginal p(mu)=3/8*(1+mu^2), mu in [-1,1].
            print(f'First scattering: N={n}, mean cos(theta)={m:.5f}, mean cos²(theta)={q:.5f} (expected 0, 0.4)')
            self.check(abs(m) <= a.sigma * math.sqrt(0.4/n), 'Rayleigh angular first moment')
            self.check(abs(q-0.4) <= a.sigma * math.sqrt((9/35-0.16)/n), 'Rayleigh angular second moment')
        else:
            self.check(False, 'no Rayleigh angular data')
        print('\nMaximum invariant errors:')
        for name, value in self.max_errors.items():
            print(f'  {name}: {value:.6g}')
        if self.failures:
            print('\nFAIL — checks that failed (number of affected tracks/events or groups):')
            for name, count in self.failures.items():
                print(f'  {name}: {count}; first example: {self.examples[name]}')
        else:
            print('\nPASS — Test A scattering checks passed.')
        return 1 if self.failures else 0


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('file', nargs='?', default='workflow_scattering.root')
    p.add_argument('--inspect', action='store_true', help='list trees, branches and process map; no physics assertions')
    p.add_argument('--tree', help='tracking tree name (otherwise autodetected)')
    p.add_argument('--process-map', help='verified JSON mapping from process names to IDs, if metadata cannot be read')
    p.add_argument('--pdg', type=int, default=-22, help='optical photon PDG code in the custom output')
    p.add_argument('--expected-events', type=int, default=None, help='optionally assert exact stored event count')
    p.add_argument('--expected-photons', type=int, default=None, help='optionally assert exact stored optical track count')
    p.add_argument('--min-photons', type=int, default=100, help='minimum photons and first scatters per wavelength')
    p.add_argument('--sigma', type=float, default=5., help='statistical threshold, in asymptotic standard deviations')
    p.add_argument('--vector-tol', type=float, default=1e-5)
    p.add_argument('--energy-rtol', type=float, default=1e-6)
    p.add_argument('--wavelength-tol', type=float, default=0.5, help='nm')
    p.add_argument('--position-tol', type=float, default=1e-3, help='mm')
    p.add_argument('--flight-tol', type=float, default=1e-4)
    p.add_argument('--half-size', type=float, default=200., help='world half-length in mm')
    a = p.parse_args()
    try:
        import awkward as ak
        import uproot
        with uproot.open(a.file) as root:
            if a.inspect:
                inspect(root, a.process_map)
                return 0
            tree = select_tree(root, a.tree)
            mapping = get_process_map(root, a.process_map)
            print('Process map:', mapping)
            validator = Validator(a, mapping)
            for batch in tree.iterate(REQUIRED, library='ak', how=dict, step_size='16 MB'):
                # Convert one batch to ordinary nested lists; keep event/track boundaries.
                data = {b: ak.to_list(batch[b]) for b in REQUIRED}
                for i in range(len(data['trackPDG'])):
                    validator.event({b: data[b][i] for b in REQUIRED})
            return validator.finish()
    except Exception as exc:
        print(f'ERROR — {type(exc).__name__}: {exc}', file=sys.stderr)
        return 2


if __name__ == '__main__':
    sys.exit(main())

