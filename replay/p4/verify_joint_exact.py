#!/usr/bin/env python3
"""Solver-free exact verifier of the WS29-P4 joint-support certificate.

Python standard library only. This verifies a structural result conditional
on the frozen WS29-P2 packet geometry; it does not rerun FITS extraction.
"""
import hashlib
import itertools
import json
import sys
import zipfile
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

SOURCE_HASH = 'aa0def618391183017daebda31ee435ce93b0bfeac757254e211d2495911851b'

def require(condition, reason):
    if not condition:
        raise ValueError(reason)

def key(row):
    return (int(row['candidate_index']), row['variant'])

def verify(p2_path, certificate_path):
    require(hashlib.sha256(p2_path.read_bytes()).hexdigest() == SOURCE_HASH, 'P2 archive SHA-256 mismatch')
    with zipfile.ZipFile(p2_path) as z:
        require(z.testzip() is None, 'P2 archive CRC failed')
        for line in z.read('SHA256SUMS.txt').decode().splitlines():
            digest, name = line.split(None, 1)
            require(hashlib.sha256(z.read(name.strip())).hexdigest() == digest, f'P2 file hash mismatch: {name}')
        packets = json.loads(z.read('results/PACKETS.json'))
        supports = json.loads(z.read('results/SUPPORT.json'))
    cert = json.loads(certificate_path.read_text())
    support = {key(r): r for r in supports}
    reported = {key(r): r for r in cert['contexts']}
    require(len(support) == len(supports) == len(reported) == len(cert['contexts']) == 44, 'context count')
    require(set(support) == set(reported), 'context identity')
    masks = defaultdict(dict)
    by_context = defaultdict(dict)
    for r in packets:
        context = key(r)
        xy = (r['control_x'], r['control_y'])
        values = r['missing_offsets_21x21']
        require(context in support and context not in masks[xy], 'duplicate or unknown control-context')
        require(len(set(values)) == len(values) and all(type(v) is int and 0 <= v < 441 for v in values), 'bad offsets')
        masks[xy][context] = set(values)
        by_context[context][xy] = set(values)
    require(len(masks) == cert['center_count'] == 2049 and len(packets) == 5468, 'geometry identity/count')
    # All distinct 21x21 stencils must be disjoint, not only their chosen offsets.
    pairs_checked = 0
    for (x1, y1), (x2, y2) in itertools.combinations(masks, 2):
        require(abs(x1-x2) >= 21 or abs(y1-y2) >= 21, 'overlapping control footprints')
        pairs_checked += 1
    base, deficit, lambdas, independent_cost = {}, {}, {}, {}
    for context, controls in by_context.items():
        r = support[context]
        require(len(controls) == r['admitted_controls'] >= 30, 'control count')
        base[context] = sum(not values for values in controls.values())
        require(base[context] == r['exact_controls'] == reported[context]['original_exact'], 'baseline count')
        deficit[context] = max(0, 30-base[context])
        lambdas[context] = Fraction(reported[context]['dual_lambda'])
        require(lambdas[context] >= 0, 'negative dual multiplier')
        independent_cost[context] = sum(sorted(map(len, controls.values()))[:30])
        require(independent_cost[context] == reported[context]['individual_minimum'], 'incorrect individual optimum')
    # Enumerate every distinct possible union of context masks at a centre,
    # via iterative set closure, not the optimizer's constraint matrix.
    total_penalty = Fraction(0)
    options_checked = 0
    for xy, contexts in masks.items():
        unions = {frozenset()}
        for s in set(frozenset(v) for v in contexts.values() if v):
            unions |= {u | s for u in list(unions)}
        best = Fraction(0)
        for u in unions:
            gain = sum((lambdas[c] for c,v in contexts.items() if v and v <= u), Fraction(0))
            best = max(best, gain-len(u))
        total_penalty += best
        options_checked += len(unions)-1
    lower = sum((lambdas[c]*deficit[c] for c in support), Fraction(0))-total_penalty
    require(options_checked == cert['option_count'] == 1936, 'option count')
    require(lower == Fraction(cert['rational_lower_bound']), 'exact lower-bound mismatch')
    chosen = {}
    pixels = set()
    for r in cert['selection']:
        xy = r['x'],r['y']
        require(xy in masks and xy not in chosen, 'unknown or repeated chosen centre')
        offsets = r['missing_offsets_21x21']
        require(len(offsets) == len(set(offsets)) > 0, 'empty or duplicate offset selection')
        chosen[xy] = set(offsets)
        require(chosen[xy] <= set().union(*masks[xy].values()), 'selected unrequested pixel')
        for o in offsets:
            pixel = (xy[0]+o%21-10, xy[1]+o//21-10)
            require(pixel not in pixels, 'duplicate physical pixel charge')
            pixels.add(pixel)
    final = {}
    for c, controls in by_context.items():
        final[c] = sum(s <= chosen.get(xy,set()) for xy,s in controls.items())
        require(final[c] >= 30 and final[c] == reported[c]['final_exact'], 'infeasible final support')
    cost = len(pixels)
    require(cost == cert['feasible_joint_pixel_positions'] == cert['integer_lower_bound'] == lower == 412, 'nonmatching exact optimum')
    require(sum(independent_cost.values()) == cert['sum_independent_minima'] == 1083, 'individual sum mismatch')
    require(cert['pair_values_if_both_required'] == 2*cost and cert['triplet_values_if_all_required'] == 3*cost, 'scalar conversion mismatch')
    require(cert['status'] == 'EXACT_CERTIFIED', 'incorrect status')
    return dict(status='PASS_EXACT_RATIONAL',contexts=len(support),packet_rows=len(packets),
                centres=len(masks),footprint_pairs_checked=pairs_checked,options_checked=options_checked,
                nonzero_dual_multipliers=sum(v>0 for v in lambdas.values()),
                dual_weighted_deficit=str(sum((lambdas[c]*deficit[c] for c in support),Fraction(0))),
                exact_penalty=str(total_penalty), exact_lower_bound=str(lower),
                witness_cost=cost,selected_centres=len(chosen),completed_support_range=[min(final.values()),max(final.values())],
                separately_optimized_context_sum=sum(independent_cost.values()),
                interpretation='Exact conditional shared-offset support budget, not physically recoverable pixels, acquisition savings or flux accuracy.')

if __name__ == '__main__':
    if len(sys.argv) != 3:
        raise SystemExit('Usage: python verify_joint_exact.py P2.zip JOINT_SUPPORT.json')
    print(json.dumps(verify(Path(sys.argv[1]), Path(sys.argv[2])), indent=2, sort_keys=True))
