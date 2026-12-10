#!/usr/bin/env python3
#
# Comparison tool for the OOFEM benchmarks (tools/bench).
#
#   compare.py timings BASE.jsonl NEW.jsonl
#       Compares two sets of run_bench.py records: wall-clock time and times of the computational
#       phases (perf scopes) for every configuration present in both files, with speedups
#       (> 1 means NEW is faster). Derived throughput: integration points evaluated per second
#       in the internal force assembly (nr.internal). If both records contain hardware counters
#       (run_bench.py --perf), they are listed per integration point evaluation, with IPC and
#       cache miss ratio.
#
#   compare.py results REF.jsonl TEST.jsonl [--rtol 1e-12]
#       Compares two result files of the json export module (e.g. the same problem solved by two
#       builds, by 1 and N threads, or by the OO and batched code paths). Every number in the
#       reference must be present in the tested file; the largest relative difference is reported
#       and the exit code is nonzero if it exceeds the tolerance. The difference of a value is
#       related to the largest magnitude of the same quantity (e.g. all z-displacements), so that
#       values close to zero do not produce spurious large relative errors.
#
import argparse
import json
import sys

# Members identifying the items of lists in the json output (list items are keyed by them,
# so that the comparison does not depend on the order of items).
ID_KEYS = ('number', 'id', 'dof', 'dofid', 'index', 'step')
# Members which are not results (timings) and are not compared.
IGNORED_KEYS = ('solution_time',)


def load_jsonl(path):
    with open(path) as f:
        return [json.loads(line) for line in f if line.strip()]


# ---------------------------------------------------------------------------------- timings
def config_key(r):
    return (r['case'], r['threads'])


def timings(args):
    base = {config_key(r): r for r in load_jsonl(args.base)}
    new = {config_key(r): r for r in load_jsonl(args.new)}
    common = [k for k in base if k in new]
    if not common:
        sys.exit('no common configurations')
    scopes = sorted({s for k in common for s in base[k].get('scopes', {})} |
                    {s for k in common for s in new[k].get('scopes', {})})
    for k in common:
        b, n = base[k], new[k]
        print('\n%s, %d thread(s)   [base %s, new %s]' % (k[0], k[1], b.get('git', {}).get('commit', '?')[:9],
                                                          n.get('git', {}).get('commit', '?')[:9]))
        if b.get('nr_iterations') != n.get('nr_iterations'):
            print('  WARNING: different number of NR iterations: %s vs %s' % (b.get('nr_iterations'), n.get('nr_iterations')))
        print('  %-24s %12s %12s %9s' % ('phase', 'base [s]', 'new [s]', 'speedup'))
        rows = [('wall', b['wall_median'], n['wall_median'])]
        for s in scopes:
            bs, ns = b.get('scopes', {}).get(s), n.get('scopes', {}).get(s)
            if bs and ns:
                rows.append((s, bs['seconds'], ns['seconds']))
        for name, tb, tn in rows:
            print('  %-24s %12.4f %12.4f %9.2f' % (name, tb, tn, tb / tn if tn > 0 else float('nan')))
        # throughput of the constitutive evaluation (integration points per second)
        for label, r in (('base', b), ('new', n)):
            s = r.get('scopes', {}).get('nr.internal')
            if s and s['seconds'] > 0:
                print('  %-24s %12.3e IP/s' % ('internal forces (%s)' % label, r['ips'] * s['calls'] / s['seconds']))
        print_counters(b, n)


def ip_evaluations(r):
    """Number of integration point evaluations in the internal force assembly of a run."""
    s = r.get('scopes', {}).get('nr.internal')
    return r['ips'] * s['calls'] if s and s['calls'] > 0 else 0


def print_counters(b, n):
    """Hardware counters of two records (run_bench.py --perf), when both have them.

    perf stat counts the whole process, so the counts include the linear solver, output, etc.,
    not just the internal forces. They are nevertheless divided by the number of integration
    point evaluations, which makes problems of different size comparable; for cases dominated by
    the solver (tmbrick11) the per-IP numbers mostly reflect the solver. The ratio is base/new,
    so > 1 means NEW needs fewer events. Events the machine does not support (e.g. LLC events in
    a VM) are missing in the records and are skipped.
    """
    cb, cn = b.get('counters', {}), n.get('counters', {})
    events = [e for e in cb if e in cn]
    if not events:
        return
    eb, en = ip_evaluations(b), ip_evaluations(n)
    print('  %-24s %12s %12s %9s   (whole run, per IP evaluation)' % ('counter', 'base', 'new', 'ratio'))
    for e in events:
        vb = cb[e] / eb if eb else cb[e]
        vn = cn[e] / en if en else cn[e]
        print('  %-24s %12.4g %12.4g %9.2f' % (e, vb, vn, vb / vn if vn > 0 else float('nan')))
    # derived: instructions per cycle and the fraction of cache references that miss
    for name, num, den in (('IPC', 'instructions', 'cycles'), ('cache miss ratio', 'cache-misses', 'cache-references')):
        if all(k in cb and k in cn for k in (num, den)) and cb[den] > 0 and cn[den] > 0:
            print('  %-24s %12.3f %12.3f' % (name, cb[num] / cb[den], cn[num] / cn[den]))


# ---------------------------------------------------------------------------------- results
def flatten(obj, path, out):
    """Collects the numeric leaves of a json object as {path tuple: value}."""
    if isinstance(obj, dict):
        for k, v in obj.items():
            if k not in IGNORED_KEYS:
                flatten(v, path + (k,), out)
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            key = i
            if isinstance(v, dict):
                for idk in ID_KEYS:
                    if idk in v and not isinstance(v[idk], (dict, list)):
                        key = '%s=%s' % (idk, v[idk])
                        break
            flatten(v, path + (key,), out)
    elif isinstance(obj, bool):
        out[path] = float(obj)
    elif isinstance(obj, (int, float)):
        out[path] = float(obj)


def quantity(path):
    """Name of the quantity of a value: its path without the list item keys."""
    return tuple(p for p in path if isinstance(p, str) and '=' not in p)


def results(args):
    ref, test = {}, {}
    # step records keyed by the step number ('=' marks keys of items, see quantity())
    for rec in load_jsonl(args.ref):
        if rec.get('kind') == 'step':
            flatten(rec, ('step=%s' % rec.get('step'),), ref)
    for rec in load_jsonl(args.test):
        if rec.get('kind') == 'step':
            flatten(rec, ('step=%s' % rec.get('step'),), test)
    if not ref:
        sys.exit('no step records in %s' % args.ref)
    # magnitude of each quantity, used to scale the differences
    scale = {}
    for path, v in ref.items():
        q = quantity(path)
        scale[q] = max(scale.get(q, 0.), abs(v))
    missing = [p for p in ref if p not in test]
    worst, worst_path = 0., None
    for path, v in ref.items():
        if path in test:
            s = scale[quantity(path)]
            d = abs(test[path] - v) / s if s > 0 else abs(test[path] - v)
            if d > worst:
                worst, worst_path = d, path
    print('compared %d values, max relative difference %.3e%s'
          % (len(ref) - len(missing), worst, ' at %s' % '/'.join(map(str, worst_path)) if worst_path else ''))
    if missing:
        print('%d values missing in %s, e.g. %s' % (len(missing), args.test, '/'.join(map(str, missing[0]))))
    if missing or worst > args.rtol:
        print('FAILED (tolerance %g)' % args.rtol)
        return 1
    print('OK (tolerance %g)' % args.rtol)
    return 0


def main(argv=None):
    p = argparse.ArgumentParser(description='Compare OOFEM benchmark timings or results.')
    sub = p.add_subparsers(dest='mode', required=True)
    t = sub.add_parser('timings', help='compare two run_bench.py record files')
    t.add_argument('base')
    t.add_argument('new')
    r = sub.add_parser('results', help='compare two json export result files')
    r.add_argument('ref')
    r.add_argument('test')
    r.add_argument('--rtol', type=float, default=1.e-12)
    args = p.parse_args(argv)
    if args.mode == 'timings':
        timings(args)
        return 0
    return results(args)


if __name__ == '__main__':
    sys.exit(main())
