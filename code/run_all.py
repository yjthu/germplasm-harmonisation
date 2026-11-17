"""run_all.py — regenerate every result table and figure in the documented order.

    python code/run_all.py              # all 19 scripts, then the figures (~7 min)
    python code/run_all.py -j 4         # four jobs at a time
    python code/run_all.py A16_size.py  # a single script, for a quick check

Apart from the one dependency (A8b_lambda_ext.py reads A8_lambda_sweep.csv, which
A8_enrich.py writes) the scripts are independent. Scripts anchor their output paths
to their own location, so the results land in results/ whatever the working
directory is.
"""
import argparse
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))

FIRST = 'A8_enrich.py'
OTHERS = [
    'A4_calibration.py', 'A5_significance.py', 'A6_decomp.py', 'A6_phase_fine.py',
    'A7_financing.py', 'A8_wL_full.py', 'A8b_lambda_ext.py', 'A9_instruments.py',
    'A9b_floor.py', 'A10_federation.py', 'A10b_control.py', 'A10c_ordering.py',
    'A11_incidence.py', 'A12_stage_robust.py', 'A13_weighted_ordering.py',
    'A14_coverage.py', 'A15_robust_extra.py', 'A16_size.py',
]
FIGURES = ['make_figs_v2.py', 'make_fig6.py', 'make_ga.py']


def run(script):
    t0 = time.time()
    proc = subprocess.run([sys.executable, os.path.join(HERE, script)], cwd=HERE)
    return script, proc.returncode, time.time() - t0


def report(results):
    for script, rc, dt in results:
        print('%-4s %-26s %6.1f s' % ('OK' if rc == 0 else 'FAIL', script, dt),
              flush=True)
    return all(rc == 0 for _, rc, _ in results)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('scripts', nargs='*', help='run only these scripts')
    ap.add_argument('-j', '--jobs', type=int, default=8, help='parallel jobs')
    ap.add_argument('--skip-figures', action='store_true')
    args = ap.parse_args()

    t0 = time.time()
    if args.scripts:
        ok = report([run(s) for s in args.scripts])
    else:
        ok = report([run(FIRST)]) and report(
            list(ThreadPoolExecutor(max_workers=args.jobs).map(run, OTHERS)))
        if ok and not args.skip_figures:
            ok = report([run(s) for s in FIGURES])

    print('elapsed %.0f s' % (time.time() - t0))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
