"""Run extract.py on every non-empty system of the raw census files (Sage's Python).

    sage-python -B extract_all.py RAWDIR EXTDIR [--degrees 1,2,3]

For RAWDIR/<config>_d<d>.jsonl the last record of every pattern is used; the analysis of every
non-empty one is written to EXTDIR/<config>_d<d>.jsonl (resumable).
"""
import argparse
import glob
import json
import os
import sys
import time

from extract import analyse_record, chart_key


def last_records(path):
    last = {}
    for line in open(path):
        r = json.loads(line)
        last[r['pattern']] = r
    return [last[k] for k in sorted(last)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('rawdir')
    ap.add_argument('extdir')
    ap.add_argument('--degrees', default='1,2,3')
    ap.add_argument('--configs', default=None)
    args = ap.parse_args()
    os.makedirs(args.extdir, exist_ok=True)
    degrees = {int(x) for x in args.degrees.split(',')}
    configs = None if args.configs is None else set(args.configs.split(','))
    for path in sorted(glob.glob(os.path.join(args.rawdir, '*_d*.jsonl'))):
        base = os.path.basename(path)[:-len('.jsonl')]
        name, dpart = base.split('_d')
        if int(dpart.split('_')[0]) not in degrees or (configs and name not in configs):
            continue
        out = os.path.join(args.extdir, base + '.jsonl')
        done = set()
        if os.path.exists(out):
            for l in open(out):
                r = json.loads(l)
                if r.get('complete') is True:
                    done.add((r['pattern'], chart_key(r.get('chart'))))
        with open(out, 'a') as fh:
            subs = []
            for rec in last_records(path):
                if rec.get('result') != 'nonempty':
                    continue
                if 'charts' in rec:
                    for part in rec['charts']:
                        if part.get('result') == 'nonempty':
                            sub = {k: v for k, v in rec.items() if k != 'charts'}
                            sub.update(part)
                            subs.append(sub)
                else:
                    subs.append(rec)
            subs = [r for r in subs if (r['pattern'], chart_key(r.get('chart'))) not in done]
            for rec in subs:
                t0 = time.monotonic()
                try:
                    if rec.get('formulation') == 'frame':
                        import extract_frame
                        res = extract_frame.analyse(rec)
                        res.update(pattern=rec['pattern'], chart=None, masks=[], cells=rec['cells'])
                    else:
                        res = analyse_record(rec)
                except Exception as exc:          # recorded, the pattern stays open
                    res = {'config': rec['config'], 'cells': rec['cells'], 'degree': rec['degree'],
                           'pattern': rec['pattern'], 'chart': rec.get('chart'), 'masks': rec['masks'],
                           'error': repr(exc), 'complete': False}
                res['seconds'] = round(time.monotonic() - t0, 2)
                fh.write(json.dumps(res) + '\n')
                fh.flush()
        print(base, 'extracted', flush=True)


if __name__ == '__main__':
    main()
