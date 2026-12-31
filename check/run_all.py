"""Run every check on the published data. Usage: python3 check/run_all.py
Exit status is 0 only if everything is as stated in the README."""
import json, os, random, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from crosscut import test
from distinct import canonical, read
from verify import check

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data')
POLAR = 'polar symmetric (oriented automorphism)'
FILES = ((11, 43, [27, 34]), (13, 1, []), (17, 4, []), (19, 1, []))


def four(job):
    return all(check(*job).values())


def main():
    ok = True

    def report(text, good):
        nonlocal ok
        ok &= bool(good)
        print('PASS' if good else 'FAIL', text, flush=True)

    sets = {n: read(os.path.join(DATA, f'polar{n}.txt')) for n, _, _ in FILES}
    # the large diagrams take about 10 seconds (17 curves) and 30 seconds (19 curves) each
    jobs = [(n, s) for n in sorted(sets, reverse=True) for s in sets[n]]
    with Pool() as pool:
        passed = dict(zip(((n, tuple(s)) for n, s in jobs), pool.map(four, jobs, chunksize=1)))

    for n, count, crosscuts in FILES:
        d = sets[n]
        report(f'n={n}: {count} diagram{"s" if count > 1 else ""} in the file', len(d) == count)
        report(f'n={n}: all are simple, monotone, rotationally symmetric, polar symmetric Venn diagrams',
               all(passed[n, tuple(s)] for s in d))
        report(f'n={n}: all different up to rotation, mirror image and exchange of the poles',
               len({canonical(n, s) for s in d}) == count)
        r = [test(n, s) for s in d]
        report(f'n={n}: none is crosscut symmetric', not any(y for _, y in r))
        report(f'n={n}: lines containing a crosscut: {crosscuts}',
               [i + 1 for i, (c, _) in enumerate(r) if c] == crosscuts)
        js = [json.load(open(os.path.join(DATA, 'sector-json', f'polar{n}-{i + 1:02d}.sector.json')))
              for i in range(count)]
        report(f'n={n}: sector-json files agree with the text file',
               [(j['n'], j['sector']) for j in js] == [(n, s) for s in d])

    # Controls: the checks must also be able to say no.
    d = read(os.path.join(DATA, 'control7.txt'))
    r = [check(7, s) for s in d]
    report('control n=7: 23 different symmetric Venn diagrams',
           len({canonical(7, s) for s in d}) == 23
           and all(v for x in r for k, v in x.items() if k != POLAR))
    report('control n=7: exactly 6 are polar symmetric', sum(x[POLAR] for x in r) == 6)
    report('control n=7: exactly 2 are crosscut symmetric', sum(test(7, s)[1] for s in d) == 2)

    rng = random.Random(1)
    s = read(os.path.join(DATA, 'polar11.txt'))[0]
    base = canonical(11, s)
    bad = 0
    for _ in range(20):
        t = s[:]
        i = rng.choice([i for i in range(len(t) - 1) if abs(t[i] - t[i + 1]) == 1])
        t[i], t[i + 1] = t[i + 1], t[i]
        bad += not all(check(11, t).values())
    report('control n=11: 20 damaged copies are all rejected', bad == 20)
    same = 0
    for _ in range(20):
        k = rng.randrange(len(s))
        t = s[k:] + s[:k]
        for _ in range(2000):
            i = rng.randrange(len(t) - 1)
            if abs(t[i] - t[i + 1]) > 1:
                t[i], t[i + 1] = t[i + 1], t[i]
        if rng.random() < .5:
            t = t[::-1]
        if rng.random() < .5:
            t = [11 - j for j in t]
        same += canonical(11, t) == base
    report('control n=11: 20 rewritten copies are all recognised as the same diagram', same == 20)

    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
