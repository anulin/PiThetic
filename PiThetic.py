#!/usr/bin/env python3
import argparse
import math
import subprocess
import sys
from itertools import combinations
import numpy as np
from scipy.special import digamma
from numba import njit, prange, set_num_threads

combs = np.array(list(combinations(range(4), 2)))


@njit(cache=True, nogil=True)
def _prepare_site(pidata, offs, idx, n_samples):
    """Build per-sample likelihood products directly from packed buffers."""
    A = np.ones((n_samples, 4), dtype=np.float64)
    F = np.ones((n_samples, 4), dtype=np.float64)
    G = np.ones((n_samples, 4), dtype=np.float64)
    has_data = np.zeros(n_samples, dtype=np.int8)
    for sample_i in range(n_samples):
        row = idx - n_samples + sample_i
        dp=0
        for base_i in range(4):
            dp+=offs[row + 1, base_i]-offs[row, base_i]
            a = 1.0
            f = 1.0
            g = 1.0
            for k in range(offs[row, base_i], offs[row + 1, base_i]):
                q = pidata[base_i][k]
                a *= q
                f *= (1.0 - q) / 3.0
                g *= (1.0 + 2.0 * q) / 6.0
            A[sample_i, base_i] = a
            F[sample_i, base_i] = f
            G[sample_i, base_i] = g
        has_data[sample_i]=2 if dp >= 2 else dp

    return A, F, G,has_data


@njit(cache=True, nogil=True)
def _terms(A, F, G, pair_i, i, p):
    """Likelihood of sample i: t0 - homozygous x, t1 - heterozygous, t2 - homozygous y; den - their mix."""
    x, y = combs[pair_i, 0], combs[pair_i, 1]
    c, d = combs[5 - pair_i, 0], combs[5 - pair_i, 1]
    t0 = A[i, x] * F[i, y] * F[i, c] * F[i, d]
    t1 = 2.0 * G[i, x] * G[i, y] * F[i, d] * F[i, c]
    t2 = F[i, x] * F[i, c] * F[i, d] * A[i, y]
    den = p * p * t0 + p * (1.0 - p) * t1 + (1.0 - p) * (1.0 - p) * t2
    return t0*p*p/den, p * (1.0 - p) *t1/den, t2*(1.0 - p) * (1.0 - p)/den, den


@njit(cache=True, nogil=True)
def _mean_freq(p, A, F, G, pair_i):
    """Expected allele frequency minus p; its root is the MLE of p."""
    total = 0.0
    for i in range(A.shape[0]):
        p11, p10, _t2, den = _terms(A, F, G, pair_i, i, p)
        if den != 0.0:
            total += (2.0 * p11 + p10)
    return total / (2.0 * A.shape[0]) - p


@njit(cache=True, nogil=True)
def _pair_freq(A, F, G, pair_i):
    """Frequency of allele x for the pair (x, y): root of _mean_freq found by bisection."""
    lo = 1e-10
    hi = 1.0 - 1e-10
    f_lo = _mean_freq(lo, A, F, G, pair_i)
    f_hi = _mean_freq(hi, A, F, G, pair_i)
    if f_lo > 0 and f_hi > 0:
        return 1.0
    if f_lo * f_hi >= 0:
        return 0.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if _mean_freq(mid, A, F, G, pair_i) * f_lo > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


@njit(cache=True, nogil=True)
def site_stats(pidata, offs, idx, n_samples):
    """For one site returns (probability of a segregating site, nucleotide diversity pi).
    Both are averaged over the 6 possible allele pairs, weighted by their likelihood."""
    A, F, G,has_data = _prepare_site(pidata, offs, idx, n_samples)
    n_eff = np.sum(has_data!=0)
    logw = np.empty(6)
    muts = np.empty(6)
    pis = np.empty(6)
    for pair_i in range(6):
        p = _pair_freq(A, F, G, pair_i)
        log_den = 0.0
        all11 = 1.0
        all00 = 1.0
        sum_x = 0.0
        sum_sq = 0.0
        for i in range(n_samples) :
            if has_data[i] == 0:
                continue
            p11, p12, p00, den = _terms(A, F, G, pair_i, i, p)
            log_den += math.log(den)
            if has_data[i]==2:
                all11 *= p11
                all00 *= p00
            else:
                all11 *=p*A[i,combs[pair_i, 0]]
                all00 *= (1-p)*F[i,combs[pair_i, 1]]
            x = 2.0 * p11 + p12
            sum_x += x
            sum_sq += x * x - 2.0 * p11
        logw[pair_i] = log_den
        muts[pair_i] = 1.0 - all11 - all00
        pis[pair_i] = 2.0 * (sum_x / (2.0 * n_eff) - (sum_x * sum_x - sum_sq) / (2.0 * n_eff * (2.0 * n_eff - 1.0)))

    w = np.exp(logw - np.max(logw))
    w /= np.sum(w)
    return np.dot(w, muts), np.dot(w, pis)


@njit(parallel=True, cache=True)
def window_stats(pidata, offs, rows, n_samples):
    """site_stats for every row; column 0 - segregating probability, column 1 - pi."""
    out = np.empty((len(rows), 2))
    for i in prange(len(rows)):
        out[i, 0], out[i, 1] = site_stats(pidata, offs, rows[i], n_samples)
    return out


@njit(fastmath=True, cache=True, nogil=True)
def lhoodDiploidB(p, x, y, A, B, C):
    return p ** 2 * A[x] * C[y] + 2 * p * (1 - p) * B[x] * B[y] + (1 - p) ** 2 * C[x] * A[y]


@njit(fastmath=True, cache=True, nogil=True)
def MlePiDip(idx, pidata, offs, n_samples):
    A = np.empty((4, n_samples))
    B = np.empty((4, n_samples))
    C = np.empty((4, n_samples))
    for i in range(4):
        for j in range(n_samples):
            start = offs[idx - n_samples + j, i]
            end = offs[idx - n_samples + j + 1, i]
            a = 1.0
            b = 1.0
            c = 1.0
            for k in range(start, end):
                ph = pidata[i][k]
                a *= ph
                b *= (1.0 + 2.0 * ph) / 6.0
                c *= (1.0 - ph) / 3.0
            A[i, j] = a
            B[i, j] = b
            C[i, j] = c
    p = round(golden_search(A, B, C), 8)
    return 2 * p * (1 - p)


@njit(fastmath=True, cache=True, nogil=True)
def func(p, A, B, C):
    total = (np.prod(lhoodDiploidB(p, combs[0, 0], combs[0, 1], A, B, C))
             + np.prod(lhoodDiploidB(1.0 - p, combs[0, 0], combs[0, 1], A, B, C))) * np.prod(C[combs[5, 1]] * C[combs[5, 0]])
    for i in range(1, 6):
        total += (np.prod(lhoodDiploidB(p, combs[i, 0], combs[i, 1], A, B, C))
                  + np.prod(lhoodDiploidB(1.0 - p, combs[i, 0], combs[i, 1], A, B, C))) * np.prod(C[combs[5 - i, 1]] * C[combs[5 - i, 0]])
    return -total


@njit(cache=True, nogil=True)
def golden_search(A, B, C, a=0.0, b=0.5, tol=1e-8, max_iter=100):
    invphi = (math.sqrt(5.0) - 1.0) / 2.0
    invphi2 = (3.0 - math.sqrt(5.0)) / 2.0

    c = a + invphi2 * (b - a)
    d = a + invphi * (b - a)

    fc = func(c, A, B, C)
    fd = func(d, A, B, C)

    for _ in range(max_iter):
        if b - a < tol:
            break
        if fc < fd:
            b = d
            d = c
            fd = fc
            c = a + invphi2 * (b - a)
            fc = func(c, A, B, C)
        else:
            a = c
            c = d
            fc = fd
            d = a + invphi * (b - a)
            fd = func(d, A, B, C)

    return 0.5 * (a + b)


@njit(parallel=True, cache=True)
def prc(windows, pidata, offs, n_samples):
    asd = np.empty(len(windows))
    for i in prange(len(windows)):
        asd[i] = MlePiDip(windows[i], pidata, offs, n_samples)
    return asd


def process(positions, tlsize, windows, pi_mle, pidatabuf, offs, n_samples):
    if windows:
        pidata = tuple(np.asarray(pidatabuf[i]) for i in range(4))
        if pi_mle:
            if tlsize:
                vls = prc(np.asarray(windows, dtype=np.int64), pidata, offs, n_samples)
            else:
                vls = [MlePiDip(windows[0], pidata, offs, n_samples)]
        else:
            vls = window_stats(pidata, offs, np.asarray(windows, dtype=np.int64), n_samples)[:, 1]
        for vl in range(len(vls)):
            print(*positions[vl], vls[vl])


def _slide_buffer(pidatabuf, offs, zrofrc, ofc, wpi, step, n_samples):
    keep = max(0, wpi - step)
    drop_off = ofc - keep * n_samples
    for i in range(4):
        pidatabuf[i][:offs[drop_off, i]] = []
    offs -= offs[drop_off]
    offs = np.roll(offs, -drop_off, axis=0)
    return offs, zrofrc[step:], keep, keep * n_samples, []


if __name__ == '__main__':
    help_text = '''PiThetic.py --[flag]  [samtools mpileup input] 
        --h - help
        mode flags: 
            --freq - frequency (default)
            --pi - nucleotide diversity (MLE); --pi 1 uses PAvg
            --pi [window] - calculate nucleotide diversity in window (non-MLE)
            --theta [window] - Watterson theta calculated within windows of provided size
            --D [window] - calculates D'
            --t - number of threads (default 1)
            --step - sliding window step
        for samtools mpileup input you may call samtools mpileup --h
        '''
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument('--h', action='store_true')
    parser.add_argument('--t', type=int, default=1)
    parser.add_argument('--pi', nargs='?', const=True, default=False)
    parser.add_argument('--theta', type=int, default=0)
    parser.add_argument('--D', type=int, default=0)
    parser.add_argument('--step', type=int, default=0)
    parser.add_argument('--freq', action='store_true')
    args, arg = parser.parse_known_args()

    if args.h:
        print(help_text)
        sys.exit(0)

    thrds = args.t
    set_num_threads(thrds)
    tlsize = max(8, thrds) if thrds > 1 else 0
    window = args.theta
    windowD = args.D

    pi = False
    pi_mle = False
    wpi = 1
    if args.pi is True:
        pi = True
        pi_mle = True
    elif isinstance(args.pi, str):
        pi = True
        if args.pi.isdigit():
            wpi = int(args.pi)
        else:
            pi_mle = True
            arg = [args.pi] + arg
    if window:
        wpi = window
    if windowD:
        wpi = windowD

    step = args.step if args.step else wpi

    proc = subprocess.Popen(['samtools', 'mpileup', *arg], stdout=subprocess.PIPE)
    chr = 0
    pidatabuf = [[], [], [], []]
    zrofrc = []
    positions = []
    windows = []
    table = [1 - 10 ** (-0.1 * (i - 33)) for i in range(128)]
    ofc = 0
    cpi = 0
    ncnm = {b'a': 0, b'g': 1, b'c': 2, b't': 3}

    stats = proc.stdout.readline()
    n_samples = len(stats.split(b'\t')[4::3])
    h_table= np.zeros(2 * n_samples + 1)
    h_table[2:] = np.cumsum(1.0 / np.arange(1, 2 * n_samples , dtype=np.float64))

    buf_sites = max(wpi, tlsize) if (pi and wpi < 2 and tlsize) else wpi
    offs = np.zeros([n_samples * buf_sites + 1, 4], dtype=int)

    while True:
        reads = 0
        if not stats:
            break
        stats = stats.split(b'\t')
        if chr != stats[0] and wpi > 0:
            if chr != 0 and pi and wpi < 2 and windows:
                process(positions, tlsize, windows, pi_mle, pidatabuf, offs, n_samples)
            for i in range(4):
                pidatabuf[i].clear()
            offs.fill(0)
            ofc = 0
            cpi = 0
            zrofrc = []
            positions = []
            windows = []
            chr = stats[0]

        ref_nuc = stats[2].lower()
        phreds = [[table[i] for i in stats[j]] for j in range(5, len(stats), 3)]
        nucleotides = stats[4::3]

        skip = 0
        number = b''
        for i in range(len(nucleotides)):
            counter = 0
            for nuc in np.frombuffer(nucleotides[i].lower(), dtype='S1'):
                if skip != 0:
                    skip -= 1
                    continue
                if number != b'' and nuc.isalpha():
                    skip = int(number) - 1
                    number = b''
                elif nuc.isdigit():
                    if number == b'':
                        print('!!!!', b'\t'.join(stats))
                        sys.exit(1)
                    number += nuc
                elif nuc == b'^':
                    skip = 1
                elif nuc == b'+' or nuc == b'-':
                    number += b'0'
                elif nuc == b'.' or nuc == b',':
                    pidatabuf[ncnm[ref_nuc]].append(phreds[i][counter])
                    counter += 1
                    reads += 1
                elif nuc == b'*' or nuc == b'<' or nuc == b'>':
                    counter += 1
                elif nuc.isalpha():
                    pidatabuf[ncnm[nuc]].append(phreds[i][counter])
                    counter += 1
                    reads += 1
            ofc += 1
            offs[ofc] = [len(pidatabuf[i]) for i in range(4)]

        if wpi > 1:
            zrofrc.append(0 if reads > 1 else 1)

        cpi += 1
        if (cpi - 1) % step == 0:
            positions.append((stats[0].decode(), stats[1].decode()))
        if (cpi - wpi) % step == 0 and cpi >= wpi:
            if wpi > 1 and sum(zrofrc) / wpi > 0.5:
                positions.pop(len(windows))
            else:
                windows.append(ofc)

        if window and cpi == window:
            if windows:
                pidata = tuple(np.asarray(pidatabuf[i]) for i in range(4))
                site_rows = np.arange(n_samples, ofc + 1, n_samples)
                muts = window_stats(pidata, offs, site_rows, n_samples)[:, 0].sum()
                effpld=np.minimum(2,(offs[1:ofc + 1] - offs[:ofc]).sum(axis=1)).reshape(len(site_rows), n_samples)
                n_eff=effpld.sum(axis=1)
                h=h_table[n_eff].sum()
                print(stats[0].decode(), str(int(stats[1]) - wpi) + '-' + stats[1].decode(), muts / h * wpi )
                positions = positions[len(windows):]
            offs, zrofrc, cpi, ofc, windows = _slide_buffer(pidatabuf, offs, zrofrc, ofc, wpi, step, n_samples)

        if windowD and cpi == windowD:
            if windows:
                pidata = tuple(np.asarray(pidatabuf[i]) for i in range(4))
                site_rows = np.arange(n_samples, ofc + 1, n_samples)
                muts, pi_sum = window_stats(pidata, offs, site_rows, n_samples).sum(axis=0)
                effpld = np.minimum(2, (offs[1:ofc + 1] - offs[:ofc]).sum(axis=1)).reshape(len(site_rows), n_samples)
                n_eff = effpld.sum(axis=1)
                h = h_table[n_eff].mean()
                if muts != 0:
                    Dpr = pi_sum / muts - 1 / h
                    print(stats[0].decode(), str(int(stats[1]) - windowD) + '-' + stats[1].decode(), Dpr)
                positions = positions[len(windows):]
            offs, zrofrc, cpi, ofc, windows = _slide_buffer(pidatabuf, offs, zrofrc, ofc, wpi, step, n_samples)

        if pi:
            if wpi < 2:
                if not tlsize or len(windows) == tlsize or ofc >= len(offs) - n_samples:
                    if windows:
                        process(positions, tlsize, windows, pi_mle, pidatabuf, offs, n_samples)
                    positions = positions[len(windows):]
                    offs, zrofrc, cpi, ofc, windows = _slide_buffer(pidatabuf, offs, zrofrc, ofc, wpi, step, n_samples)
            elif cpi == wpi:
                if windows:
                    pidata = tuple(np.asarray(pidatabuf[i]) for i in range(4))
                    site_rows = np.arange(n_samples, ofc + 1, n_samples)
                    covered = sum(1 - i for i in zrofrc)
                    piwin = window_stats(pidata, offs, site_rows, n_samples)[:, 1].sum() / covered
                    print(stats[0].decode(), str(int(stats[1]) - wpi) + '-' + stats[1].decode(), piwin)
                    positions = positions[len(windows):]
                offs, zrofrc, cpi, ofc, windows = _slide_buffer(pidatabuf, offs, zrofrc, ofc, wpi, step, n_samples)

        stats = proc.stdout.readline()

    if pi and wpi < 2 and windows:
        process(positions, tlsize, windows, pi_mle, pidatabuf, offs, n_samples)
