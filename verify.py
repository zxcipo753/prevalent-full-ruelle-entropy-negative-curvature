#!/usr/bin/env python3
"""Finite exact checks for the accompanying ray-pair and entropy arguments.

All checks are independent of the Markdown files. No numerical experiment
in this script is a proof of a semiclassical or geometric limiting statement.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial

counts = Counter()


def check(group, condition):
    if not condition:
        raise AssertionError("failed check in " + group)
    counts[group] += 1


def multiply(a, b):
    return tuple(tuple(sum(x * y for x, y in zip(row, col))
                       for col in zip(*b)) for row in a)


def subtract(a, b):
    return tuple(tuple(x - y for x, y in zip(ra, rb))
                 for ra, rb in zip(a, b))


def transpose(a):
    return tuple(zip(*a))


def det(a):
    return a[0][0] * a[1][1] - a[1][0] * a[0][1]


def inverse(a):
    d = det(a)
    return ((F(a[1][1], d), F(-a[0][1], d)),
            (F(-a[1][0], d), F(a[0][0], d)))


def inner(a, b):
    return sum(x*y for u, v in zip(a, b) for x, y in zip(u, v))


def geometry_checks():
    # Noncommuting pointwise shape matrices, each at least I.
    identity = ((1, 0), (0, 1))
    shapes = [((1+i*i, i*k), (i*k, 1+k*k))
              for i, k in product(range(1, 5), range(-2, 3))]
    noncommuting = 0
    for a, b in product(shapes, repeat=2):
        noncommuting += multiply(a, b) != multiply(b, a)
        d = subtract(a, b)
        # D' = -A D - D B for a common curvature forcing.
        riccati = subtract(multiply(b, b), multiply(a, a))
        check("Riccati energy", inner(d, riccati) == -inner(d, multiply(a,d))
              - inner(d, multiply(d,b)))
        check("Riccati order",
              subtract(subtract(multiply(a, a), multiply(b, b)),
                       multiply(d, b)) == multiply(a, d))
        check("Riccati contraction", inner(d, riccati) <= -2 * inner(d, d))
    check("Riccati order", noncommuting > 0)
    for n in range(1, 10):
        s = identity
        for a in shapes[:n]:
            s = multiply(a, s)
        t = multiply(shapes[-n], s)
        check("Jacobian ratio", multiply(t, inverse(s)) == shapes[-n])
        check("Jacobian ratio", multiply(inverse(s), s) == identity)
        check("Jacobian ratio", det(multiply(t, inverse(s))) == F(det(t), det(s)))
        check("Jacobian ratio", det(multiply(transpose(s), s)) == det(s)**2)
    # Model radial expansion in curvature -1. Exponential coordinates use
    # exp(r) as a rational variable. Radial times are integer multiples.
    for base, n, start, step in product((2, 3, 5), range(1, 7), (1, 3), (1, 2)):
        def sinh_at(k):
            v = F(base)**k
            return (v - 1/v) / 2
        square = F(1)
        for j in range(1, 8):
            t = start + step*j
            square *= F(t-step, t) * (sinh_at(t-step)/sinh_at(t))**n
            direct = F(start, t) * (sinh_at(start)/sinh_at(t))**n
            check("radial transport", square == direct)
            check("radial transport", 0 < square <= F(start, t)*F(base)**(-n*(t-start)))
            # Eikonal and derivative of log W along a ray of speed r/t.
            r = F(base + j, start)
            rho = r/t
            check("phase transport", -r*r/(2*t*t)+F(1, 2)+(rho*rho-1)/2 == 0)
            coth = (F(base)**(2*t)+1)/(F(base)**(2*t)-1)
            div = 1/F(t)+rho*n*coth
            logw_derivative = -F(1, 2*t) - n*rho*coth/2
            check("phase transport", logw_derivative + div/2 == 0)


def differentiate_ibp(terms):
    # A monomial after k integrations has the form
    # c a^(i) prod H^(l) / H^r, where H is the phase derivative.
    out = Counter()
    for (i, factors, r), coeff in terms.items():
        out[i+1, factors, r+1] += coeff
        for j in range(len(factors)):
            changed = list(factors)
            changed[j] += 1
            out[i, tuple(sorted(changed)), r+1] += coeff
        out[i, tuple(sorted((1,) + factors)), r+2] -= (r+1)*coeff
    return out


def taylor_divide(a, b):
    # Truncated ordinary power series division, independent of the monomial rule.
    ratio = []
    for k, x in enumerate(a):
        ratio.append((x-sum(ratio[k-l]*b[l] for l in range(1, k+1)))/b[0])
    return ratio


def ibp_checks():
    order = 11
    terms = Counter({(0, (), 0): 1})
    expressions = [terms]
    for q in range(1, order+1):
        terms = differentiate_ibp(terms)
        expressions.append(terms)
        check("integration by parts", max(k[-1] for k in terms) == 2*q)
        for (i, factors, power), coefficient in terms.items():
            check("integration by parts", i + sum(factors) == q)
            check("integration by parts", power == q + len(factors))
            check("integration by parts", 0 <= i <= q and power <= 2*q)
            check("integration by parts", coefficient != 0)
    for seed in range(1, 5):
        amp = [F((k+1)**2-seed, k+2) for k in range(order+1)]
        h = [F(2*seed + k, k+1) for k in range(order+1)]
        series = list(amp)
        for q in range(1, order+1):
            ratio = taylor_divide(series, h)
            series = [i*ratio[i] for i in range(1, len(ratio))]
            for scale in (F(1), F(1, 11), F(-1, 7)):
                value = F(0)
                for (i, factors, power), coefficient in expressions[q].items():
                    term = coefficient * amp[i]*factorial(i)
                    for a in factors:
                        term *= h[a]*factorial(a)*scale
                    value += term / (scale*h[0])**power
                check("rescaled IBP", value == series[0]/scale**q)


def moment_checks():
    # Exact character moments on three independent four-point circles.
    roots = (1+0j, 1j, -1+0j, -1j)
    phases = [(1,0,0), (0,1,0), (0,0,1), (1,1,1), (0,1,0), (1,0,0), (1,0,0)]
    points = list(product(range(4), repeat=3))
    characters = [[roots[sum(x*y for x, y in zip(v, m)) % 4] for v in points]
                  for m in phases]
    for i, a in enumerate(characters):
        for j, b in enumerate(characters):
            check("pair orthogonality", sum(x*y.conjugate() for x, y in zip(a, b))
                  == (len(points) if phases[i] == phases[j] else 0))
    degree = max(Counter(phases).values())
    for seed in range(51):
        coeff = [complex((seed+3*i)%7-3, (2*seed+i*i)%9-4) for i in range(len(phases))]
        def square(z):
            return z.real*z.real+z.imag*z.imag
        sums = [sum(c*col for c, col in zip(coeff, row)) for row in zip(*characters)]
        expanded = sum(square(sum(c for c, u in zip(coeff, phases) if u == v))
                       for v in set(phases))
        check("graph moment", sum(map(square, sums)) == len(points)*expanded)
        check("graph moment", expanded <= degree*sum(map(square, coeff)))
    # The pointwise obstruction with an exclusive coordinate for every ray.
    for n in range(1, 13):
        average_numerator = sum(comb(n, k)*(2*k-n)**2 for k in range(n+1))
        check("pointwise obstruction", average_numerator == (1 << n)*n)
        check("pointwise obstruction", n**2*(1 << n) == n*average_numerator)


def symbolic_trace_check():
    # A finite analogue of recording signed arcs in consecutive blocks.
    # Reversals and arbitrary orders are allowed. The label set contains
    # each signed arc once, even when different arc starts give the same word.
    for length in (4, 5, 6):
        words = list(product((0, 1), repeat=length))
        for parent in words:
            for block in (2, 3, 4):
                fragments = [parent[i:i+block] for i in range(length-block+1)]
                pieces = fragments + [p[::-1] for p in fragments]
                def record(child):
                    code = []
                    for k in range(0, length, block):
                        frag = child[k:k+block]
                        idx = next((i for i, part in enumerate(pieces)
                                    if part[:len(frag)] == frag), None)
                        if idx is None:
                            return None
                        code.append(idx)
                    return tuple(code)
                seen = set()
                for child in words:
                    code = record(child)
                    if code is None:
                        continue
                    recover = sum((pieces[i] for i in code), ())[:length]
                    check("signed block coding", recover == child and code not in seen)
                    seen.add(code)
                check("signed block coding", len(seen) <= (2*length)**((length+block-1)//block))


def lift_price_checks():
    # Exponentiated J_i/2 and nonuniform name probabilities. Each admissible
    # lift owns a disjoint collection of names, including some two-label sites.
    prices = (F(1, 13), F(3, 13), F(4, 13), F(5, 13))
    jac = (2, 3, 5, 7)
    decompositions = (((0, 1), (2, 3)), ((0,), (1, 2), (3,)),
                      ((0, 1, 2), (3,)), ((0,), (1,), (2,), (3,)))
    for slots in (1, 2, 3):
        for choices in product(decompositions, repeat=slots):
            all_names = set()
            total = F(0)
            for lift in product(*choices):
                w = F(1)
                majorant = F(1)
                for labels in lift:
                    w /= max(jac[i] for i in labels)
                    majorant *= sum(prices[i]*jac[i]**2 for i in labels)/len(labels)
                weight = F(0)
                for name in product(*lift):
                    check("lift uniqueness", name not in all_names)
                    all_names.add(name)
                    prob = F(1)
                    for i in name:
                        prob *= prices[i]
                    weight += prob
                check("squared lift sum", w*w*majorant <= weight)
                total += w*w*majorant
            check("squared lift sum", 0 < total <= 1)
            check("lift uniqueness", len(all_names) == len(prices)**slots)
    # Jensen with q=1, 3/2, 2, written using integers only in the exponents.
    # The quantities x_i = exp(q s_i) are squares for q=1, cubes for q=3/2,
    # and fourth powers for q=2. Check rational weighted geometric means.
    for q in (F(1), F(3, 2), F(2)):
        for n in range(2, 11):
            for k in range(1, n):
                for i, l in combinations(range(1, 6), 2):
                    x = F(i, 3)**int(2*q)
                    y = F(l, 3)**int(2*q)
                    check("price Jensen", x**k*y**(n-k) <= ((k*x+(n-k)*y)/n)**n)


def budget_checks():
    # Exact examples for the competition of powers. j=m^3 gives j^(1/3)
    # and j^(2/3) as integers. The constants below are trial values, not
    # analytic constants for any particular manifold.
    for beta, cost, a in product((F(0), F(1, 2), F(9, 10), F(99, 100)),
                                 (5, 17, 101, 1009), (1, 20)):
        q = int((cost+a+3)/(1-beta))+1
        for exponent in (23, 24, 26):
            m = 2**exponent
            j = m**3
            logloss = 2*q*(m*m+m+9)+(q+2)**2*(3*exponent+1)
            check("oscillatory budget", (cost-q*(1-beta))*j+logloss <= -a*j)
            check("smooth row tail", -m*m + (q+32)*m < -F(m*m,2))
            logdegree = (8+3*exponent+1)*50*(1+m*m)
            check("degree budget", logdegree < F(j,2))
            for p in (0, 1, 8, 30):
                check("continuum budget", (1+p)*j + logdegree - (p+3)*j <= -j)
    for d, t, k, j in product((3, 4, 11), (1, 6, 13), (1, 9, 30, 300), (101, 419)):
        n = (k*j)//t
        error = F((d+3)*j, 2*n)-F((d+3)*t, 2*k)
        check("strip amplification", 0 <= error < F((d+3)*t, 2*k*n))
    for q in (F(101, 100), F(4, 3), F(3, 2), F(2)):
        for d in (3, 5, 8):
            expansion = F(d-1, 3)
            entropy = (F(1, 2)+(q-1)/4)*expansion
            deficit = expansion/2-entropy/q
            check("deficit test", deficit == expansion*(q-1)/(4*q) > 0)
            epsilon = deficit/5
            k = int((d+5)/(2*(deficit-2*epsilon)))+1
            check("deficit test", 2*k*(deficit-2*epsilon)-d > 5)


def time_average_checks():
    # Product derivative of (U exp(xB))^N at x=0, with the free
    # propagation removed. All computations are rational, including U.
    identity = ((1, 0), (0, 1))
    zero = ((0, 0), (0, 0))

    def add(a, b):
        return tuple(tuple(x+y for x, y in zip(u, v)) for u, v in zip(a, b))

    for num, den in ((1, 2), (2, 3), (3, 5)):
        z = F(num, den)
        x, y = (1-z*z)/(1+z*z), 2*z/(1+z*z)
        u = ((x, -y), (y, x))
        check("unitary cancellation", multiply(transpose(u), u) == identity)
        for a, b in product(range(-1, 2), repeat=2):
            observable = ((a, b+1), (b+1, -a-b))
            power, derivative, total = identity, zero, zero
            for k in range(1, 12):
                step = multiply(transpose(power), multiply(observable, power))
                total = add(total, step)
                derivative = multiply(u, add(multiply(observable, power), derivative))
                power = multiply(u, power)
                normalized_derivative = multiply(transpose(power), derivative)
                check("time average", normalized_derivative == total)
                check("time average", transpose(normalized_derivative) == normalized_derivative)
                for t in (1, 3, 10):
                    check("time average error", F(sum(i*t for i in range(k)), k)
                          == F((k-1)*t, 2) <= F(k*t, 2))

    # Earlier sufficient width and supplementary prices, retained for
    # comparison with the direct linear bound in the spectral-law theorem.
    for d, a, b, rate in product((2, 3, 4, 12), (F(1, 10), F(1), F(3, 2)),
                                  (2, 4), (2, 10)):
        lower = (d-1)*a
        cost = ((2*d-1)*rate+2+(d-1)*b+2)*F(1, 2)
        k = -((-4*(d+3))//lower)
        width = lower/(8*cost*k)
        check("width loss", 4*(d+3) <= k*lower < 4*(d+3)+lower)
        for expansion in (lower, F((d-1)*b), (lower+(d-1)*b)/2):
            entropy = expansion-F(d+3,k)-cost*k*width
            check("width loss", entropy >= F(5,8)*expansion)
            check("linear residual", expansion - F(d-1,2)*width >= entropy)
            check("linear residual",
                  expansion - F(d-1,2)*3*a/4 >= F(5,8)*expansion)

    # Bounded supplemental prices. With probability vector proportional
    # to integers, discard names of mass below 1/M. An unused label is OK.
    for weights in product(range(1, 6), repeat=3):
        masses = [F(n, sum(weights)) for n in weights]
        for cap in range(1, 9):
            kept = [v for v in masses if v >= F(1,cap)]
            rest = [v for v in masses if v < F(1,cap)]
            supplemental = (1-sum(kept)/2)/cap
            prices = [v/2 for v in kept]+[supplemental]*cap
            check("bounded prices", min(prices) >= F(1,2*cap) and sum(prices) == 1)
            # Equivalent to the cross-entropy excess of log 2 or less,
            # when no mass is lost from the retained cores.
            check("bounded prices", all(v <= 2*supplemental for v in rest))


def covered_tuple_checks():
    # Each two-block word at position i has symbols x_i and x_(i+1).
    # The first symbol is specified by the preceding word, the second
    # by the following word, in cyclic order. Each known comparison
    # determines a block uniquely in this example. Repetitions are legal.
    alphabet = range(2)
    for size in (2, 4, 6, 8):
        for weights in product(range(3), repeat=4):
            total = sum(w*w for w in weights)
            if not total:
                continue
            plus = minus = raw = 0
            for symbols in product(alphabet, repeat=size):
                forward = reverse = F(1)
                weight = 1
                for i, x in enumerate(symbols):
                    prev_index = (i-1) % size
                    next_index = (i+1) % size
                    y = symbols[next_index]
                    w = weights[2*x+y]
                    if not w:
                        break
                    prefix = sum(z*z for z in weights[2*x:2*x+2])
                    for target, prob in ((prev_index, F(prefix, total)),
                                         (next_index, F(w*w, prefix))):
                        if target > i:
                            forward *= prob
                        else:
                            reverse *= prob
                    weight *= w
                else:
                    check("two orders", forward*reverse*total**size == weight**2)
                    plus += forward
                    minus += reverse
                    raw += weight
            check("two orders", plus <= 1 and minus <= 1)
            check("covered tuples", raw**2 <= plus*minus*total**size)
            check("covered tuples", raw <= total**(size//2))


def profile_checks():
    # Finite analogues of the higher moment budget, the spectral density
    # inequality and its equality case. Squared amplitudes model cell
    # masses, and the extra mass is singular relative to these cells.
    for p, delta, kappa in product((0, 1, 3, 17), (F(1,17), F(1,2), F(3)), (0, 1)):
        r = int((p+3)/delta)+1
        loss = p+1-kappa*r-(delta-kappa)*r
        check("moment budget", loss == 1+p-r*delta and loss < -2)
    for cells in (1, 2, 3, 5):
        for amplitudes in product(range(4), repeat=cells):
            mass = sum(a*a for a in amplitudes)
            for singular in (0, 1, 3):
                total = mass+singular
                if not total:
                    continue
                affinity_sq = F(sum(amplitudes)**2, cells*total)
                tv = F(singular,total)+sum(abs(F(a*a,total)-F(1,cells))
                                          for a in amplitudes)
                check("spectral law", affinity_sq <= F(mass,total))
                check("spectral law", (affinity_sq == 1) ==
                      (singular == 0 and len(set(amplitudes)) == 1))
                check("profile stability", tv**2 <= 4*(1-affinity_sq))
    # Rescale a hard window for Xi after selecting a center. hbar/h=1/t.
    # This checks the affine identity and endpoints, not a logarithmic limit.
    for t, c, sign in product((F(9,10), F(1), F(11,10)),
                              (F(1,7), F(1,2), F(3)), (-1, 1)):
        h_over_log = F(1,100)
        center = (t*t-1)/(2*h_over_log)
        xi = center+sign*c/2
        energy = 1+2*h_over_log*xi
        check("window rescaling", energy/(t*t)-1 == sign*c*h_over_log/(t*t))


def offset_checks():
    # Nonuniform rational block laws on binary names. Include m > T.
    for length in range(1, 8):
        for size in range(1, 5):
            words = list(product(range(2), repeat=size))
            den = len(words)*(len(words)+1)//2
            q = {w: F(i+1, den) for i, w in enumerate(words)}
            total = 0
            for name in product(range(2), repeat=length):
                probabilities = []
                starts = []
                for shift in range(size):
                    seq = list(range(shift, length-size+1, size))
                    starts.extend(seq)
                    prob = F(1, 2**(length-size*len(seq)))
                    for k in seq:
                        prob *= q[name[k:k+size]]
                    probabilities.append(prob)
                check("block offsets", sorted(starts) == list(range(length-size+1)))
                mean = sum(probabilities)/size
                total += mean
                geometric = F(1)
                for prob in probabilities:
                    geometric *= prob
                check("block offsets", mean**size >= geometric > 0)
            check("block probabilities", total == 1)


def band_checks():
    # We suppress the common Fourier factor 1/(2*pi).
    # The mean distance of two points on [0,n] is n/3.
    # For m equal grid cells the diagonal correction is n/(3*m**2).
    for n, d in product(range(1, 7), (F(1, 4), F(3, 2), F(2), F(17, 3))):
        ell = n/d
        for m in range(1, 9):
            mean = sum(abs(i-j) for i in range(m) for j in range(m))*F(n, m**3)
            check("interval kernel", (mean + F(n, 3*m*m))/d == ell/3)
        # The first moment bound has leading term ell*c**3/36.
        # The angular estimate with theta=b*x is optimized at b=ell/2.
        b = ell/2
        upper_loss = b*ell/36 - b*b/36
        for beta in (F(0), b/2, b, 3*b/2, 2*b):
            check("angular cost", upper_loss-(beta*ell-beta**2)/36
                  == (beta-b)**2/36)
        # Average t**2/12 over -ell/2 < t < ell/2 for the sinc square.
        lower_loss = 2*(ell/2)**3/(3*12*ell)
        check("cubic coefficient", upper_loss == lower_loss == ell**2/144)
        check("cubic coefficient", ell*upper_loss/2 == ell**3/288)
    # First terms in c+t*log|(t-c/2)/(t+c/2)| off the band.
    for t in (F(-7), F(-2, 3), F(2, 3), F(7)):
        q = 1/(2*t)
        check("conjugate kernel", 1-2*t*q == 0)
        check("conjugate kernel", -2*t*q**3/3 == -1/(12*t**2))
        check("conjugate kernel", all(t*q**k > 0 for k in range(5, 14, 2)))


def main():
    geometry_checks()
    ibp_checks()
    moment_checks()
    symbolic_trace_check()
    lift_price_checks()
    budget_checks()
    time_average_checks()
    covered_tuple_checks()
    profile_checks()
    offset_checks()
    band_checks()
    for name, count in sorted(counts.items()):
        print(f"PASS  {name:25} {count:6d}")
    print(f"PASS  {sum(counts.values())} finite checks in {len(counts)} groups")
    print("Scope is finite algebra and examples. No analytic theorem is machine-certified.")


if __name__ == "__main__":
    main()
