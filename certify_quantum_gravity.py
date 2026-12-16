"""Offline checks for the finite-probe noise thresholds in PROOF.md."""

import json
import os
from itertools import combinations, product
from pathlib import Path

for variable in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[variable] = '1'

import sympy as sp

import clarabel
import cvxpy as cp
import numpy as np
from scipy.integrate import quad



def check(condition, detail="failed inequality"):
    if not condition:
        raise ArithmeticError(detail)


def zero(expression):
    if isinstance(expression, sp.MatrixBase):
        for entry in expression:
            zero(entry)
    elif sp.simplify(expression) != 0:
        raise ArithmeticError(expression)


def local_algebra():
    width, local, hbar, weight, cost, resolution = sp.symbols(
        's a h w q r', positive=True)
    shear, center = sp.symbols('f c', real=True)
    zero(1 / local - 1 / width - 1 / (width * local / (width - local)))
    zero(local + local**2 / (width - local) - width * local / (width - local))
    zero(weight*hbar**2/(4*resolution) + resolution*(cost+weight*(shear-center)**2)
         - hbar*sp.sqrt(weight*cost) - resolution*weight*(shear-center)**2
         - (hbar*sp.sqrt(weight)/(2*sp.sqrt(resolution))
            - sp.sqrt(resolution*cost))**2)
    displacement, midpoint, difference = sp.symbols('y m d', real=True)
    zero(((displacement-midpoint-difference/2)**2
          + (displacement-midpoint+difference/2)**2)/(4*resolution)
         - (displacement-midpoint)**2/(2*resolution) - difference**2/(8*resolution))
    mass, distance, newton, first, second = sp.symbols('M D G x z', positive=True)
    potential = -newton*mass**2/sp.sqrt(distance**2+(first-second)**2)
    frequency = sp.symbols('omega', real=True)
    density = sp.exp(-displacement**2/(2*resolution))/sp.sqrt(2*sp.pi*resolution)
    transform = sp.integrate(density*sp.exp(sp.I*frequency*displacement),
                             (displacement, -sp.oo, sp.oo))
    zero(transform - sp.exp(-resolution*frequency**2/2))
    zero(transform.subs(frequency, 0) - 1)
    zero(difference**2/(8*resolution) - (hbar/2)**2*difference**2/(2*hbar**2*resolution))
    zero(sp.diff(potential, first, 2).subs({first: 0, second: 0})
         - newton*mass**2/distance**3)
    optimum = hbar*sp.sqrt(weight/cost)/2
    zero(hbar*sp.sqrt(weight*cost)*(1+optimum/width)
         - hbar**2*weight/(4*width) - optimum**2*cost/width - hbar*sp.sqrt(weight*cost))
    momentum = (shear**2+hbar**2/4)/local
    zero(weight*(momentum-2*center*shear+center**2*local)
         - weight*(shear-center*local)**2/local - weight*hbar**2/(4*local))
    zero(sp.diff(potential, first, second).subs({first: 0, second: 0})
         + newton*mass**2/distance**3)


def protocol(coupling, feedback, resolution, hbar):
    residual = coupling-feedback
    return hbar**2*resolution.inv()/4 + residual*resolution*residual.T


def exact_examples():
    coupling = sp.Matrix([[2, 1, -2], [1, 0, 3], [-2, 3, -1]])
    weight = sp.Matrix([[3, 1, 0], [1, 4, -1], [0, -1, 2]])
    check(weight.is_positive_definite)
    feedback = sp.diag(*[(weight*coupling)[index,index]/weight[index,index]
                         for index in range(3)])
    residual = coupling-feedback
    costs = (residual.T*weight*residual).diagonal()
    resolution = sp.diag(*[sp.sqrt(weight[index,index]/costs[index])/2
                           for index in range(3)])
    noise = protocol(coupling, feedback, resolution, 1)
    zero((weight*noise).trace()-sum(sp.sqrt(weight[index,index]*costs[index])
                                    for index in range(3)))
    widths = sp.diag(1, 2, 5)
    tilt = coupling + residual*resolution*widths.inv()
    row = (-tilt).row_join(sp.eye(3))
    witness = row.T*weight*row
    transform = sp.eye(3).col_join(coupling)
    probe = transform*widths*transform.T + sp.diag(sp.zeros(3), widths.inv()/4 + noise)
    local_bound = 0
    for site in range(3):
        indices = [site, site+3]
        block = witness.extract(indices, indices)
        factor = 1 + resolution[site, site]/widths[site, site]
        zero(block.det() - weight[site, site]*costs[site]*factor**2)
        local_bound += factor*sp.sqrt(weight[site, site]*costs[site])
    zero((witness*probe).trace() - local_bound)
    first = sp.Matrix(sp.symbols('u:3'))
    second = sp.Matrix(sp.symbols('v:3'))
    zero((first-second).T*(feedback+residual)*(first+second)
         - first.T*coupling*first + second.T*coupling*second)
    local = (widths.inv()+resolution.inv()).inv()
    cross = coupling*widths-feedback*local
    zero(widths.inv()/4+coupling*widths*coupling.T+noise
         - feedback*local*feedback.T-local.inv()/4
         - cross*(widths-local).inv()*cross.T)
    left, right, gain, hbar = sp.symbols('A B g h', positive=True)
    corr = sp.symbols('C', real=True)
    paired = protocol(sp.Matrix([[0, gain], [gain, 0]]),
                      sp.diag(-gain*corr/right, -gain*corr/left),
                      sp.diag(right, left)/(2*gain**2), hbar)
    zero((paired-sp.Matrix([[left, corr], [corr, right]])).subs(
        hbar**2, (left*right-corr**2)/gain**2))
    check(sp.Rational(4, 3) < sp.sqrt(2))
    for count in range(2, 16):
        maximum = (count**2)//4
        relative = sp.sqrt(sp.Rational(maximum, count-1))
        common = (count-1)*relative
        diagonal = ((count-1)*relative+common)/count
        check((diagonal < sp.sqrt(count-1)) if count % 2
                else (diagonal == sp.sqrt(count-1)))
        for size in range(1, count):
            corr = (common-relative)/count
            zero((relative+size*corr)*(relative+(count-size)*corr)
                 - size*(count-size)*corr**2 - maximum)
            check(maximum >= size*(count-size))


def edge_cases():
    scale = sp.symbols('t', positive=True)
    pair = sp.Matrix([[0, -1], [-1, 0]])
    asymmetric = protocol(pair, sp.zeros(2), sp.diag(scale, 1/scale), 1)
    zero(sp.limit(asymmetric[0, 0], scale, sp.oo))
    check(sp.limit(asymmetric[1, 1], scale, sp.oo) == sp.oo)
    zero(protocol(sp.diag(3, -2), sp.diag(3, -2), sp.eye(2)*scale, 1)
         .applyfunc(lambda entry: sp.limit(entry, scale, sp.oo)))
    signs = sp.diag(1, -1)
    cut_term = sp.I*(signs*pair-pair*signs)/2
    zero(cut_term.det()+1)
    zero((sp.eye(2)+cut_term).det())
    zero((sp.eye(2)/2+cut_term).det()+sp.Rational(3, 4))
    triangle = sp.ones(3)-sp.eye(3)
    optimal = protocol(triangle, sp.zeros(3), sp.eye(3)/(2*sp.sqrt(2)), 1)
    zero(optimal.trace()-3*sp.sqrt(2))
    check((sp.eye(3)+sp.ones(3)/3).trace() < optimal.trace())


def numerical_checks():
    generator = np.random.default_rng(40004)
    for count in range(2, 10):
        identity = np.eye(count)
        coupling = np.ones_like(identity)-identity
        relative = np.sqrt((count**2//4)/(count-1))
        noise = relative*(identity+(count-2)*np.ones_like(identity)/count)
        for size in range(1, count//2+1):
            for cut in combinations(range(count), size):
                signs = identity.copy()
                signs[cut, cut] = -1
                commutator = 0.5j*(signs@coupling-coupling@signs)
                check(np.linalg.eigvalsh(noise+commutator).min() > -1e-10)
        for trial in range(20):
            raw = generator.normal(size=(count, count))
            weight = raw.T@raw+identity
            raw = generator.normal(size=(count, count))
            shear = raw+raw.T
            diagonal = np.diag(weight)
            residual = shear-np.diag(np.diag(weight@shear)/diagonal)
            costs = np.diag(residual.T@weight@residual)
            optimum = np.sqrt(diagonal/costs)/2
            bound = np.sqrt(diagonal*costs).sum()
            for scale in (1, np.exp(generator.normal(size=count))):
                resolution = np.diag(scale*optimum)
                added = np.linalg.inv(resolution)/4+residual@resolution@residual.T
                value = np.trace(weight@added)
                check(value >= bound-1e-9)
                if np.isscalar(scale):
                    np.testing.assert_allclose(value, bound, rtol=1e-12)


def solve(cost, constraints, tolerance, **options):
    problem = cp.Problem(cp.Minimize(cost), constraints)
    value = problem.solve(solver='CLARABEL', tol_gap_abs=tolerance, tol_gap_rel=tolerance,
                          tol_feas=tolerance, max_iter=300, max_threads=1, **options)
    check(problem.status == cp.OPTIMAL, problem.status)
    return value


def cuts(count):
    for tail in product([1, -1], repeat=count - 1):
        if -1 in tail:
            yield np.array((1, *tail))


def cut_sdp(count):
    coupling = np.ones((count, count)) - np.eye(count)
    noise = cp.Variable((count, count), symmetric=True)
    terms = []
    for signs in cuts(count):
        flip = np.diag(signs)
        terms.append((flip @ coupling - coupling @ flip) / 2)
    constraints = [cp.bmat([[noise, -term], [term, noise]]) >> 0 for term in terms]
    factor = 100 if count == 3 else count
    objective = solve(factor * cp.trace(noise) / count, constraints, 1e-11,
                              chordal_decomposition_enable=False, equilibrate_enable=False,
                              static_regularization_enable=False, dynamic_regularization_enable=False,
                              max_step_fraction=.99 if count == 6 else .98)
    value = objective / factor
    target = 2 * np.sqrt((count - 1) * (count**2 // 4)) / count
    margin = min(np.linalg.eigvalsh(noise.value + 1j * term)[0] for term in terms)
    error = abs(value - target)
    raw = dict(cuts=len(terms), mean=float(value), error=float(error), margin=float(margin))
    check(len(terms) == 2**(count-1)-1)
    check(error < 1e-10 and margin > -1e-10, (value, target, margin))
    common = np.ones(count) / np.sqrt(count)
    projector = np.outer(common, common)
    relative, uniform = cp.Variable(), cp.Variable()
    averaged = relative * (np.eye(count) - projector) + uniform * projector
    cones = []
    for term in terms:
        strength = np.linalg.norm(term @ common)
        cones.append(cp.SOC(relative + uniform, cp.hstack([relative - uniform, 2 * strength])))
    value = solve(cp.trace(averaged) / count, cones, 1e-11)
    margin = min(np.linalg.eigvalsh(averaged.value + 1j * term)[0] for term in terms)
    error = abs(value - target)
    check(error < 1e-10 and margin > -1e-10, (value, target, margin))
    raw.update(twirled_mean=float(value), twirled_error=float(error), twirled_margin=float(margin))
    return raw


def weighted_sdp(rng, count, isolated):
    raw = rng.normal(size=(count, count))
    coupling = (raw + raw.T) / 2
    if isolated:
        coupling[-1, :-1] = coupling[:-1, -1] = 0
    raw = rng.normal(size=(count, count))
    weight = raw.T @ raw / count + 0.4 * np.eye(count)
    widths = np.diag(rng.uniform(0.4, 2, count))
    hbar = rng.uniform(0.5, 2)
    noise = cp.Variable((count, count), symmetric=True)
    position, cross, momentum = [cp.Variable(count) for _ in range(3)]
    local = cp.bmat([[cp.diag(position), cp.diag(cross)], [cp.diag(cross), cp.diag(momentum)]])
    baseline = hbar**2 / 4 * np.linalg.inv(widths) + coupling @ widths @ coupling
    output = cp.bmat([[widths, widths @ coupling], [coupling @ widths, baseline + noise]])
    constraints = [output - local >> 0]
    for site in range(count):
        constraints.append(cp.SOC(position[site] + momentum[site], cp.hstack(
            [position[site] - momentum[site], 2 * cross[site], hbar])))
    value = solve(cp.trace(weight @ noise), constraints, 2e-10)
    diagonal = np.diag(weight)
    residual = coupling - np.diag(np.diag(weight @ coupling) / diagonal)
    costs = np.diag(residual.T @ weight @ residual)
    expected = hbar * np.sqrt(diagonal * costs).sum()
    error = abs(value - expected) / max(1, expected)
    margin = min(np.linalg.eigvalsh(output.value - local.value)[0],
                 np.min(position.value * momentum.value - cross.value**2 - hbar**2 / 4))
    check(error < 1e-8 and margin > -1e-8, (count, value, expected, margin))
    return dict(sites=count, isolated=isolated, value=float(value), prediction=float(expected),
                scaled_error=float(error), margin=float(margin))


def channel(count, gain, hbar):
    identity = np.eye(count)
    ones = np.ones_like(identity)
    coupling = gain * (ones - count * identity)
    scale = hbar * abs(gain) * np.sqrt((count**2 // 4) / (count - 1))
    target = scale * (identity + (count - 2) * ones / count)
    if count == 3:
        check(np.trace(target) < 3 * hbar * abs(gain) * np.sqrt(2), target)
    checked = 0
    for signs in cuts(count):
        checked += 1
        groups = np.column_stack([signs == 1, signs == -1]).astype(float)
        groups /= np.linalg.norm(groups, axis=0)
        block = groups.T @ target @ groups
        cross_gain = (groups.T @ coupling @ groups)[0, 1]
        boundary = block * (hbar * abs(cross_gain) / np.sqrt(np.linalg.det(block)))
        reverse = np.diag(boundary)[::-1]
        variances = reverse / (2 * cross_gain**2)
        phase = np.diag(-cross_gain * boundary[0, 1] / reverse)
        feedback = np.array([[0, cross_gain], [cross_gain, 0]]) - phase
        within = coupling * (signs[:, None] == signs)
        np.testing.assert_allclose(within + groups @ (phase + feedback) @ groups.T, coupling, atol=1e-13, rtol=0)
        extra = groups @ (block - boundary) @ groups.T + scale * (identity - groups @ groups.T)
        check(np.linalg.eigvalsh(extra)[0] > -1e-12, extra)
        added = np.diag(hbar**2 / (4 * variances)) + (feedback * variances) @ feedback.T
        np.testing.assert_allclose(groups @ added @ groups.T + extra, target, atol=1e-12, rtol=0)
    return checked


def kernel(rng):
    hbar = 1.7
    coupling = np.array([[1., -.8, .4], [-.8, .3, -.7], [.4, -.7, -.2]])
    phase = np.diag([.2, -.6, .1])
    feedback = coupling - phase
    variances = np.array([.23, .9, 1.4])
    noise = np.diag(hbar**2 / (4 * variances)) + (feedback * variances) @ feedback.T
    left, right = rng.normal(size=(2, 3))
    delta = left - right
    result = np.exp(.5j * (left @ phase @ left - right @ phase @ right) / hbar)
    for first, second, variance, freq in zip(left, right, variances, delta @ feedback / hbar):
        def integrand(record):
            exponent = -((record - first)**2 + (record - second)**2) / (4 * variance)
            return np.exp(exponent + 1j * freq * record) / np.sqrt(2 * np.pi * variance)
        result *= quad(integrand, -np.inf, np.inf, complex_func=True, epsabs=1e-13, epsrel=1e-13)[0]
    expected = np.exp(.5j * (left @ coupling @ left - right @ coupling @ right) / hbar
                      - delta @ noise @ delta / (2 * hbar**2))
    return abs(result - expected)


def main():
    local_algebra()
    exact_examples()
    edge_cases()
    numerical_checks()
    generator = np.random.default_rng(410004)
    optima = {}
    reconstructions = 0
    for size in range(3, 7):
        optima[str(size)] = cut_sdp(size)
        for gain in (-.73, 1.21):
            reconstructions += channel(size, gain, 1.6)
    check(reconstructions == 112)
    weighted = [weighted_sdp(generator, size, trial == 0)
                for size in range(2, 7) for trial in range(5)]
    errors = [kernel(generator) for trial in range(32)]
    check(all(error < 1e-14 for error in errors), errors)
    report = dict(cut_optima=optima, signed_reconstructions=reconstructions,
                  weighted=weighted, seed=410004, protocol_seed=40004,
                  kernel_samples=len(errors), kernel_max_error=float(max(errors)),
                  symbolic_checks='passed', parity_sites=list(range(2, 16)))
    destination = Path(__file__).resolve().parent / 'results' / 'certificate.json'
    destination.parent.mkdir(exist_ok=True)
    destination.write_text(json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + '\n',
                           encoding='utf-8')
    print('ALL CHECKS PASSED')


if __name__ == '__main__':
    main()

