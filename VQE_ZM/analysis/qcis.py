"""Noiseless evaluation of the recorded Example 1 circuits in physical wire order."""
from functools import lru_cache
import numpy as np

GEOMETRIES = ('untreated_IS', 'untreated_TS', 'treated_IS', 'treated_TS')
WIRE = {'Q58': 0, 'Q64': 1, 'Q59': 2, 'Q65': 3}
RAILS = [1, 2, 4, 8]
PAIR = {'left': 0, 'positive': 0, 'negative': 0, 'odd': 1, 'right': 2}


@lru_cache(maxsize=None)
def simulate(qcis):
    """Use qubit Q58 as the least significant bit. Global phases cancel."""
    index = np.arange(16)
    psi = np.zeros(16, complex)
    psi[0] = 1
    measurements = []
    for line in qcis.strip().splitlines():
        op, target, *args = line.split()
        mask = 1 << WIRE[target]
        if op == 'M':
            measurements.append(target)
            continue
        if measurements:
            raise ValueError('Gate after measurement')
        if op == 'CZ':
            both_on = ((index & mask) != 0) & ((index & (1 << WIRE[args[0]])) != 0)
            psi[both_on] *= -1
        elif op == 'RZ':
            psi[index & mask != 0] *= np.exp(1j * float(args[0]))
        elif op in ('X2P', 'X2M'):
            sign = 1 if op == 'X2P' else -1
            psi = (psi - sign * 1j * psi[index ^ mask]) / np.sqrt(2)
        else:
            raise ValueError(f'Unknown instruction {op}')
    if measurements != ['Q65', 'Q59', 'Q64', 'Q58']:
        raise ValueError('Unexpected measurement order')
    return np.abs(psi) ** 2


def design(angles, basis):
    """Ideal probabilities of the circuit specified by the record label."""
    alpha, beta = angles
    amplitudes = np.array([1., np.cos(alpha), np.sin(alpha) * np.cos(beta),
                           np.sin(alpha) * np.sin(beta)]) / np.sqrt(2)
    if basis == 'negative':
        amplitudes[0] *= -1
    if basis != 'Z':
        i = PAIR[basis]
        x, y = amplitudes[i:i+2]
        amplitudes[i:i+2] = np.array([x + y, y - x]) / np.sqrt(2)
    probabilities = np.zeros(16)
    probabilities[RAILS] = amplitudes ** 2
    return probabilities


def energy(matrix, prob):
    """Apply the same 2 by 2 estimator to either set of basis probabilities."""
    def diff(basis, i):
        return prob[basis][i] - prob[basis][i+1]
    z = prob['Z']
    tail = z[1:].sum()
    if 'positive' in prob:
        c12 = (diff('positive', 0) - diff('negative', 0)) / 2
    else:
        c12 = diff('left', 0)
    c23 = diff('odd', 1)
    c34 = diff('right', 2)
    m12 = matrix[0, 1] * c12 / (2 * np.sqrt(z[0] * tail))
    m22 = (np.diag(matrix)[1:] @ z[1:] + matrix[1, 2] * c23 + matrix[2, 3] * c34) / tail
    return float(np.linalg.eigvalsh([[matrix[0, 0], m12], [m12, m22]])[0])


def phase_angles(qcis):
    """Read both repeated RZ pairs from these positive/negative circuits."""
    rotations = []
    for line in qcis.strip().splitlines():
        if line.startswith('RZ '):
            _, wire, angle = line.split()
            if abs(float(angle)) < 1.4:
                rotations.append((wire, float(angle)))
    if [r[0] for r in rotations] != ['Q58','Q64','Q64','Q59','Q59','Q65','Q58','Q64']:
        raise ValueError('Unexpected structure in phase-pair QCIS')
    values = np.array([r[1] for r in rotations])
    np.testing.assert_allclose(values[::2], values[1::2], atol=1e-12, rtol=0)
    return values[[2, 4]]


