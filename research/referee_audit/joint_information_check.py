"""Synthetic-only mathematical checks for the conditional GWTC harmonic tilt.

No catalog, frozen protocol, external dependency or prospective holdout is read.
Run: python research/referee_audit/joint_information_check.py
"""
import math
import unittest


def tilt_scores_and_information(x, q, a, b, k):
    """Return model probabilities, centered (a,b,k) scores and one-event information."""
    if len(x) != len(q) or not x or any(w < 0 for w in q) or sum(q) <= 0:
        raise ValueError("Require matched nonempty grid and nonnegative nonzero weights")
    g = []
    log_weight = []
    for xx, qq in zip(x, q):
        c, s = math.cos(k * xx), math.sin(k * xx)
        h = -a * xx * s + b * xx * c
        g.append((c, s, h))
        log_weight.append(math.log(qq) + a * c + b * s if qq > 0 else -math.inf)
    m = max(log_weight)
    unnormalized = [math.exp(z - m) if z != -math.inf else 0.0 for z in log_weight]
    zsum = sum(unnormalized)
    probs = [w / zsum for w in unnormalized]
    means = [sum(p * v[j] for p, v in zip(probs, g)) for j in range(3)]
    scores = [tuple(v[j] - means[j] for j in range(3)) for v in g]
    info = [[sum(p * v[i] * v[j] for p, v in zip(probs, scores))
             for j in range(3)] for i in range(3)]
    return probs, scores, info


def recurrence_ratio(k):
    if k <= 0:
        raise ValueError("k must be positive")
    return math.exp(2 * math.pi / k)


def transform_frequency_regions(regions):
    """Preserve disconnected components: each [k_low,k_high] maps to an interval."""
    result = []
    for lo, hi in regions:
        if lo <= 0 or hi < lo:
            raise ValueError("Invalid positive frequency interval")
        result.append((recurrence_ratio(hi), recurrence_ratio(lo)))
    return sorted(result)


def phase_gradient(a, b):
    amplitude_sq = a * a + b * b
    if amplitude_sq == 0:
        raise ValueError("Phase unidentified at zero amplitude")
    return (b / amplitude_sq, -a / amplitude_sq)


class JointInformationTests(unittest.TestCase):
    def setUp(self):
        self.x = [-1.0, -0.2, 0.25, 0.8, 1.5]
        self.q = [0.7, 1.0, 2.0, 1.2, 0.8]

    def test_frequency_unidentified_at_zero_amplitude(self):
        _, scores, info = tilt_scores_and_information(self.x, self.q, 0., 0., 9.7)
        self.assertTrue(all(row[2] == 0 for row in scores))
        self.assertTrue(all(info[2][j] == info[j][2] == 0 for j in range(3)))

    def test_joint_score_is_centered_and_information_psd(self):
        probs, scores, info = tilt_scores_and_information(self.x, self.q, .2, -.1, 9.7)
        for j in range(3):
            self.assertAlmostEqual(sum(p * row[j] for p, row in zip(probs, scores)), 0, places=12)
            for i in range(3):
                self.assertAlmostEqual(info[i][j], info[j][i], places=12)
        for direction in [(1., 0., 0.), (0., 1., 0.), (0., 0., 1.),
                          (1., -2., 3.), (.1, 1., -.7)]:
            quad = sum(direction[i] * info[i][j] * direction[j]
                       for i in range(3) for j in range(3))
            self.assertGreaterEqual(quad, -1e-12)

    def test_exact_log_likelihood_score_by_finite_differences(self):
        a, b, k, idx, eps = .2, -.1, 9.7, 2, 1e-6

        def log_probability(aa, bb, kk):
            probabilities, _, _ = tilt_scores_and_information(self.x, self.q, aa, bb, kk)
            return math.log(probabilities[idx])

        _, scores, _ = tilt_scores_and_information(self.x, self.q, a, b, k)
        for j, changes in enumerate([(eps, 0, 0), (0, eps, 0), (0, 0, eps)]):
            d = changes
            forward = log_probability(a + d[0], b + d[1], k + d[2])
            backward = log_probability(a - d[0], b - d[1], k - d[2])
            self.assertAlmostEqual((forward - backward) / (2 * eps), scores[idx][j], places=7)

    def test_disconnected_confidence_region_image(self):
        regions = transform_frequency_regions([(7., 7.5), (9.5, 11.95)])
        self.assertEqual(len(regions), 2)
        self.assertAlmostEqual(regions[0][0], 1.691794103354019)
        self.assertAlmostEqual(regions[0][1], 1.9374795494586348)
        self.assertAlmostEqual(regions[1][0], 2.3111795940138995)
        self.assertAlmostEqual(regions[1][1], 2.453701991420671)
        self.assertAlmostEqual(recurrence_ratio(9.7), 1.911237738099027)

    def test_phase_unidentified_at_zero(self):
        with self.assertRaises(ValueError):
            phase_gradient(0., 0.)
        self.assertEqual(phase_gradient(1., 0.), (0., -1.))


if __name__ == "__main__":
    unittest.main()
