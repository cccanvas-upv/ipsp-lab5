"""Physics checks: python -m unittest discover -s tests -p test_physics.py."""

import unittest
from dataclasses import replace

import numpy as np

from programmable_photonics import (
    PUC, SquareMesh, WaveguideModel, ideal_puc, ring_reference,
    ring_settings, splitter_settings,
)


class PhysicsChecks(unittest.TestCase):
    def setUp(self):
        self.mesh = SquareMesh()
        self.model = WaveguideModel()
        self.wl = np.linspace(1.5487, 1.5513, 83)

    def test_puc_is_mzi_unitary_and_reciprocal(self):
        hybrid = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
        for theta in (0, 0.31, np.pi/4, np.pi/2):
            phi = 0.43
            u = ideal_puc(theta, phi)
            np.testing.assert_allclose(u, hybrid @ np.diag(np.exp(1j*np.array([phi+theta, phi-theta]))) @ hybrid, atol=1e-14)
            np.testing.assert_allclose(u.conj().T @ u, np.eye(2), atol=1e-14)
        s = PUC(0.3, phi).scattering(self.wl, self.model)
        np.testing.assert_allclose(s, s.swapaxes(-1, -2), atol=1e-14)

    def test_lossless_mesh_conserves_power_for_arbitrary_program(self):
        rng = np.random.default_rng(42)
        settings = {n: PUC(rng.uniform(.05, .95), rng.uniform(0, 2*np.pi)) for n in self.mesh.names}
        lossless = replace(self.model, loss_db_cm=0, puc_loss_db=0)
        for mesh in (self.mesh, SquareMesh(2, 2)):
            # Also check a mesh with an interior four-way vertex.
            program = {n: settings.get(n, PUC(.37, .23)) for n in mesh.names}
            s = mesh.scattering(self.wl[:7], program, lossless)
            np.testing.assert_allclose(s, s.swapaxes(-1, -2), atol=2e-13)
            identity = np.broadcast_to(np.eye(len(mesh.external_ports)), s.shape)
            np.testing.assert_allclose(s.conj().swapaxes(-1, -2) @ s, identity, atol=2e-13)

    def test_same_mesh_splitter_has_two_expected_outputs(self):
        k = .37
        lossless = replace(self.model, loss_db_cm=0, puc_loss_db=0)
        fields = self.mesh.solve(self.wl, splitter_settings(k), lossless)
        np.testing.assert_allclose(abs(fields["h1_0:b0"])**2, 1-k, atol=1e-14)
        np.testing.assert_allclose(abs(fields["h0_1:b1"])**2, k, atol=1e-14)
        np.testing.assert_allclose(sum(abs(fields[p])**2 for p in self.mesh.external_ports), 1, atol=1e-14)

    def test_feedback_matches_independent_ring_reference_with_phase(self):
        for k in (.02, .13, .6):
            settings = ring_settings(k, .72)
            fields = self.mesh.solve(self.wl, settings, self.model)
            np.testing.assert_allclose(fields["h1_0:b0"], ring_reference(self.wl, settings, self.model), atol=2e-13)
            total = sum(abs(fields[p])**2 for p in self.mesh.external_ports)
            self.assertTrue(np.all(total <= 1 + 1e-12))

    def test_critical_coupling_and_resonance_shift(self):
        m = self.model
        a = 10 ** (-4*m.unit_loss_db / 20)
        kcrit = 1-a*a
        phase = (-2*np.pi*m.neff_ref*(4*m.length_um)/m.wl_ref_um) % (2*np.pi)
        fields = self.mesh.solve(m.wl_ref_um, ring_settings(kcrit, phase), m)
        self.assertLess(float(abs(fields["h1_0:b0"])**2), 1e-20)
        delta_phi = np.pi/2
        # Constant-ng first-order dispersion gives this exact shifted wavelength.
        shifted_wl = 1 / (1/m.wl_ref_um - delta_phi/(2*np.pi*m.ng*4*m.length_um))
        shifted = self.mesh.solve(shifted_wl, ring_settings(kcrit, phase+delta_phi), m)
        self.assertLess(float(abs(shifted["h1_0:b0"])**2), 1e-20)
        ideal = replace(m, loss_db_cm=0, puc_loss_db=0)
        response = self.mesh.solve(self.wl, ring_settings(.23, phase), ideal)
        np.testing.assert_allclose(abs(response["h1_0:b0"])**2, 1, atol=1e-12)

    def test_ring_disappears_when_feedback_route_is_opened(self):
        settings = ring_settings(.15, .41)
        settings["h0_0"] = PUC(1)
        fields = self.mesh.solve(self.wl, settings, self.model)
        np.testing.assert_allclose(fields["h1_0:b0"], PUC(.15).transfer(self.wl, self.model)[..., 0, 0], atol=1e-14)

    def test_invalid_controls_and_wavelengths_are_rejected(self):
        for k in (-.1, 1.01, np.nan):
            with self.assertRaises(ValueError):
                PUC(k)
        with self.assertRaises(ValueError):
            self.model.factor(0)
        with self.assertRaises(ValueError):
            self.mesh.solve(self.wl, {"typo": PUC()}, self.model)
        with self.assertRaises(ValueError):
            self.mesh.solve(self.wl, {}, self.model, input_port="h1_0:a1")


if __name__ == "__main__":
    unittest.main()
