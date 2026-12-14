"""Small reciprocal waveguide-mesh model for IPSP Laboratory 5.

Lengths and wavelengths: um. Propagation loss: dB/cm. PUC excess loss: dB.
Only NumPy and Matplotlib are required. No layout or FEM calculation is used.
"""

from dataclasses import dataclass

import numpy as np


def ideal_puc(theta, phi=0.0):
    """Phase-referenced MZI: U = exp(i phi) H diag(exp(+-i theta)) H.

    theta controls cross POWER coupling, kappa = sin(theta)**2.
    phi is common phase; theta and phi are scalar control settings in radians.
    """
    if not np.all(np.isfinite([theta, phi])):
        raise ValueError("PUC phases must be finite.")
    c, s = np.cos(theta), 1j * np.sin(theta)
    return np.exp(1j * phi) * np.array([[c, s], [s, c]])


@dataclass(frozen=True)
class WaveguideModel:
    length_um: float = 250.0  # one basic unit length, INCLUDING its PUC
    neff_ref: float = 2.4
    ng: float = 4.2
    wl_ref_um: float = 1.55
    loss_db_cm: float = 2.0
    puc_loss_db: float = 0.1

    def __post_init__(self):
        values = list(vars(self).values())
        if not np.all(np.isfinite(values)):
            raise ValueError("Model parameters must be finite.")
        if min(self.length_um, self.neff_ref, self.ng, self.wl_ref_um) <= 0:
            raise ValueError("Lengths and indices must be positive.")
        if min(self.loss_db_cm, self.puc_loss_db) < 0:
            raise ValueError("Losses must be nonnegative.")

    @property
    def unit_loss_db(self):
        return self.loss_db_cm * self.length_um / 1e4 + self.puc_loss_db

    def factor(self, wl_um):
        """Field transmission for one BUL, with first-order neff dispersion."""
        wl = np.asarray(wl_um, dtype=float)
        if np.any(~np.isfinite(wl)) or np.any(wl <= 0):
            raise ValueError("Wavelengths must be positive and finite.")
        neff = self.neff_ref + (self.neff_ref - self.ng) * (wl - self.wl_ref_um) / self.wl_ref_um
        return 10 ** (-self.unit_loss_db / 20) * np.exp(2j * np.pi * neff * self.length_um / wl)


@dataclass(frozen=True)
class PUC:
    kappa: float = 1.0  # parked in cross, not an isolated closed loop
    phi: float = 0.0

    def __post_init__(self):
        if not np.isfinite(self.kappa) or not 0 <= self.kappa <= 1:
            raise ValueError("kappa is a POWER coupling ratio between 0 and 1.")
        if not np.isfinite(self.phi):
            raise ValueError("phi must be finite, in radians.")

    @property
    def theta(self):
        return np.arcsin(np.sqrt(self.kappa))

    def transfer(self, wl_um, model):
        return model.factor(wl_um)[..., None, None] * ideal_puc(self.theta, self.phi)

    def scattering(self, wl_um, model):
        """Order a0,a1,b0,b1. Reciprocal reverse transfer is U.T, NOT U.H."""
        u = self.transfer(wl_um, model)
        s = np.zeros(u.shape[:-2] + (4, 4), dtype=complex)
        s[..., 2:, :2] = u
        s[..., :2, 2:] = np.swapaxes(u, -1, -2)
        return s


@dataclass
class SquareMesh:
    rows: int = 1
    cols: int = 2

    def __post_init__(self):
        if any(isinstance(v, bool) or not isinstance(v, int) or v < 1 for v in (self.rows, self.cols)):
            raise ValueError("rows and cols must be positive integers.")
        # h: A west, B east; rail 0 north, rail 1 south.
        # v: A south, B north; rail 0 east, rail 1 west.
        self.positions = {}
        for r in range(self.rows + 1):
            for c in range(self.cols):
                self.positions[f"h{r}_{c}"] = (c + 0.5, r, "h")
        for r in range(self.rows):
            for c in range(self.cols + 1):
                self.positions[f"v{r}_{c}"] = (c, r + 0.5, "v")
        self.names = tuple(self.positions)
        self.ports = tuple(f"{name}:{p}" for name in self.names for p in ("a0", "a1", "b0", "b1"))
        self.connections = []
        for r in range(self.rows):
            for c in range(self.cols):
                bottom, top = f"h{r}_{c}", f"h{r + 1}_{c}"
                left, right = f"v{r}_{c}", f"v{r}_{c + 1}"
                self.connections.extend([
                    (f"{bottom}:a0", f"{left}:a0"),
                    (f"{bottom}:b0", f"{right}:a1"),
                    (f"{right}:b1", f"{top}:b1"),
                    (f"{top}:a1", f"{left}:b0"),
                ])
        flat = [p for pair in self.connections for p in pair]
        if len(set(flat)) != len(flat):
            raise ValueError("An internal port cannot have two connections.")
        self.external_ports = tuple(p for p in self.ports if p not in set(flat))

    def _solve(self, wl_um, settings, model, sources):
        unknown = set(settings) - set(self.names)
        if unknown:
            raise ValueError(f"Unknown PUCs: {sorted(unknown)}")
        if not sources or any(p not in self.external_ports for p in sources):
            raise ValueError("Sources must be external mesh ports.")
        wl = np.asarray(wl_um, dtype=float)
        count = len(self.ports)
        s = np.zeros(wl.shape + (count, count), dtype=complex)
        for j, name in enumerate(self.names):
            s[..., 4*j:4*j+4, 4*j:4*j+4] = settings.get(name, PUC()).scattering(wl, model)
        index = {p: j for j, p in enumerate(self.ports)}
        internal = np.array([index[p] for pair in self.connections for p in pair])
        # Connections are paired, so P simply swaps adjacent port rows.
        partner = np.arange(len(internal)).reshape(-1, 2)[:, ::-1].ravel()
        source_indices = [index[p] for p in sources]
        sii = s[..., internal[:, None], internal]
        sie = s[..., internal[:, None], source_indices]
        # a_i = P b_i; b = S a. Solve (I - P S_ii) a_i = P S_ie a_e.
        system = np.eye(len(internal)) - sii[..., partner, :]
        rhs = sie[..., partner, :]
        try:
            incoming_internal = np.linalg.solve(system, rhs)
        except np.linalg.LinAlgError as error:
            raise ValueError(
                "Singular feedback system: check for isolated, exactly lossless resonant loops. "
                "Park unused routes to external ports or include physical loss."
            ) from error
        incoming = np.zeros(wl.shape + (count, len(sources)), dtype=complex)
        incoming[..., internal, :] = incoming_internal
        for j, port_index in enumerate(source_indices):
            incoming[..., port_index, j] = 1.0
        return s @ incoming

    def solve(self, wl_um, settings, model, input_port="h1_0:a0"):
        """Outgoing fields at ALL ports for one unit-power external input.

        Other external inputs are zero (matched terminations). Internal port
        powers can exceed 1 in a resonator; they are not external outputs.
        """
        waves = self._solve(wl_um, settings, model, [input_port])[..., 0]
        return {p: waves[..., j] for j, p in enumerate(self.ports)}

    def scattering(self, wl_um, settings, model):
        """External S matrix in external_ports order (output row, input column)."""
        waves = self._solve(wl_um, settings, model, self.external_ports)
        indices = [self.ports.index(p) for p in self.external_ports]
        return waves[..., indices, :]


def splitter_settings(kappa=0.5):
    """Two-square mesh: h1_0 is adjustable; all other PUCs drain in cross."""
    return {"h1_0": PUC(kappa)}


def ring_settings(kappa=0.1, tuning_phase=0.0):
    """Same fixed mesh, left face closed by three bar-state PUCs."""
    return {
        "h1_0": PUC(kappa),
        "v0_0": PUC(0.0, tuning_phase),
        "h0_0": PUC(0.0),
        "v0_1": PUC(0.0),
    }


def ring_reference(wl_um, settings, model):
    """Independent single-loop reduction for the left-face bar-state route.

    Includes the coupling PUC's phase and loss. This is only applicable when
    v0_0, h0_0 and v0_1 are bar; it is not the mesh solver.
    """
    for name in ("v0_0", "h0_0", "v0_1"):
        if settings.get(name, PUC()).kappa != 0:
            raise ValueError("Analytical ring reference requires three bar routes.")
    u = settings.get("h1_0", PUC()).transfer(wl_um, model)
    p = np.ones_like(np.asarray(wl_um), dtype=complex)
    for name in ("v0_0", "h0_0", "v0_1"):
        p *= settings[name].transfer(wl_um, model)[..., 0, 0]
    return u[..., 0, 0] + u[..., 0, 1] * p * u[..., 1, 0] / (1 - u[..., 1, 1] * p)


def draw_mesh(mesh, settings, ax=None, title="Fixed two-square waveguide mesh", labels=None):
    """Connectivity schematic (not a fabrication layout). Lines are both rails."""
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    if ax is None:
        _, ax = plt.subplots(figsize=(11, 5))
    delta = 0.18
    # These are actual optical rail centre-lines, not edges of a decorative grid.
    coords = {}
    for name, (x, y, orientation) in mesh.positions.items():
        if orientation == "h":
            endpoints = [(x-.5+delta, y+delta), (x-.5+delta, y-delta),
                         (x+.5-delta, y+delta), (x+.5-delta, y-delta)]
        else:
            endpoints = [(x+delta, y-.5+delta), (x-delta, y-.5+delta),
                         (x+delta, y+.5-delta), (x-delta, y+.5-delta)]
        for p, xy in zip(("a0", "a1", "b0", "b1"), endpoints):
            coords[f"{name}:{p}"] = xy
        for first, last in ((0, 2), (1, 3)):
            ax.plot([endpoints[first][0], endpoints[last][0]],
                    [endpoints[first][1], endpoints[last][1]], color="#526779", lw=2, zorder=1)
        setting = settings.get(name, PUC())
        state = "BAR" if setting.kappa == 0 else "CROSS" if setting.kappa == 1 else f"K={setting.kappa:.2f}"
        colour = "#d8e8f4" if state == "BAR" else "#eeeeee" if state == "CROSS" else "#ffe1a3"
        width, height = (0.34, 0.44) if orientation == "h" else (0.44, 0.34)
        ax.add_patch(Rectangle((x-width/2, y-height/2), width, height,
                               facecolor=colour, edgecolor="#334155", zorder=3))
        ax.text(x, y, f"{name}\n{state}", ha="center", va="center", fontsize=8, zorder=4)
    for first, second in mesh.connections:
        p, q = coords[first], coords[second]
        ax.plot([p[0], q[0]], [p[1], q[1]], color="#526779", lw=2)
        ax.plot(*p, ".", color="#526779", ms=4)
    for p in mesh.external_ports:
        ax.plot(*coords[p], "o", mfc="white", mec="#526779", ms=4)
    for port, (text, offset) in (labels or {}).items():
        ax.annotate(text, xy=coords[port], xytext=offset, textcoords="offset points",
                    ha="center", fontsize=9, color="#9a3412",
                    arrowprops={"arrowstyle": "->", "color": "#9a3412"})
    for r in range(mesh.rows):
        for c in range(mesh.cols):
            ax.text(c+.5, r+.5, f"square ({r}, {c})", ha="center", va="center", fontsize=9)
    ax.set(xlim=(-.48, mesh.cols+.48), ylim=(-.55, mesh.rows+.55), title=title)
    ax.set_aspect("equal")
    ax.axis("off")
    return ax
