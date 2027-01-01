"""Continuum mechanics and idealized branching theory (not exact finite ELS)."""
from dataclasses import dataclass
import numpy as np
from scipy.optimize import brentq


@dataclass(frozen=True)
class StrengthLaw:
    name: str = "uniform"
    shape: float = 2.0
    scale: float = 1.0

    def __post_init__(self):
        if self.name not in {"uniform", "weibull"}:
            raise ValueError("Supported laws: uniform and weibull")
        if self.shape <= 0 or self.scale <= 0:
            raise ValueError("Shape and scale must be positive")

    def sample(self, rng, n):
        if self.name == "uniform":
            return rng.uniform(np.nextafter(0.0, 1.0), 1.0, n)
        return self.scale * rng.weibull(self.shape, n)

    def survival(self, x):
        x = np.asarray(x, dtype=float)
        if self.name == "uniform":
            return np.clip(1-x, 0, 1)
        return np.exp(-np.power(np.maximum(x, 0)/self.scale, self.shape))

    def cdf(self, x):
        return 1 - self.survival(x)

    def pdf(self, x):
        x = np.asarray(x, dtype=float)
        if self.name == "uniform":
            return np.where((x >= 0) & (x < 1), 1., 0.)
        with np.errstate(divide="ignore", invalid="ignore"):
            y = np.maximum(x, 0)/self.scale
            density = self.shape/self.scale * y**(self.shape-1) * np.exp(-y**self.shape)
        return np.where(x >= 0, density, 0.)

    def mu(self, x):
        """Large-bundle mean x*h(x)/(1-H(x)) on the support's interior."""
        x = np.asarray(x, dtype=float)
        if self.name == "uniform":
            with np.errstate(divide="ignore", invalid="ignore"):
                return np.where((x >= 0) & (x < 1), x/(1-x), np.nan)
        return self.shape * (np.maximum(x, 0)/self.scale)**self.shape

    def capacity(self, x):
        return np.asarray(x) * self.survival(x)

    def critical(self):
        x = .5 if self.name == "uniform" else self.scale*self.shape**(-1/self.shape)
        return x, float(self.capacity(x))

    def conditional_sample(self, rng, x, count):
        """Strengths conditioned on T > x; used in forced-root experiments."""
        if self.name == "uniform":
            if not 0 <= x < 1:
                raise ValueError("Uniform conditional sampling requires 0 <= x < 1")
            return x + (1-x)*rng.random(count)
        return self.scale * ((x/self.scale)**self.shape + rng.exponential(size=count))**(1/self.shape)

    def conditional_failure_probability(self, x, x_next):
        """P(x < T <= x_next | T > x), stable near x_next=x."""
        if np.isinf(x_next):
            return 1.
        if self.name == "uniform":
            return float(np.clip((x_next-x)/(1-x), 0, 1)) if x < 1 else 0.
        delta = (x_next/self.scale)**self.shape - (x/self.scale)**self.shape
        return float(-np.expm1(-max(0., delta)))


def expected_size(mu):
    mu = np.asarray(mu, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(mu < 1, 1/(1-mu), np.inf)


def extinction_probability(mu):
    """Smallest fixed point q of q=exp(mu(q-1))."""
    if mu < 0:
        raise ValueError("mu must be nonnegative")
    if mu <= 1:
        return 1.
    # Solve for survival probability r>0; divide by r to remove trivial root.
    r = brentq(lambda r: -np.expm1(-mu*r)/r-1, 1e-14, 1., xtol=1e-14)
    return 1-r
