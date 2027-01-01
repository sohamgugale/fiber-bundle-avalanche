"""Exact, force-controlled equal-load-sharing (ELS) mechanics.

Thresholds are sorted once. Indices are zero-based strength ranks, not spatial locations.
The external force is held constant during an avalanche. A threshold equal to
current load is treated as failed. Continuous distributions produce ties with
probability zero, but the mechanics also handles exact ties.
"""
from dataclasses import dataclass
from collections import deque
import numpy as np


@dataclass(frozen=True)
class Bundle:
    strengths: np.ndarray
    forces: np.ndarray
    starts: np.ndarray
    ends: np.ndarray  # exclusive

    @property
    def sizes(self):
        return self.ends - self.starts

    @property
    def start_loads(self):
        return self.strengths[self.starts]

    @property
    def critical_stress(self):
        return float(self.forces.max() / self.strengths.size)

    @property
    def collapse_load(self):
        return float(self.start_loads[-1])


def sorted_strengths(strengths):
    t = np.sort(np.asarray(strengths, dtype=float))
    if t.ndim != 1 or not len(t) or not np.all(np.isfinite(t)) or np.any(t <= 0):
        raise ValueError("Expected a nonempty vector of finite, strictly positive strengths")
    return t


def simulate_bundle(strengths):
    """O(N log N) sorting + O(N) record scan. Strict records start avalanches."""
    t = sorted_strengths(strengths)
    n = len(t)
    forces = t * np.arange(n, 0, -1)
    previous_max = np.r_[-np.inf, np.maximum.accumulate(forces[:-1])]
    starts = np.flatnonzero(forces > previous_max)
    ends = np.r_[starts[1:], n]
    return Bundle(t, forces, starts, ends)


@dataclass(frozen=True)
class Node:
    fiber: int
    parent: int | None
    generation: int
    load_before: float
    load_after: float
    intact_before: int
    undiscovered_before: int
    children: tuple[int, ...]


@dataclass(frozen=True)
class Tree:
    nodes: tuple[Node, ...]
    force: float
    terminal: bool

    @property
    def size(self):
        return len(self.nodes)

    @property
    def generations(self):
        return np.bincount([node.generation for node in self.nodes])


def reconstruct_tree(strengths, start=0, *, order="ascending", presorted=False):
    """Reconstruct a single avalanche, starting at strength rank `start`.

    Discovered failed fibers are queued, but are progressively removed for the
    purpose of assigning each load increment to a parent. Pending fibers are
    still included in the bookkeeping denominator until processed. BFS ensures
    generation sizes equal simultaneous physical failure waves. The choice of
    sibling order can change edges, not the avalanche size or wave sizes.
    Assumes the starting configuration is stable apart from the triggered root.
    """
    t = np.asarray(strengths, dtype=float) if presorted else sorted_strengths(strengths)
    N = len(t)
    if not 0 <= start < N or order not in {"ascending", "descending"}:
        raise ValueError("Invalid start or sibling order")
    F = float(t[start] * (N - start))
    # For exact initial ties, the designated root receives the other tied fibers
    # when it is removed. This convention is immaterial for continuous strengths.
    queue = deque([(start, None, 0)])
    discovered = start + 1
    removed = start
    nodes = []
    while queue:
        fiber, parent, gen = queue.popleft()
        n = N - removed
        x = F / n
        m = N - discovered
        x_next = F / (n - 1) if n > 1 else np.inf
        # Compare required forces directly, as in simulate_bundle. searchsorted
        # gives a candidate boundary; correct near a roundoff-level equality.
        end = int(np.searchsorted(t, x_next, side="right"))
        if n > 1:
            while end > discovered and t[end-1] * (n-1) > F:
                end -= 1
            while end < N and t[end] * (n-1) <= F:
                end += 1
        end = max(discovered, end)
        children = tuple(range(discovered, end))
        nodes.append(Node(fiber, parent, gen, x, x_next, n, m, children))
        iterator = children if order == "ascending" else reversed(children)
        queue.extend((child, fiber, gen + 1) for child in iterator)
        discovered = end
        removed += 1
    return Tree(tuple(nodes), F, removed == N)


def simultaneous_waves(strengths, start=0, *, presorted=False):
    """Reference mechanical avalanche: remove all overloaded fibers in waves."""
    t = np.asarray(strengths, float) if presorted else sorted_strengths(strengths)
    N = len(t)
    F = float(t[start] * (N - start))
    removed, wave = start, 1
    waves = []
    while wave:
        waves.append(wave)
        removed += wave
        n = N - removed
        if n == 0:
            break
        # Independent direct mechanical reference (O(N) per wave).
        wave = int(np.count_nonzero(t[removed:] * n <= F))
    return np.array(waves)
